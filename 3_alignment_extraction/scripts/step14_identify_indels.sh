#!/usr/bin/env bash
# ==============================================================================
# Script: step14_identify_indels.sh
# Description: Biological mutation identifier. Maps insertions and deletions across the alignments. Specifically flags catastrophic 3-bp insertions that themselves form a premature stop codon (TAG, TAA, TGA).
# Usage: ./step14_identify_indels.sh <step9_trimmed_dir> <output_dir> <bed_file> <reference_species> <step11_summary_tsv> [missing_data_mask_tsv [masked_deletions_tsv]]
#
# 2026-10-28 (LINGUA stage 3, NEE revision): optional 6th argument, the missing-data mask written by step 8c
# (step8c_missing_data.tsv: alignment, species, exon, ref_start, ref_end, reason). A deletion of a species whose
# whole span lies inside a masked reference range of that species is NOT reported: the species has no aligned
# sequence there (exon absent from the alignment, or exon piece removed by step 8c), which is missing data, not a
# deletion. Masked reference ranges (BED genomic coordinates, 0-based half-open) are converted to CDS positions
# through the exon order of the transcript. Without the argument the behaviour is unchanged.
# 2026-10-29 to 2026-11-15: a deletion that overlapped the mask was TRIMMED to its part(s) outside the mask and the
# remainders were reported. Since 2026-11-15 a deletion run that overlaps the mask is not reported at all (the run
# covers missing data; a trimmed remainder of an unaligned end became an internal deletion at an exon boundary), and
# neither is a deletion run that reaches the first or last reference CDS base (an unaligned end of the sequence).
# Alignment files are read in sorted order; optional 7th argument writes every
# deletion not reported for either reason (action unaligned_end or masked_out) to a TSV. Keep that TSV outside
# <output_dir>: stage 4 reads every .tsv in the step 14 folder as indel calls.
#
# Insertions: step 9 output has no column where the reference has a gap (in the Capra hircus test, 2026-11-10, the
# reference rows had no gaps already in the step 1 MAFs, and step 9 removes any such column), so the insertion
# branch below (frameshift insertions, 3-bp stop insertions) never fires on step 9 alignments.
# T2T 2026-11-29: step 8d version 5 (REINSERT=1) with step 9 KEEP_REF_GAP_COLUMNS=1 puts the hidden insertions back, so
# reference-gap columns exist. Set INSERTIONS_TSV=<file outside output_dir> to write EVERY insertion run there (one row per run:
# IndelStart_RefPos = IndelEnd_RefPos = the reference CDS position before the insertion, 0 if before the first base, plus the
# inserted bases) and keep insertions out of the step 14 tables, which stage 4 reads as deletions. Without INSERTIONS_TSV the
# old branch below writes frameshifting insertions into the step 14 tables.
# INSERTION_EVENTS=1 (T2T 2026-11-29, his decision: frameshifting insertions are disablers like deletions): every insertion run whose
# length is not a multiple of 3 is ALSO written to the step 14 tables, as IndelStart_RefPos = IndelEnd_RefPos = -p (minus the reference
# CDS position after which it is inserted) and IndelLength = its length. The negative position marks it as an insertion and keeps it
# a separate event from any deletion at p; stage 4 reads it as an indel event (see stage4 README, "Insertion events").
# ==============================================================================

set -euo pipefail

if [ "$#" -lt 5 ] || [ "$#" -gt 7 ]; then
  echo "Usage: $0 <step9_trimmed_dir> <output_dir> <bed_file> <reference_species> <step11_summary_tsv> [missing_data_mask_tsv [masked_deletions_tsv]]"
  exit 1
fi
if [ "$#" -eq 7 ] && [ -z "$6" ]; then
  echo "Error: masked_deletions_tsv (7th argument) needs a missing_data_mask_tsv (6th argument)" >&2
  exit 1
fi

python3 - "$1" "$2" "$3" "$4" "$5" "${6:-}" "${7:-}" << 'EOF'
import os, sys, glob

input_dir, output_dir, bed_file, reference_species, summary_file, mask_file, audit_file = sys.argv[1:8]
if audit_file and os.path.abspath(os.path.dirname(audit_file) or ".") == os.path.abspath(output_dir):
    sys.exit("Error: write the masked-deletions TSV outside the step 14 output folder (stage 4 reads every .tsv there)")
os.makedirs(output_dir, exist_ok=True)
out_master = os.path.join(output_dir, "master_indels.tsv")

STOP_CODONS = {"TAG", "TGA", "TAA"}
ins_file = os.environ.get("INSERTIONS_TSV", "")
if ins_file and os.path.abspath(os.path.dirname(ins_file) or ".") == os.path.abspath(output_dir):
    sys.exit("Error: write INSERTIONS_TSV outside the step 14 output folder (stage 4 reads every .tsv there)")
ins_rows = []
ins_events = os.environ.get("INSERTION_EVENTS", "0") == "1"
if ins_events and not ins_file:
    sys.exit("Error: INSERTION_EVENTS=1 needs INSERTIONS_TSV")

# We keep bed_map for legacy compatibility but prioritize summary_file data
bed_map = {}
with open(bed_file, "r") as f:
    for line in f:
        if line.strip() and not line.startswith("#"):
            parts = line.strip().split("\t")
            if len(parts) >= 7:
                bed_map[parts[6].strip()] = {"chrom": parts[0], "strand": parts[5]}

# Load metadata strictly from the step 11 summary file
# 1:tid, 2:chrom, 3:strand; reference length = actual_nt (trimmed reference length),
# found by name because step 11 appends its columns after however many step 8 wrote
meta_map = {}
with open(summary_file, "r") as f:
    summary_header = f.readline().rstrip("\r\n").split("\t")
    if "actual_nt" not in summary_header:
        sys.exit(f"Error: no actual_nt column in {summary_file}; pass the step 11 summary")
    len_idx = summary_header.index("actual_nt")
    for line in f:
        if line.strip():
            parts = line.rstrip("\r\n").split("\t")
            if len(parts) > len_idx:
                meta_map[parts[0].strip()] = {
                    "tid": parts[1].strip(),
                    "chrom": parts[2].strip(),
                    "strand": parts[3].strip(),
                    "length": parts[len_idx].strip()
                }

# missing-data mask -> per (alignment, species) list of CDS intervals [a, b] (1-based, inclusive)
exons_by_tid = {}
with open(bed_file, "r") as f:
    for line in f:
        if line.strip() and not line.startswith("#"):
            parts = line.strip().split("\t")
            if len(parts) >= 7 and parts[1].strip().isdigit() and parts[2].strip().isdigit():
                exons_by_tid.setdefault(parts[6].strip(), []).append((int(parts[1]), int(parts[2]), parts[5].strip()))
def cds_interval(tid, r0, r1):
    """CDS positions covered by the genomic half-open range [r0, r1) of transcript tid, clipped to its exons."""
    exs = exons_by_tid.get(tid)
    if not exs:
        return None
    minus = exs[0][2] == "-"
    order = sorted(exs, key=lambda x: x[0], reverse=minus)
    cum, out = 0, []
    for s0, e0, _ in order:
        lo, hi = max(r0, s0), min(r1, e0)
        if lo < hi:
            if minus:
                a, b = cum + (e0 - hi) + 1, cum + (e0 - lo)
            else:
                a, b = cum + (lo - s0) + 1, cum + (hi - s0)
            out.append((a, b))
        cum += e0 - s0
    return out
masked = {}
n_mask_rows = 0
if mask_file:
    n_unmapped = 0
    with open(mask_file, "r") as f:
        next(f)
        for line in f:
            aln, sp, exon, r0, r1, reason = line.rstrip("\n").split("\t")
            # transcript of the alignment from the step 11 summary (contig names may contain underscores)
            tid = meta_map.get(aln, {}).get("tid")
            if tid is None:
                sys.exit(f"ERROR: mask alignment {aln} not in the step 11 summary")
            ivs = cds_interval(tid, int(r0), int(r1))
            if not ivs:
                # a block made only of the padding base step 4 adds beyond an exon end (trimmed by step 9) maps
                # to nothing and is ignored; anything else outside the exons is an error
                exs = exons_by_tid.get(tid, [])
                padding = int(r1) - int(r0) <= 1 and any(int(r0) in (s0 - 1, e0) for s0, e0, _ in exs)
                if padding:
                    continue
                n_unmapped += 1
            for a, b in ivs or []:
                masked.setdefault((aln, sp), []).append((a, b))
                n_mask_rows += 1
    if n_unmapped:
        sys.exit(f"ERROR: {n_unmapped} mask rows did not map to any exon of their transcript")
    # coalesce overlapping or adjacent masked intervals: a species absent from two consecutive exons shows one gap
    # run spanning both, and that run must count as masked
    for key, ivs in masked.items():
        ivs.sort()
        merged = []
        for a, b in ivs:
            if merged and a <= merged[-1][1] + 1:
                merged[-1] = (merged[-1][0], max(merged[-1][1], b))
            else:
                merged.append((a, b))
        masked[key] = merged
def unmasked_parts(aln, sp, a, b):
    """[a, b] minus the masked intervals of (aln, sp) -> (remainders longer than 1 bp, 1-bp remainders dropped at a
    mask boundary, whether [a, b] overlaps the mask)."""
    ivs = masked.get((aln, sp), [])
    if not any(x <= b and y >= a for x, y in ivs):
        return [(a, b)], [], False
    parts, cur = [], a
    for x, y in ivs:
        if y < cur or x > b:
            continue
        if x > cur:
            parts.append((cur, x - 1))
        cur = max(cur, y + 1)
    if cur <= b:
        parts.append((cur, b))
    return [(x, y) for x, y in parts if y - x + 1 > 1], [(x, y) for x, y in parts if y - x + 1 <= 1], True
n_masked_out = 0
n_terminal = 0
audit_rows = []
header = "file_name\tgff_transcriptID\tChromosome\tStart\tEnd\tSpecies\tIndelStart_RefPos\tIndelEnd_RefPos\tIndelLength\tgff_strand_ref\tcds_length\treference_length\n"
all_rows = []

def fmt(ivs):
    return ";".join(f"{x}-{y}" for x, y in ivs) or "-"

for aln_file in sorted(glob.glob(os.path.join(input_dir, "*.aln"))):
    file_name = os.path.basename(aln_file).replace(".aln", "")
    if not file_name.startswith(reference_species): continue

    # Pull attributes from summary map
    metadata = meta_map.get(file_name, {})
    tid = metadata.get("tid", "NA")
    chrom = metadata.get("chrom", "NA")
    strand = metadata.get("strand", "NA")
    ref_length_val = metadata.get("length", "NA")

    # --- ROBUST ID EXTRACTION (For Coordinates) ---
    clean_fname = file_name
    if clean_fname.startswith(reference_species + "_"):
        clean_fname = clean_fname[len(reference_species)+1:]

    parts = clean_fname.split("_")
    start_coord = parts[-2] if len(parts) > 1 else "0"
    end_coord = parts[-1] if len(parts) > 1 else "0"

    def indel_rows(is_insertion, length, indel_seq, sp, a, b):
        """Rows to report for one indel run: an insertion that shifts the frame (or is a 3-bp stop), or a frameshifting
        deletion that neither reaches the first or last reference CDS base nor overlaps the missing-data mask.
        2026-11-15: a deletion run reaching a CDS end is an unaligned end of the sequence, and a run overlapping
        the mask covers missing data; neither is reported, in whole or in part. Until 2026-11-15 a run overlapping
        the mask was trimmed and its unmasked remainders were reported, so an unaligned end that crossed a missing
        exon became an internal deletion at the exon boundary (Brassicaceae AT5G03710.1: 14-78 reported for a run
        over 1-78), and terminal runs were left to stage 4."""
        global n_masked_out, n_terminal
        def row(x, y, L):
            return [file_name, tid, chrom, start_coord, end_coord, sp, str(x), str(y), str(L), strand, cds_len, str(ref_length_val)]
        if is_insertion and ins_file:
            ins_rows.append(row(a, b, length) + [indel_seq])
            if ins_events and length % 3 != 0:
                if a != b:
                    sys.exit(f"Error: insertion run in {file_name} {sp} spans reference positions {a}-{b}")
                return [row(-a, -b, length)]
            return []
        if is_insertion:
            if length % 3 != 0 or (length == 3 and indel_seq in STOP_CODONS):
                return [row(a, b, length)]
            return []
        if a == 1 or b == ref_pos_map[-1]:
            n_terminal += 1
            audit_rows.append([file_name, tid, sp, str(a), str(b), str(length), "unaligned_end", "-", "-", "-"])
            return []
        parts, boundary_1bp, overlapped = unmasked_parts(file_name, sp, a, b)
        if overlapped:
            n_masked_out += 1
            audit_rows.append([file_name, tid, sp, str(a), str(b), str(length), "masked_out", "-", "-", "-"])
            return []
        return [row(a, b, length)] if length % 3 != 0 else []

    species_seqs = {}
    with open(aln_file, "r") as f:
        curr_sp, curr_seq = None, []
        for line in f:
            if line.startswith(">"):
                if curr_sp: species_seqs[curr_sp] = "".join(curr_seq)
                curr_sp = line[1:].strip().split(".")[0]
                curr_seq = []
            else:
                curr_seq.append(line.strip())
        if curr_sp: species_seqs[curr_sp] = "".join(curr_seq)

    ref_seq = species_seqs.get(reference_species)
    if not ref_seq: continue

    ref_pos_map = []
    curr_p = 0
    for char in ref_seq:
        if char != "-": curr_p += 1
        ref_pos_map.append(curr_p)

    file_specific_rows = []

    for sp, sp_seq in species_seqs.items():
        if sp == reference_species: continue
        cds_len = str(len(sp_seq.replace("-", "")))
        in_indel, indel_type, start_col, run_len = False, None, 0, 0

        for i in range(len(ref_seq)):
            r, s = ref_seq[i], sp_seq[i]
            # T2T 2026-11-29: a column where both the reference and this row have a gap (another row's insertion, REINSERT=1)
            # neither ends nor extends a run, so a deletion across it stays one deletion; lengths count focal columns
            # (deletions) or row bases (insertions). Alignments without reference-gap columns give exactly the earlier output.
            if r == "-" and s == "-":
                continue
            cur = "Deletion" if (s == "-" and r != "-") else "Insertion" if (s != "-" and r == "-") else None

            if cur != indel_type:
                if in_indel:
                    length = run_len
                    is_insertion = (indel_type == "Insertion")
                    indel_seq = sp_seq[start_col:i].replace("-", "").upper()

                    # --- STRICT BIOLOGICAL FILTER ---
                    for row_data in indel_rows(is_insertion, length, indel_seq, sp, ref_pos_map[start_col], ref_pos_map[i-1]):
                        all_rows.append(row_data)
                        file_specific_rows.append(row_data)

                if cur:
                    in_indel, indel_type, start_col, run_len = True, cur, i, 0
                else:
                    in_indel, indel_type = False, None
            if cur:
                run_len += 1

        if in_indel:
            length = run_len
            is_insertion = (indel_type == "Insertion")
            indel_seq = sp_seq[start_col:].replace("-", "").upper()

            # --- STRICT BIOLOGICAL FILTER (End of sequence) ---
            for row_data in indel_rows(is_insertion, length, indel_seq, sp, ref_pos_map[start_col], ref_pos_map[-1]):
                all_rows.append(row_data)
                file_specific_rows.append(row_data)

    indiv_path = os.path.join(output_dir, f"{file_name}_indels.tsv")
    with open(indiv_path, "w") as ind:
        ind.write(header)
        for r in file_specific_rows: ind.write("\t".join(r) + "\n")

all_rows.sort(key=lambda x: (x[1], int(x[6]) if x[6].isdigit() else 0))
with open(out_master, "w") as f:
    f.write(header)
    for r in all_rows: f.write("\t".join(r) + "\n")

print(f"Indels done. Master summary at {out_master}")
if ins_file:
    with open(ins_file, "w") as f:
        f.write(header.rstrip("\n") + "\tInsertedBases\n")
        for r in sorted(ins_rows, key=lambda x: (x[1], x[5], int(x[6]))):
            f.write("\t".join(r) + "\n")
    print(f"Insertions (all {len(ins_rows)} runs, not in the step 14 tables) written to {ins_file}")
print(f"Deletion runs reaching the first or last reference CDS base (unaligned ends) not reported: {n_terminal}")
if mask_file:
    print(f"Missing-data mask: {n_mask_rows} masked CDS intervals; {n_masked_out} deletion runs overlapping them not "
          f"reported")
if audit_file:
    with open(audit_file, "w") as f:
        f.write("file_name\tgff_transcriptID\tSpecies\tDeletionStart_RefPos\tDeletionEnd_RefPos\tDeletionLength\t"
                "action\treported_remainders\tinframe_remainders_dropped\tboundary_1bp_remainders_dropped\n")
        for r in audit_rows:
            f.write("\t".join(r) + "\n")
    print(f"Deletions not reported ({len(audit_rows)}: unaligned ends and runs over missing data) listed in {audit_file}")
EOF
