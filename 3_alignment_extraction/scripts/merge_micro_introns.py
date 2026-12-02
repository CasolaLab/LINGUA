#!/usr/bin/env python3
"""
merge_micro_introns.py - stage 3 input step (T2T, 2026-11-30): put back the genome bases that a gene model skips with a micro-intron.

Some NCBI models (Gnomon "LOW QUALITY PROTEIN" models, a few curated RefSeq models) skip 1-5 genome bases through "introns" of 1-2 bp so
that the annotated protein reads through a frameshift. No real intron is that short. Here every pair of consecutive CDS exons of a
transcript separated by fewer than --max-intron bp (default 30) is merged into one exon that includes the skipped bases, and the CDS of
that transcript is cut again from the genome, so the focal row of stage 3 is the genome sequence. Stage 4 option focal_cds_orf_required
then tests whether that sequence is still an ORF.

Input folder (one species): <Species>.bed (header line; chrom, start (0-based), end, name, score, strand, transcript ID), cds.fna
(records named by transcript ID), genome.fna (+ .fai), proteins.faa. Output folder: <Species>.bed, cds.fna, genome.fna, genome.fna.fai and
proteins.faa (links), micro_intron_merges.tsv (one row per merged transcript). Transcripts without a micro-intron keep their BED rows and
CDS records byte for byte. Checks (the script stops on any failure): every merged CDS, with the restored bases removed again, equals the
input CDS; its length equals the input length plus the restored bases; the merged BED exons span exactly the original exons and introns.

--noncanonical-only (Brassicaceae, 2026-12-01): merge only micro-introns whose bases, on the transcript strand, do not start and end with
GT-AG, GC-AG or AT-AC. In the 32,999 Brassicaceae input models 139 of 171 introns < 30 bp are canonical GT-AG/GC-AG introns of 6-29 bp
(TAIR among them); merging them shifts the frame of correct models. The canonical ones kept are listed in micro_introns_kept_canonical.tsv.
--min-canonical-intron N (2026-12-02, his decision: N = 20 for Brassicaceae): with --noncanonical-only, a gap shorter than N bp is
merged whatever its end bases, because no intron that short is real; GT...AG at the ends of a 4-19 bp gap is taken as chance
(38 such gaps of 4-19 bp in the 32,999 Brassicaceae models, 17 of them TAIR). Default 0 keeps the earlier behaviour.

Usage: python3 merge_micro_introns.py IN_DIR OUT_DIR SPECIES [--max-intron 30] [--noncanonical-only] [--min-canonical-intron 20]
       [--samtools PATH]
"""
import argparse
import os
import subprocess
import sys

RC = str.maketrans("ACGTNacgtn", "TGCANtgcan")
STOPS = {"TAA", "TAG", "TGA"}


def die(msg):
    sys.exit(f"ERROR: {msg}")


def read_fasta_raw(path, bed_len=None):
    """[(header line, [sequence lines])] in file order, plus {ID: sequence}. A repeated ID stops the run, unless bed_len
    ({ID: (0-based BED exon total, 1-based total)}) is given: then the record whose length equals it is kept, or the last record when none or several
    match (as stage 3 prepare_species_inputs.py, 2026-12-02; A. arabicum has 39 repeated CDS IDs); the others are dropped."""
    recs = []
    for line in open(path):
        if line.startswith(">"):
            recs.append([line, []])
        elif recs:
            recs[-1][1].append(line)
    key = lambda h: h[1:].split()[0].split("__")[0]  # noqa: E731
    seq = lambda r: "".join(x.strip() for x in r[1]).upper()  # noqa: E731
    groups = {}
    for i, r in enumerate(recs):
        groups.setdefault(key(r[0]), []).append(i)
    keep = set()
    for k, idx in groups.items():
        if len(idx) == 1:
            keep.add(idx[0])
            continue
        if bed_len is None:
            die(f"duplicate record {k} in {path}")
        pick = idx[-1]
        for n in bed_len.get(k, (None,)):       # BED totals, 0-based then 1-based, as prepare_species_inputs.py
            m = [i for i in idx if len(seq(recs[i])) == n]
            if len(m) == 1:
                pick = m[0]
                break
        keep.add(pick)
    recs = [r for i, r in enumerate(recs) if i in keep]
    return recs, {key(r[0]): seq(r) for r in recs}


def faidx(samtools, genome, chrom, s0, e0):
    """genome bases [s0, e0) (0-based half-open), plus strand."""
    r = subprocess.run([samtools, "faidx", genome, f"{chrom}:{s0 + 1}-{e0}"], capture_output=True, text=True)
    if r.returncode != 0:
        die(f"samtools faidx failed for {chrom}:{s0 + 1}-{e0}: {r.stderr.strip()}")
    seq = "".join(r.stdout.split("\n")[1:]).upper()
    if len(seq) != e0 - s0:
        die(f"samtools returned {len(seq)} bases for {chrom}:{s0 + 1}-{e0}")
    return seq


CANONICAL = {"GT-AG", "GC-AG", "AT-AC"}


def splice_site(samtools, genome, chrom, s0, e0, strand):
    """donor-acceptor dinucleotides of the intron [s0, e0) on the transcript strand, e.g. GT-AG"""
    q = faidx(samtools, genome, chrom, s0, e0)
    if strand == "-":
        q = q.translate(RC)[::-1]
    return f"{q[:2]}-{q[-2:]}" if len(q) >= 4 else "short"


def orf_status(s):
    why = []
    if len(s) % 3:
        why.append("length_not_multiple_of_3")
    if any(s[i:i + 3] in STOPS for i in range(0, len(s) - 3 - len(s) % 3, 3)):
        why.append("in_frame_internal_stop")
    return ";".join(why) or "ORF"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("in_dir")
    ap.add_argument("out_dir")
    ap.add_argument("species")
    ap.add_argument("--max-intron", type=int, default=30)
    ap.add_argument("--noncanonical-only", action="store_true",
                    help="merge only micro-introns without GT-AG, GC-AG or AT-AC splice sites (Brassicaceae, 2026-12-01)")
    ap.add_argument("--min-canonical-intron", type=int, default=0,
                    help="with --noncanonical-only, gaps shorter than this are merged even with canonical sites "
                         "(Brassicaceae: 20, his decision 2026-12-02)")
    ap.add_argument("--samtools", default="samtools")
    a = ap.parse_args()
    sp = a.species
    bed_in = os.path.join(a.in_dir, f"{sp}.bed")
    cds_in = os.path.join(a.in_dir, "cds.fna")
    genome = os.path.join(a.in_dir, "genome.fna")
    for p in (bed_in, cds_in, genome, genome + ".fai", os.path.join(a.in_dir, "proteins.faa")):
        if not os.path.exists(p):
            die(f"missing input {p}")
    if os.path.exists(a.out_dir):
        die(f"{a.out_dir} exists; refusing to overwrite")
    os.makedirs(a.out_dir)

    header, rows, order = None, {}, []
    for line in open(bed_in):
        t = line.rstrip("\n").split("\t")
        if header is None and (line.startswith("#") or not t[1].isdigit()):
            header = line
            continue
        tid = t[6]
        if tid not in rows:
            rows[tid] = []
            order.append(tid)
        rows[tid].append((line, t[0], int(t[1]), int(t[2]), t[4], t[5]))
    recs, cds = read_fasta_raw(cds_in, {t: (sum(x[3] - x[2] for x in r), sum(x[3] - x[2] + 1 for x in r)) for t, r in rows.items()})
    if set(cds) != set(rows):
        die(f"BED and cds.fna transcripts differ: {len(set(rows) ^ set(cds))}")

    merges, new_rows, kept_canonical = [], {}, []
    for tid in order:
        ex = sorted(rows[tid], key=lambda x: x[2])
        chrom, strand = ex[0][1], ex[0][5]
        if any(x[1] != chrom or x[5] != strand for x in ex):
            die(f"{tid}: exons on more than one chromosome or strand")
        groups = [[ex[0]]]
        introns = []
        for x in ex[1:]:
            gap = x[2] - groups[-1][-1][3]
            if gap < 0:
                die(f"{tid}: overlapping exons")
            if a.min_canonical_intron <= gap < a.max_intron and gap > 0 and a.noncanonical_only:
                site = splice_site(a.samtools, genome, chrom, groups[-1][-1][3], x[2], strand)
                if site in CANONICAL:
                    kept_canonical.append([sp, tid, chrom, strand, groups[-1][-1][3], x[2], gap, site])
                    groups.append([x])
                    continue
            if gap < a.max_intron:
                if gap > 0:                          # abutting exons (gap 0) are joined with nothing to restore (review 2026-11-30)
                    introns.append((groups[-1][-1][3], x[2]))
                groups[-1].append(x)
            else:
                groups.append([x])
        if not introns:
            new_rows[tid] = [x[0] for x in rows[tid]]
            continue
        merged = [(g[0][2], g[-1][3]) for g in groups]
        lines = []
        for s0, e0 in merged:
            lines.append("\t".join([chrom, str(s0), str(e0), f"{tid}__CDS_{s0}_{e0}", ex[0][4], strand, tid]) + "\n")
        starts_in = [x[2] for x in rows[tid]]
        if len(starts_in) > 1 and starts_in == sorted(starts_in, reverse=True):
            lines = lines[::-1]                      # keep the input's row order (descending starts)
        new_rows[tid] = lines
        # CDS from the genome over the merged exons, transcript order
        parts = [faidx(a.samtools, genome, chrom, s0, e0) for s0, e0 in merged]
        seq = "".join(parts)
        skipped = [faidx(a.samtools, genome, chrom, s0, e0) for s0, e0 in introns]
        if strand == "-":
            seq = seq.translate(RC)[::-1]
            skipped_t = [x.translate(RC)[::-1] for x in skipped][::-1]
        else:
            skipped_t = skipped
        # check: removing the restored bases gives back the input CDS
        keep = "".join(faidx(a.samtools, genome, chrom, x[2], x[3]) for x in ex)
        if strand == "-":
            keep = keep.translate(RC)[::-1]
        if keep != cds[tid]:
            die(f"{tid}: genome exons do not reproduce the input CDS")
        n_add = sum(e0 - s0 for s0, e0 in introns)
        if len(seq) != len(cds[tid]) + n_add:
            die(f"{tid}: merged CDS length {len(seq)} != {len(cds[tid])} + {n_add}")
        # positions (transcript order, 1-based CDS coordinates of the merged CDS) where restored bases sit
        pos = []
        for s0, e0 in introns:
            if strand == "+":
                before = sum(min(x[3], s0) - x[2] for x in ex if x[2] < s0) + sum(e - s for s, e in introns if e <= s0)
            else:
                before = sum(x[3] - max(x[2], e0) for x in ex if x[3] > e0) + sum(e - s for s, e in introns if s >= e0)
            pos.append(before + 1)
        merges.append([tid, chrom, strand, len(ex), len(merged), len(introns), ",".join(str(e - s) for s, e in introns),
                       ",".join(skipped_t), ",".join(map(str, sorted(pos))), len(cds[tid]), len(seq), orf_status(cds[tid]), orf_status(seq)])
        cds[tid] = seq

    with open(os.path.join(a.out_dir, f"{sp}.bed"), "w") as fh:
        if header:
            fh.write(header)
        for tid in order:
            fh.writelines(new_rows[tid])
    merged_ids = {m[0] for m in merges}
    with open(os.path.join(a.out_dir, "cds.fna"), "w") as fh:
        for h, lines in recs:
            k = h[1:].split()[0].split("__")[0]
            if k in merged_ids:
                s = cds[k]
                fh.write(h + "".join(s[i:i + 60] + "\n" for i in range(0, len(s), 60)))
            else:
                fh.write(h + "".join(lines))
    with open(os.path.join(a.out_dir, "micro_intron_merges.tsv"), "w") as fh:
        fh.write("transcript\tchrom\tstrand\texons_in\texons_out\tmicro_introns\tmicro_intron_bp\trestored_bases\trestored_cds_pos\t"
                 "cds_len_in\tcds_len_out\torf_in\torf_out\n")
        for m in merges:
            fh.write("\t".join(map(str, m)) + "\n")
    if a.noncanonical_only:
        with open(os.path.join(a.out_dir, "micro_introns_kept_canonical.tsv"), "w") as fh:
            fh.write("species\ttranscript\tchrom\tstrand\tstart0\tend0\tlength\tsplice_site\n")
            for k in kept_canonical:
                fh.write("\t".join(map(str, k)) + "\n")
    for f in ("genome.fna", "genome.fna.fai", "proteins.faa"):
        os.symlink(os.path.realpath(os.path.join(a.in_dir, f)), os.path.join(a.out_dir, f))
    print(f"{sp}: {len(order)} transcripts, {len(merges)} with micro-introns merged "
          f"({sum(m[5] for m in merges)} micro-introns); ORF after merge: "
          f"{sum(1 for m in merges if m[12] == 'ORF')}, not ORF: {sum(1 for m in merges if m[12] != 'ORF')}")


if __name__ == "__main__":
    main()
