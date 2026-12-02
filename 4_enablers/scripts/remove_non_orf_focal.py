#!/usr/bin/env python3
"""
remove_non_orf_focal.py  (stage 4, step 7b2; T2T 2026-11-30, method option focal_cds_orf_required)

Remove candidates whose focal coding sequence, read from the focal genome, is not an open reading frame: its length is not a multiple of 3,
or it has a stop codon in frame before the last codon. The focal sequence is the focal row of the candidate's stage 3 alignment with
gaps removed; stage 3 builds it from the genome over the annotated exons, and since 2026-11-30 the input step merge_micro_introns.py
puts back the 1-5 bases that some gene models skip with 1-2 bp "introns" to read through a frameshift. Such a model is not encoded by
its genome, so the candidate is dropped (DNG and PDNG alike).

Reads and rewrites <out_prefix>_nodes_summary_filtered.tsv (the step 7b output) and writes <out_prefix>_non_orf_focal_removed.tsv
with one row per removed gene (length, reasons). Run right after step 7b, which regenerates the filtered file.

Usage: python3 remove_non_orf_focal.py NODES_DIR ALN_DIR FOCAL_SPECIES OUT_PREFIX
"""
import csv
import glob
import os
import sys

STOPS = {"TAA", "TAG", "TGA"}


def die(msg):
    sys.exit(f"ERROR: {msg}")


def focal_row(path, focal):
    seq, on = [], False
    for line in open(path):
        if line.startswith(">"):
            on = line[1:].split(".")[0] == focal
        elif on:
            seq.append(line.strip().upper())
    if not seq:
        die(f"no {focal} row in {path}")
    return "".join(seq).replace("-", "")


def reasons(s):
    why = []
    if len(s) % 3:
        why.append("length_not_multiple_of_3")
    if any(s[i:i + 3] in STOPS for i in range(0, len(s) - 3 - len(s) % 3, 3)):
        why.append("in_frame_internal_stop")
    return why


def main():
    if len(sys.argv) != 5:
        sys.exit(__doc__)
    nodes_dir, aln_dir, focal, prefix = sys.argv[1:5]
    summ = os.path.join(nodes_dir, f"{prefix}_nodes_summary_filtered.tsv")
    if not os.path.isfile(summ):
        die(f"not found: {summ}")
    with open(summ, newline="") as fh:
        rd = csv.DictReader(fh, delimiter="\t")
        fields, rows = rd.fieldnames, list(rd)
    kept, removed, no_aln = [], [], []
    for r in rows:
        g = r["geneID"]
        f = glob.glob(os.path.join(aln_dir, f"{focal}_{g}_*.aln"))
        if not f and g.endswith(".p"):
            f = glob.glob(os.path.join(aln_dir, f"{focal}_{g[:-2]}_*.aln"))
        if not f:
            # Brassicaceae 2026-12-01: an LSG with no stage 3 alignment (17 in the 32,210 catalog) is left for the later steps
            # that handle unaligned loci; it cannot be tested here
            no_aln.append(g)
            kept.append(r)
            continue
        if len(f) != 1:
            die(f"{len(f)} alignments for {g} in {aln_dir}")
        s = focal_row(f[0], focal)
        why = reasons(s)
        if why:
            removed.append([g, r["Gene_type"], r["ORF_Node"], len(s), ";".join(why)])
        else:
            kept.append(r)
    if len(kept) + len(removed) != len(rows):
        die("kept + removed does not equal the input rows")
    if removed:  # same writer as step 7c; the table is left untouched when nothing is removed
        tmp = summ + ".tmp"
        with open(tmp, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=fields, delimiter="\t")
            w.writeheader()
            w.writerows(kept)
        os.replace(tmp, summ)
    with open(os.path.join(nodes_dir, f"{prefix}_non_orf_focal_removed.tsv"), "w") as fh:
        fh.write("geneID\tGene_type\tORF_Node\tfocal_cds_len\treason\n")
        for x in removed:
            fh.write("\t".join(map(str, x)) + "\n")
    with open(os.path.join(nodes_dir, f"{prefix}_non_orf_focal_no_alignment.tsv"), "w") as fh:   # audit 2026-12-02
        fh.write("geneID\n" + "".join(g + "\n" for g in no_aln))
    print(f"  {prefix}: {len(rows)} in, {len(removed)} removed (focal genome CDS not an ORF), {len(kept)} kept "
          f"({len(no_aln)} without an alignment, not tested{': ' + ','.join(no_aln[:5]) if no_aln else ''})", file=sys.stderr)


if __name__ == "__main__":
    main()
