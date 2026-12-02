#!/usr/bin/env python3
"""
add_start_codon_events.py  (stage 4, step 5b; method option start_codon_events, T2T 2026-11-13)

Start-codon gain as an enabler. For every locus whose focal start codon is ATG, every other alignment row (ancestor
or living species) with an aligned non-ATG codon at the focal start-codon columns (no gap, no N) gets one row in the
step 13 stop table, at StopCodonStart_RefPos 1 with StopCodon "noATG_<codon>". Position 1 is in the focal frame and is
never the focal terminal stop, so from here on the event follows every stop rule unchanged: shared by >= 2 consecutive
lineage ancestors, conditional N0, step 6c, synteny, ORF-clade consistency, option B (living carriers = living species
with a non-ATG codon there), step 7g. Any non-ATG codon counts as the same event. A row already present at position 1
for that taxon (a stop codon there) is not duplicated.

start_codon_extension_max (2026-11-14): a row is not a carrier when it already has an ATG-initiated ORF that reads at
least this % of the focal CDS in the focal frame. In such a row the start-codon change only extends an existing open
frame at its 5' end (Brassicaceae locus KAF8101894.1: every ancestor N1-N19 open in frame from a downstream ATG over
73.7% of the CDS). Rows skipped this way are listed in start_codon_extension_rows_<F>.tsv in STOPS_DIR.

Split start codons (T2T 2026-11-30, as step 5a for stops): when a row has bases in focal-gap columns between the first and the
third focal column of the start codon (stage 3 REINSERT=1 insertions), its start codon is not the triplet on the three focal
columns. It is read over all the codon's columns when every inserted run there is a multiple of 3 and the three focal bases are
present: the row's first three bases there are its start codon. Otherwise (a frameshifting insertion, an indel event of its own,
or a gap) the row's start codon is not read and the row is not a carrier. Without focal-gap columns this is the earlier rule.

The original table is kept once as <table>.pre_start (no .tsv suffix, so step 6 does not read it) and is the input of
every later run, which makes the step idempotent.

Usage: python3 add_start_codon_events.py STOPS_DIR ALN_DIR ANCSEQ_TSV --focal-species Homo_sapiens
"""
import argparse
import csv
import glob
import os
import shutil
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import lingua_config as cfg  # noqa: E402
from orf_length_node import all_orfs, focal_frame_orf, start_read  # noqa: E402

csv.field_size_limit(10 ** 9)


def read_aln(path):
    rows, k = {}, None
    for line in open(path):
        line = line.strip()
        if line.startswith(">"):
            k = line[1:].split(".")[0]
            rows[k] = []
        elif k:
            rows[k].append(line.upper())
    return {a: "".join(b) for a, b in rows.items()}


def start_codon(ref, row, cols):
    """The row's codon at the focal start codon (cols = focal columns): the triplet on cols[0..2], or, when the row has bases in
    focal-gap columns inside the codon, its first three bases over cols[0]..cols[2] if every inserted run is a multiple of 3 and the
    three focal bases are present; None when it cannot be read. 2026-12-01: ATG when bases inserted inside the codon can slide to
    before it and leave an intact ATG (orf_length_node.start_read, the same reader as the ORF test)."""
    return start_read(ref, row, cols, 0, {"ATG"})[0]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("stops_dir")
    ap.add_argument("aln_dir")
    ap.add_argument("ancseq")
    ap.add_argument("--focal-species", required=True)
    ap.add_argument("--table", default=None, help="step 13 stop table (default <stops_dir>/<F>_DNG_stop_codon_summary.tsv)")
    a = ap.parse_args()
    F = a.focal_species
    table = a.table or os.path.join(a.stops_dir, f"{F}_DNG_stop_codon_summary.tsv")
    base = table + ".pre_start"
    for p in (a.aln_dir, a.ancseq):
        if not os.path.exists(p):
            sys.exit(f"ERROR: not found: {p}")
    if not os.path.exists(base):
        if not os.path.exists(table):
            sys.exit(f"ERROR: not found: {table}")
        shutil.copy2(table, base)
    rows = list(csv.DictReader(open(base), delimiter="\t"))
    fields = list(csv.DictReader(open(base), delimiter="\t").fieldnames)
    have = {(r["gff_transcriptID"], r["Species"], r["StopCodonStart_RefPos"]) for r in rows}
    genes = [r["geneID"] for r in csv.DictReader(open(a.ancseq), delimiter="\t")]
    added, loci, skipped, noaln = 0, 0, 0, 0
    new, ext = [], []
    ext_max = float(cfg.opt("start_codon_extension_max", 0) or 0)
    for g in genes:
        g = g[:-2] if g.endswith(".p") else g  # Phytozome IDs carry ".p" in the protein tables, not in alignments
        paths = glob.glob(os.path.join(a.aln_dir, f"{F}_{g}_*.aln"))
        if not paths:
            noaln += 1
            continue
        if len(paths) != 1:
            sys.exit(f"ERROR: {len(paths)} alignments for {g} in {a.aln_dir}")
        aln = read_aln(paths[0])
        ref = aln[F]
        cols = [i for i, c in enumerate(ref) if c != "-"]
        if "".join(ref[c] for c in cols[:3]) != "ATG":
            skipped += 1
            continue
        fname = os.path.basename(paths[0])[:-4]
        tail = fname[len(f"{F}_{g}_"):].rsplit("_", 2)
        chrom, start, end = (tail + ["NA", "NA", "NA"])[:3] if len(tail) == 3 else ("NA", "NA", "NA")
        n_here = 0
        for taxon, row in aln.items():
            if taxon == F:
                continue
            cod = start_codon(ref, row, cols)
            if cod is None or cod == "ATG" or set(cod) & set("-N") or len(cod) < 3:
                continue
            if (g, taxon, "1") in have:
                continue
            if ext_max and cfg.OPTIONS.get("orf_frame_measure") == "contiguous":
                # T2T 2026-11-15: with the contiguous measure, a row is not a carrier when it has an ATG-started ORF that
                # passes the step 4b test (focal frame unbroken over >= start_codon_extension_max %, bases >= orf_min_len %)
                has, best, _ = focal_frame_orf(ref, row, {"ATG"}, ext_max, float(cfg.opt("orf_min_len", 80)))
                if has:
                    ext.append({"geneID": g, "taxon": taxon, "codon": cod, "orf_in_frame_pct": f"{best:.1f}"})
                    continue
            elif ext_max:
                pos = {c: p for p, c in enumerate(cols)}
                best = max([100.0 * 3 * sum(1 for c in o[3] if c in pos and pos[c] % 3 == 0) / len(cols)
                            for o in all_orfs(row, {"ATG"}, bool(cfg.opt("orf_count_stop")))] or [0.0])
                if best >= ext_max:
                    ext.append({"geneID": g, "taxon": taxon, "codon": cod, "orf_in_frame_pct": f"{best:.1f}"})
                    continue
            rec = {k: "NA" for k in fields}
            rec.update({"file_name": fname, "gff_transcriptID": g, "Chromosome": chrom, "Start": start, "End": end,
                        "Species": taxon, "StopCodonStart_RefPos": "1", "StopCodonEnd_RefPos": "3",
                        "StopCodon": f"noATG_{cod}", "reference_length": str(len(cols))})
            new.append(rec)
            n_here += 1
        added += n_here
        loci += n_here > 0
    with open(table, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows + new)
    if ext_max:
        with open(os.path.join(a.stops_dir, f"start_codon_extension_rows_{F}.tsv"), "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=["geneID", "taxon", "codon", "orf_in_frame_pct"], delimiter="\t")
            w.writeheader()
            w.writerows(ext)
        print(f"  {F}: {len(ext)} rows in {len({e['geneID'] for e in ext})} loci not counted as start-codon carriers "
              f"(an ATG ORF already reads >= {ext_max:g}% of the CDS in frame)")
    print(f"  {F}: {added} start-codon rows added in {loci} loci ({skipped} loci without a focal ATG start skipped, {noaln} without an alignment); "
          f"original kept as {os.path.basename(base)}")


if __name__ == "__main__":
    main()
