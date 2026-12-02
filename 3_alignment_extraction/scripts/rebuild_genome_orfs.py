#!/usr/bin/env python3
"""
rebuild_genome_orfs.py - stage 3 input step (T2T, 2026-11-30), run after merge_micro_introns.py.

A model merged by merge_micro_introns.py whose genome CDS is no longer an ORF (a restored base shifts the frame) is rebuilt from the
genome when the genome still holds a long ORF at the locus: read from the annotated start codon in the annotated frame, through the
merged exons and, if no stop codon comes first, on past the annotated CDS end into the downstream genome (same strand, no splicing, up
to --flank bp), up to the first stop codon. If that ORF (stop excluded) is at least --min-pct % of the annotated protein length, the
model is cut at that stop (exons beyond it dropped, the exon holding it trimmed) or its last exon is extended to it, and its protein
becomes the translation of the rebuilt CDS. Otherwise the model is left as it is (stage 4 step 7b2 then removes it).

Input folder = an output folder of merge_micro_introns.py (<Species>.bed, cds.fna, genome.fna(.fai), proteins.faa, micro_intron_merges.tsv).
Output folder: the same files; BED rows, CDS and protein records of transcripts not rebuilt are kept byte for byte; proteins.faa is a
real file (rebuilt records replaced); rebuilt_genome_orfs.tsv has one row per merged non-ORF transcript with the decision.
Checks (stop on failure): the rebuilt CDS re-cut from the genome over the new BED rows equals the sequence read; it starts with the
annotated start codon, ends with a stop, has length % 3 == 0 and no internal stop; its first codons equal the merged CDS up to the stop.

Optional cap (2026-12-01): with --max-pct X an ORF longer than X % of the annotated protein is not rebuilt (kept_not_orf_over_cap).

Usage: python3 rebuild_genome_orfs.py IN_DIR OUT_DIR SPECIES [--min-pct 80] [--max-pct X] [--flank 3000] [--samtools PATH]
"""
import argparse
import csv
import os
import shutil
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from merge_micro_introns import RC, STOPS, die, faidx, read_fasta_raw  # noqa: E402

CODE = {}
_b = "TCAG"
_aa = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
for _i, _x in enumerate(_b):
    for _j, _y in enumerate(_b):
        for _k, _z in enumerate(_b):
            CODE[_x + _y + _z] = _aa[16 * _i + 4 * _j + _k]


def translate(s):
    return "".join(CODE.get(s[i:i + 3], "X") for i in range(0, len(s) - 2, 3))


def cut_exons(exons, strand, n):
    """first n transcript bases over exons given in transcript order -> new exons (genomic (s0, e0))."""
    out, left = [], n
    for s0, e0 in exons:
        if left <= 0:
            break
        L = e0 - s0
        if left >= L:
            out.append((s0, e0))
        elif strand == "+":
            out.append((s0, s0 + left))
        else:
            out.append((e0 - left, e0))
        left -= L
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("in_dir")
    ap.add_argument("out_dir")
    ap.add_argument("species")
    ap.add_argument("--min-pct", type=float, default=80.0)
    ap.add_argument("--max-pct", type=float, default=None,
                    help="2026-12-01: cap; an ORF longer than this %% of the annotated protein is not rebuilt (default: no cap)")
    ap.add_argument("--flank", type=int, default=3000)
    ap.add_argument("--samtools", default="samtools")
    a = ap.parse_args()
    sp = a.species
    need = [f"{sp}.bed", "cds.fna", "genome.fna", "genome.fna.fai", "proteins.faa", "micro_intron_merges.tsv"]
    for f in need:
        if not os.path.exists(os.path.join(a.in_dir, f)):
            die(f"missing input {a.in_dir}/{f}")
    if os.path.exists(a.out_dir):
        die(f"{a.out_dir} exists; refusing to overwrite")
    genome = os.path.join(a.in_dir, "genome.fna")
    fai = {l.split("\t")[0]: int(l.split("\t")[1]) for l in open(genome + ".fai")}

    header, rows, order = None, {}, []
    for line in open(os.path.join(a.in_dir, f"{sp}.bed")):
        t = line.rstrip("\n").split("\t")
        if header is None and (line.startswith("#") or not t[1].isdigit()):
            header = line
            continue
        if t[6] not in rows:
            rows[t[6]] = []
            order.append(t[6])
        rows[t[6]].append((line, t[0], int(t[1]), int(t[2]), t[4], t[5]))
    recs, cds = read_fasta_raw(os.path.join(a.in_dir, "cds.fna"))
    precs, prot = read_fasta_raw(os.path.join(a.in_dir, "proteins.faa"))
    merges = list(csv.DictReader(open(os.path.join(a.in_dir, "micro_intron_merges.tsv")), delimiter="\t"))

    table, new_rows, new_cds, new_prot = [], {}, {}, {}
    for m in merges:
        tid = m["transcript"]
        if m["orf_out"] == "ORF":
            continue
        ex = rows[tid]
        chrom, strand = ex[0][1], ex[0][5]
        tx = sorted(((x[2], x[3]) for x in ex), reverse=(strand == "-"))
        G = cds[tid]
        if strand == "+":
            e = max(x[1] for x in tx)
            down = faidx(a.samtools, genome, chrom, e, min(e + a.flank, fai[chrom]))
        else:
            s = min(x[0] for x in tx)
            down = faidx(a.samtools, genome, chrom, max(0, s - a.flank), s).translate(RC)[::-1]
        p = translate(G + down)
        stop = p.find("*")
        pa = len(prot[tid].rstrip("*"))
        if stop < 0:
            table.append([tid, pa, "NA", "NA", "no_stop_within_flank", 0, len(G), "", "kept_not_orf"])
            continue
        n = (stop + 1) * 3
        pct = 100 * stop / pa
        where = "inside_cds" if n <= len(G) else "downstream"
        if pct < a.min_pct:
            table.append([tid, pa, stop, f"{pct:.1f}", where, n - len(G), len(G), "", "kept_not_orf"])
            continue
        if a.max_pct is not None and pct > a.max_pct:
            table.append([tid, pa, stop, f"{pct:.1f}", where, n - len(G), len(G), "", "kept_not_orf_over_cap"])
            continue
        if n <= len(G):
            nex = cut_exons(tx, strand, n)
        else:
            extra = n - len(G)
            nex = list(tx)
            s0, e0 = nex[-1]
            nex[-1] = (s0, e0 + extra) if strand == "+" else (s0 - extra, e0)
        seq = "".join(faidx(a.samtools, genome, chrom, s0, e0) for s0, e0 in sorted(nex))
        if strand == "-":
            seq = seq.translate(RC)[::-1]
        read = (G + down)[:n]
        if seq != read:
            die(f"{tid}: rebuilt CDS re-cut from the genome differs from the sequence read")
        if seq[:3] != G[:3] or seq[-3:] not in STOPS or len(seq) % 3 or "*" in translate(seq)[:-1]:
            die(f"{tid}: rebuilt CDS is not a clean ORF")
        if seq[:min(n, len(G))] != G[:min(n, len(G))]:
            die(f"{tid}: rebuilt CDS does not start with the merged CDS")
        lines = ["\t".join([chrom, str(s0), str(e0), f"{tid}__CDS_{s0}_{e0}", ex[0][4], strand, tid]) + "\n"
                 for s0, e0 in sorted(nex)]
        starts_in = [x[2] for x in ex]
        if len(starts_in) > 1 and starts_in == sorted(starts_in, reverse=True):
            lines = lines[::-1]
        new_rows[tid], new_cds[tid], new_prot[tid] = lines, seq, translate(seq)[:-1]
        table.append([tid, pa, stop, f"{pct:.1f}", where, n - len(G), len(G), len(seq), "rebuilt"])

    os.makedirs(a.out_dir)
    with open(os.path.join(a.out_dir, f"{sp}.bed"), "w") as fh:
        if header:
            fh.write(header)
        for tid in order:
            fh.writelines(new_rows[tid] if tid in new_rows else [x[0] for x in rows[tid]])
    for name, rr, new in (("cds.fna", recs, new_cds), ("proteins.faa", precs, new_prot)):
        with open(os.path.join(a.out_dir, name), "w") as fh:
            for h, lines in rr:
                k = h[1:].split()[0].split("__")[0]
                if k in new:
                    s = new[k]
                    fh.write(h + "".join(s[i:i + 60] + "\n" for i in range(0, len(s), 60)))
                else:
                    fh.write(h + "".join(lines))
    shutil.copy2(os.path.join(a.in_dir, "micro_intron_merges.tsv"), a.out_dir)
    for f in ("genome.fna", "genome.fna.fai"):
        os.symlink(os.path.realpath(os.path.join(a.in_dir, f)), os.path.join(a.out_dir, f))
    with open(os.path.join(a.out_dir, "rebuilt_genome_orfs.tsv"), "w") as fh:
        fh.write("transcript\tprotein_aa\tgenome_orf_aa\tgenome_orf_pct_of_protein\tfirst_stop\tcds_change_nt\tmerged_cds_len\t"
                 "rebuilt_cds_len\tdecision\n")
        for r in table:
            fh.write("\t".join(map(str, r)) + "\n")
    print(f"{sp}: {len(table)} merged non-ORF models, rebuilt {len(new_cds)}, left as non-ORF {len(table) - len(new_cds)}")


if __name__ == "__main__":
    main()
