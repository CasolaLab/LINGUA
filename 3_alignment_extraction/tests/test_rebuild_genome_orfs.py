"""
test_rebuild_genome_orfs.py - toy check of scripts/rebuild_genome_orfs.py after scripts/merge_micro_introns.py (2026-11-30), answers
worked out by hand.

Toy genome chrT (120 bp):
  tA  + strand, model exons [0,9) [10,19), skips chrT[9] = C. Model ATG GCT GCT GCT GCT TAA = MAAAA. Merged ATG GCT GCT CGC TGC TTA A,
      no stop inside; downstream GGTGA gives AGG then TGA: genome ORF 7 codons (140% of 5 aa) -> rebuilt, exon [0,24), protein MAARCLR.
  tB  + strand, model exons [30,33) [34,49), skips chrT[33] = T. Merged ATG TAA ...: ORF 1 codon (20%) -> left as non-ORF.
  tC  - strand at [60,97), model ATG GCT x8 AAG GCT TAA = MAAAAAAAAKA (11 aa), skips transcript base 28 (T; genome 69). Merged
      ATG GCT x8 TAA GGC TTA A: stop at codon 9 (81.8%) -> rebuilt, cut inside the CDS, exon [67,97), protein MAAAAAAAA.
  tN  + strand, one exon [24,30): untouched.
  tD  - strand, two exons at [120,184) = reverse complement of S = ATGGCT + C x40 (intron) + GCTCGCTGCTTAAGGTGA; same transcript as tA
      (model exons S[0,6), S[46,49), S[50,59) = genome [178,184), [135,138), [125,134); skips genome 134). Rebuilt: last exon
      extended by 5 nt -> exons [120,138) and [178,184), protein MAARCLR (checks exon order on the minus strand).
  cap  --max-pct 120: tA and tD (140%) are left as non-ORF (kept_not_orf_over_cap), tC is still rebuilt.
Needs samtools on PATH (or SAMTOOLS=...).
Usage: python LINGUA_t2t/stage3/tests/test_rebuild_genome_orfs.py   (or pytest)
"""
import csv
import os
import shutil
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
S3 = os.path.join(os.path.dirname(HERE), "scripts")
SAM = os.environ.get("SAMTOOLS") or shutil.which("samtools")
RC = str.maketrans("ACGT", "TGCA")
TC_MERGED = "ATG" + "GCT" * 8 + "T" + "AAGGCTTAA"
S = "ATGGCT" + "C" * 40 + "GCTCGCTGCTTAAGGTGA"
G = "ATGGCTGCTCGCTGCTTAAGGTGA" + "CCCCCC" + "ATGTAAAGCTGCTGCTTAA" + "C" * 11 + TC_MERGED.translate(RC)[::-1] + "C" * 23
G = G + S.translate(RC)[::-1] + "C" * 20
assert len(G) == 204 and G[9] == "C" and G[33] == "T" and G[69] == "A" and G[134] == "G"


def run(cmd):
    p = subprocess.run(cmd, capture_output=True, text=True)
    assert p.returncode == 0, p.stderr
    return p


def fasta(p):
    d, k = {}, None
    for l in open(p):
        l = l.strip()
        if l.startswith(">"):
            k = l[1:].split()[0]
            d[k] = ""
        elif k:
            d[k] += l
    return d


def test_rebuild():
    assert SAM, "samtools not found"
    d = tempfile.mkdtemp()
    try:
        ind = os.path.join(d, "in")
        os.makedirs(ind)
        open(os.path.join(ind, "genome.fna"), "w").write(">chrT\n" + G + "\n")
        run([SAM, "faidx", os.path.join(ind, "genome.fna")])
        bed = [("tA", "+", [(0, 9), (10, 19)]), ("tB", "+", [(30, 33), (34, 49)]), ("tC", "-", [(70, 97), (60, 69)]),
               ("tN", "+", [(24, 30)]), ("tD", "-", [(178, 184), (135, 138), (125, 134)])]
        with open(os.path.join(ind, "Toy.bed"), "w") as fh:
            fh.write("#chrom\tchromStart\tchromEnd\tname\tscore\tstrand\tProteinID\n")
            for t, st, ex in bed:
                for s, e in ex:
                    fh.write(f"chrT\t{s}\t{e}\t{t}__CDS_{s}_{e}\t0\t{st}\t{t}\n")
        cds = {}
        for t, st, ex in bed:
            s = "".join(G[a:b] for a, b in sorted(ex))
            cds[t] = s.translate(RC)[::-1] if st == "-" else s
        assert cds["tA"] == "ATGGCTGCTGCTGCTTAA" and cds["tD"] == cds["tA"] and cds["tC"] == "ATG" + "GCT" * 8 + "AAGGCTTAA"
        with open(os.path.join(ind, "cds.fna"), "w") as fh:
            for t in ("tA", "tB", "tC", "tN", "tD"):
                fh.write(f">{t}\n{cds[t]}\n")
        open(os.path.join(ind, "proteins.faa"), "w").write(">tA\nMAAAA\n>tB\nMKAAA\n>tC desc\nMAAAAAAAAKA\n>tN\nCC\n>tD\nMAAAA\n")
        mer = os.path.join(d, "merged")
        run([sys.executable, os.path.join(S3, "merge_micro_introns.py"), ind, mer, "Toy", "--samtools", SAM])
        out = os.path.join(d, "out")
        run([sys.executable, os.path.join(S3, "rebuild_genome_orfs.py"), mer, out, "Toy", "--samtools", SAM])
        tab = {r["transcript"]: r for r in csv.DictReader(open(os.path.join(out, "rebuilt_genome_orfs.tsv")), delimiter="\t")}
        assert set(tab) == {"tA", "tB", "tC", "tD"}
        assert (tab["tD"]["decision"], tab["tD"]["genome_orf_pct_of_protein"], tab["tD"]["cds_change_nt"]) == ("rebuilt", "140.0", "5")
        assert (tab["tA"]["decision"], tab["tA"]["genome_orf_aa"], tab["tA"]["genome_orf_pct_of_protein"], tab["tA"]["first_stop"],
                tab["tA"]["cds_change_nt"]) == ("rebuilt", "7", "140.0", "downstream", "5")
        assert (tab["tB"]["decision"], tab["tB"]["genome_orf_aa"], tab["tB"]["genome_orf_pct_of_protein"]) == ("kept_not_orf", "1", "20.0")
        assert (tab["tC"]["decision"], tab["tC"]["genome_orf_aa"], tab["tC"]["genome_orf_pct_of_protein"], tab["tC"]["first_stop"],
                tab["tC"]["cds_change_nt"]) == ("rebuilt", "9", "81.8", "inside_cds", "-7")
        b = {}
        for l in open(os.path.join(out, "Toy.bed")):
            if not l.startswith("#"):
                f = l.rstrip("\n").split("\t")
                b.setdefault(f[6], []).append((int(f[1]), int(f[2])))
        assert {k: sorted(v) for k, v in b.items()} == {"tA": [(0, 24)], "tB": [(30, 49)], "tC": [(67, 97)], "tN": [(24, 30)],
                                                        "tD": [(120, 138), (178, 184)]}
        assert b["tD"] == [(178, 184), (120, 138)]
        c, p = fasta(os.path.join(out, "cds.fna")), fasta(os.path.join(out, "proteins.faa"))
        assert c["tA"] == G[:24] and c["tC"] == "ATG" + "GCT" * 8 + "TAA" and c["tN"] == cds["tN"] and c["tD"] == G[:24]
        assert c["tB"] == fasta(os.path.join(mer, "cds.fna"))["tB"]
        assert p == {"tA": "MAARCLR", "tB": "MKAAA", "tC": "MAAAAAAAA", "tN": "CC", "tD": "MAARCLR"}
        assert ">tC desc" in open(os.path.join(out, "proteins.faa")).read()
        # cap (2026-12-01): with --max-pct 120 the 140% ORFs (tA, tD) are not rebuilt; tC (81.8%) still is
        out2 = os.path.join(d, "rebuilt_cap")
        run([sys.executable, os.path.join(S3, "rebuild_genome_orfs.py"), mer, out2, "Toy", "--samtools", SAM, "--max-pct", "120"])
        tab2 = {r["transcript"]: r["decision"] for r in csv.DictReader(open(os.path.join(out2, "rebuilt_genome_orfs.tsv")), delimiter="\t")}
        assert tab2 == {"tA": "kept_not_orf_over_cap", "tB": "kept_not_orf", "tC": "rebuilt", "tD": "kept_not_orf_over_cap"}
        assert fasta(os.path.join(out2, "cds.fna"))["tA"] == fasta(os.path.join(mer, "cds.fna"))["tA"]
        print("test_rebuild OK")
    finally:
        shutil.rmtree(d)


if __name__ == "__main__":
    test_rebuild()
