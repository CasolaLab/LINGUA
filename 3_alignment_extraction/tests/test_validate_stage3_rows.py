"""
test_validate_stage3_rows.py - tools/validate_stage3_rows.py on a toy stage 3 folder (no HAL: a stub hal2fasta serves a FASTA).
Answers worked out by hand.

Focal Foc, one + gene t1 on chr1 [0,12): ATG AAA CCC TAA. Row Sp2.ctgA, genome GG ATGAAA G CCCTAA TT (17 nt): the MAF
(step 1) has two blocks, Foc 0-6 / Sp2 2-8 (ATGAAA) and Foc 6-12 / Sp2 9-15 (CCCTAA), so the G at Sp2 position 8 is a hidden
insertion. Step 9 with REINSERT=1: Foc ATGAAA-CCCTAA, Sp2 ATGAAAGCCCTAA (the G put back in an insertion column).
  clean           -> CLEAN, exit 0; 1 new base (insertion column) verified between its neighbors 7 and 9; joins all contiguous;
                     12 mapped bases, 0 mismatches
  wrong_insert    the put-back base is T, not the genome's G -> it cannot be placed: unmapped_unverified 1 -> FAILS, exit 1
  genome_mismatch the genome has C at Sp2 position 4 where the MAF row has G -> base_mismatch 1 -> FAILS, exit 1
  missing input   no step9/ -> exit 2
Usage: python test_validate_stage3_rows.py   (or pytest)
"""
import os
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
TOOL = os.path.join(os.path.dirname(HERE), "tools", "validate_stage3_rows.py")
GENOME = "GGATGAAAGCCCTAATT"
STUB = '''import sys
fa, genome = sys.argv[1], sys.argv[2]
a = sys.argv[3:]
seq, start, length = a[a.index("--sequence") + 1], int(a[a.index("--start") + 1]), int(a[a.index("--length") + 1])
recs, name = {}, None
for line in open(fa):
    line = line.strip()
    if line.startswith(">"):
        name = line[1:]
        recs[name] = []
    elif name:
        recs[name].append(line)
s = "".join(recs[genome + "." + seq])
print(">" + seq)
print(s[start:start + length])
'''


def build(d, sp2_row, genome):
    w = os.path.join(d, "Foc")
    for sub in ("step9", "step1"):
        os.makedirs(os.path.join(w, sub))
    aln = "Foc_t1_chr1_0_12.aln"
    with open(os.path.join(w, "Foc.bed"), "w") as fh:
        fh.write("chr1\t0\t12\tt1__CDS_0_12\t0\t+\tt1\n")
    with open(os.path.join(w, "step17_all_species.tsv"), "w") as fh:
        fh.write("file_name\tspecies_name\tspecies_type\n")
        fh.write(f"{aln}\tSp2\tliving\n")
    with open(os.path.join(w, "step1", "Foc.chr1_0_12.txt"), "w") as fh:
        fh.write("##maf version=1\n")
        fh.write("a score=0\ns Foc.chr1 0 6 + 100 ATGAAA\ns Sp2.ctgA 2 6 + 17 ATGAAA\n\n")
        fh.write("a score=0\ns Foc.chr1 6 6 + 100 CCCTAA\ns Sp2.ctgA 9 6 + 17 CCCTAA\n\n")
    with open(os.path.join(w, "step9", aln), "w") as fh:
        fh.write(f">Foc.chr1\nATGAAA-CCCTAA\n>Sp2.ctgA\n{sp2_row}\n")
    hal = os.path.join(d, "genomes.fa")
    with open(hal, "w") as fh:
        fh.write(f">Sp2.ctgA\n{genome}\n>Foc.chr1\n{'ATGAAACCCTAA' + 'A' * 88}\n")
    stub = os.path.join(d, "stub_hal2fasta.py")
    open(stub, "w").write(STUB)
    exe = os.path.join(d, "hal2fasta")
    with open(exe, "w") as fh:
        fh.write(f'#!/bin/sh\nexec "{sys.executable}" "{stub}" "$@"\n')
    os.chmod(exe, 0o755)
    return w, hal, exe


def run(w, hal, exe, out):
    p = subprocess.run([sys.executable, TOOL, w, "Foc", "--hal", hal, "--out", out, "--hal2fasta", exe],
                       capture_output=True, text=True)
    summ = {}
    sf = os.path.join(out, "summary.txt")
    if os.path.exists(sf):
        for line in open(sf):
            k, _, v = line.rstrip("\n").rpartition("\t")
            if k:
                summ[k] = v
    return p, summ


def test_clean():
    with tempfile.TemporaryDirectory() as d:
        w, hal, exe = build(d, "ATGAAAGCCCTAA", GENOME)
        p, s = run(w, hal, exe, os.path.join(d, "out"))
        assert p.returncode == 0, p.stdout + p.stderr
        assert "VERDICT CLEAN" in p.stdout and "new bases 1/1 verified" in p.stdout, p.stdout
        assert s["('living', 'new_bases_in_ins_cols')"] == "1"
        assert s["('living', 'mapped')"] == "12" and s["('living', 'base_mismatch')"] == "0"
        assert s["('living', 'contiguous')"] == "12" and s["('living', 'ri_contiguous')"] == "2"
        assert s["('rows', 'living', 'ok')"] == "1"


def test_wrong_insert():
    with tempfile.TemporaryDirectory() as d:
        w, hal, exe = build(d, "ATGAAATCCCTAA", GENOME)
        p, s = run(w, hal, exe, os.path.join(d, "out"))
        assert p.returncode == 1, p.stdout + p.stderr
        assert "VERDICT FAILS" in p.stdout and "unmapped_unverified=1" in p.stdout, p.stdout


def test_genome_mismatch():
    with tempfile.TemporaryDirectory() as d:
        w, hal, exe = build(d, "ATGAAAGCCCTAA", GENOME[:4] + "C" + GENOME[5:])
        p, s = run(w, hal, exe, os.path.join(d, "out"))
        assert p.returncode == 1, p.stdout + p.stderr
        assert "base_mismatch=1" in p.stdout, p.stdout


def test_missing_input():
    with tempfile.TemporaryDirectory() as d:
        w, hal, exe = build(d, "ATGAAAGCCCTAA", GENOME)
        os.rename(os.path.join(w, "step9"), os.path.join(w, "step9_x"))
        p, _ = run(w, hal, exe, os.path.join(d, "out"))
        assert p.returncode == 2 and "not found" in p.stderr, p.stderr


if __name__ == "__main__":
    for t in (test_clean, test_wrong_insert, test_genome_mismatch, test_missing_input):
        t()
        print(f"{t.__name__} PASSED")
