"""
test_repeated_cds_ids.py - repeated CDS IDs (2026-12-02; 39 in the Aethionema arabicum annotation), answers worked out by hand.

prepare_species_inputs.py, BED (0-based) with transcripts tA (one exon [0,9), 9 nt), tB (exons [20,26) and [30,36), 12 nt),
tC ([40,46), 6 nt) and tD.p-matched tD ([50,56), 6 nt); CDS FASTA:
  tA once (unique: kept as before)
  tB twice: 12 nt (matches the BED) then 15 nt -> the 12-nt record (before 2026-12-02 the last, 15-nt one was used)
  tC twice: 9 nt then 3 nt, neither 6 -> the last record (3 nt), as before
  tD.p twice: 6 nt then 9 nt -> the 6-nt record (the '.p' fallback also applies to repeated IDs)
repeated_ids.tsv lists tB, tC, tD.p; a FASTA without repeated IDs writes no such file.
merge_micro_introns.read_fasta_raw: a repeated ID still stops the run without BED lengths; with them the matching record is kept.
Usage: python test_repeated_cds_ids.py   (or pytest)
"""
import os
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
S = os.path.join(os.path.dirname(HERE), "scripts")
sys.path.insert(0, S)


def run_prepare(d, fasta):
    bed = os.path.join(d, "Toy.bed")
    with open(bed, "w") as fh:
        fh.write("#chrom\tchromStart\tchromEnd\tname\tscore\tstrand\tProteinID\n")
        for t, ex in (("tA", [(0, 9)]), ("tB", [(20, 26), (30, 36)]), ("tC", [(40, 46)]), ("tD", [(50, 56)])):
            for a, b in ex:
                fh.write(f"c1\t{a}\t{b}\t{t}__CDS_{a}_{b}\t0\t+\t{t}\n")
    cds = os.path.join(d, "cds.fna")
    open(cds, "w").write(fasta)
    ref = os.path.join(d, "ref_raw.fna")
    p = subprocess.run([sys.executable, os.path.join(S, "prepare_species_inputs.py"), bed, cds, os.path.join(d, "coords.tsv"),
                        os.path.join(d, "N"), ref], capture_output=True, text=True)
    assert p.returncode == 0, p.stderr + p.stdout
    seqs, k = {}, None
    for line in open(ref):
        if line.startswith(">"):
            k = line[1:].strip()
        else:
            seqs[k] = line.strip()
    return ref, seqs


def test_prepare_picks_bed_length_match():
    fasta = (">tA\nATGAAATAA\n>tB\nATGCCCGGGTAA\n>tC\nATGCCCTAA\n>tB\nATGCCCGGGAAATAA\n>tC\nTAA\n"
             ">tD.p\nATGTAA\n>tD.p\nATGCCCTAA\n")
    with tempfile.TemporaryDirectory() as d:
        ref, seqs = run_prepare(d, fasta)
        assert seqs == {"tA": "ATGAAATAA", "tB": "ATGCCCGGGTAA", "tC": "TAA", "tD": "ATGTAA"}, seqs
        log = [line.split("\t") for line in open(ref + ".repeated_ids.tsv")][1:]
        assert sorted((x[0], x[4].strip()) for x in log) == [("tB", "length_match_12"), ("tC", "last_record"),
                                                              ("tD.p", "length_match_6")], log


def test_prepare_unique_ids_unchanged():
    fasta = ">tA\nATGAAATAA\n>tB\nATGCCCGGGTAA\n>tC\nATGTAA\n>tD\nATGTAA\n"
    with tempfile.TemporaryDirectory() as d:
        ref, seqs = run_prepare(d, fasta)
        assert seqs == {"tA": "ATGAAATAA", "tB": "ATGCCCGGGTAA", "tC": "ATGTAA", "tD": "ATGTAA"}
        assert not os.path.exists(ref + ".repeated_ids.tsv")


def test_merge_reader_repeated_ids():
    import merge_micro_introns as M
    with tempfile.TemporaryDirectory() as d:
        p = os.path.join(d, "cds.fna")
        open(p, "w").write(">tB\nATGCCCGGGAAATAA\n>tA\nATGAAATAA\n>tB\nATGCCCGGGTAA\n")
        try:
            M.read_fasta_raw(p)
            raise AssertionError("a repeated ID without BED lengths must stop")
        except SystemExit:
            pass
        recs, seqs = M.read_fasta_raw(p, {"tA": (9, 10), "tB": (12, 14)})
        assert seqs == {"tA": "ATGAAATAA", "tB": "ATGCCCGGGTAA"}
        assert [r[0].strip() for r in recs] == [">tA", ">tB"]
        # 1-based fallback: no record is 11 nt (0-based total), the 12-nt one matches the 1-based total 12
        recs, seqs = M.read_fasta_raw(p, {"tA": (9, 10), "tB": (11, 12)})
        assert seqs["tB"] == "ATGCCCGGGTAA"
        # no match at all: the last record, as before
        recs, seqs = M.read_fasta_raw(p, {"tA": (9, 10), "tB": (20, 21)})
        assert seqs["tB"] == "ATGCCCGGGTAA"
        open(p, "w").write(">tB\nATGCCCGGGTAA\n>tA\nATGAAATAA\n>tB\nATGCCCGGGAAATAA\n")
        assert M.read_fasta_raw(p, {"tA": (9, 10), "tB": (20, 21)})[1]["tB"] == "ATGCCCGGGAAATAA"


if __name__ == "__main__":
    test_prepare_picks_bed_length_match()
    test_prepare_unique_ids_unchanged()
    test_merge_reader_repeated_ids()
    print("ok")
