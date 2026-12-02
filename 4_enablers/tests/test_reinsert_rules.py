"""
test_reinsert_rules.py

Toy checks of the rules added for stage 3 REINSERT=1 alignments (insertion columns, 2026-11-29/30), answers worked out by hand.
  1. frame_breaks, deletions through other rows' insertion columns: a 2-nt deletion whose gap runs on through 3 columns where only
     another row has bases is one 2-nt deletion (break at its first position); a 3-nt deletion there is in frame (no break).
  2. frame_breaks, an insertion of 1 base followed 4 nt later by a 1-nt deletion: two breaks (each frameshift on its own) without
     orf_ignore_compensated_indels; with it (window 10, 2026-12-01) none: the row's own codons over focal 4-12 read GCT AGC TGT.
  3. focal_frame_stops on a codon split by an insertion: in-frame insertion read over all columns (stop found in the row's own
     codons); frameshifting insertion or a gap at a focal base of that codon: not read.
  4. add_start_codon_events.start_codon: focal triplet without insertion; row's first three bases when the inserted run inside the
     start codon is a multiple of 3; None when it is not.
  5. filter_enabler_events.row_indels / compensated: positions and signed lengths; compensation within W only.
  6. filter_enabler_events end to end (Brassicaceae tree config, 96-nt CDS, insertion columns after CDS 25 (2), 40 (1), 50 (1)):
     e1 insertion after 40, carriers N3 (1-nt deletion at 45: compensated) and N4 (not compensated) -> kept;
     e2 insertion after 50, carriers N5, N6, both with a 1-nt deletion at 55 -> removed (compensated_nearby);
     e3 2-nt deletion at 20 in N3, 2-base insertion after 25 -> removed with scope "all", kept with scope "insertions";
     e4 1-nt deletion at 70 in N3 (96 - 70 = 26 <= 30) -> removed (end_margin);
     e5 1-nt deletion at 60 in N4 (96 - 60 = 36) -> kept. Without the options every event is kept.
     indel_end_margin_pct (2026-12-01): 80 % -> 76.8 nt upstream needed, every event kept (e4 has 69 upstream, unlike the 30-nt rule);
     60 % -> 57.6: e4 (69) and e5 (59) removed (end_margin_pct), the insertion after 50 (50 upstream) kept.
     indel_end_margin_combine "all" with 30 nt and 60 %: only e4 (26 nt from the end and 69 upstream) removed (end_margin_min);
     e5 (36 nt from the end) kept.
  7. end-margin boundaries (test_end_margin_boundaries, 2026-12-02 audit), 100-nt CDS, 80 %: a deletion at 81 has 80 bases upstream
     (removed), at 80 has 79 (kept); an insertion after 80 has 80 (removed), after 79 has 79 (kept). 30 nt: a deletion at 70 is
     30 nt from the end (removed), at 69 is 31 (kept); insertions after 80 and 79 are 20 and 21 nt from the end (both removed by 30 nt). "any" with both margins lists both reasons; "all" without a pct value stops.
Usage: python stage4/tests/test_reinsert_rules.py   (or pytest)
"""
import csv
import json
import os
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
S = os.path.join(os.path.dirname(HERE), "scripts")
sys.path.insert(0, S)
TREE = os.path.join(os.path.dirname(HERE), "data", "tree_config.json")
os.environ.setdefault("LINGUA_CONFIG", TREE)
from orf_length_node import frame_breaks  # noqa: E402
from focal_frame_stops import focal_frame_stops  # noqa: E402
import add_start_codon_events as SC  # noqa: E402
import filter_enabler_events as FE  # noqa: E402

F = "Arabidopsis_thaliana"
CDS = "ATG" + "GCT" * 30 + "TAA"  # 96 nt, no stop in any frame of the GCT repeats


def w(path, text):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w") as fh:
        fh.write(text)


def test_deletion_through_insertion_columns():
    ref = "ATGGCT" + "---" + "GCTGCTTAA"
    # row: focal 1-4 present, 5-6 deleted, then the 3 insertion columns (row gap), then focal 7.. present: one 2-nt deletion
    row = "ATGG--" + "---" + "GCTGCTTAA"
    assert frame_breaks(ref, row) == [5]
    # 3-nt deletion (focal 4-6) through the same columns: in frame
    row3 = "ATG---" + "---" + "GCTGCTTAA"
    assert frame_breaks(ref, row3) == []


def test_insertion_then_deletion_both_break():
    ref = "ATGGCT" + "-" + "GCTGCTGCTTAA"
    row = "ATGGCT" + "A" + "GCTG-TGCTTAA"
    assert frame_breaks(ref, row, 0, "all") == [7, 11]
    assert frame_breaks(ref, row, 10, "all") == []


def test_split_stop_codon():
    # codon 4-6 = G C | 3 inserted bases | T: the row's bases GCTAAT read as GCT AAT, no stop (the focal columns alone read GCT)
    assert all(p != 4 for p, _ in focal_frame_stops("ATGGC---TGCTTAA", "ATGGCTAATGCTTAA"))
    # codon 4-6 = T | 3 inserted bases | A A: row bases TAACCA -> TAA CCA, a stop at 4
    assert (4, "TAA") in focal_frame_stops("ATGT---AAGCTTAA", "ATGTAACCAGCTTAA")
    assert all(p != 4 for p, _ in focal_frame_stops("ATGT---AAGCTTAA", "ATGTA--AAGCTTAA"))  # 1 inserted base: not read
    assert all(p != 4 for p, _ in focal_frame_stops("ATGT---AAGCTTAA", "ATG-AAC-AGCTTAA"))  # gap at a focal base: not read


def test_split_start_codon():
    assert SC.start_codon("ATGCCC", "ATACCC", [0, 1, 2, 3, 4, 5]) == "ATA"
    ref = "A---TGCCC"
    cols = [i for i, c in enumerate(ref) if c != "-"]
    assert SC.start_codon(ref, "AGGGTGCCC", cols) == "AGG"
    assert SC.start_codon(ref, "A---TGCCC", cols) == "ATG"
    assert SC.start_codon(ref, "ATG--TGCC", cols) is None          # 2 inserted bases
    assert SC.start_codon("A-TGCCC", "ACTGCCC", [0, 2, 3, 4, 5, 6]) is None


def test_row_indels_and_compensated():
    ref, row = "ACG-TACGTA", "ACGTTA-GTA"
    assert FE.row_indels(ref, row) == [(3.5, 1), (6, -1)]
    assert FE.compensated(ref, row, "-3", 10) is True
    assert FE.compensated(ref, row, "-3", 1) is False
    assert FE.compensated(ref, "ACGTTACGTA", "-3", 10) is False
    assert FE.compensated(ref, row, "6", 10) is True
    assert FE.compensated(ref, row, "-4", 10) is None


def _aln():
    ins_after = {25: 2, 40: 1, 50: 1}   # insertion columns after these focal positions
    cols = []
    for p in range(1, 97):
        cols.append(p)
        cols += [None] * ins_after.get(p, 0)

    def row(dels=(), ins=None):
        s = ["-" if c is None or c in dels else CDS[c - 1] for c in cols]
        for p, bases in (ins or {}).items():
            i = cols.index(p) + 1
            for k, b in enumerate(bases):
                s[i + k] = b
        return "".join(s)
    return row(), {
        "N3": row(dels={45, 20, 21, 70}, ins={40: "A", 25: "CC"}),
        "N4": row(dels={60}, ins={40: "A"}),
        "N5": row(dels={55}, ins={50: "A"}),
        "N6": row(dels={55}, ins={50: "C"}),
    }


def test_filter_enabler_events_end_to_end():
    focal, rows = _aln()
    events = [("-40", "N3|N4", {"N3": 1, "N4": 1}), ("-50", "N5|N6", {"N5": 1, "N6": 1}), ("20", "N3", {"N3": 2}),
              ("70", "N3", {"N3": 1}), ("60", "N4", {"N4": 1})]
    hdr = ["file_name", "gff_transcriptID", "Chromosome", "Start", "End", "Species", "IndelStart_RefPos", "IndelEnd_RefPos",
           "IndelLength", "gff_strand_ref", "cds_length", "reference_length"]
    with tempfile.TemporaryDirectory() as d:
        fn = f"{F}_g1_chr1_1_96"
        w(f"{d}/aln/{fn}.aln", f">{F}.c\n{focal}\n" + "".join(f">{k}.x\n{v}\n" for k, v in rows.items()))
        det = "\t".join(hdr) + "\n"
        for pos, nodes, car in events:
            for sp, L in car.items():
                end = pos if int(pos) < 0 else str(int(pos) + L - 1)
                det += "\t".join([fn, "g1", "chr1", "1", "96", sp, pos, end, str(L), "+", "96", "96"]) + "\n"
        exp_runs = [({}, {"-40", "-50", "20", "70", "60"}),
                    ({"compensated_indel_window": 10, "compensated_indel_scope": "insertions", "indel_end_margin": 30}, {"-40", "20", "60"}),
                    ({"compensated_indel_window": 10, "compensated_indel_scope": "all", "indel_end_margin": 30}, {"-40", "60"}),
                    ({"indel_end_margin_pct": 80}, {"-40", "-50", "20", "70", "60"}),
                    ({"indel_end_margin_pct": 60}, {"-40", "-50", "20"}),
                    ({"indel_end_margin": 30, "indel_end_margin_pct": 60, "indel_end_margin_combine": "all"}, {"-40", "-50", "20", "60"})]
        for i, (opt, exp) in enumerate(exp_runs):
            ind = f"{d}/ind{i}"
            w(f"{ind}/{F}_DNG_indels_summary.tsv", det)
            w(f"{ind}/all_indels_nodes_{F}.tsv", "geneID\tIndelStart_RefPos\tNodes_indels\n" +
              "".join(f"g1\t{p}\t{n}\n" for p, n, _ in events))
            w(f"{d}/opt{i}.json", json.dumps(opt))
            env = dict(os.environ, LINGUA_CONFIG=TREE, LINGUA_OPTIONS=f"{d}/opt{i}.json")
            p = subprocess.run([sys.executable, os.path.join(S, "filter_enabler_events.py"), ind, f"{d}/aln", "--focal-species", F],
                               capture_output=True, text=True, env=env)
            assert p.returncode == 0, p.stderr
            kept = {r["IndelStart_RefPos"] for r in csv.DictReader(open(f"{ind}/all_indels_nodes_{F}.tsv"), delimiter="\t")}
            assert kept == exp, (opt, kept)
            gone = {r["IndelStart_RefPos"]: r["reason"] for r in csv.DictReader(open(f"{ind}/removed_enabler_events_{F}.tsv"), delimiter="\t")}
            if i == 2:
                assert gone == {"-50": "compensated_nearby", "20": "compensated_nearby", "70": "end_margin"}, gone
            if i == 4:
                assert gone == {"70": "end_margin_pct", "60": "end_margin_pct"}, gone
            if i == 5:
                assert gone == {"70": "end_margin_min"}, gone


def test_end_margin_boundaries():
    cds = "ATG" + "GCT" * 32 + "T"      # 100 nt
    events = ["81", "80", "-80", "-79", "70", "69"]
    hdr = ["file_name", "gff_transcriptID", "Chromosome", "Start", "End", "Species", "IndelStart_RefPos", "IndelEnd_RefPos",
           "IndelLength", "gff_strand_ref", "cds_length", "reference_length"]
    with tempfile.TemporaryDirectory() as d:
        fn = f"{F}_g2_chr1_1_100"
        w(f"{d}/aln/{fn}.aln", f">{F}.c\n{cds}\n>N3.x\n{cds}\n")
        det = "\t".join(hdr) + "\n" + "".join("\t".join([fn, "g2", "chr1", "1", "100", "N3", p, p, "1", "+", "100", "100"]) + "\n"
                                            for p in events)
        runs = [({"indel_end_margin_pct": 80}, {"81": "end_margin_pct", "-80": "end_margin_pct"}),
                ({"indel_end_margin": 30}, {"81": "end_margin", "80": "end_margin", "-80": "end_margin", "-79": "end_margin",
                                             "70": "end_margin"}),
                ({"indel_end_margin": 30, "indel_end_margin_pct": 80}, {"81": "end_margin,end_margin_pct", "80": "end_margin",
                                                                       "-80": "end_margin,end_margin_pct", "-79": "end_margin", "70": "end_margin"}),
                ({"indel_end_margin": 30, "indel_end_margin_pct": 80, "indel_end_margin_combine": "all"},
                 {"81": "end_margin_min", "-80": "end_margin_min"})]
        for i, (opt, exp) in enumerate(runs):
            ind = f"{d}/b{i}"
            w(f"{ind}/{F}_DNG_indels_summary.tsv", det)
            w(f"{ind}/all_indels_nodes_{F}.tsv", "geneID\tIndelStart_RefPos\tNodes_indels\n" + "".join(f"g2\t{p}\tN3\n" for p in events))
            w(f"{d}/bopt{i}.json", json.dumps(opt))
            env = dict(os.environ, LINGUA_CONFIG=TREE, LINGUA_OPTIONS=f"{d}/bopt{i}.json")
            p = subprocess.run([sys.executable, os.path.join(S, "filter_enabler_events.py"), ind, f"{d}/aln", "--focal-species", F],
                               capture_output=True, text=True, env=env)
            assert p.returncode == 0, p.stderr
            gone = {r["IndelStart_RefPos"]: r["reason"] for r in csv.DictReader(open(f"{ind}/removed_enabler_events_{F}.tsv"), delimiter="\t")}
            assert gone == exp, (opt, gone)
        w(f"{d}/bad.json", json.dumps({"indel_end_margin": 30, "indel_end_margin_combine": "all"}))
        p = subprocess.run([sys.executable, os.path.join(S, "filter_enabler_events.py"), f"{d}/b0", f"{d}/aln", "--focal-species", F],
                           capture_output=True, text=True, env=dict(os.environ, LINGUA_CONFIG=TREE, LINGUA_OPTIONS=f"{d}/bad.json"))
        assert p.returncode != 0 and "needs both" in (p.stderr + p.stdout)


if __name__ == "__main__":
    for name, fn in list(globals().items()):
        if name.startswith("test_"):
            fn()
    print("ok")
