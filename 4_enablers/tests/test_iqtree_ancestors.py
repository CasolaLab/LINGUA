"""Stage 4 step 1b, IQ-TREE ancestral bases (scripts/iqtree_ancestors.py; method option ancestors = "iqtree", 2026-12-02).

1. A Cactus ancestral base is replaced by the IQ-TREE MAP base only where its posterior probability is >= 0.95; gaps and N bases
   stay; the root (N0, no IQ-TREE state) keeps its Cactus row; extant rows never change.
2. build + apply on a folder of alignments with cached reconstructions: the input alignment gets the new ancestral bases; a second
   apply leaves it as it is (idempotent); apply refuses a built alignment whose extant row differs from the input.
3. A cached reconstruction made for other extant rows is not used by build (it must be recomputed).
4. With iqtree3 on PATH: mode run end to end on a 3-species alignment (skipped otherwise)."""
import gzip
import json
import os
import shutil
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
SCRIPT = os.path.join(HERE, "..", "scripts", "iqtree_ancestors.py")
sys.path.insert(0, os.path.join(HERE, "..", "scripts"))
import iqtree_ancestors as ia  # noqa: E402

TREE = "((Aaa:0.1,Bbb:0.1)N1:0.1,Ccc:0.2)N0;\n"
ALN = {"Aaa": "ATGAAACCC-GGTAA", "N1": "ATGAAAGCC-GGTAA", "N0": "ATGAAAGCC-GGTAA", "Bbb": "ATGAAAGCCTGGTAA",
       "Ccc": "ATGAAAGCCTGGTAA"}
ORDER = ["Aaa", "N1", "N0", "Bbb", "Ccc"]
#        position   0123456789012345
MAP_N1 = "ATGTAACCCAGGTAG"   # differs from Cactus N1 at 3 (T), 6 (C), 9 (gap column), 14 (G)
PP_N1 = "99" * 3 + "99" + "99" * 2 + "50" + "99" * 7 + "94"  # 3: 0.99 -> replace; 6: 0.50 -> keep; 14: 0.94 -> keep
EXPECT_N1 = "ATGTAAGCC-GGTAA"


def write(d, sub, name, rows, order=ORDER):
    os.makedirs(os.path.join(d, sub), exist_ok=True)
    with open(os.path.join(d, sub, name), "w") as fh:
        for n in order:
            fh.write(f">{n}.x\n{rows[n]}\n")


def cache(out, sub, name, seqs, tips, tree_text, n1=(MAP_N1, PP_N1)):
    wd = os.path.join(out, "iqtree_bl", sub, name[:-4])
    os.makedirs(wd, exist_ok=True)
    with gzip.open(os.path.join(wd, "asr.json.gz"), "wt") as fh:
        json.dump({"N1": list(n1), "_model": "HKY", "_input": ia.input_key(seqs, tips, tree_text)}, fh)


def args(**k):
    class A:
        pass
    a = A()
    a.iqtree, a.workers, a.pp = "iqtree3", 1, 0.95
    for x, y in k.items():
        setattr(a, x, y)
    return a


def test_conf_rows():
    parent, children, root = ia.parse_tree(TREE)
    assert root == "N0" and sorted(children) == ["N0", "N1"]
    v, counts = ia.conf_rows(dict(ALN), {"N1": [MAP_N1, PP_N1]}, sorted(children), root, 0.95, "test")
    assert v["N1"] == EXPECT_N1, v["N1"]
    assert v["N0"] == ALN["N0"] and all(v[t] == ALN[t] for t in ("Aaa", "Bbb", "Ccc"))
    assert counts == [("N1", 14, 1, 2)], counts


def test_build_apply_idempotent():
    d = tempfile.mkdtemp()
    try:
        alns, out, tree = os.path.join(d, "alns"), os.path.join(d, "out"), os.path.join(d, "tree.nwk")
        open(tree, "w").write(TREE)
        write(alns, "Aaa_DNG", "Aaa_g1_chr1_1_15.aln", ALN)
        tips = ["Aaa", "Bbb", "Ccc"]
        cache(out, "Aaa_DNG", "Aaa_g1_chr1_1_15.aln", ALN, tips, TREE)
        a = args(alignments=alns, tree=tree, out=out)
        ia.mode_build(a)
        ia.mode_apply(a)
        _, _, s = ia.read_aln(os.path.join(alns, "Aaa_DNG", "Aaa_g1_chr1_1_15.aln"))
        assert s["N1"] == EXPECT_N1 and s["N0"] == ALN["N0"] and s["Aaa"] == ALN["Aaa"]
        before = open(os.path.join(alns, "Aaa_DNG", "Aaa_g1_chr1_1_15.aln")).read()
        ia.mode_build(a)           # building again from the replaced rows gives the same rows
        ia.mode_apply(a)
        assert open(os.path.join(alns, "Aaa_DNG", "Aaa_g1_chr1_1_15.aln")).read() == before
        bad = dict(ALN, Bbb="ATGAAAGCCTGGTAG")
        write(os.path.join(out, "aln_iq_conf_bl"), "Aaa_DNG", "Aaa_g1_chr1_1_15.aln", bad)
        try:
            ia.mode_apply(a)
            raise AssertionError("apply accepted a changed extant row")
        except SystemExit as e:
            assert "extant row" in str(e)
    finally:
        shutil.rmtree(d)


def test_stale_cache_refused():
    d = tempfile.mkdtemp()
    try:
        alns, out, tree = os.path.join(d, "alns"), os.path.join(d, "out"), os.path.join(d, "tree.nwk")
        open(tree, "w").write(TREE)
        write(alns, "Aaa_DNG", "Aaa_g1_chr1_1_15.aln", ALN)
        other = dict(ALN, Ccc="ATGAAAGCCTGGTAG")
        cache(out, "Aaa_DNG", "Aaa_g1_chr1_1_15.aln", other, ["Aaa", "Bbb", "Ccc"], TREE)
        try:
            ia.mode_build(args(alignments=alns, tree=tree, out=out))
            raise AssertionError("build used a reconstruction made for other extant rows")
        except SystemExit as e:
            assert "other extant rows" in str(e)
    finally:
        shutil.rmtree(d)


def test_iqtree_end_to_end():
    iq = shutil.which(os.environ.get("IQTREE", "iqtree3"))
    if not iq:
        return "SKIPPED (iqtree3 not on PATH)"
    d = tempfile.mkdtemp()
    try:
        alns, out, tree = os.path.join(d, "alns"), os.path.join(d, "out"), os.path.join(d, "tree.nwk")
        open(tree, "w").write(TREE)
        write(alns, "Aaa_DNG", "Aaa_g1_chr1_1_15.aln", ALN)
        p = subprocess.run([sys.executable, SCRIPT, "run", "--alignments", alns, "--tree", tree, "--out", out, "--iqtree", iq,
                            "--workers", "1"], capture_output=True, text=True)
        assert p.returncode == 0, p.stderr[-800:]
        _, _, s = ia.read_aln(os.path.join(alns, "Aaa_DNG", "Aaa_g1_chr1_1_15.aln"))
        assert all(s[t] == ALN[t] for t in ("Aaa", "Bbb", "Ccc", "N0"))
        assert [i for i, c in enumerate(s["N1"]) if c == "-"] == [9]
    finally:
        shutil.rmtree(d)


if __name__ == "__main__":
    for _name, _fn in sorted(globals().items()):
        if _name.startswith("test_") and callable(_fn):
            _r = _fn()
            print(f"{_name} {_r or 'PASSED'}")
