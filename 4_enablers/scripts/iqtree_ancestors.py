#!/usr/bin/env python3
"""
iqtree_ancestors.py  (stage 4, step 1b; method option ancestors = "iqtree")

Replace the Cactus ancestral bases of the stage 3 alignments with IQ-TREE marginal reconstructions where IQ-TREE is confident.
Method of the Brassicaceae catalog of 2026-12-02 (and of the T2T mammal calls of the same date):

  asr     per alignment, IQ-TREE 3 on the extant rows only: species tree fixed (-te), -m MFP (ModelFinder), -asr, one thread,
          seed 1. A species without a row is written as all-N, and every sequence gets one extra constant 'A' column because
          IQ-TREE refuses all-missing sequences (the column carries no substitution information; its state is dropped).
  asr_bl  the same run with the model ModelFinder chose fixed (-m <model>) and -blscale (species-tree branch lengths, one
          scaling factor per gene). -blscale is silently ignored together with -m MFP, hence the two passes.
  build   ancestor rows N1.. keep the Cactus gap pattern; a Cactus base (A/C/G/T) is replaced by the IQ-TREE MAP base of the
          asr_bl pass only where its posterior probability is >= --pp (default 0.95); otherwise the Cactus base stays. IQ-TREE
          unroots the tree, so the root (N0) has no reconstruction and keeps its Cactus row. Extant rows are never changed.
          Stage 3 indel tables stay valid (same gap pattern). Writes OUT/aln_iq_conf_bl/<subfolder>/<alignment> and
          OUT/tables/conf_bl_replacements.tsv (per alignment x node: Cactus bases, bases replaced, kept at low PP).
  apply   copies the built alignments over the input alignments, after checking that extant rows and every gap are identical.
          Idempotent: an alignment already replaced is left as it is (building again from replaced rows gives the same rows).
  run     asr, asr_bl, build and apply in that order (what run_pipeline.sh step 1b does).

Reconstructions are cached per alignment in OUT/iqtree*/<subfolder>/<alignment>/asr.json.gz ({node: [MAP sequence, PP as two
digits per site, floor(100 pp) capped at 99], "_model": ..., "_input": md5 of the extant rows + tree}); a cached result is
reused only when the extant rows and the tree are unchanged, so rerunning after a new stage 3 recomputes what changed.

Usage: python3 iqtree_ancestors.py MODE --alignments RESULTS_DIR --tree species_tree_N.nwk --out OUT_DIR
                                   [--iqtree iqtree3] [--workers 8] [--pp 0.95]
RESULTS_DIR holds one subfolder per focal species with the stage 3 .aln files (first row = focal species, ancestors named N0,
N1, ... as in the tree's internal labels). The tree must carry branch lengths and the same internal labels.
"""
import argparse
import collections
import concurrent.futures as cf
import gzip
import hashlib
import json
import os
import re
import shutil
import subprocess
import sys


def die(m):
    sys.exit(f"ERROR: {m}")


def parse_tree(nwk):
    s = re.sub(r":[0-9.eE+-]+", "", nwk.strip().rstrip(";"))
    parent, children, pos = {}, collections.defaultdict(list), [0]

    def node():
        kids = []
        if s[pos[0]] == "(":
            pos[0] += 1
            kids.append(node())
            while s[pos[0]] == ",":
                pos[0] += 1
                kids.append(node())
            pos[0] += 1
        name = re.match(r"[^(),]*", s[pos[0]:]).group(0)
        pos[0] += len(name)
        for k in kids:
            parent[k] = name
            children[name].append(k)
        return name
    root = node()
    return parent, dict(children), root


def read_aln(path):
    order, seqs, heads, name = [], {}, {}, None
    for line in open(path):
        line = line.rstrip("\n")
        if line.startswith(">"):
            name = line[1:].split(".")[0]
            if name in seqs:
                die(f"{path}: two rows for {name}")
            order.append(name)
            heads[name] = line
            seqs[name] = []
        elif name is not None:
            seqs[name].append(line.strip().upper())
    seqs = {k: "".join(v) for k, v in seqs.items()}
    if len({len(v) for v in seqs.values()}) != 1:
        die(f"{path}: rows of different length")
    return order, heads, seqs


def write_aln(path, order, heads, seqs):
    with open(path + ".tmp", "w") as fh:
        for n in order:
            fh.write(heads[n] + "\n")
            s = seqs[n]
            for i in range(0, len(s), 60):
                fh.write(s[i:i + 60] + "\n")
    os.replace(path + ".tmp", path)


def alignments(root):
    out = []
    for d in sorted(os.listdir(root)):
        p = os.path.join(root, d)
        if os.path.isdir(p):
            out += [(d, f) for f in sorted(os.listdir(p)) if f.endswith(".aln")]
    if not out:
        die(f"no .aln files in the subfolders of {root}")
    return out


def tree_parts(tree):
    parent, children, root = parse_tree(open(tree).read())
    tips = [n for n in parent if n not in children]
    anc = sorted(children, key=lambda x: (len(x), x))
    return parent, children, root, tips, anc


def input_key(seqs, tips, tree_text):
    h = hashlib.md5(tree_text.encode())
    for t in tips:
        h.update(f">{t}\n{seqs.get(t, '')}\n".encode())
    return h.hexdigest()


def run_one(job):
    a, d, f, tips, blscale = job
    sub = "iqtree_bl" if blscale else "iqtree"
    wd = os.path.join(a.out, sub, d, f[:-4])
    res = os.path.join(wd, "asr.json.gz")
    order, heads, seqs = read_aln(os.path.join(a.alignments, d, f))
    tree_text = open(a.tree).read()
    key = input_key(seqs, tips, tree_text)
    if os.path.exists(res):
        old = json.load(gzip.open(res, "rt"))
        if old.get("_input") == key:
            return d, f, None
    os.makedirs(wd, exist_ok=True)
    L = len(next(iter(seqs.values())))
    with open(os.path.join(wd, "extant.fa"), "w") as fh:
        for t in tips:
            s = seqs.get(t)
            if s is None or not re.search("[ACGT]", s):
                s = "N" * L
            fh.write(f">{t}\n{s}A\n")
    with open(os.path.join(wd, "tree.nwk"), "w") as fh:
        fh.write(tree_text)
    env = dict(os.environ, TMPDIR=os.path.abspath(wd))
    if blscale:
        prev = os.path.join(a.out, "iqtree", d, f[:-4], "asr.json.gz")
        if not os.path.exists(prev):
            return d, f, "no ModelFinder reconstruction to take the model from (run mode asr first)"
        pj = json.load(gzip.open(prev, "rt"))
        if pj.get("_input") not in (None, key):
            return d, f, "the ModelFinder reconstruction is for other extant rows (run mode asr again)"
        model = pj["_model"]
        if not model:
            return d, f, "the ModelFinder run recorded no model"
        margs = ["-m", model, "-blscale"]
    else:
        margs = ["-m", "MFP"]
    p = subprocess.run([a.iqtree, "-s", "extant.fa", "-te", "tree.nwk", "-st", "DNA"] + margs +
                       ["-asr", "-T", "1", "-seed", "1", "-pre", "asr", "--redo", "-quiet"],
                       cwd=wd, capture_output=True, text=True, env=env)
    st = os.path.join(wd, "asr.state")
    if p.returncode != 0 or not os.path.exists(st):
        return d, f, f"iqtree exit {p.returncode}: {(p.stdout + p.stderr)[-400:]}"
    nodes = collections.defaultdict(lambda: [[None] * (L + 1), [None] * (L + 1)])
    head = None
    for line in open(st):
        if line.startswith("#"):
            continue
        x = line.rstrip("\n").split("\t")
        if head is None:
            head = x
            continue
        r = dict(zip(head, x))
        i = int(r["Site"]) - 1
        pp = max(float(r[k]) for k in ("p_A", "p_C", "p_G", "p_T"))
        nodes[r["Node"]][0][i] = r["State"]
        nodes[r["Node"]][1][i] = f"{min(99, int(pp * 100)):02d}"
    comp = {}
    for n, (b, q) in nodes.items():
        if None in b:
            return d, f, f"node {n}: missing sites in asr.state"
        comp[n] = ["".join(b[:L]), "".join(q[:L])]
    model = margs[1] if blscale else ""
    for line in open(os.path.join(wd, "asr.iqtree")):
        if line.startswith("Best-fit model according to BIC"):
            model = line.split(":", 1)[1].strip()
    comp["_model"] = model
    comp["_input"] = key
    with gzip.open(res + ".tmp", "wt") as fh:
        json.dump(comp, fh)
    os.replace(res + ".tmp", res)
    for g in os.listdir(wd):
        if g not in ("asr.json.gz", "asr.iqtree"):
            os.remove(os.path.join(wd, g))
    return d, f, None


def mode_asr(a, blscale):
    if shutil.which(a.iqtree) is None and not os.path.exists(a.iqtree):
        die(f"IQ-TREE not found: {a.iqtree} (conda install -c bioconda iqtree, version 3)")
    _, _, _, tips, _ = tree_parts(a.tree)
    jobs = [(a, d, f, tips, blscale) for d, f in alignments(a.alignments)]
    print(f"IQ-TREE {'-blscale' if blscale else 'ModelFinder'} pass on {len(jobs)} alignments, {len(tips)} species, "
          f"{a.workers} workers", file=sys.stderr)
    fails = []
    ex = cf.ProcessPoolExecutor(a.workers) if a.workers > 1 else None
    results = ex.map(run_one, jobs, chunksize=4) if ex else map(run_one, jobs)
    for k, (d, f, err) in enumerate(results, 1):
        if err:
            fails.append((d, f, err))
            print(f"FAILED {d}/{f}: {err}", file=sys.stderr)
        if k % 1000 == 0:
            print(f"  {k}/{len(jobs)}", file=sys.stderr)
    if ex:
        ex.shutdown()
    with open(os.path.join(a.out, "asr_bl_status.txt" if blscale else "asr_status.txt"), "w") as fh:
        fh.write(f"alignments\t{len(jobs)}\nfailed\t{len(fails)}\n")
        for x in fails:
            fh.write("\t".join(x) + "\n")
    if fails:
        die(f"{len(fails)} of {len(jobs)} IQ-TREE runs failed (see {a.out}/asr{'_bl' if blscale else ''}_status.txt)")


def conf_rows(seqs, asr, anc, root, pp, where):
    """Ancestor rows with Cactus gaps kept and bases replaced where the IQ-TREE PP >= pp. Returns rows and per-node counts."""
    L = len(next(iter(seqs.values())))
    v, counts = dict(seqs), []
    for n in anc:
        if n == root or n not in seqs:
            continue
        if n not in asr:
            die(f"{where}: IQ-TREE has no state for {n}")
        cs, (ib, iq) = seqs[n], asr[n]
        if len(ib) != L or len(iq) != 2 * L:
            die(f"{where} {n}: reconstruction length {len(ib)} vs alignment {L}")
        out, nb, rep, keep = [], 0, 0, 0
        for i in range(L):
            c = cs[i]
            if c not in "ACGT":
                out.append(c)
                continue
            nb += 1
            conf = int(iq[2 * i:2 * i + 2]) / 100 >= pp - 1e-9
            if conf and ib[i] != c:
                out.append(ib[i])
                rep += 1
            else:
                out.append(c)
                keep += (not conf) and ib[i] != c
        v[n] = "".join(out)
        if len(v[n]) != L or any((x == "-") != (y == "-") for x, y in zip(v[n], cs)):
            die(f"{where} {n}: gap pattern changed")
        counts.append((n, nb, rep, keep))
    return v, counts


def mode_build(a):
    _, _, root, tips, anc = tree_parts(a.tree)
    od0 = os.path.join(a.out, "aln_iq_conf_bl")
    tdir = os.path.join(a.out, "tables")
    os.makedirs(tdir, exist_ok=True)
    tot, n_aln = collections.Counter(), 0
    tree_text = open(a.tree).read()
    with open(os.path.join(tdir, "conf_bl_replacements.tsv"), "w") as fh:
        fh.write("focal_dir\talignment\tnode\tcactus_bases\treplaced_pp\tkept_disagree_low_pp\n")
        for d, f in alignments(a.alignments):
            order, heads, seqs = read_aln(os.path.join(a.alignments, d, f))
            res = os.path.join(a.out, "iqtree_bl", d, f[:-4], "asr.json.gz")
            if not os.path.exists(res):
                die(f"no -blscale reconstruction for {d}/{f} (run mode asr_bl)")
            asr = json.load(gzip.open(res, "rt"))
            if asr.get("_input") not in (None, input_key(seqs, tips, tree_text)):
                die(f"{d}/{f}: the reconstruction is for other extant rows (run modes asr and asr_bl again)")
            v, counts = conf_rows(seqs, asr, anc, root, a.pp, f"{d}/{f}")
            for n, nb, rep, keep in counts:
                fh.write(f"{d}\t{f}\t{n}\t{nb}\t{rep}\t{keep}\n")
                tot["cactus_bases"] += nb
                tot["replaced"] += rep
                tot["kept_disagree_low_pp"] += keep
            od = os.path.join(od0, d)
            os.makedirs(od, exist_ok=True)
            write_aln(os.path.join(od, f), order, heads, v)
            n_aln += 1
    print(f"built {n_aln} alignments; ancestral bases {tot['cactus_bases']:,}, replaced (PP >= {a.pp}) {tot['replaced']:,}, "
          f"kept where IQ-TREE disagreed at lower PP {tot['kept_disagree_low_pp']:,}", file=sys.stderr)


def mode_apply(a):
    _, _, root, tips, anc = tree_parts(a.tree)
    src = os.path.join(a.out, "aln_iq_conf_bl")
    c = collections.Counter()
    for d, f in alignments(a.alignments):
        tgt, new = os.path.join(a.alignments, d, f), os.path.join(src, d, f)
        if not os.path.exists(new):
            die(f"no built alignment for {d}/{f} (run mode build)")
        o1, h1, s1 = read_aln(tgt)
        o2, h2, s2 = read_aln(new)
        if o1 != o2 or h1 != h2 or any(s1[t] != s2[t] for t in o1 if t not in anc) or \
                any((x == "-") != (y == "-") for n in o1 for x, y in zip(s1[n], s2[n])):
            die(f"{d}/{f}: built alignment differs from the input in an extant row, a header or a gap")
        if s1 == s2:
            c["unchanged"] += 1
            continue
        shutil.copyfile(new, tgt + ".tmp")
        os.replace(tgt + ".tmp", tgt)
        c["replaced"] += 1
    print(f"alignments with IQ-TREE ancestral bases written: {c['replaced']:,}; already identical: {c['unchanged']:,}",
          file=sys.stderr)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("mode", choices=("asr", "asr_bl", "build", "apply", "run"))
    ap.add_argument("--alignments", required=True)
    ap.add_argument("--tree", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--iqtree", default="iqtree3")
    ap.add_argument("--workers", type=int, default=8)
    ap.add_argument("--pp", type=float, default=0.95)
    a = ap.parse_args()
    for p in (a.alignments, a.tree):
        if not os.path.exists(p):
            die(f"{p} missing")
    if not 0 < a.pp <= 1:
        die("--pp must be in (0, 1]")
    a.out = os.path.abspath(a.out)
    os.makedirs(a.out, exist_ok=True)
    if a.mode in ("asr", "run"):
        mode_asr(a, False)
    if a.mode in ("asr_bl", "run"):
        mode_asr(a, True)
    if a.mode in ("build", "run"):
        mode_build(a)
    if a.mode in ("apply", "run"):
        mode_apply(a)


if __name__ == "__main__":
    main()
