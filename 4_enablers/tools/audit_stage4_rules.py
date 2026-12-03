#!/usr/bin/env python3
"""
audit_stage4_rules.py - independent recomputation of the stage 4 rules applied after step 7 (6c, option B 7f/7f+/7f', consecutive
enablers 7g, 7h, 7i) and of step 6b's compensated-indel and end-margin removals, for one LINGUA stage 4 run (LINGUA v1.3.0 tool).
Written from the rule statements, not from the pipeline code. Ported from the audits that validated the Brassicaceae catalog of
2026-12-02 (audit_lingua_rules_brassicaceae_20261201.py) and the T2T mammal runs (audit_lingua_rules_t2t.py); the checks are
unchanged, only the inputs became arguments (per-species files from WORK/logs/stage4_inputs.tsv rebased on WORK; tree config,
species table and method options of the run; options default WORK/logs/method_options_used.json). Tables read: stage4_rules ->
stage4_optionB (7f) -> stage4_final (7g, 7h, 7i). Every rule is audited only when its option is on.

Checks per focal species (halts on nothing; every mismatch is listed and counted):
  6c  ORF-bearing filter: post table rows are a subset of the pre table; every dropped event has >= 1 node whose ancestral
      sequence carries the ORF (AncSeq table 1); no kept event has one.
  7   ORF-clade consistency: for every DNG of the rules stage, each chosen enabler event (Indels/Stops_event_RefPos) is absent
      from the ORF clade: no internal node inside clade(ORF_Node) (ORF_Node included) in its node list, no living species of
      clade(ORF_Node) other than the focal one carrying it (same position; indels the length of the event's nearest older
      lineage carrier node). A moved ORF node (ORF_Node != ORF_Node_tblastn) must be younger on the focal lineage.
  7f  option B: a rules-stage DNG stays DNG iff each enabler node n has a valid disabler event (any event of the filtered
      step 6 tables containing n, not inside the ORF clade by the test above) carried by a living species on n's side branch
      (descendants of n not descending from the next younger lineage node), same position, indels the length of n's own copy
      (else of the nearest older lineage carrier node of the event).
  7g  consecutive enablers: an option-B DNG stays DNG iff Enablers_Nodes == {parent, grandparent} of ORF_Node on the lineage.

  7f+ (option_b_outer_side_branch, 2026-11-13) an enabler node without such support counts as supported when, for a valid
      event it carries, no living species of its own side branch has a base other than '-'/N within 10 alignment columns of
      the event and a living species on the side branch of an OLDER lineage node carries it; each enabler node must then
      be supported through a different side branch (its own, or the older one standing in).

  7f' (option_b_outer_skip_root_branches, 2026-11-15) the side branches of excluded enabler nodes never stand in.
  7h  (older_orf_makes_pdng, 2026-11-15) a DNG after 7g becomes PDNG when a focal-lineage ancestor older than its ORF node
      has the ORF (AncSeq cell 1); the final table is compared with 7g + 7h.

  7'' (orf_clade_living_parent_orf "start" | "all", 2026-11-15) in the inside tests of 7 and 7f, a living carrier of the ORF clade does
      not count when the youngest ancestor containing it has the ORF (AncSeq cell 1); "start": start-codon events only.

  7i  (orf_clade_parsimony_pdng, 2026-11-15) a DNG after 7h becomes PDNG unless, for every chosen enabler event, the ORF node is intact (0)
      in every most-parsimonious history: living species scored 1 (carry the event: same position; indels the length of the event's
      nearest lineage carrier older than the ORF node, from Indels_Node/Stops_Node), 0 (site aligned without the event: the 3 bases of the
      codon, or every base of the indel interval, present and not N) or missing; focal 0. Computed by re-rooting the unrooted tree at the
      ORF node and comparing the minimum cost with the ORF node fixed to 0 and to 1 (intact iff cost(0) < cost(1)); not the pipeline's
      up/down pass.

  6b-comp (compensated_indel_window W, compensated_indel_scope; rule of 2026-12-01, local_comp) recomputed from the alignments with a column-state
      scan (M both bases, D focal base / row gap, I focal gap / row base, B both gaps): a deletion is a run of D/B columns holding
      >= 1 D, at the focal position of its first D, length = number of D; an insertion is a run of I/B columns (a focal-gap block)
      holding >= 1 I, at p + 0.5, length = number of I. An event in scope is compensated in a row when it lies in a stretch of local_comp
      (a frameshift and the following indels within W returning the row to its earlier frame, with no stop in its own codons); removed (reason
      compensated_nearby) iff that holds in every carrier ancestor (detail rows whose Species is in the event's node list).

  6b-end (indel_end_margin N, 2026-11-30) an indel event in the step 6 table must be removed (reason end_margin) iff the focal CDS length
      (non-gap focal bases of the alignment) minus |position| is <= N.

Usage:
  python3 audit_stage4_rules.py WORK [--tree-config JSON] [--species-tsv TSV] [--options JSON] [--only "prefixes"] > audit_rules.txt
Progress and errors on stderr, the report on stdout; last line "VERDICT CLEAN" or "VERDICT <n> FINDINGS"; exit 1 on findings.
"""
import collections
import csv
import glob
import json
import os
import sys

csv.field_size_limit(10 ** 9)

import argparse as _ap
_TOOLS = os.path.dirname(os.path.abspath(__file__))
_p = _ap.ArgumentParser(description=__doc__, formatter_class=_ap.RawDescriptionHelpFormatter)
_p.add_argument("work", help="stage 4 work directory (holds logs/stage4_inputs.tsv)")
_p.add_argument("--tree-config", default=os.environ.get("LINGUA_CONFIG", os.path.join(_TOOLS, "..", "data", "tree_config.json")),
                help="tree config JSON of the run (default: LINGUA_CONFIG, else 4_enablers/data/tree_config.json)")
_p.add_argument("--species-tsv", default=os.environ.get("SPECIES_TSV", os.path.join(_TOOLS, "..", "data", "species.tsv")),
                help="species table of the run (default: SPECIES_TSV, else 4_enablers/data/species.tsv)")
_p.add_argument("--options", default=None, help="method options JSON (default: WORK/logs/method_options_used.json)")
_p.add_argument("--only", default=os.environ.get("ONLY", ""),
                help="space-separated query prefixes the run was restricted to (as ONLY of run_pipeline.sh; default: ONLY, else all)")
ARGS = _p.parse_args()
TEST = os.path.abspath(ARGS.work)
_OPTS = ARGS.options or os.path.join(TEST, "logs", "method_options_used.json")
for _x in (os.path.join(TEST, "logs", "stage4_inputs.tsv"), ARGS.tree_config, ARGS.species_tsv, _OPTS):
    if not os.path.exists(_x):
        sys.exit(f"missing {_x}")
OPT = json.load(open(_OPTS))
INP = {}                      # focal species -> dict(npref, alnd, indt, stpt, anc), paths rebased on the work directory
for _l in open(os.path.join(TEST, "logs", "stage4_inputs.tsv")):
    _f = _l.rstrip("\n").split("\t")
    if len(_f) < 8 or _f[0] == "focal":
        continue
    _focal, _q, _o, _np, _alnd, _indt, _stpt, _anc = _f[:8]
    # the results folder keeps the name run_pipeline.sh gave it; only its location is rebased on the work directory
    INP[_focal] = {"npref": _np, "qpref": _q,
                   "alnd": os.path.join(TEST, os.path.basename(os.path.dirname(_alnd.rstrip("/"))), os.path.basename(_alnd.rstrip("/"))) if _alnd != "NA" else None,
                   "indt": os.path.join(TEST, "indels_dir", os.path.basename(_indt)) if _indt != "NA" else None,
                   "stpt": os.path.join(TEST, "stops_dir", os.path.basename(_stpt)) if _stpt != "NA" else None,
                   "anc": os.path.join(TEST, "cdngs_tblastn_results", os.path.basename(_anc)) if _anc != "NA" else None}
PRE2F = {v["npref"]: k for k, v in INP.items()}


def aln_file(F, g):
    p = glob.glob(f"{INP[F]['alnd']}/{F}_{g}_*.aln")
    if not p and g.endswith(".p"):
        p = glob.glob(f"{INP[F]['alnd']}/{F}_{g[:-2]}_*.aln")
    if len(p) != 1:
        sys.exit(f"{len(p)} alignments for {F} {g}")
    return p[0]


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
CLADES = (json.load(open(ARGS.tree_config)).get("clade", "run"),)


def state_indels(ref, row):
    import re
    st = "".join("B" if a == "-" and b == "-" else "I" if a == "-" else "D" if b == "-" else "M" for a, b in zip(ref, row))
    fpos = []
    q = 0
    for a in ref:
        q += a != "-"
        fpos.append(q)
    out = []
    for m in re.finditer(r"[DB]+", st):
        seg = st[m.start():m.end()]
        if "D" in seg:
            first = m.start() + seg.index("D")
            out.append((fpos[first], -seg.count("D")))
    for m in re.finditer(r"[IB]+", st):
        seg = st[m.start():m.end()]
        # an insertion block = consecutive focal-gap columns; a [IB] match may start/end inside a D/B run at B columns, so trim to
        # the focal-gap block itself
        cols = range(m.start(), m.end())
        if "I" in seg and all(ref[c] == "-" for c in cols):
            before = fpos[m.start()] if ref[m.start()] != "-" else (fpos[m.start() - 1] if m.start() else 0)
            out.append((before + 0.5, seg.count("I")))
    return out


def local_comp(ref, row, ids, W):
    """2026-12-01 rule (third implementation, on state_indels): positions of indels in compensated stretches. Sorted indels; from a
    frameshifting one (not yet in a stretch), the first later indel within W with which the running sum is a multiple of 3 closes the
    stretch; it counts when the row's bases, from the first base of the focal codon holding the opener (bases inserted after the focal
    base before it included) through the codon holding the last base before a closing deletion / the last base of a closing insertion,
    read as codons hold no stop (codons reaching the focal terminal codon region excepted)."""
    ids = sorted(ids)
    n = sum(c != "-" for c in ref)
    term = n - 3 - (n % 3) + 1
    own, q = [], 0
    for a, b in zip(ref, row):
        q += a != "-"
        if b != "-":
            own.append((q if a != "-" else q + 0.5, b))
    res, x = set(), 0
    while x < len(ids):
        o, L0 = ids[x]
        y, run, hit = x + 1, L0, None
        while L0 % 3 and y < len(ids) and ids[y][0] - o <= W:
            run += ids[y][1]
            if run % 3 == 0:
                hit = y
                break
            y += 1
        if hit is None:
            x += 1
            continue
        c, Lc = ids[hit]
        start = 3 * (((int(o) if o == int(o) else max(1, int(o))) - 1) // 3) + 1
        bases = [(cq, b) for cq, b in own if cq > start - 1]
        k = sum(1 for cq, _ in bases if (cq < c if Lc < 0 else cq <= c))
        stop = False
        t0 = 0                     # 2026-12-01 (refinement b): codons wholly before the opener o are not checked
        while t0 < k and len(bases[t0:t0 + 3]) == 3 and all(cq < o for cq, _ in bases[t0:t0 + 3]):
            t0 += 3
        for t in range(t0, k, 3):
            cod = bases[t:t + 3]
            if len(cod) == 3 and all(cq < term for cq, _ in cod) and "".join(b for _, b in cod) in ("TAA", "TAG", "TGA"):
                stop = True
        if stop:
            x += 1
            continue
        res |= {p for p, _ in ids[x:hit + 1]}
        x = hit + 1
    return res


def reroot_cost(adj, at, tips):
    """minimum parsimony cost of the unrooted tree with node `at` fixed to state 0 and to 1 (tips: name -> allowed states)."""
    def dp(n, frm):
        nb = [m for m in adj[n] if m != frm]
        if not nb:
            ok = tips.get(n, {0, 1})
            return [0 if s in ok else 10 ** 9 for s in (0, 1)]
        sub_ = [dp(m, n) for m in nb]
        return [sum(min(c[t_] + (s != t_) for t_ in (0, 1)) for c in sub_) for s in (0, 1)]
    return dp(at, None)


def _strip_p(rows):
    """nodes, AncSeq and event tables can carry '.p' gene IDs (Phytozome proteins) that the stage 3 detail tables lack (the
    pipeline matches them without the suffix); every table is read with the suffix stripped"""
    for r in rows:
        for k in ("geneID", "gff_transcriptID"):
            if k in r and r[k].endswith(".p"):
                r[k] = r[k][:-2]
    return rows


def tsv(p):
    if not os.path.exists(p):
        sys.exit(f"missing {p}")
    return _strip_p(list(csv.DictReader(open(p), delimiter="\t")))


def audit_clade(clade, out):
    cfg = json.load(open(ARGS.tree_config))
    cl = {n: set(v) for n, v in cfg["node_clades"].items()}
    living = set(cfg["species"])
    al = cfg["aliases"]
    # unrooted tree for 7i: every node linked to its smallest strict superset clade
    global ADJ
    ADJ = collections.defaultdict(set)
    for n, c in cl.items():
        sup = [m for m, d in cl.items() if c < d]
        if sup:
            par = min(sup, key=lambda m: len(cl[m]))
            ADJ[n].add(par)
            ADJ[par].add(n)
    for sp in living:
        par = min((m for m in cl if sp in cl[m]), key=lambda m: len(cl[m]))
        ADJ[sp].add(par)
        ADJ[par].add(sp)
    W = TEST
    tot = collections.Counter()
    for fsum in sorted(glob.glob(f"{W}/stage4_final/nodes_summary_by_species/*_nodes_summary_filtered.tsv")):
        pre = os.path.basename(fsum).split("_nodes")[0]
        F = PRE2F[pre]
        lineage = sorted([n for n in cl if F in cl[n]], key=lambda n: -len(cl[n])) + [f"{F}-specific"]   # old -> young

        def clade_of(node):
            return cl[node] if node in cl else {F}

        def inside_nodes(orf):
            c = clade_of(orf)
            return {n for n in cl if cl[n] <= c} | {orf}

        def side(n):
            i = lineage.index(n)
            return cl[n] - clade_of(lineage[i + 1])

        # ancestral ORF presence
        anc = tsv(INP[F]["anc"])
        orf_nodes = {r["geneID"]: {k for k, v in r.items() if k[:1] == "N" and k[1:].isdigit() and v.strip() == "1"} for r in anc}
        # ---- 6c
        for kind, d, col in (("indels", "indels_dir", "Nodes_indels"), ("stops", "stops_dir", "Nodes_stops")):
            p0 = f"{W}/{d}/all_{kind}_nodes_{F}.pre_orf_bearing.tsv"
            p1 = f"{W}/{d}/all_{kind}_nodes_{F}.tsv"
            a = [tuple(r.values()) for r in tsv(p0)]
            b = [tuple(r.values()) for r in tsv(p1)]
            sb = set(b)
            if not sb <= set(a):
                out.append(f"6c {F} {kind}: {len(sb - set(a))} kept rows not in the input")
            for r in a:
                g, nodes = r[0], set(r[2].split("|"))
                hit = nodes & orf_nodes.get(g, set())
                if r in sb and hit:
                    out.append(f"6c {F} {kind} {g} {r[1]}: kept although ORF-bearing {sorted(hit)}")
                if r not in sb and not hit:
                    out.append(f"6c {F} {kind} {g} {r[1]}: dropped without an ORF-bearing node")
            tot["6c_events_in"] += len(a)
            tot["6c_events_dropped"] += len(a) - len(b)
        # ---- 6b-comp
        W6 = int(OPT.get("compensated_indel_window", 0) or 0)
        if W6:
            scope = OPT.get("compensated_indel_scope", "insertions")
            unf = tsv(f"{W}/indels_dir/all_indels_nodes_{F}.unfiltered.tsv")
            rem = {(r["geneID"], r["IndelStart_RefPos"], r["Nodes_indels"]): r["reason"] for r in tsv(f"{W}/indels_dir/removed_enabler_events_{F}.tsv")}
            det6 = collections.defaultdict(set)
            for r in tsv(INP[F]["indt"]):
                det6[(r["gff_transcriptID"], r["IndelStart_RefPos"])].add(r["Species"])
            alc = {}
            for r in unf:
                g, pos = r["geneID"], r["IndelStart_RefPos"]
                if scope != "all" and int(pos) > 0:
                    continue
                if g not in alc:
                    alc.clear()
                    alc[g] = read_aln(aln_file(F, g))
                al_ = alc[g]
                ref = al_[F]
                p = int(pos)
                at = -p + 0.5 if p < 0 else p
                verdicts = []
                for sp in sorted(det6[(g, pos)] & set(r["Nodes_indels"].split("|"))):
                    ids = state_indels(ref, al_[sp])
                    ev = [x for x in ids if x[0] == at and (x[1] > 0) == (p < 0)]
                    if not ev:
                        out.append(f"6b-comp {F} {g} {pos}: carrier {sp} has no such indel")
                        continue
                    verdicts.append(at in local_comp(ref, al_[sp], ids, W6))
                want = bool(verdicts) and all(verdicts)
                got = "compensated_nearby" in rem.get((g, pos, r["Nodes_indels"]), "").split(",")   # one position can be two events (separate node runs)
                tot["6b_comp_tested"] += 1
                tot["6b_comp_removed"] += got
                if want != got:
                    out.append(f"6b-comp {F} {g} {pos}: recomputed {want}, pipeline {got}")
        # ---- 6b-end
        EP = float(OPT.get("indel_end_margin_pct", 0) or 0)
        COMB = OPT.get("indel_end_margin_combine", "any")
        if COMB == "all":
            # 6b-end-min (2026-12-01, his decision): removed (reason end_margin_min) iff BOTH L - |p| <= N and upstream >= EP % of L
            N = int(OPT.get("indel_end_margin", 0) or 0)
            unf = tsv(f"{W}/indels_dir/all_indels_nodes_{F}.unfiltered.tsv")
            rem = {(r["geneID"], r["IndelStart_RefPos"], r["Nodes_indels"]): r["reason"] for r in tsv(f"{W}/indels_dir/removed_enabler_events_{F}.tsv")}
            flen = {}
            for r in unf:
                g, pos = r["geneID"], r["IndelStart_RefPos"]
                if g not in flen:
                    flen[g] = sum(ch != "-" for ch in read_aln(aln_file(F, g))[F])
                p = int(pos)
                up = -p if p < 0 else p - 1
                want = (flen[g] - abs(p) <= N) and (up * 100 >= EP * flen[g])
                reasons = rem.get((g, pos, r["Nodes_indels"]), "").split(",")
                got = "end_margin_min" in reasons
                if "end_margin" in reasons or "end_margin_pct" in reasons:
                    out.append(f"6b-end-min {F} {g} {pos}: single-margin reason with combine all")
                tot["6b_endmin_tested"] += 1
                tot["6b_endmin_removed"] += got
                if want != got:
                    out.append(f"6b-end-min {F} {g} {pos}: recomputed {want}, pipeline {got}")
        if EP and COMB != "all":
            # 6b-end-pct (2026-12-01): removed (reason end_margin_pct) iff the bases upstream of the event (p - 1 for a deletion
            # at focal position p, p for an insertion after p, i.e. IndelStart_RefPos -p) are >= EP % of the focal CDS length
            unf = tsv(f"{W}/indels_dir/all_indels_nodes_{F}.unfiltered.tsv")
            rem = {(r["geneID"], r["IndelStart_RefPos"], r["Nodes_indels"]): r["reason"] for r in tsv(f"{W}/indels_dir/removed_enabler_events_{F}.tsv")}
            flen = {}
            for r in unf:
                g, pos = r["geneID"], r["IndelStart_RefPos"]
                if g not in flen:
                    flen[g] = sum(ch != "-" for ch in read_aln(aln_file(F, g))[F])
                p = int(pos)
                up = -p if p < 0 else p - 1
                want = up * 100 >= EP * flen[g]
                got = "end_margin_pct" in rem.get((g, pos, r["Nodes_indels"]), "").split(",")
                tot["6b_endpct_tested"] += 1
                tot["6b_endpct_removed"] += got
                if want != got:
                    out.append(f"6b-end-pct {F} {g} {pos}: recomputed {want}, pipeline {got}")
        EM = int(OPT.get("indel_end_margin", 0) or 0)
        if EM and COMB != "all":
            unf = tsv(f"{W}/indels_dir/all_indels_nodes_{F}.unfiltered.tsv")
            rem = {(r["geneID"], r["IndelStart_RefPos"], r["Nodes_indels"]): r["reason"] for r in tsv(f"{W}/indels_dir/removed_enabler_events_{F}.tsv")}
            flen = {}
            for r in unf:
                g, pos = r["geneID"], r["IndelStart_RefPos"]
                if g not in flen:
                    flen[g] = sum(ch != "-" for ch in read_aln(aln_file(F, g))[F])
                want = flen[g] - abs(int(pos)) <= EM
                got = "end_margin" in rem.get((g, pos, r["Nodes_indels"]), "").split(",")
                tot["6b_end_tested"] += 1
                tot["6b_end_removed"] += got
                if want != got:
                    out.append(f"6b-end {F} {g} {pos}: recomputed {want}, pipeline {got}")
        # detail tables: (gene, kind, pos) -> species/node -> set(length or 'stop')
        det = collections.defaultdict(lambda: collections.defaultdict(set))
        for r in tsv(INP[F]["indt"]):
            det[(r["gff_transcriptID"], "indel", r["IndelStart_RefPos"])][r["Species"]].add(r["IndelLength"])
        for r in tsv(INP[F]["stpt"]):
            det[(r["gff_transcriptID"], "stop", r["StopCodonStart_RefPos"])][r["Species"]].add("stop")
        events = collections.defaultdict(list)
        for kind, d, col, pc in (("indel", "indels_dir", "Nodes_indels", "IndelStart_RefPos"),
                                 ("stop", "stops_dir", "Nodes_stops", "StopCodonStart_RefPos")):
            for r in tsv(f"{W}/{d}/all_{kind}s_nodes_{F}.tsv"):
                events[r["geneID"]].append((kind, r[pc], set(r[col].split("|")) - {"", "NA"}))

        def lengths_at(g, kind, pos, node, nodes, inf=()):
            # an inferred node has no reconstructed copy of the event: the length comes from the nearest older
            # reconstructed carrier (as step 7 does), never from the inferred node's own indel at that start
            car = det.get((g, kind, pos), {})
            if kind == "stop":
                return {"stop"}
            if node in car and node not in inf:
                return set(car[node])
            older = [x for x in lineage if x in nodes and x in car and x not in inf and lineage.index(x) < lineage.index(node)] \
                if node in lineage else []
            return set(car[older[-1]]) if older else set()

        def carriers(g, kind, pos, L):
            return {sp for sp, v in det.get((g, kind, pos), {}).items() if v & L}

        lp_scope = OPT.get("orf_clade_living_parent_orf") or ""

        def living_inside(g, kind, pos, car, orf):
            if lp_scope == "living_never":
                return set()
            applies = lp_scope == "all" or (lp_scope == "start" and kind == "stop" and pos == "1")
            out_ = set()
            for sp in car & (clade_of(orf) - {F}) & living:
                par = min((len(cl[n]), n) for n in cl if sp in cl[n])[1]
                if not (applies and par in orf_nodes.get(g, set())):
                    out_.add(sp)
            return out_

        def inside(g, kind, pos, nodes, orf):
            if nodes & inside_nodes(orf):
                return True
            older = [x for x in lineage if x in nodes and lineage.index(x) < lineage.index(orf)]
            if not older:
                return False
            L = lengths_at(g, kind, pos, older[-1], nodes)
            return bool(living_inside(g, kind, pos, carriers(g, kind, pos, L), orf))

        rules = {r["geneID"]: r for r in tsv(f"{W}/stage4_rules/nodes_summary_by_species/{pre}_nodes_summary_filtered.tsv")}
        optb = {r["geneID"]: r for r in tsv(f"{W}/stage4_optionB/nodes_summary_by_species/{pre}_nodes_summary_filtered.tsv")}
        fin = {r["geneID"]: r for r in tsv(fsum)}
        for g, r in rules.items():
            orf = r["ORF_Node"]
            if r.get("ORF_Node_tblastn", orf) != orf:
                o0 = r["ORF_Node_tblastn"]
                tot["orf_moved"] += 1
                if not (o0 in lineage and orf in lineage and lineage.index(orf) > lineage.index(o0)):
                    out.append(f"7 {F} {g}: ORF node moved {o0} -> {orf}, not younger on the lineage")
            if r["Gene_type"] != "DNG":
                continue
            tot["rules_DNG"] += 1
            # ---- 7, chosen events not inside the ORF clade
            inferred = collections.defaultdict(set)
            for it in (r.get("Enablers_living_inferred") or "NA").split(";"):
                if it != "NA":
                    x, k, q = it.split(":")
                    inferred[(k, q)].add(x)
            for kind, pc in (("indel", "Indels_event_RefPos"), ("stop", "Stops_event_RefPos")):
                pos = r.get(pc, "NA")
                if pos in ("NA", ""):
                    continue
                evs = [e for e in events.get(g, []) if e[0] == kind and e[1] == pos]
                for _, _, nodes in evs:
                    if inside(g, kind, pos, nodes | inferred.get((kind, pos), set()), orf):
                        out.append(f"7 {F} {g}: chosen {kind} at {pos} present inside the ORF clade of {orf}")
            # ---- 7f, independent extant support
            E = set(r["Enablers_Nodes"].split("|")) - {"NA"}
            sup = {n: False for n in E}
            stand = collections.defaultdict(set)
            outer = OPT.get("option_b_outer_side_branch")
            a = None
            if outer:
                a = read_aln(aln_file(F, g))
                fc = [i for i, c in enumerate(a[F]) if c != "-"]
            for kind, pos, nodes in events.get(g, []):
                nodes = nodes | inferred.get((kind, pos), set())
                if inside(g, kind, pos, nodes, orf):
                    continue
                for n in E & nodes:
                    if n not in lineage:
                        continue
                    car = carriers(g, kind, pos, lengths_at(g, kind, pos, n, nodes, inferred.get((kind, pos), set())))
                    if living_inside(g, kind, pos, car, orf):
                        continue
                    if car & side(n) & living:
                        sup[n] = True
                    elif outer:
                        c0 = fc[min(abs(int(pos)) - 1, len(fc) - 1)]
                        win = range(max(0, c0 - 10), c0 + 11)
                        if any(sp in a and any(j < len(a[sp]) and a[sp][j] not in "-N" for j in win) for sp in side(n) & living):
                            continue
                        for x in lineage[:lineage.index(n)]:
                            if OPT.get("option_b_outer_skip_root_branches") and x in set(cfg["excluded_enabler_nodes"]):
                                continue
                            if x in cl and car & side(x) & living:
                                stand[n].add(x)
            if outer and E and not all(sup.values()):
                opts = [[n] if sup[n] else sorted(stand[n]) for n in sorted(E)]
                ok = False
                def assign(i, used):
                    if i == len(opts):
                        return True
                    return any(x not in used and assign(i + 1, used | {x}) for x in opts[i])
                if all(opts) and assign(0, frozenset()):
                    sup = {n: True for n in E}
                    tot["7f_outer_rescued"] += 1
            mine = "DNG" if E and all(sup.values()) else "PDNG"
            if mine != optb[g]["Gene_type"]:
                out.append(f"7f {F} {g}: pipeline {optb[g]['Gene_type']}, audit {mine} (support {sup})")
                tot["7f_mismatch"] += 1
            tot["7f_" + mine] += 1
        # ---- 7g
        for g, r in optb.items():
            if r["Gene_type"] != "DNG":
                if fin[g]["Gene_type"] != r["Gene_type"]:
                    out.append(f"7g {F} {g}: non-DNG changed type")
                continue
            i = lineage.index(r["ORF_Node"])
            want = {lineage[i - 1], lineage[i - 2]} if i >= 2 else None
            mine = "DNG" if want and set(r["Enablers_Nodes"].split("|")) == want else "PDNG"
            if mine == "DNG" and OPT.get("older_orf_makes_pdng"):
                if set(lineage[:i]) & orf_nodes.get(g, set()):
                    mine = "PDNG"
                    tot["7h_PDNG"] += 1
            if mine == "DNG" and OPT.get("orf_clade_parsimony_pdng"):
                A = read_aln(aln_file(F, g))
                fcol = [j for j, ch in enumerate(A[F]) if ch != "-"]
                orf = r["ORF_Node"]
                for kind, pc, nc in (("indel", "Indels_event_RefPos", "Indels_Node"), ("stop", "Stops_event_RefPos", "Stops_Node")):
                    pos = r.get(pc, "NA")
                    if pos in ("NA", ""):
                        continue
                    car = det.get((g, kind, pos), {})
                    older = [x for x in lineage if x in (r.get(nc) or "").split("|") and x in car and lineage.index(x) < lineage.index(orf)]
                    L = set(car[older[-1]]) if older else set()
                    if int(pos) < 0:     # insertion event after focal position -pos: its two flanking bases
                        site = [fcol[j] for j in (-int(pos) - 1, -int(pos)) if 0 <= j < len(fcol)]
                    else:
                        span = 3 if kind == "stop" else max(int(x) for x in L)
                        site = fcol[int(pos) - 1:int(pos) - 1 + span]
                    tips = {}
                    for sp in living:
                        if sp == F:
                            tips[sp] = {0}
                        elif car.get(sp, set()) & L:
                            tips[sp] = {1}
                        elif sp in A and site and all(A[sp][j] not in "-N" for j in site):
                            tips[sp] = {0}
                        else:
                            tips[sp] = {0, 1}
                    c0, c1 = reroot_cost(ADJ, orf, tips) if orf in ADJ else (0, 1)
                    if not c0 < c1:
                        mine = "PDNG"
                        tot["7i_PDNG"] += 1
                        break
            if mine != fin[g]["Gene_type"]:
                out.append(f"7g {F} {g}: pipeline {fin[g]['Gene_type']}, audit {mine}")
            tot["7g_" + mine] += 1
        out.append(f"# {F}: done")
    return tot


def main():
    out, T = [], collections.Counter()
    for c in CLADES:
        T.update(audit_clade(c, out))
    # 2026-12-01 (code review): every focal species of each clade's species.tsv must have been audited; a run with no tables used
    # to print CLEAN
    for c in CLADES:
        sp_tsv = ARGS.species_tsv
        if not os.path.exists(sp_tsv):
            out.append(f"NOT_AUDITED {c}: missing {sp_tsv}")
            continue
        expected = {r["focal_species"] for r in csv.DictReader(open(sp_tsv), delimiter="\t")
                    if not ARGS.only.split() or r["query_prefix"] in ARGS.only.split()}
        done = {l.split()[1].rstrip(":") for l in out if l.startswith("# ") and l.endswith(": done")}
        for F in sorted(expected - done):
            out.append(f"NOT_AUDITED {c} {F}: in species.tsv, not audited")
        out.append(f"# {c}: {len(expected & done)} of {len(expected)} species audited")
    errs = [l for l in out if not l.startswith("#")]
    for l in out:
        print(l)
    print(f"SUMMARY {dict(T)}")
    print(f"VERDICT {'CLEAN' if not errs else f'{len(errs)} FINDINGS'}")
    sys.exit(1 if errs else 0)


if __name__ == "__main__":
    main()
