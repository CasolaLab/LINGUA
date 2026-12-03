#!/usr/bin/env python3
"""
audit_stage4_calls.py - independent audit of one LINGUA stage 4 run, steps 4 to 7e and the final table (LINGUA v1.3.0 tool).

Recomputes, from the rule statements and the run's own inputs (tree config, method options, stage 3 alignments and detail tables), the
ORF table, synteny nodes, step 6 events, step 6b removals, the step 7 classification and the reconciliation 7 -> 7b -> 7b2 -> 7c -> 7e,
and compares every value with the pipeline's tables; it does not import the pipeline's code (lingua_config.py and friends). Option
B (7f), consecutive enablers (7g), 7h and 7i are audited by audit_stage4_rules.py. Ported from the audits that validated the
Brassicaceae catalog of 2026-12-02 (audit_stage4_full_brassicaceae_20261201.py) and the T2T mammal runs (audit_stage4_full_t2t.py);
the checks are unchanged, only the inputs became arguments:
  - per-species files from WORK/logs/stage4_inputs.tsv, rebased on WORK (the results folder keeps its name);
  - tree config, species table and method options of the run (options default WORK/logs/method_options_used.json);
  - step 7b removal list (--remove-list, as REMOVE_LIST of run_pipeline.sh; default none);
  - step 7c conserved nodes (--conserved-nodes, as CONSERVED_NODES; default the tree config's excluded_orf_nodes);
  - step 7e literature ETEs read from <prefix>_ete_removed.tsv when the option remove_literature_etes is on;
  - an ORF-node override list (--overrides TSV with species, geneID, new_ORF_Node), for runs that apply one after step 7.
Gene IDs with a '.p' suffix (Phytozome proteins) are matched without it, as the pipeline does. LSGs without a stage 3 alignment
are counted (NOALN) and skipped by the checks that need one.

Checks (see the comments in the code for each rule; each is audited only when its option is on):
  O  ORF table (orf_test tblastn); L / L' / L'' length-based ORF test (orf_test length, orf_frame_measure row | orf | contiguous,
     orf_ignore_compensated_indels); S0 / S synteny cells and node; E step 6 events; B5 / B5' start-codon events; F5a focal-frame
     stop table; C5 unaligned-end indel rows; step 6b reconciliation (compensated_nearby and end_margin recomputed); A step 7
     classification (with orf_clade_consistency, living-inferred carriers, A' / A''); R reconciliation of every candidate into
     exactly one bucket; FT the final table equals the audited step 7 table except Gene_type (and override ORF nodes).

Usage:
  python3 audit_stage4_calls.py WORK [--tree-config JSON] [--species-tsv TSV] [--options JSON] [--only "prefixes"] [--remove-list FILE]
                                     [--conserved-nodes "N1 N0"] [--overrides TSV] > audit_calls.txt
Progress and errors on stderr, the report on stdout; last line "VERDICT CLEAN" or "VERDICT FINDINGS"; exit 1 on findings.
"""
import collections
import csv
import glob
import hashlib
import json
import os
import re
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
_p.add_argument("--remove-list", default="", help="step 7b removal list (default: none)")
_p.add_argument("--conserved-nodes", default=None, help="step 7c conserved nodes (default: CONSERVED_NODES, else excluded_orf_nodes)")
_p.add_argument("--overrides", default=None, help="ORF-node override TSV: species, geneID, new_ORF_Node (default: none)")
ARGS = _p.parse_args()
RUN = os.path.abspath(ARGS.work)
OPTS = ARGS.options or os.path.join(RUN, "logs", "method_options_used.json")
for _x in (os.path.join(RUN, "logs", "stage4_inputs.tsv"), ARGS.tree_config, ARGS.species_tsv, OPTS):
    if not os.path.exists(_x):
        sys.exit(f"missing {_x}")
if ARGS.remove_list and not os.path.exists(ARGS.remove_list):
    sys.exit(f"missing {ARGS.remove_list}")
opt = json.load(open(OPTS))
# 2026-12-01: ORF test ignores frameshift pairs undone within the step 6b window (option orf_ignore_compensated_indels)
COMP_W = int(opt.get("compensated_indel_window", 0) or 0) if opt.get("orf_ignore_compensated_indels") else 0
COMP_SCOPE = opt.get("compensated_indel_scope", "insertions")
NOALN = collections.Counter()
INP = {}                      # focal species -> dict(npref, alnd, indt, stpt, anc), paths rebased on the work directory
for _l in open(os.path.join(RUN, "logs", "stage4_inputs.tsv")):
    _f = _l.rstrip("\n").split("\t")
    if len(_f) < 8 or _f[0] == "focal":
        continue
    _focal, _q, _o, _np, _alnd, _indt, _stpt, _anc = _f[:8]
    # the results folder keeps the name run_pipeline.sh gave it; only its location is rebased on the work directory
    INP[_focal] = {"npref": _np, "qpref": _q,
                   "alnd": os.path.join(RUN, os.path.basename(os.path.dirname(_alnd.rstrip("/"))), os.path.basename(_alnd.rstrip("/"))) if _alnd != "NA" else None,
                   "indt": os.path.join(RUN, "indels_dir", os.path.basename(_indt)) if _indt != "NA" else None,
                   "stpt": os.path.join(RUN, "stops_dir", os.path.basename(_stpt)) if _stpt != "NA" else None,
                   "anc": os.path.join(RUN, "cdngs_tblastn_results", os.path.basename(_anc)) if _anc != "NA" else None}
PRE2F = {v["npref"]: k for k, v in INP.items()}
NOGAPS = {r["focal_species"]: r["nogaps_dir"] for r in csv.DictReader(open(ARGS.species_tsv), delimiter="\t")}


def aln_path(F, g):
    """alignment of gene g of focal F, or None (LSG without a stage 3 alignment); '.p' IDs matched without the suffix"""
    p = glob.glob(f"{INP[F]['alnd']}/{F}_{g}_*.aln")
    if not p and g.endswith(".p"):
        p = glob.glob(f"{INP[F]['alnd']}/{F}_{g[:-2]}_*.aln")
    if len(p) > 1:
        raise ValueError(f"{len(p)} alignments for {F} {g}")
    return p[0] if p else None
fails = collections.Counter()
lines = []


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
    with open(p) as f:
        return _strip_p(list(csv.DictReader(f, delimiter="\t")))


def one(pat):
    g = sorted(glob.glob(pat))
    if len(g) != 1:
        sys.exit(f"expected 1 file for {pat}, found {len(g)}")
    return g[0]


def bad(check, F, gid, a, b):
    fails[check] += 1
    if fails[check] <= 30:
        lines.append(f"FAIL {check} {F} {gid}: pipeline {a} | audit {b}")


STOPS = {"TAA", "TAG", "TGA"}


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


def focal_is_orf(row):
    """7b2 (focal_cds_orf_required): the focal row without gaps has a length divisible by 3 and no stop in frame before the last codon."""
    s = row.replace("-", "")
    codons = [s[i:i + 3] for i in range(0, len(s) - len(s) % 3, 3)]
    return len(s) % 3 == 0 and not any(c in STOPS for c in codons[:-1])


def aln_of(W, F, g):
    p = aln_path(F, g)
    return read_aln(p) if p else None


def best_orf(row, starts, count_stop):
    pos = [i for i, c in enumerate(row) if c != "-"]
    seq = "".join(row[i] for i in pos)
    best = (0, None, None)
    for fr in range(3):
        cod = [seq[i:i + 3] for i in range(fr, len(seq) - 2, 3)]
        nxt, L = None, len(cod)
        stop_at = [None] * L      # index of the first stop codon at or after each codon
        for i in range(L - 1, -1, -1):
            if cod[i] in STOPS:
                nxt = i
            stop_at[i] = nxt
        for i, c in enumerate(cod):
            if c in starts:
                e = stop_at[i]
                end = (e + 1 if count_stop else e) if e is not None else L
                nt = (end - i) * 3
                if nt > best[0]:
                    best = (nt, pos[fr + 3 * i], pos[fr + 3 * end - 1])
    return best


def frame_stretch(ref, row):
    fcols = [i for i, c in enumerate(ref) if c != "-"]
    n = len(fcols)
    breaks = []
    ncod = (n - n % 3) // 3 - 1                  # terminal codon excluded
    for c in range(ncod):
        if "".join(row[fcols[3 * c + j]] for j in range(3)) in STOPS:
            breaks.append(3 * c + 1)
    # gap runs: focal base vs row gap, or row base vs focal gap; position = focal position at the run start
    fp = [0] * len(ref)
    k = 0
    for i, c in enumerate(ref):
        if c != "-":
            k += 1
        fp[i] = k
    i = 0
    while i < len(ref):
        for cond in ((lambda j: ref[j] != "-" and row[j] == "-"), (lambda j: ref[j] == "-" and row[j] != "-")):
            if cond(i):
                j = i
                while j < len(ref) and cond(j):
                    j += 1
                if (j - i) % 3:
                    breaks.append(fp[i] if ref[i] != "-" else fp[i])
                i = j - 1
                break
        i += 1
    best, prev = 0, 0
    for b in sorted(breaks):
        best = max(best, b - 1 - prev)
        prev = b
    return 100.0 * max(best, n - prev) / n


def orf_inframe_pass(ref, row, starts, count_stop, mlen, mcov, minf):
    """L' rule: some ORF passes length, coverage and in-frame (codons starting on focal codon boundaries)."""
    fcols = [i for i, c in enumerate(ref) if c != "-"]
    n = len(fcols)
    fstart = {c: (k % 3 == 0) for k, c in enumerate(fcols)}
    pos = [i for i, c in enumerate(row) if c != "-"]
    seq = "".join(row[i] for i in pos)
    for fr in range(3):
        cod = [seq[i:i + 3] for i in range(fr, len(seq) - 2, 3)]
        L = len(cod)
        inf = [1 if fstart.get(pos[fr + 3 * i], False) else 0 for i in range(L)]
        pref = [0]
        for x in inf:
            pref.append(pref[-1] + x)
        nxt, stop_at = None, [None] * L
        for i in range(L - 1, -1, -1):
            if cod[i] in STOPS:
                nxt = i
            stop_at[i] = nxt
        for i, c in enumerate(cod):
            if c not in starts:
                continue
            e = stop_at[i]
            end = (e + 1 if count_stop else e) if e is not None else L
            if end <= i:
                continue
            nt = (end - i) * 3
            c0, c1 = pos[fr + 3 * i], pos[fr + 3 * end - 1]
            cov = 100.0 * sum(1 for c_ in fcols if c0 <= c_ <= c1) / n
            fr_pct = 100.0 * 3 * (pref[end] - pref[i]) / n
            if 100.0 * nt / n >= mlen and cov >= mcov and fr_pct >= minf:
                return True
    return False


def insertion_breaks(ref, row, fs_out=None, kind_out=None):
    """Row bases in focal-gap columns (stage 3 REINSERT=1). Walks the row's own bases with a codon phase: a focal base at 1-based
    position q has phase (q - 1) % 3, an inserted base the phase after the previous row base. An insertion run whose length is
    not a multiple of 3 breaks the frame; an in-frame one breaks it when a codon of the row (three consecutive row bases from
    phase 0) that contains an inserted base is a stop. Returns ({0-based index of the scan stop}, {0-based starts of focal codons
    that an insertion splits, not read as codons}). Written independently of orf_length_node.frame_breaks."""
    stop_at, skip = set(), set()
    seq = []                                   # (base, phase, focal 1-based position or None, insertion id)
    q, ph, run_id, i = 0, 0, 0, 0
    off = 0                                    # 2026-12-01: running length change mod 3 (row out of the focal frame when != 0)
    runs = {}
    while i < len(ref):
        if ref[i] != "-":
            q += 1
            if row[i] != "-":
                seq.append((row[i], (q - 1) % 3, q, None))
                ph = (q - 1) % 3
            else:
                off = (off - 1) % 3
            i += 1
            continue
        j = i
        while j < len(ref) and ref[j] == "-":
            j += 1
        ins = [row[x] for x in range(i, j) if row[x] != "-"]
        if ins:
            run_id += 1
            runs[run_id] = (q, len(ins))
            L = len(ins)
            closing = off != 0 and (off + L) % 3 == 0
            for jj, b in enumerate(ins):
                # a run that brings the row back into the focal frame: its bases take their codon positions from the next focal
                # base (focal frame), not from the previous row base, which lies in the shifted stretch
                # 2026-12-01: a run that starts with the row in frame takes them from focal position q (the previous row base may
                # lie in a stretch that a deletion has just closed)
                # 2026-12-01 (later, fuzz after refinement b): an in-frame run between two focal codons is read in the focal frame
                # from q whatever the running offset, as the pipeline reads such a group (an ORF starting after an unclosed upstream
                # frameshift is in the focal frame there)
                ph = ((q + jj - L) % 3 if closing else
                      ((q + jj) % 3 if off == 0 or (L % 3 == 0 and q % 3 == 0) else (ph + 1) % 3))
                seq.append((b, ph, None, run_id))
            off = (off + L) % 3
        i = j
    gapped = {q for q, ch in enumerate((row[i] for i in range(len(ref)) if ref[i] != "-"), 1) if ch == "-"}
    for rid, (pq, L) in runs.items():
        if L % 3:
            if fs_out is None:
                stop_at.add(pq)                # scan index pq = 1-based position pq + 1: the stretch ends at pq
            else:
                fs_out[pq] = L                 # 2026-12-01: frameshifting insertion after focal position pq, left to the caller
        if pq % 3:
            skip.add(3 * ((pq - 1) // 3))      # the row has no such codon (any insertion inside a focal codon)
    for x in range(len(seq) - 2):
        b0, b1, b2 = seq[x], seq[x + 1], seq[x + 2]
        if b0[1] != 0 or (b1[1], b2[1]) != (1, 2):
            continue
        rids = {b[3] for b in (b0, b1, b2) if b[3] is not None}
        if rids and b0[0] + b1[0] + b2[0] in STOPS:
            for rid in rids:
                pq, L = runs[rid]
                cs = 3 * ((pq - 1) // 3) + 1
                # read only when the focal codon holding the insertion has row bases at all three positions (same rule as the
                # pipeline: codons formed across a nearby row gap are not read)
                # (2026-11-30) and, inside a focal codon, every insertion run in that codon a multiple of 3 (a codon holding a
                # frameshifting run is not read; the frameshift breaks the frame itself)
                same = [L2 for (pq2, L2) in runs.values() if pq2 % 3 and 3 * ((pq2 - 1) // 3) + 1 == cs]
                if L % 3 == 0 and not (pq % 3 and (gapped & {cs, cs + 1, cs + 2} or any(L2 % 3 for L2 in same))):
                    # 2026-11-30 (code review): inside a focal codon the whole codon is broken (stretch ends before its first
                    # base, as for a plain stop); between codons the stretch ends at pq
                    stop_at.add(pq if pq % 3 == 0 else cs - 1)
                    if kind_out is not None:   # 2026-12-01: between two focal codons (insertion after pq) or inside codon cs
                        kind_out.setdefault(pq if pq % 3 == 0 else cs - 1, set()).add("between" if pq % 3 == 0 else "inside")
    return stop_at, skip


def row_codon(ref, row, fcols, k):
    """2026-11-30: the row's codon at focal codon k (0-based first focal index): the three focal bases, or, with row bases in
    focal-gap columns inside the codon, the first three of the row's own bases there if every block of them is a multiple of 3 and
    the three focal bases are present; None otherwise. Independent of orf_length_node.codon_read (regex blocks, as check B5)."""
    import re  # local: audit_stage5_t2t.py execs this function's source in its own namespace, which has no `re`
    seg_r, seg_q = ref[fcols[k]:fcols[k + 2] + 1], row[fcols[k]:fcols[k + 2] + 1]
    blocks = [b for b in (sum(1 for i in range(m.start(), m.end()) if seg_q[i] != "-") for m in re.finditer("-+", seg_r)) if b]
    foc = "".join(row[fcols[k + x]] for x in range(3))
    if not blocks:
        return foc
    if any(b % 3 for b in blocks) or "-" in foc:
        return None
    return seg_q.replace("-", "")[:3]


def slid_start(ref, row, fcols, k, starts):
    """2026-12-01 (his decision): True when focal codon k is not read as a start by row_codon, the row has its three focal bases
    there and bases in focal-gap columns between them, and the row's bases over the codon, read from the right, end in a start codon
    (the insertion can be placed before the codon instead). Independent of orf_length_node.start_read."""
    seg_r, seg_q = ref[fcols[k]:fcols[k + 2] + 1], row[fcols[k]:fcols[k + 2] + 1]
    if "-" in "".join(row[fcols[k + x]] for x in range(3)):
        return False
    if not any(a == "-" and b != "-" for a, b in zip(seg_r, seg_q)):
        return False
    own = [b for b in seg_q if b != "-"]
    return "".join(own[-3:]) in starts


def audit_stretches(ref, row, comp_w, comp_scope="all"):
    """2026-12-01: the row's indels [(position, signed length)] (deletion = first focal position, insertion after q = q + 0.5),
    the focal positions after which the row has inserted bases, and, for comp_w > 0, the indel positions and focal spans of locally
    compensated stretches (the frame before a frameshift restored within comp_w, no stop in the row's own codons; contiguous_scan)."""
    fcols = [i for i, c in enumerate(ref) if c != "-"]
    n = len(fcols)
    r = [row[c] for c in fcols]
    ins_after, q0 = set(), 0             # scan index q = 1-based position q + 1 follows an insertion of this row (2026-11-29)
    ins_len, coord = {}, []              # coord: (focal coordinate, base) of every row base; inserted after q -> q + 0.5
    for i, c in enumerate(ref):
        if c != "-":
            q0 += 1
            if row[i] != "-":
                coord.append((q0, row[i]))
        elif row[i] != "-":
            ins_after.add(q0)
            ins_len[q0] = ins_len.get(q0, 0) + 1
            coord.append((q0 + 0.5, row[i]))
    indels = [(q + 0.5, L) for q, L in ins_len.items()]
    p = 0
    while p < n:
        if r[p] == "-":
            q = p + 1
            while q < n and r[q] == "-" and q not in ins_after:
                q += 1
            indels.append((p + 1, -(q - p)))
            p = q
        else:
            p += 1
    indels.sort()
    skip_fs, skip_span = set(), []       # indel positions and focal spans (1-based, inclusive) of accepted stretches
    if comp_w:
        # 2026-12-01 (local rule): from each frameshifting indel not yet used, the shortest run of following indels within comp_w
        # whose total length change, with it, is a multiple of 3 (prefix sums mod 3); accepted when the row's own bases over the
        # touched focal codons read no stop
        pre = [0]
        for _, L in indels:
            pre.append(pre[-1] + L)
        x = 0
        while x < len(indels):
            o, L0 = indels[x]
            hit = None
            if L0 % 3:
                y = x + 1
                while y < len(indels) and indels[y][0] - o <= comp_w:
                    if (pre[y + 1] - pre[x]) % 3 == 0:
                        hit = y
                        break
                    y += 1
            if hit is None:
                x += 1
                continue
            c, L = indels[hit]
            lo = 3 * (((int(o) if o == int(o) else max(1, int(o))) - 1) // 3) + 1
            # own bases from focal codon lo (inserted ones after lo - 1 included) up to the last shifted base: before a closing deletion,
            # through a closing insertion; read as codons, plus the one codon that may straddle the end
            own = [(q, b) for q, b in coord if q > lo - 1]
            nshift = sum(1 for q, _ in own if (q < c if L < 0 else q <= c))
            ncod = (nshift + 2) // 3
            term1 = n - 3 - (n % 3) + 1
            # 2026-12-01 (refinement b): the codons read before the first one with a base at or after the opener o (an inserted base
            # of o counts) are not checked and are left out of the span
            pre_ = 0
            while pre_ < ncod and len(own[3 * pre_:3 * pre_ + 3]) == 3 and max(q for q, _ in own[3 * pre_:3 * pre_ + 3]) < o:
                pre_ += 1
            stop_in = any(len(own[3 * t:3 * t + 3]) == 3 and max(q for q, _ in own[3 * t:3 * t + 3]) < term1
                          and "".join(b for _, b in own[3 * t:3 * t + 3]) in STOPS for t in range(pre_, ncod))
            lastq = int(own[nshift - 1][0]) if nshift else lo
            hi = min(n, 3 * ((max(lastq, lo) - 1) // 3) + 3)
            lo += 3 * pre_
            if not stop_in:
                group = indels[x:hit + 1]
                if comp_scope == "all" or all(y_ > 0 for _, y_ in group if y_ % 3):
                    skip_fs |= {q for q, _ in group}
                    skip_span.append((lo, hi))
                x = hit + 1
            else:
                x += 1
    return indels, ins_after, skip_fs, skip_span


def contiguous_scan(ref, row, starts, mspan, mbases, comp_w=0, comp_scope="all"):
    """L'' rule, by a forward scan per start (independent of the pipeline's break list). comp_w > 0 (option
    orf_ignore_compensated_indels, 2026-12-01): a stretch of the row from a frameshifting indel to the nearest following indel within
    comp_w that brings the total length change to a multiple of 3 (the frame the row had before it, judged locally), whose own codons
    (row bases over the focal codons it touches, read from the first codon's first base) hold no stop, is skipped: its frameshifts
    and the focal-frame stops in those codons are no breaks (comp_scope "insertions": only stretches whose frameshifts are insertions).
    Positions: deletion = its first focal position, insertion after q = q + 0.5."""
    fcols = [i for i, c in enumerate(ref) if c != "-"]
    n = len(fcols)
    r = [row[c] for c in fcols]
    last_codon = n - 3 - (n % 3)          # first position of the focal terminal codon region (excluded from stops)
    fs_ins, kinds = {}, {}
    stop_at0, skip0 = insertion_breaks(ref, row, fs_ins, kinds)
    indels, ins_after, skip_fs, skip_span = audit_stretches(ref, row, comp_w, comp_scope)
    inside = lambda q: any(a <= q <= b for a, b in skip_span)  # noqa: E731

    def ins_stop_inside(x):
        # inside a focal codon x + 1 .. x + 3: that codon in a skipped stretch; between codons (inserted after focal x): the inserted
        # bases inside a skipped stretch (lo - 1 <= x <= hi). A focal stop is read separately by the scan.
        k = kinds.get(x, set())
        return all((kk == "inside" and inside(x + 1)) or (kk == "between" and any(a - 1 <= x <= b for a, b in skip_span))
                   for kk in k) if k else inside(x + 1)

    stop_at0 = {x for x in stop_at0 if not ins_stop_inside(x)}   # inserted stops inside a skipped stretch
    stop_at0 = {x for x in stop_at0 if x < last_codon}         # 2026-12-01: none in the focal terminal codon region
    for q, L in fs_ins.items():
        if q + 0.5 not in skip_fs:
            stop_at0.add(q)
    for k in range(0, n - 2, 3):
        slid = False
        if row_codon(ref, row, fcols, k) not in starts:       # 2026-11-30: a start codon split by an insertion is read as step 5b
            if not slid_start(ref, row, fcols, k, starts):
                continue
            slid = True                  # 2026-12-01: its insertions lie before the start, so they end nothing here
        p, end, bases = k, n, 0          # 0-based scan position
        while p < n:
            if p in stop_at0 and p > (k + 2 if slid else k):
                end = p                  # an insertion after focal position p (1-based) breaks the frame or holds a stop
                break
            if r[p] == "-":
                q = p + 1                # a deletion is counted in focal positions and ends where this row has an insertion
                while q < n and r[q] == "-" and q not in ins_after:
                    q += 1
                if (q - p) % 3 and (p + 1) not in skip_fs:
                    end = p              # break at the run start: stretch = k .. p-1
                    break
                p = q
                continue
            if (p % 3 == 0 and p not in skip0 and p < last_codon and p + 2 < n and r[p] + r[p + 1] + r[p + 2] in STOPS
                    and not inside(p + 1)):
                end = p
                break
            bases += r[p] != "N"
            p += 1
        span = 100.0 * (end - k) / n
        if span >= mspan and 100.0 * bases / n >= mbases:
            return True
    return False


def best_atg_inframe(ref, row, count_stop):
    """highest in-frame % of any ATG-started ORF of the row (B5')."""
    fcols = [i for i, c in enumerate(ref) if c != "-"]
    n = len(fcols)
    fstart = {c: (k % 3 == 0) for k, c in enumerate(fcols)}
    pos = [i for i, c in enumerate(row) if c != "-"]
    seq = "".join(row[i] for i in pos)
    best = 0.0
    for fr in range(3):
        cod = [seq[i:i + 3] for i in range(fr, len(seq) - 2, 3)]
        L = len(cod)
        for i, c in enumerate(cod):
            if c != "ATG":
                continue
            j = i
            while j < L and cod[j] not in STOPS:
                j += 1
            end = j + 1 if (count_stop and j < L) else j
            k = sum(1 for x in range(i, end) if fstart.get(pos[fr + 3 * x], False))
            best = max(best, 100.0 * 3 * k / n)
    return best


def audit_focal_frame_stops(W, F, anc):
    p = INP[F]["stpt"]
    base = p + ".pre_start" if opt.get("start_codon_events") else p
    tab = tsv(base)
    theirs = collections.Counter((r["file_name"], r["Species"], r["StopCodonStart_RefPos"], r["StopCodon"]) for r in tab)
    reflen_bad = 0
    mine = collections.Counter()
    for g in anc:
        pth = [aln_path(F, g)] if aln_path(F, g) else []
        if len(pth) != 1:
            continue
        fn = os.path.basename(pth[0])[:-4]
        a = read_aln(pth[0])
        fcols = [i for i, c in enumerate(a[F]) if c != "-"]
        for t, row in a.items():
            if t == F:
                continue
            for k in range(0, len(fcols) - 2, 3):
                # 2026-11-29: inserted bases inside the codon = row bases in the two blocks of focal-gap columns between its
                # focal columns; with any, the codon is read over all its columns only if both blocks are multiples of 3 and
                # the three focal bases are present (first stop among the row's own codons there)
                blk = [sum(row[c] != "-" for c in range(fcols[k + x] + 1, fcols[k + x + 1])) for x in (0, 1)]
                foc = row[fcols[k]] + row[fcols[k + 1]] + row[fcols[k + 2]]
                if not any(blk):
                    if foc in STOPS:
                        mine[(fn, t, str(k + 1), foc)] += 1
                    continue
                if blk[0] % 3 or blk[1] % 3 or "-" in foc:
                    continue
                own = "".join(ch for ch in row[fcols[k]:fcols[k + 2] + 1] if ch != "-")
                cods = [own[x:x + 3] for x in range(0, len(own) - 2, 3)]
                hit = [c for c in cods if c in STOPS]
                if hit:
                    mine[(fn, t, str(k + 1), hit[0])] += 1
            # 2026-11-30 (code review): stop codon inside an in-frame insertion between focal codons k and k + 3, reported at
            # position k + 4 unless a stop is already reported there for this row; not after the last focal codon
            have = {key[2] for key in mine if key[0] == fn and key[1] == t}
            for k in range(0, len(fcols) - 3, 3):
                ins = "".join(ch for ch in row[fcols[k + 2] + 1:fcols[k + 3]] if ch != "-")
                if not ins or len(ins) % 3 or str(k + 4) in have:
                    continue
                if str(k + 4) in {key[2] for key in mine if key[0] == fn and key[1] == t}:
                    continue
                hit = [ins[x:x + 3] for x in range(0, len(ins) - 2, 3) if ins[x:x + 3] in STOPS]
                if hit:
                    mine[(fn, t, str(k + 4), hit[0])] += 1
        L = str(len(fcols))
        reflen_bad += sum(1 for r in tab if r["file_name"] == fn and r["reference_length"] != L)
    for k in mine - theirs:
        bad("F5a", F, k[0], "absent", k[1:])
    for k in theirs - mine:
        bad("F5a", F, k[0], k[1:], "absent")
    if reflen_bad:
        bad("F5a_reference_length", F, "-", reflen_bad, "rows with reference_length != focal CDS length")
    lines.append(f"# {F} F5a: {sum(theirs.values())} stop rows before step 5b, recomputed {sum(mine.values())}")


def audit_unaligned_end_rows(W, F):
    p = INP[F]["indt"]
    orig, cur = tsv(p + ".pre_unaligned"), tsv(p)
    mask_rem = bool(opt.get("indel_mask_remainder_from_alignment"))
    alns = {}
    mine = []
    for r in orig:
        fn = r["file_name"]
        if fn not in alns:
            pth = glob.glob(f"{INP[F]['alnd']}/{fn}.aln")
            alns[fn] = read_aln(pth[0]) if len(pth) == 1 else None
        a = alns[fn]
        keep = True
        sp = r["Species"].split(".")[0]
        if a is not None and sp in a:
            fcols = [i for i, c in enumerate(a[F]) if c != "-"]
            gap = [a[sp][c] == "-" for c in fcols]
            s, e = int(r["IndelStart_RefPos"]), int(r["IndelEnd_RefPos"])
            if s > 0 and all(gap[s - 1:e]):     # insertion events (negative positions) are never unaligned ends
                lo, hi = s, e
                while lo > 1 and gap[lo - 2]:
                    lo -= 1
                while hi < len(gap) and gap[hi]:
                    hi += 1
                if lo == 1 or hi == len(gap):
                    keep = False
                elif mask_rem and (lo, hi) != (s, e):
                    keep = False
        if keep:
            mine.append(r)
    A = collections.Counter(tuple(r.values()) for r in mine)
    B = collections.Counter(tuple(r.values()) for r in cur)
    for k in A - B:
        bad("C5", F, k[1], "removed", k[5:9])
    for k in B - A:
        bad("C5", F, k[1], k[5:9], "removed")
    lines.append(f"# {F} C5: {len(orig)} rows before step 5c, {len(cur)} after; recomputed {len(mine)}")


def audit_length_cells(W, pre, F, anc, cfg):
    mlen, mcov, minf = float(opt.get("orf_min_len", 80)), float(opt.get("orf_min_cov", 80)), float(opt.get("orf_min_in_frame", 0) or 0)
    nodes = cfg["node_order_young_to_old"]
    ncell = 0
    for g, r in anc.items():
        a = aln_of(W, F, g)
        if a is None:
            NOALN[(F, "L")] += 1
            continue
        ref = a[F]
        fcols = [i for i, c in enumerate(ref) if c != "-"]
        n = len(fcols)
        starts = {"ATG", "".join(ref[c] for c in fcols[:3])}
        for nd in nodes:
            row = a.get(nd)
            mine = 0
            if row is not None:
                if opt.get("orf_frame_measure") == "contiguous":
                    mine = int(contiguous_scan(ref, row, starts, minf, mlen, COMP_W, COMP_SCOPE))
                elif opt.get("orf_frame_measure", "orf") == "orf":
                    mine = int(orf_inframe_pass(ref, row, starts, bool(opt.get("orf_count_stop")), mlen, mcov, minf))
                else:
                    nt, c0, c1 = best_orf(row, starts, bool(opt.get("orf_count_stop")))
                    cov = 100.0 * sum(1 for c in fcols if c0 is not None and c0 <= c <= c1) / n
                    inf = frame_stretch(ref, row)
                    mine = int(100.0 * nt / n >= mlen and cov >= mcov and inf >= minf)
            ncell += 1
            if int(r[nd]) != mine:
                bad("L_cell", F, g, f"{nd}={r[nd]}", mine)
    lines.append(f"# {F} L: {ncell} ancestor cells recomputed from the alignments")


def audit_start_rows(W, pre, F, anc):
    cur = tsv(INP[F]["stpt"])
    base_p = INP[F]["stpt"] + ".pre_start"
    base = tsv(base_p)
    if cur[:len(base)] != base:
        bad("B5_prefix", F, "-", "table does not start with the original rows", "")
    added = collections.Counter((r["gff_transcriptID"], r["Species"], r["StopCodonStart_RefPos"]) for r in cur[len(base):])
    had = {(r["gff_transcriptID"], r["Species"]) for r in base if r["StopCodonStart_RefPos"] == "1"}
    mine = collections.Counter()
    for g in anc:
        a = aln_of(W, F, g)
        if a is None:
            continue
        ref = a[F]
        fcols = [i for i, c in enumerate(ref) if c != "-"]
        if "".join(ref[c] for c in fcols[:3]) != "ATG":
            continue
        for t, row in a.items():
            if t == F:
                continue
            seg_r, seg_q = ref[fcols[0]:fcols[2] + 1], row[fcols[0]:fcols[2] + 1]
            blocks = [sum(1 for i in range(m.start(), m.end()) if seg_q[i] != "-") for m in re.finditer("-+", seg_r)]
            blocks = [b for b in blocks if b]
            if not blocks:
                cod = "".join(row[c] for c in fcols[:3])
            elif slid_start(ref, row, fcols, 0, {"ATG"}):
                continue                 # 2026-12-01: the insertion slides to before an intact ATG
            elif any(b % 3 for b in blocks) or "-" in "".join(row[c] for c in fcols[:3]):
                continue
            else:
                cod = seg_q.replace("-", "")[:3]
            if cod != "ATG" and not set(cod) & set("-N") and (g, t) not in had:
                xm = float(opt.get("start_codon_extension_max", 0) or 0)
                if xm and opt.get("orf_frame_measure") == "contiguous":
                    if contiguous_scan(ref, row, {"ATG"}, xm, float(opt.get("orf_min_len", 80)), COMP_W, COMP_SCOPE):
                        continue
                elif xm and best_atg_inframe(ref, row, bool(opt.get("orf_count_stop"))) >= xm:
                    continue
                mine[(g, t, "1")] += 1
    for k in mine - added:
        bad("B5", F, k[0], "absent", k[1])
    for k in added - mine:
        bad("B5", F, k[0], k[1], "absent")
    lines.append(f"# {F} B5: {sum(added.values())} start-codon rows in the table, recomputed {sum(mine.values())}")


def audit_species(clade, cfg, pre, F):
    W = RUN
    cl = {n: set(v) for n, v in cfg["node_clades"].items()}
    living = set(cfg["species"])
    lineage_old = sorted([n for n in cl if F in cl[n]], key=lambda n: -len(cl[n]))      # old -> young
    spec = f"{F}-specific"
    young = [spec] + lineage_old[::-1]                                                   # young -> old
    age = {n: i for i, n in enumerate(young)}
    excl_en = set(cfg["excluded_enabler_nodes"])
    cond = cfg.get("conditional_enabler_nodes", {})
    excl_orf = set(cfg["excluded_orf_nodes"])
    to_n = {v: k for k, v in cfg["node_original_names"].items()}
    # step 7c CONSERVED_NODES default = the tree config's excluded ORF nodes (run_pipeline.sh)
    conserved = set((ARGS.conserved_nodes if ARGS.conserved_nodes is not None
                     else os.environ.get("CONSERVED_NODES", " ".join(cfg["excluded_orf_nodes"]))).split())
    anc_path = INP[F]["anc"]
    anc = {r["geneID"]: r for r in tsv(anc_path)}

    def orf_node_of(cells):
        if opt.get("orf_node_contiguous"):
            node = spec
            for n in lineage_old[::-1]:
                if cells.get(n) != 1:
                    break
                node = n
            return node
        for n in lineage_old:
            if cells.get(n) == 1:
                return n
        return spec

    # ---- O
    if opt.get("orf_test", "tblastn") == "tblastn":
        hits = tsv(re.sub(r"_AncSeq\.tsv$", ".tsv", anc_path))
        cells = collections.defaultdict(dict)
        for h in hits:
            sp = h["sseqid"].split(".")[0]
            if not re.fullmatch(r"N\d+", sp):
                continue
            s = h["sseq"].replace("*", "X").replace("-", "")
            m = s.find("M")
            L = 0 if m < 0 else ((s.find("X", m) if s.find("X", m) >= 0 else len(s)) - m)
            q = int(float(h["qlen"]))
            frac = L / (q - 1) * 100 if q > 1 else 0
            if float(h["pident"]) >= 40 and frac >= 80 and L > 0:
                cells[h["geneID"]][sp] = 1
        for g, r in anc.items():
            for n in cfg["node_order_young_to_old"]:
                if int(r[n]) != cells[g].get(n, 0):
                    bad("O_cell", F, g, f"{n}={r[n]}", cells[g].get(n, 0))
            if r["Node_AncSeq_ORF"] != orf_node_of(cells[g]):
                bad("O_node", F, g, r["Node_AncSeq_ORF"], orf_node_of(cells[g]))
    if opt.get("orf_test") == "length":
        audit_length_cells(W, pre, F, anc, cfg)
    if opt.get("stops_focal_frame_table"):
        audit_focal_frame_stops(W, F, anc)
    if opt.get("start_codon_events"):
        audit_start_rows(W, pre, F, anc)
    if opt.get("indel_unaligned_end_from_alignment") or opt.get("indel_mask_remainder_from_alignment"):
        audit_unaligned_end_rows(W, F)
    anc_cells = {g: {n: int(r[n]) for n in cfg["node_order_young_to_old"]} for g, r in anc.items()}
    orf0 = {g: orf_node_of(c) for g, c in anc_cells.items()}
    for g in anc:
        if anc[g]["Node_AncSeq_ORF"] != orf0[g]:
            bad("O_node_table", F, g, anc[g]["Node_AncSeq_ORF"], orf0[g])

    # ---- S
    syn_rows = tsv(one(f"{W}/synteny_40perc/{NOGAPS[F]}-synteny-40_AncSeq.tsv"))   # named by species.tsv nogaps_dir
    if opt.get("synteny_focal_columns"):
        ns0 = 0
        for r in syn_rows:
            g = r["geneID"]
            try:
                a = aln_of(W, F, g)
            except ValueError as ex:
                # 2026-12-01: a synteny row whose geneID matches several alignments (gene IDs truncated at '_' by the synteny
                # step, e.g. S. parvula SpUn0001 for SpUn0001_0080.1, SpUn0001_0090.1, ...) is a pipeline finding
                bad("S0_synteny_geneID_ambiguous", F, g, str(ex), "one alignment per gene")
                continue
            if a is None:
                NOALN[(F, "S0")] += 1
                continue
            fc = [i for i, ch in enumerate(a[F]) if ch != "-"]
            for nd in cfg["node_order_young_to_old"]:
                if nd not in r:
                    continue
                mine = int(nd in a and sum(a[nd][i] != "-" for i in fc) * 100.0 >= 40.0 * len(fc))
                ns0 += 1
                if str(mine) != r[nd].strip():
                    bad("S0_cell", F, g, f"{nd}={r[nd]}", mine)
        lines.append(f"# {F} S0: {ns0} synteny cells recomputed from the alignments")
    scol = [c for c in syn_rows[0] if c.startswith("Node_Synteny")][0]
    have_syn = {r["geneID"] for r in syn_rows}
    for g in anc:
        if g not in have_syn:
            if aln_path(F, g) is None:
                NOALN[(F, "S")] += 1
            else:
                bad("S_missing_row", F, g, "no synteny row", "a synteny row for every aligned candidate")
    syn = {}
    for r in syn_rows:
        s = next((n for n in lineage_old if r.get(n, "0").strip() == "1"), spec)
        syn[r["geneID"]] = s
        if r[scol] != s:
            bad("S_node", F, r["geneID"], r[scol], s)

    # ---- detail tables
    det = collections.defaultdict(lambda: collections.defaultdict(set))   # (gene, kind, start) -> species -> lengths
    raw = {"indel": collections.defaultdict(lambda: collections.defaultdict(set)),
           "stop": collections.defaultdict(lambda: collections.defaultdict(set))}
    reflen = {}
    for r in tsv(INP[F]["indt"]):
        sp = r["Species"].split(".")[0]
        det[(r["gff_transcriptID"], "indel", r["IndelStart_RefPos"])][r["Species"]].add(r["IndelLength"])
        if re.fullmatch(r"N\d+", sp):
            key = (r["gff_transcriptID"], r["IndelStart_RefPos"]) + ((r["IndelLength"],) if opt.get("indel_events_by_length") else ())
            raw["indel"][key][sp].add(1)
    for r in tsv(INP[F]["stpt"]):
        sp = r["Species"].split(".")[0]
        det[(r["gff_transcriptID"], "stop", r["StopCodonStart_RefPos"])][r["Species"]].add("stop")
        reflen[r["gff_transcriptID"]] = int(r["reference_length"])
        if re.fullmatch(r"N\d+", sp):
            raw["stop"][(r["gff_transcriptID"], r["StopCodonStart_RefPos"])][sp].add(1)
    # LINGUA keeps stops_focal_frame_only in the options (step 6b filter_stop_events, with drop_terminal_stop); the
    # step 6 stop table checked below (.pre_orf_bearing) is after that filter
    focal_frame = bool(cfg.get("stops_focal_frame_only")) or bool(opt.get("stops_focal_frame_only"))
    drop_term = bool(opt.get("drop_terminal_stop"))
    _fes = {}

    def focal_ends_stop(g):
        if g not in _fes:
            a_ = aln_of(W, F, g)
            _fes[g] = a_ is not None and a_[F].replace("-", "")[-3:] in STOPS
        return _fes[g]
    livd = collections.defaultdict(set)
    for (g_, k_, p_), spd in det.items():
        for sp_, ls_ in spd.items():
            spc = sp_.split(".")[0]
            if spc in living:
                if k_ == "indel" and opt.get("indel_events_by_length"):
                    for L_ in ls_:
                        livd[("indel", g_, p_, L_)].add(spc)
                else:
                    livd[(k_, g_, p_)].add(spc)

    def living_carriers(kind, key):
        if kind == "indel" and opt.get("indel_events_by_length"):
            return livd[("indel", key[0], key[1], key[2])]
        return livd[(kind, key[0], key[1])]

    # ---- E
    for kind, d, col, pc in (("indel", "indels_dir", "Nodes_indels", "IndelStart_RefPos"),
                             ("stop", "stops_dir", "Nodes_stops", "StopCodonStart_RefPos")):
        mine = collections.Counter()
        for key, car in raw[kind].items():
            g, pos = key[0], key[1]
            if kind == "stop" and focal_frame and (int(pos) - 1) % 3:
                continue
            if kind == "stop" and cfg.get("stops_focal_frame_only") and int(pos) == reflen[g] - 2:
                continue                        # tree-config rule (stops_focal_frame_only in the tree config)
            # LINGUA rule of 2026-11-15 (filter_stop_events.py docstring): the stop at L-2 is the focal gene's own stop only when the
            # focal row ends with a stop codon (some alignments carry the CDS without it)
            if kind == "stop" and drop_term and int(pos) == reflen[g] - 2 and focal_ends_stop(g):
                continue
            present = [n for n in lineage_old if n not in excl_en and n in car and all(q in car for q in cond.get(n, ()))]
            if len(present) < 2:
                continue
            if opt.get("event_gap_living_inferred"):
                livc = living_carriers(kind, key)
                filled = [present[0]]
                for a, b in zip(present, present[1:]):
                    ia, ib = lineage_old.index(a), lineage_old.index(b)
                    if ib - ia == 2:
                        gnode = lineage_old[ia + 1]
                        yng = cl[lineage_old[ia + 2]]
                        if (cl[gnode] - yng) & livc:
                            filled.append(gnode)
                    filled.append(b)
                present = filled
            runs = [present]
            if opt.get("contiguous_event_nodes"):
                runs, cur = [], [present[0]]
                for a, b in zip(present, present[1:]):
                    if lineage_old.index(b) == lineage_old.index(a) + 1:
                        cur.append(b)
                    else:
                        runs.append(cur)
                        cur = [b]
                runs.append(cur)
            for run in runs:
                if len(run) >= 2:
                    mine[(g, pos, "|".join(run))] += 1
        base = f"{W}/{d}/all_{kind}s_nodes_{F}"
        six_b = (opt.get("drop_terminal_indels") or opt.get("homopolymer_needs_extant") or opt.get("compensated_indel_window")
                 or opt.get("indel_end_margin") or opt.get("indel_end_margin_pct"))
        p = base + ".unfiltered.tsv" if (kind == "indel" and six_b) else base + ".pre_orf_bearing.tsv"
        theirs = collections.Counter((r["geneID"], r[pc], r[col]) for r in tsv(p))
        for k in (mine - theirs):
            bad(f"E_{kind}", F, k[0], "absent", f"{k[1]} {k[2]}")
        for k in (theirs - mine):
            bad(f"E_{kind}", F, k[0], f"{k[1]} {k[2]}", "absent")
        lines.append(f"# {F} E_{kind}: {sum(theirs.values())} events ({os.path.basename(p)}), recomputed {sum(mine.values())}")

    # ---- A
    ev = collections.defaultdict(lambda: {"indel": [], "stop": []})
    for kind, d, col, pc in (("indel", "indels_dir", "Nodes_indels", "IndelStart_RefPos"),
                             ("stop", "stops_dir", "Nodes_stops", "StopCodonStart_RefPos")):
        for r in tsv(f"{W}/{d}/all_{kind}s_nodes_{F}.tsv"):
            ev[r["geneID"]][kind].append((r[col].split("|"), r[pc]))

    def choose(rows, orf):
        oi, best, bn, bk = age[orf], None, None, -1
        for nodes, pos in rows:
            if orf in nodes:
                continue
            if opt.get("skip_events_in_younger_nodes") and any(0 < age.get(n, 0) < oi for n in nodes):
                continue
            older = [age[n] for n in nodes if n not in excl_en and n in age and age[n] > oi]
            if not older:
                continue
            nn = min(older)
            if bn is None or nn < bn or (nn == bn and len(nodes) > bk):
                best, bn, bk = (nodes, pos), nn, len(nodes)
        return best

    def clade_of(n):
        return cl[n] if n in cl else {F}

    def lengths_at(car, nodes, orf):
        lin = sorted(age[n] for n in nodes if n in age and age[n] > age[orf] and n in car)
        return set(car[young[lin[0]]]) if lin else set()

    def inside(e, kind, g, orf):
        if e is None:
            return False
        nodes, pos = e
        c = clade_of(orf)
        if set(nodes) & ({n for n in cl if cl[n] <= c} | {orf}):
            return True
        car = det.get((g, kind, pos), {})
        L = lengths_at(car, nodes, orf)
        scope = opt.get("orf_clade_living_parent_orf") or ""
        if scope == "living_never":
            return False
        applies = scope == "all" or (scope == "start" and kind == "stop" and pos == "1")

        def parent_has_orf(sp):
            par = min((len(cl[n]), n) for n in cl if sp in cl[n])[1]
            return anc_cells[g].get(par) == 1
        return any(sp in c and sp != F and car[sp] & L and not (applies and parent_has_orf(sp)) for sp in car)

    step7 = {r["geneID"]: r for r in tsv(f"{W}/stage4_rules/nodes_summary_by_species/{pre}_nodes_summary.tsv")}
    removed_excl = set()
    for g in anc:
        orf = orf0[g]
        e = {k: choose(ev[g][k], orf) for k in ("indel", "stop")}
        inferred = []
        if opt.get("orf_clade_consistency"):
            o_start = orf
            while age[orf] > 0 and (inside(e["indel"], "indel", g, orf) or inside(e["stop"], "stop", g, orf)):
                orf = young[age[orf] - 1]
                e = {k: choose(ev[g][k], orf) for k in ("indel", "stop")}
            if orf != o_start:
                for k in ("indel", "stop"):
                    if e[k] is None:
                        continue
                    nodes, pos = e[k]
                    car = det.get((g, k, pos), {})
                    L = lengths_at(car, nodes, orf)
                    older = [age[n] for n in nodes if n in age and age[n] > age[orf]]
                    add = []
                    if older and L:
                        for i in range(age[orf] + 1, min(older)):
                            x = young[i]
                            side = cl[x] - clade_of(young[i - 1])
                            if any(sp in side and car[sp] & L for sp in car):
                                if opt.get("inferred_carrier_needs_no_orf") and anc_cells[g].get(x) == 1:
                                    continue
                                if opt.get("orf_clade_inferred_no_contradiction"):
                                    A = aln_of(W, F, g) or {F: ""}
                                    refcols = [j for j, ch in enumerate(A[F]) if ch != "-"]
                                    c0 = refcols[min(abs(int(pos)), len(refcols)) - 1]
                                    win = range(max(0, c0 - 10), c0 + 11)
                                    seen = {sp for sp in side & living if sp in A
                                            and sum(1 for j in win if j < len(A[sp]) and A[sp][j] not in "-N") > 0}
                                    if seen - {sp for sp in car if car[sp] & L}:
                                        continue
                                add.append(x)
                    if add:
                        inferred += [f"{x}:{k}:{pos}" for x in add]
                        e[k] = (nodes + add, pos)
        s = syn.get(g, "NA")
        kept = {}
        for k in ("indel", "stop"):
            if e[k] is None or s == "NA":
                kept[k] = []
            else:
                kept[k] = sorted({n for n in e[k][0] if n not in excl_en and n in age and age[n] <= age[s]},
                                 key=lambda n: -age[n])
        cand = sorted({age[n] for n in kept["indel"] + kept["stop"] if age[n] > age[orf]})
        enab = cand[:2] if len(cand) >= 2 else []
        typ = "DNG" if enab and enab[0] - age[orf] <= 1 else "PDNG"
        en_s = "|".join(young[i] for i in sorted(enab, reverse=True)) if enab else "NA"
        if typ == "PDNG" and orf in excl_orf:
            removed_excl.add(g)
            if g in step7:
                bad("A_excluded_orf_kept", F, g, "present", "removed")
            continue
        r = step7.get(g)
        if r is None:
            bad("A_missing", F, g, "absent", f"{typ} {orf}")
            continue
        mine = {"ORF_Node": orf, "Enablers_Nodes": en_s, "Gene_type": typ,
                "Indels_Node": "|".join(kept["indel"]) or "NA", "Stops_Node": "|".join(kept["stop"]) or "NA"}
        if opt.get("orf_clade_consistency"):
            mine["ORF_Node_tblastn"] = orf0[g]
            mine["Enablers_living_inferred"] = ";".join(inferred) or "NA"
        if opt.get("record_enabler_events"):
            mine["Indels_event_RefPos"] = e["indel"][1] if e["indel"] and kept["indel"] else "NA"
            mine["Stops_event_RefPos"] = e["stop"][1] if e["stop"] and kept["stop"] else "NA"
        for k, v in mine.items():
            if r.get(k) != v:
                bad(f"A_{k}", F, g, r.get(k), v)
    for g in step7:
        if g not in anc:
            bad("A_extra", F, g, "present", "not a candidate")

    # ---- R
    rem = {x.strip() for x in open(ARGS.remove_list) if x.strip()} if ARGS.remove_list else set()
    filt = {r["geneID"]: r for r in tsv(f"{W}/stage4_rules/nodes_summary_by_species/{pre}_nodes_summary_filtered.tsv")}
    ete = set()                 # step 7e (remove_literature_etes): the genes listed in <prefix>_ete_removed.tsv
    if opt.get("remove_literature_etes"):
        ete = {r["geneID"] for r in tsv(f"{W}/stage4_rules/nodes_summary_by_species/{pre}_ete_removed.tsv")}
    b = collections.Counter()
    for g in anc:
        if g in removed_excl:
            b["excluded_orf"] += 1
        elif g in rem:
            b["7b"] += 1
            if g in filt:
                bad("R_7b", F, g, "kept", "removed")
        elif opt.get("focal_cds_orf_required") and aln_path(F, g) is None:
            b["kept_noaln"] += 1        # 2026-12-01: step 7b2 cannot test an LSG without an alignment and keeps it
            NOALN[(F, "7b2")] += 1
            if g not in filt:
                bad("R_noaln", F, g, "removed", "kept")
            elif filt[g] != step7[g]:
                bad("R_row", F, g, "row changed", "identical")
        elif opt.get("focal_cds_orf_required") and not focal_is_orf(aln_of(W, F, g)[F]):
            b["7b2"] += 1
            if g in filt:
                bad("R_7b2", F, g, "kept", "removed")
        elif opt.get("conserved_orf_filter", True) and any(anc_cells[g][n] for n in conserved):
            b["7c"] += 1
            if g in filt:
                bad("R_7c", F, g, "kept", "removed")
        elif g in ete:
            b["7e"] += 1
            if g in filt:
                bad("R_7e", F, g, "kept", "removed")
        else:
            b["kept"] += 1
            if g not in filt:
                bad("R_kept", F, g, "removed", "kept")
            elif filt[g] != step7[g]:
                bad("R_row", F, g, "row changed", "identical")
    assert sum(b.values()) == len(anc)
    lines.append(f"# {F}: candidates {len(anc)} = {dict(b)}; filtered table {len(filt)} rows; "
                 f"DNG {sum(r['Gene_type'] == 'DNG' for r in filt.values())}")
    audit_step6b(W, F)
    audit_final_table(W, pre, F, filt)


def audit_step6b(W, F):
    """2026-12-01 (code review): step 6b reconciliation, exact (step 6 events = events kept + events removed, as multisets of whole
    rows), and an independent recomputation of the compensated_nearby and end_margin reasons (terminal_gap and
    homopolymer_no_extant_support are counted, not recomputed)."""
    d = f"{W}/indels_dir"
    unf_p = f"{d}/all_indels_nodes_{F}.unfiltered.tsv"
    if not os.path.exists(unf_p):
        if opt.get("compensated_indel_window") or opt.get("indel_end_margin") or opt.get("indel_end_margin_pct") or opt.get("drop_terminal_indels"):
            bad("6b_missing", F, "-", "no step 6 table", unf_p)
        return
    unf = tsv(unf_p)
    out_p = f"{d}/all_indels_nodes_{F}.pre_orf_bearing.tsv"
    out = tsv(out_p if os.path.exists(out_p) else f"{d}/all_indels_nodes_{F}.tsv")
    rem = tsv(f"{d}/removed_enabler_events_{F}.tsv")
    key = lambda r: tuple((k, r[k]) for k in sorted(r) if k != "reason")  # noqa: E731
    A = collections.Counter(key(r) for r in unf)
    B = collections.Counter(key(r) for r in out) + collections.Counter(key(r) for r in rem)
    for k in A - B:
        bad("6b_lost", F, dict(k).get("geneID"), "in step 6", "neither kept nor removed")
    for k in B - A:
        bad("6b_extra", F, dict(k).get("geneID"), "kept or removed", "not in step 6")
    reason = {}
    for r in rem:
        reason.setdefault(key(r), set()).update(r["reason"].split(","))
    W_c = int(opt.get("compensated_indel_window", 0) or 0)
    scope = opt.get("compensated_indel_scope", "insertions")
    margin = int(opt.get("indel_end_margin", 0) or 0)
    pct = float(opt.get("indel_end_margin_pct", 0) or 0)
    comb = opt.get("indel_end_margin_combine", "any")
    detail = collections.defaultdict(list)
    for r in tsv(INP[F]["indt"]):
        detail[(r["gff_transcriptID"], r["IndelStart_RefPos"])].append(r)
    n_comp = n_end = n_pct = n_min = 0
    for r in unf:
        g, pos = r["geneID"], int(r["IndelStart_RefPos"])
        got = reason.get(key(r), set())
        al = aln_of(W, F, g)
        if al is None:
            bad("6b_noaln", F, g, "event", "no alignment")
            continue
        L = len(al[F].replace("-", ""))
        hit_fixed = bool(margin) and L - abs(pos) <= margin
        up = -pos if pos < 0 else pos - 1                     # indel_end_margin_pct (2026-12-01): bases upstream of the event
        hit_pct = bool(pct) and up * 100 >= pct * L
        mine_end, mine_pct = (False, False) if comb == "all" else (hit_fixed, hit_pct)
        mine_min = comb == "all" and hit_fixed and hit_pct   # indel_end_margin_combine all: smaller of the two windows
        n_min += mine_min
        if mine_min != ("end_margin_min" in got):
            bad("6b_end_margin_min", F, g, f"{pos} pipeline {'end_margin_min' in got}", mine_min)
        n_pct += mine_pct
        if mine_pct != ("end_margin_pct" in got):
            bad("6b_end_margin_pct", F, g, f"{pos} pipeline {'end_margin_pct' in got}", mine_pct)
        mine_comp = False
        if W_c and (scope == "all" or pos < 0):
            nodes = r["Nodes_indels"].split("|")
            car = sorted({x["Species"] for x in detail.get((g, r["IndelStart_RefPos"]), []) if x["Species"] in nodes})
            at = -pos + 0.5 if pos < 0 else pos
            res = []
            for sp in car:
                ids, _, skip_fs, _ = audit_stretches(al[F], al[sp], W_c, "all")
                if not any(x == at and (y > 0) == (pos < 0) for x, y in ids):
                    bad("6b_no_indel", F, g, f"{pos} in {sp}", "no such indel in the row")
                res.append(at in skip_fs)
            mine_comp = bool(res) and all(res)
        n_comp += mine_comp
        n_end += mine_end
        if mine_comp != ("compensated_nearby" in got):
            bad("6b_compensated", F, g, f"{pos} pipeline {'compensated_nearby' in got}", mine_comp)
        if mine_end != ("end_margin" in got):
            bad("6b_end_margin", F, g, f"{pos} pipeline {'end_margin' in got}", mine_end)
    other = collections.Counter(x for v in reason.values() for x in v if x not in ("compensated_nearby", "end_margin", "end_margin_pct", "end_margin_min"))
    lines.append(f"# {F} 6b: {len(unf)} events = {len(out)} kept + {len(rem)} removed; compensated {n_comp}, end margin {n_end}, end margin pct {n_pct}, end margin min {n_min} "
                 f"recomputed; other reasons (not recomputed) {dict(other)}")


def audit_final_table(W, pre, F, filt):
    """2026-12-01 (code review): the final table (nodes_summary_by_species/<pre>_nodes_summary_filtered.tsv, what counts and stage 5
    read) equals the audited step 7 table in every field except Gene_type (checked by audit_lingua_rules_t2t.py) and ORF_Node of the
    step 7j override list (= the list's new value); the stage4_final copy, when present, is byte-identical."""
    fin_p = f"{W}/stage4_final/nodes_summary_by_species/{pre}_nodes_summary_filtered.tsv"
    fin_rows = tsv(fin_p)
    fin = {r["geneID"]: r for r in fin_rows}
    if len(fin) != len(fin_rows):
        bad("FT_dup", F, "-", "duplicate geneIDs", len(fin_rows) - len(fin))
    ov = {}                     # optional ORF-node override list applied after step 7 (--overrides)
    if ARGS.overrides:
        ov = {r["geneID"]: r["new_ORF_Node"] for r in tsv(ARGS.overrides) if r["species"] == F}
    if set(fin) != set(filt):
        bad("FT_genes", F, "-", f"{len(set(fin) ^ set(filt))} genes differ", "same gene set")
    n_ov = 0
    for g in set(fin) & set(filt):
        a, b = fin[g], filt[g]
        if list(a) != list(b):
            bad("FT_columns", F, g, list(a), list(b))
            continue
        for k in a:
            if k == "Gene_type":
                continue
            if k == "ORF_Node" and g in ov:
                n_ov += 1
                if a[k] != ov[g]:
                    bad("FT_override", F, g, a[k], ov[g])
                continue
            if a[k] != b[k]:
                bad(f"FT_{k}", F, g, a[k], b[k])
    for g in ov:
        if g not in fin and g in filt:
            bad("FT_override_missing", F, g, "not in final table", ov[g])
    lines.append(f"# {F} final table: {len(fin)} rows = step 7 filtered table except Gene_type; {n_ov} ORF_Node overrides")


def main():
    cfg = json.load(open(ARGS.tree_config))
    for clade in (cfg.get("clade", "run"),):
        found = sorted(glob.glob(f"{RUN}/stage4_rules/nodes_summary_by_species/*_nodes_summary.tsv"))
        for f in found:
            pre = os.path.basename(f).split("_nodes")[0]
            audit_species(clade, cfg, pre, PRE2F[pre])
        # 2026-11-30: an audit that finds nothing to audit must not say CLEAN (a run without the stage4_rules folder, e.g. one that
        # silently ran with no options, gave "FAILS {} VERDICT CLEAN" with zero species audited)
        expected = [r["focal_species"] for r in tsv(ARGS.species_tsv) if not ARGS.only.split() or r["query_prefix"] in ARGS.only.split()]
        audited = {PRE2F[os.path.basename(f).split("_nodes")[0]] for f in found}
        for F in expected:
            if F not in audited:
                bad("NOT_AUDITED", F, "-", "species in species.tsv", "no stage4_rules table found")
        lines.append(f"# {clade}: {len(audited)} of {len(expected)} species audited")
    for l in lines:
        print(l)
    print(f"NOALN (LSGs without an alignment, skipped by check) {dict(NOALN)}")
    print(f"FAILS {dict(fails)}")
    print(f"VERDICT {'CLEAN' if not fails else 'FINDINGS'}")
    sys.exit(1 if fails else 0)


if __name__ == "__main__":
    main()
