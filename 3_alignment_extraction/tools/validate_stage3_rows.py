#!/usr/bin/env python3
"""
validate_stage3_rows.py - check every row of the stage 3 (step 9) alignments of one focal species against its own genome, including
the bases step 8d puts back (REINSERT=1). Optional quality check after run_stage3.sh; reads only, writes OUT_DIR.

No string matching: every row base is located through the step 1 MAF block it came from.
1. Columns. Focal columns of exon x are focal genome positions (BED, CDS only; + genes ascending, - genes descending, complemented);
   the focal row must equal the step 1 MAF reference bases (checked per file). Insertion columns (focal '-', written by step 8d with
   REINSERT=1) have no focal position: each belongs to the exon of the focal column before it (columns before the first focal column or
   between two exons are counted, ins_cols_outside_exon).
2. Coordinates. For a row named Species.contig, a focal-column base is looked up in the MAF blocks of its exon (same row name, same
   letter at that focal position); several candidates are resolved by continuity, none = unmapped. Mapped bases outside the longest
   increasing run of coordinates on the exon's main strand are treated as unmapped.
3. New bases = bases in insertion columns, plus (with --old-step9) focal-column bases that differ from the row in the alignment
   without step 8d. Mode anchored (default): new bases are never looked up in the MAF; only bases that existed in the old row and moved
   get the 20-column exclusion, so unchanged bases keep their exact MAF coordinates and each new run is tested against the genome gap
   between its two Cactus-placed neighbors. Mode exclusion: every column within 20 of a new base is re-placed.
4. Genome check. The row's genome is fetched from the HAL (hal2fasta) over each exon's range; every mapped base must equal the genome
   base (base_mismatch otherwise). Each run of unmapped bases must occur, in order, as exact genome bases between its neighbors (fewest
   separate skips; runs at exon ends searched outward up to 2,000 bases): unmapped_verified, otherwise unmapped_unverified.
5. Joins of consecutive row bases: L = focal columns between them with no row base, k = genome bases between them not in the row.
   contiguous, deletion_confirmed (L>0, k=0), hidden_insertion (L=0, k>0), false_gap (k == L, skipped bases ~ focal gap bases),
   indel_pair, large_skip (k > 50), strand_switch (different strand or out of order). frame_inconsistent = a join with k % 3 != 0
   (large skips excluded). Joins touching a new base are also counted as ri_<class>; ri_minor_strand_bases = new bases on the
   exon's minority strand. A model whose micro-introns were merged has a longer focal CDS than its old alignment: validated as a
   file with no old alignment (file_old_focal_length_differs, also counted in file_no_old).
6. Stops: focal-frame codons reading TAA/TAG/TGA in a row; confirmed iff the three bases have consecutive coordinates on one strand.

Outputs (OUT_DIR): rows.tsv (per row: status ok/check and every class), events.tsv (every non-contiguous join), summary.txt (totals by
row type ancestor/living from step17_all_species.tsv, then the verdict). Verdict CLEAN when these classes are all 0: base_mismatch,
unmapped_unverified, frame_inconsistent, file_columns_or_maf_missing, file_focal_mismatch, file_no_bed; FAILS otherwise (exit 1).
Large skips (k > 50: hidden stretches longer than step 8d puts back) are reported, not failures.

Usage: python3 validate_stage3_rows.py STAGE3_DIR FOCAL_SPECIES --hal HAL --out OUT_DIR
                                       [--old-step9 DIR] [--files LIST] [--mode anchored|exclusion] [--hal2fasta BIN]
  STAGE3_DIR = run_stage3.sh output folder of FOCAL_SPECIES (step9/, step1/, FOCAL_SPECIES.bed, step17_all_species.tsv).
  Exit 0 CLEAN, 1 FAILS, 2 missing input. Progress on stderr, summary and verdict on stdout. Set DEBUG=1 to print unplaced runs.
"""
import argparse
import csv
import os
import shutil
import subprocess
import sys
from collections import Counter, defaultdict

HAL2FASTA = os.environ.get("HAL2FASTA", "hal2fasta")
LARGE = 50
FLANK = 2500
OUTWARD = 2000
COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")
STOPS = {"TAA", "TAG", "TGA"}
ANCHOR = True
FAIL_CLASSES = ("base_mismatch", "unmapped_unverified", "frame_inconsistent", "file_columns_or_maf_missing", "file_focal_mismatch",
                "file_no_bed")


def read_aln(p):
    names, d, c = [], {}, None
    for line in open(p):
        line = line.strip()
        if line.startswith(">"):
            c = line[1:].split()[0]
            names.append(c)
            d[c] = []
        elif c:
            d[c].append(line)
    return names, {k: "".join(v) for k, v in d.items()}


def read_maf(path, focal):
    """-> ref {pos: base}, rows: name -> list of (strand, src, {pos: (base, coord)})"""
    ref, rows = {}, defaultdict(list)
    cur = None
    for line in open(path):
        if line.startswith("a"):
            cur = {"ref": None, "rows": []}
        elif line.startswith("s ") and cur is not None:
            f = line.split()
            if f[1].split(".")[0] == focal:
                cur["ref"] = (int(f[2]), f[6].upper())
                for k, ch in enumerate(cur["ref"][1]):
                    ref[cur["ref"][0] + k] = ch
                for r in cur["rows"]:
                    add_row(rows, cur["ref"][0], r)
                cur["done"] = True
            else:
                r = (f[1], int(f[2]), f[4], int(f[5]), f[6].upper())
                if cur.get("done"):
                    add_row(rows, cur["ref"][0], r)
                else:
                    cur["rows"].append(r)
    return ref, rows


def add_row(rows, rs, r):
    name, start, strand, src, seq = r
    m, off = {}, 0
    for k, ch in enumerate(seq):
        if ch == "-":
            continue
        m[rs + k] = (ch, start + off)
        off += 1
    rows[name].append((strand, src, m))


def lis_indices(vals):
    """Indices of one longest strictly increasing subsequence of vals."""
    import bisect
    tails, tidx, prev = [], [], [-1] * len(vals)
    for i, v in enumerate(vals):
        k = bisect.bisect_left(tails, v)
        if k == len(tails):
            tails.append(v)
            tidx.append(i)
        else:
            tails[k] = v
            tidx[k] = i
        prev[i] = tidx[k - 1] if k else -1
    out, i = [], tidx[-1] if tidx else -1
    while i >= 0:
        out.append(i)
        i = prev[i]
    return out[::-1]


def place_run(rb, seg, gapj, anchored_left=True, anchored_right=True):
    """Place row bases rb (in order) at exact positions of seg (N matches anything). Cost (separate skips, skips at joins without
    an alignment gap, -position) is minimized; a skip before the first base counts only if anchored left, after the last only if
    anchored right. Returns positions or None."""
    n, m = len(rb), len(seg)
    if n == 0 or n > m:
        return None if n else []
    INF = (10 ** 9, 0, 0)
    ok = [[rb[i] == seg[j] or "N" in (rb[i], seg[j]) for j in range(m)] for i in range(n)]
    cost = [[INF] * m for _ in range(n)]
    back = [[-1] * m for _ in range(n)]
    for j in range(m):
        if ok[0][j]:
            sk = 1 if (anchored_left and j > 0) else 0
            cost[0][j] = (sk, sk if gapj[0] == 0 else 0, 0)
    for i in range(1, n):
        best, bj = INF, -1
        for j in range(m):
            # candidate predecessor j-1 (adjacent) handled separately; best over j' < j-1 (skip)
            if j - 2 >= 0 and cost[i - 1][j - 2] < best:
                best, bj = cost[i - 1][j - 2], j - 2
            if not ok[i][j]:
                continue
            c_adj = cost[i - 1][j - 1] if j - 1 >= 0 else INF
            c_skip = (best[0] + 1, best[1] + (1 if gapj[i] == 0 else 0), best[2]) if bj >= 0 else INF
            if c_adj <= c_skip:
                cost[i][j], back[i][j] = c_adj, j - 1
            else:
                cost[i][j], back[i][j] = c_skip, bj
    fin = [(cost[n - 1][j][0] + (1 if anchored_right and j < m - 1 else 0), cost[n - 1][j][1], j) for j in range(m) if cost[n - 1][j] < INF]
    if not fin:
        return None
    _, _, j = min(fin)
    pos = [0] * n
    for i in range(n - 1, -1, -1):
        pos[i] = j
        j = back[i][j]
    return pos


def fetch(hal, genome, seq, start, end):
    start = max(0, start)
    o = subprocess.run([HAL2FASTA, hal, genome, "--sequence", seq, "--start", str(start), "--length", str(end - start)],
                       capture_output=True, text=True)
    return "".join(o.stdout.split("\n")[1:]).upper() if o.returncode == 0 else None


def classify(L, k, skipped, focal_gap):
    if L == 0 and k == 0:
        return "contiguous"
    if k > LARGE:
        return "large_skip"
    if L > 0 and k == 0:
        return "deletion_confirmed"
    if L == 0 and k > 0:
        return "hidden_insertion"
    if k == L and sum(a != b and "N" not in (a, b) for a, b in zip(skipped, focal_gap)) <= L // 3:
        return "false_gap"
    return "indel_pair"


def main():
    global HAL2FASTA, ANCHOR
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("stage3_dir", help="stage 3 output folder of one focal species (step9/, step1/, <focal>.bed, step17_all_species.tsv)")
    ap.add_argument("focal_species", help="focal species name as in the alignment row names and the BED file name")
    ap.add_argument("--hal", required=True, help="the Cactus HAL file stage 3 extracted from")
    ap.add_argument("--out", required=True, help="output folder (must not exist)")
    ap.add_argument("--old-step9", default=None,
                    help="step 9 alignments of the same step 8c without step 8d (e.g. a REINSERT=0 run); bases differing from them are "
                         "'new'. Without it only bases in insertion columns are new")
    ap.add_argument("--files", default=None, help="file with step 9 alignment names to check (default: all)")
    ap.add_argument("--mode", choices=("anchored", "exclusion"), default="anchored",
                    help="anchored (default): new bases are placed in the genome between unchanged neighbors that keep their MAF "
                         "coordinates; exclusion: every base within 20 columns of a new base is re-placed (gives false skips in repeats)")
    ap.add_argument("--hal2fasta", default=HAL2FASTA, help=f"hal2fasta binary (default {HAL2FASTA}; env HAL2FASTA)")
    a = ap.parse_args()
    HAL2FASTA, ANCHOR = a.hal2fasta, a.mode == "anchored"
    wd, focal, hal, out, old9 = a.stage3_dir.rstrip("/"), a.focal_species, a.hal, a.out, a.old_step9
    for p in (f"{wd}/step9", f"{wd}/step1", f"{wd}/{focal}.bed", f"{wd}/step17_all_species.tsv", hal) + ((old9,) if old9 else ()) \
            + ((a.files,) if a.files else ()):
        if not os.path.exists(p):
            print(f"ERROR: not found: {p}", file=sys.stderr)
            sys.exit(2)
    if shutil.which(HAL2FASTA) is None and not os.access(HAL2FASTA, os.X_OK):
        print(f"ERROR: hal2fasta not found: {HAL2FASTA}", file=sys.stderr)
        sys.exit(2)
    os.makedirs(out, exist_ok=False)
    want = {l.strip() for l in open(a.files) if l.strip()} if a.files else None
    exons = defaultdict(list)
    for line in open(f"{wd}/{focal}.bed"):
        c = line.rstrip("\n").split("\t")
        if len(c) >= 7 and c[1].strip().isdigit():
            exons[c[6].strip()].append((c[0].strip(), int(c[1]), int(c[2]), c[5].strip()))
    rtype = {}
    for r in csv.DictReader(open(f"{wd}/step17_all_species.tsv"), delimiter="\t"):
        rtype[(r["file_name"], r["species_name"])] = r["species_type"]
    files = sorted(f for f in os.listdir(f"{wd}/step9") if f.endswith(".aln") and (want is None or f in want))
    keys = ["bases", "mapped", "unmapped", "unmapped_verified", "base_mismatch", "contiguous", "deletion_confirmed", "hidden_insertion",
            "false_gap", "indel_pair", "large_skip", "strand_switch", "frame_inconsistent", "hidden_frameshift", "fs_gap_confirmed",
            "fs_gap_not_frameshift_in_genome", "stop_confirmed", "stop_across_join", "exons_present", "exons_without_anchor",
            "exons_placed_whole", "new_bases", "new_bases_in_ins_cols", "new_bases_verified", "ri_contiguous", "ri_deletion_confirmed",
            "ri_hidden_insertion", "ri_false_gap", "ri_indel_pair", "ri_large_skip", "ri_strand_switch", "ri_join_unresolved",
            "ri_minor_strand_bases", "join_unresolved", "ins_cols_outside_exon"]
    rw = csv.writer(open(f"{out}/rows.tsv", "w"), delimiter="\t", lineterminator="\n")
    ew = csv.writer(open(f"{out}/events.tsv", "w"), delimiter="\t", lineterminator="\n")
    rw.writerow(["file", "row", "row_type", "status"] + keys)
    ew.writerow(["file", "row", "row_type", "exon", "col_from", "col_to", "gap_L", "skip_k", "class", "frame_consistent", "skipped_or_codon",
                 "focal_gap", "touches_new_base"])
    tot = Counter()
    for fi, f in enumerate(files, 1):
        tid = next((t for t in exons if f.startswith(f"{focal}_{t}_")), None)
        names, A = read_aln(f"{wd}/step9/{f}")
        fk = next(n for n in names if n.split(".")[0] == focal)
        F = A[fk].upper()
        if tid is None:
            tot["file_no_bed"] += 1
            continue
        ex = exons[tid]
        strand = ex[0][3]
        ex = sorted(ex, key=lambda e: e[1], reverse=strand == "-")
        fcols = [i for i, ch in enumerate(F) if ch != "-"]
        excols, o, mafs, bad = [], 0, [], False
        colp, colx = {}, {}
        for xi, (chrom, s0, e0, _) in enumerate(ex):
            poss = list(range(s0, e0)) if strand == "+" else list(range(e0 - 1, s0 - 1, -1))
            if o + len(poss) > len(fcols):
                bad = True
                break
            excols.append([(fcols[o + i], p) for i, p in enumerate(poss)])
            for i, p in enumerate(poss):
                colp[fcols[o + i]] = p
                colx[fcols[o + i]] = xi
            o += len(poss)
            mp = f"{wd}/step1/{focal}.{chrom}_{s0}_{e0}.txt"
            if not os.path.exists(mp):
                bad = True
                break
            mafs.append(read_maf(mp, focal))
        if bad or o != len(fcols):
            tot["file_columns_or_maf_missing"] += 1
            continue
        # insertion columns -> exon of the previous focal column (inside an exon when the next focal column is in the same exon)
        inscols = [i for i, ch in enumerate(F) if ch == "-"]
        ins_ex, outside = {}, 0
        for c in inscols:
            prev = next((colx[k] for k in range(c - 1, -1, -1) if k in colx), None)
            nxt = next((colx[k] for k in range(c + 1, len(F)) if k in colx), None)
            if prev is None or nxt is None or prev != nxt:
                outside += 1
            ins_ex[c] = prev if prev is not None else nxt
        for cols, (ref, _) in zip(excols, mafs):
            for c, p in cols:
                b = ref.get(p, "?")
                b = b if strand == "+" else b.translate(COMP)
                if b != F[c]:
                    bad = True
                    break
        if bad:
            tot["file_focal_mismatch"] += 1
            continue
        nfoc_before = [0] * (len(F) + 1)
        for i, ch in enumerate(F):
            nfoc_before[i + 1] = nfoc_before[i] + (ch != "-")
        OLD = read_aln(f"{old9}/{f}")[1] if old9 and os.path.exists(f"{old9}/{f}") else {}
        if OLD and any(len(v) != len(fcols) for v in OLD.values()):
            # a model whose micro-introns were merged (merge_micro_introns.py) has a longer focal CDS than its old alignment, so the
            # old alignment is not comparable; validated as a file with no old alignment (every focal-column base by MAF lookup)
            OLD = {}
            tot["file_old_focal_length_differs"] += 1
        if not OLD:
            tot["file_no_old"] += 1
        for n in names:
            if n == fk:
                continue
            R = A[n]
            unmap, new = set(), set()
            for c in inscols:
                if R[c] != "-":
                    new.add(c)
            if n in OLD:
                if len(OLD[n]) != len(fcols):
                    sys.exit(f"ERROR: {f} {n}: old row length {len(OLD[n])} != focal columns {len(fcols)}")
                for i, c in enumerate(fcols):
                    if OLD[n][i] != R[c]:
                        new.add(c)
            else:
                tot["rows_not_in_old"] += 1
            if ANCHOR:
                # anchored mode: new bases are never looked up; the +-20 exclusion only around bases that existed in the old row and
                # changed (moved by step 8d fix 2), so unchanged bases keep their exact MAF coordinates
                unmap.update(new)
                for i, c in enumerate(fcols):
                    if n in OLD and OLD[n][i] != "-" and OLD[n][i] != R[c]:
                        unmap.update(range(c - 20, c + 21))
            else:
                for c in new:
                    unmap.update(range(c - 20, c + 21))
            gen, contig = (n.split(".", 1) + [""])[:2]
            typ = rtype.get((f, gen), "not_in_step17")
            cnt = Counter()
            cnt["ins_cols_outside_exon"] = sum(1 for c in inscols if R[c] != "-") if outside else 0
            evs = []
            for xi, (cols, (ref, mrows)) in enumerate(zip(excols, mafs)):
                blocks = mrows.get(n, [])
                allc = sorted([c for c, _ in cols] + [c for c in inscols if ins_ex[c] == xi])
                if strand == "-":
                    allc = allc[::-1]
                items = []          # [col, focal pos or None, base, (strand, coord) or candidates]
                for c in allc:
                    ch = R[c].upper()
                    if ch == "-":
                        continue
                    p = colp.get(c)
                    want_ch = ch if strand == "+" else ch.translate(COMP)
                    cand = [] if (c in unmap or p is None) else [(st, m[p][1]) for st, src, m in blocks if p in m and m[p][0] == want_ch]
                    items.append([c, p, ch, cand])
                if not items:
                    continue
                region_hint = None
                if not any(it[3] for it in items):
                    hint = [x for it in items if it[1] is not None for x in [(st, m[it[1]][1]) for st, src, m in blocks if it[1] in m]]
                    if hint:
                        region_hint = Counter(h[0] for h in hint).most_common(1)[0][0]
                        hcs = [h[1] for h in hint if h[0] == region_hint]
                        region_hint = (region_hint, min(hcs), max(hcs))
                    cnt["exons_without_anchor"] += 1
                cnt["exons_present"] += 1
                prev = None
                for it in items:
                    cand = it[3]
                    if len(cand) > 1 and prev is not None:
                        cand = sorted(cand, key=lambda x: (x[0] != prev[0], abs(x[1] - prev[1] - 1)))[:1]
                    it[3] = cand[0] if cand else None
                    if it[3] is not None:
                        prev = it[3]
                strands = Counter(it[3][0] for it in items if it[3])
                if strands:
                    main = strands.most_common(1)[0][0]
                    idx = [i for i, it in enumerate(items) if it[3] and it[3][0] == main]
                    keep = set(lis_indices([items[i][3][1] for i in idx]))
                    keep = {idx[t] for t in keep}
                    for i, it in enumerate(items):
                        if it[3] and i not in keep:
                            it[3] = None
                srcs = {st: src for st, src, m in blocks}
                cnt["bases"] += len(items)
                gm = {}
                for st in {it[3][0] for it in items if it[3]}:
                    cs = [it[3][1] for it in items if it[3] and it[3][0] == st]
                    lo, hi = max(0, min(cs) - FLANK), min(max(cs) + FLANK, srcs[st] - 1)
                    if st == "+":
                        gm[st] = (lo, fetch(hal, gen, contig, lo, hi + 1))
                    else:
                        src = srcs[st]
                        g = fetch(hal, gen, contig, src - 1 - hi, src - 1 - lo + 1)
                        gm[st] = (lo, g[::-1].translate(COMP) if g else None)

                def gbase(st, coord):
                    lo, g = gm.get(st, (0, None))
                    if g is None or not (0 <= coord - lo < len(g)):
                        return None
                    return g[coord - lo]
                for it in items:
                    c, p, ch, cc = it
                    want_ch = ch if strand == "+" else ch.translate(COMP)
                    if cc is None:
                        cnt["unmapped"] += 1
                        continue
                    cnt["mapped"] += 1
                    gb = gbase(*cc)
                    if gb is None or (gb != want_ch and "N" not in (gb, want_ch)):
                        cnt["base_mismatch"] += 1

                def gapcols(c1, c2):
                    a, b = sorted((c1, c2))
                    return nfoc_before[b] - nfoc_before[a + 1]
                mi = [i for i, it in enumerate(items) if it[3] is not None]
                main_st = items[mi[0]][3][0] if mi else None
                if mi:
                    runs, i = [], 0
                    while i < len(items):
                        if items[i][3] is None:
                            j = i
                            while j < len(items) and items[j][3] is None:
                                j += 1
                            runs.append((i, j))
                            i = j
                        else:
                            i += 1
                    for a, b in runs:
                        left = items[a - 1][3] if a > 0 else None
                        right = items[b][3] if b < len(items) else None
                        if left is None and right is None:
                            continue
                        st = (left or right)[0]
                        if left is not None and right is not None and (left[0] != right[0] or right[1] <= left[1]):
                            continue
                        g_lo = left[1] + 1 if left else max(0, right[1] - (b - a) - OUTWARD)
                        g_hi = right[1] - 1 if right else left[1] + (b - a) + OUTWARD
                        seg = "".join(gbase(st, q) or "?" for q in range(g_lo, g_hi + 1))
                        rb = [items[t][2] if strand == "+" else items[t][2].translate(COMP) for t in range(a, b)]
                        gapj = [gapcols(items[t - 1][0], items[t][0]) if t > 0 else 0 for t in range(a, b)]
                        pl = place_run(rb, seg, gapj, anchored_left=left is not None, anchored_right=right is not None)
                        if pl is None:
                            if os.environ.get("DEBUG"):
                                print("UNPLACED", f, n, xi, "run", "".join(rb), "seg", seg[:80], "left", left, "right", right, file=sys.stderr)
                            continue
                        for t, q in zip(range(a, b), pl):
                            items[t][3] = (st, g_lo + q)
                        cnt["unmapped_verified"] += b - a
                if any(it[3] is None for it in items) and (mi or region_hint):
                    if mi:
                        st = main_st
                        cs = [it[3][1] for it in items if it[3] and it[3][0] == st]
                        g_lo, g_hi = max(0, min(cs) - OUTWARD), max(cs) + OUTWARD
                    else:
                        st, h_lo, h_hi = region_hint
                        g_lo, g_hi = max(0, h_lo - OUTWARD), h_hi + OUTWARD
                        if st not in gm:
                            src = srcs[st]
                            lo2, hi2 = max(0, h_lo - FLANK), min(h_hi + FLANK, src - 1)
                            if st == "+":
                                gm[st] = (lo2, fetch(hal, gen, contig, lo2, hi2 + 1))
                            else:
                                gg = fetch(hal, gen, contig, src - 1 - hi2, src - 1 - lo2 + 1)
                                gm[st] = (lo2, gg[::-1].translate(COMP) if gg else None)
                    seg = "".join(gbase(st, q) or "?" for q in range(g_lo, g_hi + 1))
                    rb = [it[2] if strand == "+" else it[2].translate(COMP) for it in items]
                    gapj = [gapcols(items[t - 1][0], items[t][0]) if t > 0 else 0 for t in range(len(items))]
                    pl = place_run(rb, seg, gapj, anchored_left=False, anchored_right=False)
                    if pl is not None:
                        newly = sum(1 for it in items if it[3] is None)
                        for it, q in zip(items, pl):
                            it[3] = (st, g_lo + q)
                        cnt["unmapped_verified"] += newly
                        cnt["exons_placed_whole"] += 1
                cnt["unmapped_unverified"] += sum(1 for it in items if it[3] is None)
                # new bases (reinserted / filled / moved)
                ex_main = Counter(it[3][0] for it in items if it[3]).most_common(1)
                ex_main = ex_main[0][0] if ex_main else None
                for it in items:
                    if it[0] in new:
                        cnt["new_bases"] += 1
                        cnt["new_bases_in_ins_cols"] += it[1] is None
                        if it[3] is not None:
                            cnt["new_bases_verified"] += 1
                            if it[3][0] != ex_main:
                                cnt["ri_minor_strand_bases"] += 1
                for a_i in range(len(items) - 1):
                    A1, B1 = items[a_i], items[a_i + 1]
                    touch = A1[0] in new or B1[0] in new
                    pre = ["ri_"] if touch else []
                    if A1[3] is None or B1[3] is None:
                        for q in [""] + pre:
                            cnt[q + "join_unresolved"] += 1
                        continue
                    (s1, c1), (s2, c2) = A1[3], B1[3]
                    Lcols = gapcols(A1[0], B1[0])
                    if s1 != s2 or c2 <= c1:
                        for q in [""] + pre:
                            cnt[q + "strand_switch"] += 1
                        evs.append((xi, min(A1[0], B1[0]) + 1, max(A1[0], B1[0]) + 1, Lcols, "", "strand_switch", "", "", "", int(touch)))
                        continue
                    k = c2 - c1 - 1
                    skipped = "".join(gbase(s1, c1 + 1 + t) or "?" for t in range(min(k, 60))) if k else ""
                    lo_c, hi_c = sorted((A1[0], B1[0]))
                    fgp = [colp[c] for c in range(lo_c + 1, hi_c) if c in colp]
                    focal_gap = "".join(ref.get(q, "?") for q in sorted(fgp))
                    cl = classify(Lcols, k, skipped, focal_gap)
                    for q in [""] + pre:
                        cnt[q + cl] += 1
                    if cl == "contiguous":
                        continue
                    cons = None if cl == "large_skip" else (k % 3 == 0)
                    if cons is False:
                        cnt["frame_inconsistent"] += 1
                    if Lcols % 3:
                        cnt["fs_gap_confirmed" if (k - Lcols) % 3 else "fs_gap_not_frameshift_in_genome"] += 1
                    if cl == "hidden_insertion" and k % 3:
                        cnt["hidden_frameshift"] += 1
                    evs.append((xi, lo_c + 1, hi_c + 1, Lcols, k, cl, "" if cons is None else cons, skipped[:60], focal_gap[:60], int(touch)))
            st = "ok" if (cnt["base_mismatch"] == 0 and cnt["unmapped_unverified"] == 0 and cnt["strand_switch"] == 0) else "check"
            rw.writerow([f, n, typ, st] + [cnt.get(k, 0) for k in keys])
            for e in evs:
                ew.writerow([f, n, typ] + list(e))
            tot[("rows", typ, st)] += 1
            if cnt["new_bases"]:
                tot[("rows_with_new_bases", typ, st)] += 1
            for k in keys + ["unmapped_unverified"]:
                tot[(typ, k)] += cnt.get(k, 0)
        if fi % 50 == 0:
            print(f"{fi}/{len(files)}", file=sys.stderr)
    with open(f"{out}/summary.txt", "w") as fh:
        fh.write(f"files {len(files)}\n")
        for k, v in sorted(tot.items(), key=str):
            fh.write(f"{k}\t{v}\n")
    print(open(f"{out}/summary.txt").read(), end="")
    fails = {}
    for k, v in tot.items():
        name = k if isinstance(k, str) else k[-1]
        if name in FAIL_CLASSES and v > 0:
            fails[name] = fails.get(name, 0) + v
    new_b = sum(v for k, v in tot.items() if isinstance(k, tuple) and k[-1] == "new_bases")
    new_v = sum(v for k, v in tot.items() if isinstance(k, tuple) and k[-1] == "new_bases_verified")
    rows = sum(v for k, v in tot.items() if isinstance(k, tuple) and k[0] == "rows")
    verdict = "CLEAN" if not fails else "FAILS " + " ".join(f"{k}={v}" for k, v in sorted(fails.items()))
    line = f"VERDICT {verdict} (files {len(files)}, rows {rows}, new bases {new_v}/{new_b} verified)"
    open(f"{out}/summary.txt", "a").write(line + "\n")
    print(line)
    sys.exit(0 if not fails else 1)



if __name__ == "__main__":
    main()
