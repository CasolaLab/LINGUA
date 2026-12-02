#!/usr/bin/env python3
"""
step8d_restore_projection_gaps.py  (2026-11-29, version 4; runs between step 8c and step 9, run_stage3.sh)

Version 5 (2026-11-29, REINSERT=1): after fixes 1 and 2, every row's hidden insertions are put back (reinsert_row): bases of the
row's own genome that lie between two consecutive row bases of an exon but that focal projection dropped (1-MAXJUMP bp, same
strand) fill the gap columns between those two bases first, and the rest become new alignment columns where the focal row has '-'.
The ungapped row then equals its genome segment within every exon (except skips > MAXJUMP and strand switches, logged). Step 9
must then run with KEEP_REF_GAP_COLUMNS=1. Fix 1 is NOT run with REINSERT=1: reinsertion fills those gaps itself (net indel shown,
nothing dropped), from the rows' exact step 1 MAF coordinates; fix 1's contiguity test compares sequence text only, so in homopolymers it
could accept a window with wrong genome coordinates (found in the 89-call test: 15 rows got 1-21 extra bases). Fix 2 still runs.
Split-model junctions: exons joined by a split-model padding column are one stretch; the padding column is never filled, and a row
base standing in it (a real base between the two CDS pieces that step 9 would delete) moves into an insertion column before it when its
MAF coordinates fit (logged reinsert_split_pad_base). Log column 'exon' holds the stretch index for reinsert rows.
REINSERT=0 = version 4 exactly (this script's default; run_stage3.sh sets REINSERT=1 by default since 2026-11-29).

Repairs two kinds of false gaps found by checking stage 3 rows against their genomes (t2t_mammals
stage4_t2t_checks/false_gap_check_20261128/README.md):

Fix 1, paired indels. The step 1 MAFs are focal-referenced: they keep only columns where the focal genome has a base. When
Cactus writes a collinear stretch as a deletion next to an insertion (common in homopolymers and short repeats), the inserted
bases of the other species never reach the MAF and its row keeps only the gap, a false frameshift. For every non-focal row
(living or ancestor) and every exon, the MAF blocks the row was built from are identified (the block row whose bases equal the
step 8c row at its columns); wherever the row's own coordinates jump between two consecutive blocks (same contig and strand,
jump <= MAXJUMP bp) and the row has a gap opposite focal bases within WINDOW focal bp of that boundary, the skipped bases are
read from the HAL genome (hal2fasta, the same genome the alignment was made from) and the window is realigned pairwise
(global, affine gaps) against the focal bases, then projected on the focal again (bases opposite focal gaps are dropped, as in
the rest of stage 3). The new window is kept only if (a) it has fewer gap columns than the old one, (b) the row bases left of
the boundary + the skipped bases + the row bases right of it are one contiguous stretch of the species' genome (else the row's
bases around the boundary did not come from the two blocks, as in repeats Cactus aligned elsewhere; logged fix1_not_contiguous),
and (c) it does not add frameshifting gap runs; padding columns are never part of the window (version 3) to the row as step 9 will write it (logged fix1_new_frameshift; stops one long
gap being broken into several short ones in low-complexity repeats).
(d) Version 4 (2026-11-29, frame guard): the skipped bases that cannot be placed opposite focal bases are dropped, as stage 3 drops
every insertion; dropped = jump - (old gap columns - new gap columns). The window is kept only if dropped is a multiple of 3, so the
frame the row shows equals the species' own local frame (net indel = jump - old gap columns). Without it, fix 1 filled a gap next to a
real insertion with inserted bases and erased real frameshifts (13,954 of 54,731 repairs in the version 3 rerun); logged fix1_frame.
Jumps whose right-hand block starts at the padding base (the focal intron's first base) are not used (logged fix1_exon_end): the
skipped bases can be the row's own intron, e.g. macaque in Gorilla_gorilla XP_055224058.1, whose exon ends ...GGGGAG|GTAAGT with a real
1-bp deletion; fix 1 filled the deletion with the G of the donor.
Every run of consecutive dropped bases in the pairwise path must also be a multiple of 3 (2026-11-29, after the exact genome check
of the 89-call test): a window total of 9 dropped as 4 + 5 shifts the frame between the two pieces. Same two rules for fix 2.

Fix 2 (version 2, 2026-11-28), split RefSeq models. Step 1 extracts every exon with one extra base at its genomic right end;
step 9 deletes that column (last column of each exon block for + genes, first for - genes). When the next CDS piece starts one
genomic base after the padding base (the RefSeq model skips a genome base, e.g. a corrected indel), the padding base sits inside
the coding sequence context, and another row may hold its real base in the padding column with its gap elsewhere, so step 9
deletes a real base (e.g. LINC01006). Here, for every such split-model padding column and every non-focal row, the row's bases
within WINDOW columns on each side (other padding columns excluded) are realigned (same global affine alignment) against the focal
bases of the window without the padding column; the padding column gets a gap. Kept only if the window has fewer gap columns as
step 9 will write it and no frameshifting gap run is added (logged fix2s / fix2s_not_better / fix2s_new_frameshift).
Version 4 frame guard for fix 2: the row's own genome bases spanned by the window are counted from the step 1 MAF coordinates of
its first and last base in the window (true_count; it includes bases the row lacks because Cactus wrote them as an insertion); the
window shows `placed` row bases opposite the focal CDS bases. Disablers are measured against the focal CDS (whose model skips the
focal genome's padding base), so the row's frame relative to the focal CDS is shown correctly iff (true_count - placed) is a
multiple of 3, the same rule as for fix 1; logged fix2s_frame. (LINC01006: human genome C6 = bonobo CDS C6; 20 bases span 20.) Windows whose columns fix 1 changed
(fix2s_after_fix1) or whose bases lack MAF coordinates on one strand (fix2s_no_coords) are left unchanged.
Padding columns at introns and gene ends are not touched: whether a 1-bp homopolymer gap lies on the exon or the flanking side
cannot be decided from sequence (version 1 moved such gaps to the flanking side; withdrawn).

Files whose focal row does not equal the step 1 MAF focal sequence are copied unchanged and logged (focal_mismatch).
Every change is logged in <out_dir>/step8d_log.tsv (file, row, exon, fix, columns, old, new, detail). Since 2026-12-01 the run
stops after writing the log when it holds any failure (FATAL: skip, *_fetch_failed, *_no_coords, reinsert_flank_mismatch).

Usage: python3 step8d_restore_projection_gaps.py <step8c_dir> <step1_dir> <bed> <focal_species> <hal> <out_dir> [file_list]
  file_list: optional text file with step 8c file names to process (test sets); others are not written.
Environment: HAL2FASTA (default /opt/cactus/cactus/bin/hal2fasta), WINDOW (10), MAXJUMP (50)
"""
import collections
import os
import subprocess
import sys
from collections import defaultdict

HAL2FASTA = os.environ.get("HAL2FASTA", "/opt/cactus/cactus/bin/hal2fasta")
WINDOW = int(os.environ.get("WINDOW", "10"))
MAXJUMP = int(os.environ.get("MAXJUMP", "50"))
REINSERT = os.environ.get("REINSERT", "0") == "1"
RC = str.maketrans("ACGTNacgtn", "TGCANtgcan")


FATAL = {"skip", "fix1_fetch_failed", "fix2s_no_coords", "reinsert_no_coords", "reinsert_fetch_failed", "reinsert_flank_mismatch",
         "reinsert_split_pad_no_coords"}


def die(m):
    sys.exit(f"ERROR: {m}")


def rc(s):
    return s.translate(RC)[::-1]


def read_aln(path):
    names, seqs, cur = [], {}, None
    for line in open(path):
        line = line.rstrip("\n")
        if line.startswith(">"):
            cur = line[1:].split()[0]
            names.append(cur)
            seqs[cur] = []
        elif cur:
            seqs[cur].append(line.strip())
    return names, {k: list("".join(v)) for k, v in seqs.items()}


def write_aln(path, names, seqs):
    with open(path, "w") as f:
        for n in names:
            s = "".join(seqs[n])
            f.write(f">{n}\n")
            for i in range(0, len(s), 60):
                f.write(s[i:i + 60] + "\n")


def read_maf(path, focal):
    blocks, cur = [], None
    for line in open(path):
        if line.startswith("a"):
            cur = {"ref": None, "rows": []}
            blocks.append(cur)
        elif line.startswith("s ") and cur is not None:
            f = line.split()
            name = f[1]
            if name.split(".")[0] == focal:
                if f[4] != "+" or "-" in f[6]:
                    die(f"{path}: focal row not + or gapped")
                cur["ref"] = (int(f[2]), f[6].upper())
            else:
                if int(f[3]) != len(f[6]) - f[6].count("-"):
                    die(f"{path}: block row {name} size {f[3]} != bases in its text (coordinates would not be contiguous)")
                cur["rows"].append(dict(name=name, start=int(f[2]), size=int(f[3]), strand=f[4], src=int(f[5]), seq=f[6].upper()))
    return [b for b in blocks if b["ref"]]


def load_bed(path):
    tx = defaultdict(list)
    for line in open(path):
        if line.startswith("#"):
            continue
        c = line.rstrip("\n").split("\t")
        if len(c) < 7:
            continue
        try:
            tx[c[6]].append((c[0], int(c[1]), int(c[2]), c[5]))
        except ValueError:
            continue
    return tx


_fetch_cache = {}


def fetch(genome, seq, start, length):
    key = (genome, seq, start, length)
    if key not in _fetch_cache:
        o = subprocess.run([HAL2FASTA, HAL, genome, "--sequence", seq, "--start", str(start), "--length", str(length)],
                           capture_output=True, text=True)
        if o.returncode != 0:
            _fetch_cache[key] = None
        else:
            _fetch_cache[key] = "".join(o.stdout.split("\n")[1:]).upper()
    return _fetch_cache[key]


def nw(a, b, match=2, mismatch=-3, gopen=-5, gext=-2):
    """Global affine alignment of a (species) vs b (focal); returns list of (ai or None, bj or None)."""
    n, m = len(a), len(b)
    NEG = -10 ** 9
    M = [[NEG] * (m + 1) for _ in range(n + 1)]
    X = [[NEG] * (m + 1) for _ in range(n + 1)]   # gap in b (a base vs nothing)
    Y = [[NEG] * (m + 1) for _ in range(n + 1)]   # gap in a
    M[0][0] = 0
    for i in range(1, n + 1):
        X[i][0] = gopen + (i - 1) * gext
    for j in range(1, m + 1):
        Y[0][j] = gopen + (j - 1) * gext
    for i in range(1, n + 1):
        for j in range(1, m + 1):
            s = match if a[i - 1] == b[j - 1] else mismatch
            M[i][j] = max(M[i - 1][j - 1], X[i - 1][j - 1], Y[i - 1][j - 1]) + s
            X[i][j] = max(M[i - 1][j] + gopen, X[i - 1][j] + gext, Y[i - 1][j] + gopen)
            Y[i][j] = max(M[i][j - 1] + gopen, Y[i][j - 1] + gext, X[i][j - 1] + gopen)
    i, j = n, m
    state = max((M[n][m], 0), (X[n][m], 1), (Y[n][m], 2))[1]
    path = []
    while i > 0 or j > 0:
        if state == 0:
            s = match if a[i - 1] == b[j - 1] else mismatch
            prev = M[i][j] - s
            path.append((i - 1, j - 1))
            i, j = i - 1, j - 1
            state = 0 if M[i][j] == prev else (1 if X[i][j] == prev else 2)
        elif state == 1:
            path.append((i - 1, None))
            prev = X[i][j]
            i -= 1
            state = 0 if M[i][j] + gopen == prev else (1 if X[i][j] + gext == prev else 2)
        else:
            path.append((None, j - 1))
            prev = Y[i][j]
            j -= 1
            state = 0 if M[i][j] + gopen == prev else (2 if Y[i][j] + gext == prev else 1)
    return path[::-1]


def dropped_runs(path):
    """Lengths of the runs of consecutive row bases the pairwise path leaves opposite no focal base (dropped)."""
    runs, k = [], 0
    for ai, bj in path:
        if ai is not None and bj is None:
            k += 1
        else:
            if k:
                runs.append(k)
            k = 0
    if k:
        runs.append(k)
    return runs


def fs_runs(row, pads):
    """Frameshifting gap runs of the row as step 9 will write it (padding columns removed; the focal has no gaps here)."""
    v = "".join(ch for c, ch in enumerate(row) if c not in pads)
    n, k = 0, 0
    for ch in v + "x":
        if ch == "-":
            k += 1
        else:
            n += k % 3 != 0
            k = 0
    return n


def process(fname, step8c, step1, bed, focal, out, log):
    names, seqs = read_aln(os.path.join(step8c, fname))
    stem = fname[:-4]
    toks = stem.split("_")
    tid = next((t for i in range(2, len(toks) - 3) for j in range(i + 1, len(toks) - 2)
                for t in ["_".join(toks[i:j])] if t in bed), None)
    if tid is None:
        log.append([fname, "", "", "skip", "", "", "", "transcript not in BED"])
        write_aln(os.path.join(out, fname), names, seqs)
        return
    ex = bed[tid]
    strand = ex[0][3]
    ex = sorted(ex, key=lambda e: e[1], reverse=(strand == "-"))
    fname_focal = next(n for n in names if n.split(".")[0] == focal)
    F = seqs[fname_focal]
    # exon blocks: MAF ref positions start..end (inclusive), alignment columns in exon order
    blocks_cols = []      # per exon: list of (col, refpos) in alignment order, plus padding col
    mafs = []
    off = 0
    focal_ok = True
    for chrom, s, e, _ in ex:
        p = os.path.join(step1, f"{focal}.{chrom}_{s}_{e}.txt")
        if not os.path.exists(p):
            focal_ok = False
            break
        mb = read_maf(p, focal)
        refseq = {}
        for b in mb:
            for k, ch in enumerate(b["ref"][1]):
                refseq[b["ref"][0] + k] = ch
        poss = sorted(x for x in refseq if s <= x <= e)
        if strand == "-":
            poss = poss[::-1]
        pad = (e in refseq)
        cols = [(off + k, x) for k, x in enumerate(poss)]
        off += len(poss)
        blocks_cols.append(dict(chrom=chrom, s=s, e=e, cols=cols, pad=pad, refseq=refseq))
        mafs.append(mb)
    if focal_ok:
        exp = "".join((refseq_b["refseq"][x] if strand == "+" else refseq_b["refseq"][x].translate(RC))
                      for refseq_b in blocks_cols for _, x in refseq_b["cols"])
        focal_ok = exp == "".join(c for c in F if c != "-").upper() and off == len(F)
    if not focal_ok:
        log.append([fname, "", "", "skip", "", "", "", "focal_mismatch"])
        write_aln(os.path.join(out, fname), names, seqs)
        return
    seqs = {k: list(v) for k, v in seqs.items()}
    ins_at = {}           # version 5: column -> {row: bases inserted just before that column}
    pads, split_pads = set(), []
    for eb in blocks_cols:
        if eb["pad"]:
            pc = eb["cols"][-1][0] if strand == "+" else eb["cols"][0][0]
            pads.add(pc)
            if any(c2 == eb["chrom"] and s2 == eb["e"] + 1 for c2, s2, _, _ in ex):
                split_pads.append(pc)
    for n in names:
        if n == fname_focal:
            continue
        genome, contig = (n.split(".", 1) + [""])[:2]
        row = seqs[n]
        orig = list(row)
        colgen = {}       # column -> (strand, MAF coordinate on that strand) of the row base, from the step 1 blocks
        srclen = {}       # (strand) -> contig length (MAF srcSize) of the row's blocks
        # ---------- fix 1 ----------
        for xi, (eb, mb) in enumerate(zip(blocks_cols, mafs)):
            pos2col = {x: c for c, x in eb["cols"]}
            used = []
            for b in mb:
                rs = b["ref"][0]
                for r in b["rows"]:
                    if r["name"] != n:
                        continue
                    ok, nb = True, 0
                    for k, ch in enumerate(r["seq"]):
                        c = pos2col.get(rs + k)
                        if c is None:
                            continue
                        rowch = row[c].upper()
                        want = ch if strand == "+" else ch.translate(RC)
                        if rowch != want:
                            ok = False
                            break
                        nb += ch != "-"
                    if ok and nb > 0:
                        used.append((rs, len(r["seq"]), r))
                        off = 0
                        for k, ch in enumerate(r["seq"]):
                            if ch == "-":
                                continue
                            c = pos2col.get(rs + k)
                            if c is not None:
                                colgen[c] = (r["strand"], r["start"] + off)
                            off += 1
                        srclen[r["strand"]] = r["src"]
                        break
            used.sort(key=lambda t: t[0])
            # version 5: with REINSERT=1 fix 1 is not run; reinsert_row fills the same gaps with the row's own skipped bases from
            # exact MAF coordinates (fix 1's contiguity test compares text only and can accept wrong coordinates in homopolymers)
            for (ra, la, x), (rb, lb, y) in ([] if REINSERT else zip(used, used[1:])):
                if x["strand"] != y["strand"]:
                    continue
                jump = y["start"] - (x["start"] + x["size"])
                if jump <= 0 or jump > MAXJUMP:
                    continue
                if eb["pad"] and rb >= eb["e"]:
                    # the right block starts at the padding base (the focal intron's first base): the skipped bases may be the
                    # row's own intron (e.g. the G of its GT donor), never fill CDS columns with them
                    log.append([fname, n, xi, "fix1_exon_end", "", "", "", f"jump {jump}"])
                    continue
                lo, hi = ra + la - WINDOW, rb + WINDOW      # ref positions of the window (inclusive lo, exclusive hi)
                wpos = [p for p in range(lo, hi) if p in pos2col and pos2col[p] not in pads]   # padding columns never in the window
                if not wpos:
                    continue
                wcols = sorted(pos2col[p] for p in wpos)
                if not any(row[c] == "-" for c in wcols):
                    continue
                if x["strand"] == "+":
                    S = fetch(genome, contig, x["start"] + x["size"], jump)
                else:
                    S = fetch(genome, contig, x["src"] - y["start"], jump)
                    S = rc(S) if S else S
                if not S or len(S) != jump:
                    log.append([fname, n, xi, "fix1_fetch_failed", "", "", "", f"{genome}:{contig} jump {jump}"])
                    continue
                # window in MAF (+ ref) orientation
                ref_w = [p for p in range(lo, hi) if p in pos2col and pos2col[p] not in pads]
                fseq = "".join(eb["refseq"][p] for p in ref_w)

                def rowbase(p):
                    ch = row[pos2col[p]].upper()
                    return ch if strand == "+" else ch.translate(RC)
                left = "".join(rowbase(p) for p in ref_w if p < rb and rowbase(p) != "-")
                right = "".join(rowbase(p) for p in ref_w if p >= rb and rowbase(p) != "-")
                sseq = left + S + right
                xe = x["start"] + x["size"]
                glen = len(left) + jump + len(right)
                if x["strand"] == "+":
                    G = fetch(genome, contig, xe - len(left), glen)
                else:
                    G = fetch(genome, contig, x["src"] - (y["start"] + len(right)), glen)
                    G = rc(G) if G else G
                if xe - len(left) < 0 or G != sseq:
                    log.append([fname, n, xi, "fix1_not_contiguous", "", "", "", f"jump {jump} ({x['strand']})"])
                    continue
                path = nw(sseq, fseq)
                newb = {}
                for ai, bj in path:
                    if bj is not None:
                        newb[ref_w[bj]] = sseq[ai] if ai is not None else "-"
                old_gaps = sum(rowbase(p) == "-" for p in ref_w)
                new_gaps = sum(v == "-" for v in newb.values())
                if new_gaps >= old_gaps:
                    log.append([fname, n, xi, "fix1_not_better", "", "", "", f"jump {jump} old_gaps {old_gaps} new_gaps {new_gaps}"])
                    continue
                dropped = jump - (old_gaps - new_gaps)
                if dropped < 0:
                    die(f"{fname} {n}: negative dropped bases (jump {jump} old_gaps {old_gaps} new_gaps {new_gaps})")
                if dropped % 3 or any(r % 3 for r in dropped_runs(path)):
                    log.append([fname, n, xi, "fix1_frame", "", "", "",
                                f"jump {jump} old_gaps {old_gaps} new_gaps {new_gaps} dropped {dropped}"])
                    continue
                oldtxt = "".join(row[c] for c in wcols)
                trial = list(row)
                for p, ch in newb.items():
                    c = pos2col[p]
                    v = ch if strand == "+" else ch.translate(RC)
                    trial[c] = v.lower() if row[c].islower() and v != "-" else v
                if fs_runs(trial, pads) > fs_runs(row, pads):
                    log.append([fname, n, xi, "fix1_new_frameshift", f"{wcols[0]}-{wcols[-1]}", oldtxt,
                                "".join(trial[c] for c in wcols), f"jump {jump}"])
                    continue
                row[:] = trial
                # version 5: row bases of the new window take their genome coordinates from the contiguous segment G (= sseq)
                for c in wcols:
                    colgen.pop(c, None)
                for ai, bj in path:
                    if ai is not None and bj is not None:
                        colgen[pos2col[ref_w[bj]]] = (x["strand"], xe - len(left) + ai)
                log.append([fname, n, xi, "fix1", f"{wcols[0]}-{wcols[-1]}", oldtxt, "".join(row[c] for c in wcols),
                            f"jump {jump} ({x['strand']}) old_gaps {old_gaps} new_gaps {new_gaps} dropped {dropped}"])
        # ---------- fix 2 (split-model padding columns only) ----------
        for pc in split_pads:
            lo, hi = pc, pc
            while lo - 1 >= 0 and pc - (lo - 1) <= WINDOW and (lo - 1) not in pads:
                lo -= 1
            while hi + 1 < len(F) and (hi + 1) - pc <= WINDOW and (hi + 1) not in pads:
                hi += 1
            wcols = [c for c in range(lo, hi + 1) if c != pc]
            old_gaps = sum(row[c] == "-" for c in wcols)
            if old_gaps == 0:
                continue
            fseq = "".join(F[c].upper() for c in wcols)
            sseq = "".join(row[c].upper() for c in range(lo, hi + 1) if row[c] != "-")
            path = nw(sseq, fseq)
            trial = list(row)
            trial[pc] = "-"
            for ai, bj in path:
                if bj is not None:
                    c = wcols[bj]
                    v = sseq[ai] if ai is not None else "-"
                    trial[c] = v.lower() if row[c].islower() and v != "-" else v
            new_gaps = sum(trial[c] == "-" for c in wcols)
            oldtxt, newtxt = "".join(row[lo:hi + 1]), "".join(trial[lo:hi + 1])
            if new_gaps >= old_gaps:
                log.append([fname, n, "", "fix2s_not_better", f"{lo}-{hi}", oldtxt, newtxt, f"padding col {pc}"])
                continue
            if any(row[c] != orig[c] for c in range(lo, hi + 1)):
                log.append([fname, n, "", "fix2s_after_fix1", f"{lo}-{hi}", oldtxt, newtxt, f"padding col {pc}"])
                continue
            gc = [colgen.get(c) for c in range(lo, hi + 1) if row[c] != "-"]
            if any(x is None for x in gc) or len({x[0] for x in gc}) != 1:
                log.append([fname, n, "", "fix2s_no_coords", f"{lo}-{hi}", oldtxt, newtxt, f"padding col {pc}"])
                continue
            true_count = max(x[1] for x in gc) - min(x[1] for x in gc) + 1
            placed = len(wcols) - new_gaps
            if true_count < len(sseq):
                die(f"{fname} {n}: window spans {true_count} genome bases but holds {len(sseq)} row bases")
            dropped = true_count - placed
            if dropped % 3 or any(r % 3 for r in dropped_runs(path)):
                log.append([fname, n, "", "fix2s_frame", f"{lo}-{hi}", oldtxt, newtxt,
                            f"padding col {pc}, true_count {true_count} placed {placed}"])
                continue
            if fs_runs(trial, pads) > fs_runs(row, pads):
                log.append([fname, n, "", "fix2s_new_frameshift", f"{lo}-{hi}", oldtxt, newtxt, f"padding col {pc}"])
                continue
            row[:] = trial
            for c in range(lo, hi + 1):
                colgen.pop(c, None)
            for ai, bj in path:
                if ai is not None and bj is not None:
                    colgen[wcols[bj]] = gc[ai]
            log.append([fname, n, "", "fix2s", f"{lo}-{hi}", oldtxt, newtxt,
                        f"padding col {pc}, old_gaps {old_gaps} new_gaps {new_gaps} true_count {true_count} placed {placed}"])
        if REINSERT:
            reinsert_row(fname, n, genome, contig, row, colgen, srclen, blocks_cols, pads, set(split_pads), strand, ins_at, log)
    if ins_at:
        names_seqs = {}
        for n in names:
            new = []
            for c, ch in enumerate(seqs[n]):
                if c in ins_at:
                    m = max(len(v) for v in ins_at[c].values())
                    new.extend(ins_at[c].get(n, "").ljust(m, "-"))
                new.append(ch)
            names_seqs[n] = new
        widths = {len(v) for v in names_seqs.values()}
        if len(widths) != 1:
            die(f"{fname}: rows differ in length after reinsertion")
        seqs = names_seqs
    write_aln(os.path.join(out, fname), names, seqs)


def reinsert_row(fname, n, genome, contig, row, colgen, srclen, blocks_cols, pads, split, strand, ins_at, log):
    """Version 5 (2026-11-29): put back the row's own bases that focal projection dropped (hidden insertions). Between two
    consecutive row bases of one exon whose genome coordinates (step 1 MAF blocks, updated by fixes 1 and 2) skip k bases
    (1 <= k <= MAXJUMP, same strand), the k bases are read from the HAL; they first fill the row's gap columns between the two
    bases (from the left), so an adjacent deletion and insertion show only their net length, and the rest go into new columns
    (focal '-') just before the right-hand base. Joins touching a padding column are not used (the skipped bases may be intron),
    except split-model padding columns (the next CDS piece starts one genome base after the padding base): exons joined by one are
    treated as one stretch, the padding column itself is never filled, and a row base left in it (a real base between the two CDS
    pieces, which step 9 would delete with the column) is moved into an insertion column just before it when its coordinates fit."""
    groups = []
    for eb in blocks_cols:
        cs = sorted(c for c, _ in eb["cols"])
        if groups and (groups[-1][-1] in split or cs[0] in split):
            groups[-1].extend(cs)
        else:
            groups.append(cs)
    for xi, gcols in enumerate(groups):
        cols = [c for c in gcols if c not in pads or c in split]
        based = [c for c in cols if row[c] != "-"]
        for c1, c2 in zip(based, based[1:]):
            g1, g2 = colgen.get(c1), colgen.get(c2)
            if g1 is None or g2 is None:
                log.append([fname, n, xi, "reinsert_no_coords", f"{c1}-{c2}", "", "", ""])
                continue
            if g1[0] != g2[0]:
                log.append([fname, n, xi, "reinsert_strand_switch", f"{c1}-{c2}", "", "", ""])
                continue
            k = (g2[1] - g1[1] - 1) if strand == "+" else (g1[1] - g2[1] - 1)
            if k == 0:
                continue
            if k < 0:
                log.append([fname, n, xi, "reinsert_order", f"{c1}-{c2}", "", "", f"k {k}"])
                continue
            if k > MAXJUMP:
                log.append([fname, n, xi, "reinsert_large_skip", f"{c1}-{c2}", "", "", f"k {k}"])
                continue
            lo = min(g1[1], g2[1])          # MAF coordinate (row strand) of the left flank in MAF orientation
            if g1[0] == "+":
                seg = fetch(genome, contig, lo, k + 2)
            else:
                L = srclen[g1[0]]
                seg = fetch(genome, contig, L - (lo + k + 2), k + 2)
                seg = rc(seg) if seg else seg
            if not seg or len(seg) != k + 2:
                log.append([fname, n, xi, "reinsert_fetch_failed", f"{c1}-{c2}", "", "", f"{genome}:{contig} k {k}"])
                continue
            if strand == "-":
                seg = rc(seg)               # alignment orientation of a minus-strand focal gene
            f1, f2 = row[c1].upper(), row[c2].upper()
            if (seg[0] != f1 and "N" not in (seg[0], f1)) or (seg[-1] != f2 and "N" not in (seg[-1], f2)):
                log.append([fname, n, xi, "reinsert_flank_mismatch", f"{c1}-{c2}", f1 + f2, seg[0] + seg[-1], f"k {k}"])
                continue
            ins = seg[1:-1]
            gaps = [c for c in range(c1 + 1, c2) if c not in pads]
            nfill = min(len(gaps), k)
            for c, ch in zip(gaps[:nfill], ins[:nfill]):
                row[c] = ch
            rest = ins[nfill:]
            if rest:
                if n in ins_at.get(c2, {}):
                    die(f"{fname} {n}: two insertions before column {c2}")
                ins_at.setdefault(c2, {})[n] = rest
            log.append([fname, n, xi, "reinsert", f"{c1}-{c2}", "", ins,
                        f"k {k} gap_cols {len(gaps)} filled {nfill} inserted {len(rest)}"])
        for pc in [c for c in gcols if c in split and row[c] != "-"]:
            k = based.index(pc)
            nb = [based[j] for j in (k - 1, k + 1) if 0 <= j < len(based)]
            g = colgen.get(pc)
            if g is None or any(colgen.get(c) is None or colgen[c][0] != g[0] for c in nb):
                log.append([fname, n, xi, "reinsert_split_pad_no_coords", str(pc), row[pc], "", ""])
                continue
            ins_at.setdefault(pc, {})[n] = ins_at.get(pc, {}).get(n, "") + row[pc].upper()
            log.append([fname, n, xi, "reinsert_split_pad_base", str(pc), row[pc], "", "row base in a split-model padding column kept"])
            row[pc] = "-"


def main():
    global HAL
    if len(sys.argv) not in (7, 8):
        die(__doc__)
    step8c, step1, bedf, focal, HAL, out = sys.argv[1:7]
    for p in (step8c, step1, bedf, HAL):
        if not os.path.exists(p):
            die(f"missing {p}")
    if os.path.exists(out) and os.listdir(out):
        die(f"{out} exists and is not empty")
    os.makedirs(out, exist_ok=True)
    files = sorted(f for f in os.listdir(step8c) if f.endswith(".aln"))
    if len(sys.argv) == 8:
        want = {l.strip() for l in open(sys.argv[7]) if l.strip()}
        files = [f for f in files if f in want]
        if len(files) != len(want):
            die(f"{len(want) - len(files)} listed files not in {step8c}")
    bed = load_bed(bedf)
    log = []
    for k, f in enumerate(files, 1):
        process(f, step8c, step1, bed, focal, out, log)
        if k % 50 == 0:
            print(f"{k}/{len(files)}", file=sys.stderr)
    with open(os.path.join(out, "step8d_log.tsv"), "w") as fh:
        fh.write("file\trow\texon\tfix\tcolumns\told\tnew\tdetail\n")
        for r in log:
            fh.write("\t".join(map(str, r)) + "\n")
    if REINSERT:
        ri = [r for r in log if r[3] == "reinsert"]
        print(f"reinsert (REINSERT=1): {len(ri)} joins, {sum(len(r[6]) for r in ri)} bases put back; not used: " +
              ", ".join(f"{k} {sum(r[3] == k for r in log)}" for k in ("reinsert_large_skip", "reinsert_strand_switch",
                        "reinsert_no_coords", "reinsert_order", "reinsert_fetch_failed", "reinsert_flank_mismatch")))
    # 2026-12-01 (code review): a failure is no longer only logged. Files copied unchanged (skip: transcript not in BED, focal
    # row not equal to the step 1 MAF), genome fetches that failed, flanks that do not match and bases without MAF coordinates
    # stop the run, after the log is written (0 of each in the 11 T2T species, 2026-11-30)
    fatal = collections.Counter(r[3] for r in log if r[3] in FATAL)
    if fatal:
        die(f"step 8d failures {dict(fatal)}; see {out}/step8d_log.tsv")
    n1 = sum(r[3] == "fix1" for r in log)
    n2 = sum(r[3] == "fix2s" for r in log)
    rej = {k: sum(r[3] == k for r in log) for k in ("fix1_not_contiguous", "fix1_frame", "fix1_new_frameshift", "fix2s_frame", "fix2s_new_frameshift")}
    print(f"{len(files)} files; fix1 {n1}, fix2s {n2}; rejected {rej}; skipped "
          f"{sum(r[3] == 'skip' for r in log)}; see {out}/step8d_log.tsv")


if __name__ == "__main__":
    main()
