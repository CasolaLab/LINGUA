#!/usr/bin/env python3
"""
orf_length_node.py  (stage 4, step 4b; method option orf_test = "length")

Replace the tBLASTn-based ancestral ORF presence of step 4 with a length-based test (his principle:
ORF length matters far more than protein conservation). For every locus and every ancestor
(N label) in the stage 3 alignment, the longest ORF in the three forward frames of the ancestor's
gap-free row is found, starting at ATG or at the focal gene's own first codon (so annotated non-ATG
starts such as CUG are honoured) and ending at the first stop. The ancestor has the ORF when that
ORF is >= MIN_LEN % of the focal CDS length and spans >= MIN_COV % of the focal CDS positions. No
identity cutoff, any frame.

Rewrites ANCSEQ_TSV (same columns: geneID, Node_AncSeq_ORF = oldest focal-lineage ancestor with the
ORF or <focal>-specific, then one 0/1 column per ancestor), keeping the step 4 table as
<name>.tblastn.tsv (read from there on reruns), and writes <name>.orf_length_details.tsv with, per
locus and ancestor, the ORF length %, coverage %, in-frame % of the row (longest unbroken focal-frame stretch) and
in-frame % of the ORF (share of the focal CDS that the ORF reads in the focal frame). With orf_min_in_frame the
call also needs the ORF itself to be mostly in the focal frame (orf_frame_measure "orf", the default since
2026-11-14), or, with orf_frame_measure "row", the row stretch to reach the cutoff (the 2026-11-13 runs).
orf_frame_measure "contiguous" (T2T, 2026-11-15, his decision: disablers are the main signal of de novo birth, focal-frame
conservation decides whether an ancestor still has the ORF): the ancestor has the ORF when, from a start codon (ATG or the
focal first codon) read in the focal frame (the row bases aligned to one focal codon), the focal frame runs unbroken by a
stop codon or a frameshifting gap over >= orf_min_in_frame % of the focal CDS positions, and that stretch holds row bases
(not '-' or N) at >= MIN_LEN % of the focal CDS positions. Pieces of the focal frame separated by a frameshift are never
added together. Breaks are those of in_frame_pct (the focal stop codon itself is not a break).

Usage: python3 orf_length_node.py ANCSEQ_TSV ALN_DIR --focal-species Homo_sapiens
                                  [--min-len 80] [--min-cov 80]
"""
import argparse
import csv
import glob
import os
import shutil
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import lingua_config as cfg  # noqa: E402
from filter_enabler_events import compensated_positions  # noqa: E402

STOP = {"TAA", "TAG", "TGA"}


def die(m):
    sys.exit(f"ERROR: {m}")


def read_aln(path):
    rows, k = {}, None
    for line in open(path):
        line = line.strip()
        if line.startswith(">"):
            k = line[1:].split(".")[0]
            rows.setdefault(k, "")
        elif k:
            rows[k] += line.upper()
    return rows


def longest_orf(row, starts, count_stop=False):
    """Longest ORF of the 3 forward frames of the gap-free row: (length in nt, first column, last column).
    count_stop (method option orf_count_stop): an ORF ended by a stop codon includes it, as the focal CDS length
    does, so an ORF identical to the focal one scores 100% (without it, (L - 3) / L)."""
    cols = [i for i, c in enumerate(row) if c != "-"]
    s = "".join(row[i] for i in cols)
    best = (0, None, None)
    for f in range(3):
        i = f
        while i + 3 <= len(s):
            if s[i:i + 3] in starts:
                j = i
                while j + 3 <= len(s) and s[j:j + 3] not in STOP:
                    j += 3
                k = j + 3 if count_stop and j + 3 <= len(s) else j
                if k - i > best[0]:
                    best = (k - i, cols[i], cols[k - 1])
                i = j + 3
            else:
                i += 3
    return best


def all_orfs(row, starts, count_stop=False):
    """Every ORF of the 3 forward frames of the gap-free row, as (length in nt, first column, last column, columns of
    the first base of each codon); an ORF starts at the first start codon after the previous stop of its frame."""
    cols = [i for i, c in enumerate(row) if c != "-"]
    s = "".join(row[i] for i in cols)
    out = []
    for f in range(3):
        i = f
        while i + 3 <= len(s):
            if s[i:i + 3] in starts:
                j = i
                while j + 3 <= len(s) and s[j:j + 3] not in STOP:
                    j += 3
                k = j + 3 if count_stop and j + 3 <= len(s) else j
                if k > i:
                    out.append((k - i, cols[i], cols[k - 1], [cols[x] for x in range(i, k - 2, 3)]))
                i = j + 3
            else:
                i += 3
    return out


def orf_call(ref, row, min_len, min_cov, min_in_frame=0.0, count_stop=False, measure="orf"):
    """Step 4b ORF call of one ancestral row. Returns (has_orf, length %, coverage %, in-frame % of the row,
    in-frame % of the ORF), the last four for the ORF that decided the call (the longest ORF when none passes).
    measure "orf" (default; fix 2026-11-14): an ORF counts when it passes the length and coverage tests AND reads at
    least min_in_frame % of the focal CDS in the focal frame (its codons start on focal codon boundaries); every
    ORF is tried, so a long ORF in another frame no longer hides a shorter one in the focal frame. measure "row" (the
    2026-11-13 runs): the longest ORF passes length and coverage and, separately, the longest unbroken focal-frame
    stretch of the row (in_frame_pct, not tied to that ORF) is >= min_in_frame %. measure "contiguous" (T2T 2026-11-15):
    see focal_frame_orf; min_cov is not used (the stretch span is the coverage)."""
    hcols = [i for i, c in enumerate(ref) if c != "-"]
    n = len(hcols)
    pos = {c: p for p, c in enumerate(hcols)}
    inf = in_frame_pct(ref, row)

    def score(o):
        L, c0, c1, codons = o
        cov = 100.0 * sum(1 for i in hcols if c0 <= i <= c1) / n
        fr = 100.0 * 3 * sum(1 for c in codons if c in pos and pos[c] % 3 == 0) / n
        return 100.0 * L / n, cov, fr

    starts = {"ATG", "".join(ref[hcols[k]] for k in range(3))}
    orfs = sorted(all_orfs(row, starts, count_stop), key=lambda o: -o[0])
    if measure == "contiguous":
        # (has, length % = row bases in the stretch, coverage % = stretch span, row in-frame %, stretch span %)
        has, span, bases = focal_frame_orf(ref, row, starts, min_in_frame, min_len)
        return has, bases, span, inf, span
    if not orfs:
        return False, 0.0, 0.0, inf, 0.0
    if measure == "row":
        lp, cov, fr = score(orfs[0])
        return lp >= min_len and cov >= min_cov and inf >= min_in_frame, lp, cov, inf, fr
    if measure != "orf":
        die(f"orf_frame_measure must be orf, row or contiguous, not {measure}")
    for o in orfs:
        lp, cov, fr = score(o)
        if lp >= min_len and cov >= min_cov and fr >= min_in_frame:
            return True, lp, cov, inf, fr
    lp, cov, fr = score(orfs[0])
    return False, lp, cov, inf, fr


def in_frame_pct(ref, row):
    """Longest stretch of the focal CDS with no stop in focal codon columns and no frameshifting
    gap run, as % of the CDS (same measure as frame_check_orf_nodes.py)."""
    cols = [i for i, c in enumerate(ref) if c != "-"]
    n = len(cols)
    cuts = set()
    for k in range(0, n - 3 - (n % 3), 3):
        if "".join(row[cols[k + j]] for j in range(3)) in STOP:
            cuts.add(k + 1)
    i, refpos = 0, 0
    while i < len(ref):
        if ref[i] != "-":
            refpos += 1
        if ref[i] != "-" and row[i] == "-":
            j, k = i, 0                          # 2026-11-29: counted in focal positions, through columns where both are gaps
            while j < len(ref) and row[j] == "-":
                k += ref[j] != "-"
                j += 1
            if k % 3:
                cuts.add(refpos)
            refpos += k - 1
            i = j
            continue
        if ref[i] == "-" and row[i] != "-":
            j, k = i, 0                          # 2026-11-29: all row bases of the focal-gap block
            while j < len(ref) and ref[j] == "-":
                k += row[j] != "-"
                j += 1
            if k % 3:
                cuts.add(refpos)
            i = j
            continue
        i += 1
    best, prev = 0, 0
    for c in sorted(cuts):
        best = max(best, c - 1 - prev)
        prev = c
    return 100.0 * max(best, n - prev) / n


def frame_breaks(ref, row, comp_w=None, comp_scope=None):
    """Focal CDS positions where the focal frame of `row` breaks (contiguous measure): the first base of a stop codon read in
    the focal frame (the focal terminal codon excepted), the first focal position of a row gap run whose length is not a
    multiple of 3, and the focal position before a row insertion (bases in focal-gap columns) not a multiple of 3. The same
    rules as in_frame_pct, written separately (in_frame_pct counts gaps and insertions the same way since 2026-11-29).
    Option orf_ignore_compensated_indels (T2T 2026-12-01, his decision): the frameshifts of a stretch that returns to the frame the
    row had just before it within compensated_indel_window focal positions with no stop codon in the row's own codons there
    (filter_enabler_events.local_stretches / compensated_positions, the step 6b rule) are not breaks, and focal-frame stops read inside that stretch's
    codons are not breaks either (the row's own codons there were read and hold none). With compensated_indel_scope "insertions"
    only stretches made of insertions alone are skipped. comp_w / comp_scope override the options (tests)."""
    if comp_w is None:
        comp_w = int(cfg.opt("compensated_indel_window", 0) or 0) if cfg.opt("orf_ignore_compensated_indels") else 0
    if comp_scope is None:
        comp_scope = cfg.opt("compensated_indel_scope", "insertions")
    cols = [i for i, c in enumerate(ref) if c != "-"]
    n = len(cols)
    cuts = set()
    # T2T 2026-11-29 (stage 3 REINSERT=1 puts the rows' hidden insertions back as focal-gap columns). Stops inside in-frame
    # insertions: the row bases are grouped by focal codon over ALL alignment columns from the codon's first to its last focal column
    # (so every insertion inside the codon belongs to it), and the insertion columns between two focal codons form a group of their own.
    # A group holding inserted bases, all of its insertion runs multiples of 3 (a frameshifting run is a break below anyway) and no row
    # gap, is read as codons; a stop breaks the frame at the focal position before its first insertion. A focal codon holding an
    # insertion is not read on its focal columns alone. Alignments without focal-gap columns give exactly the earlier result.
    def ins_runs(c0, c1):
        # one run = the row bases of one block of focal-gap columns (gap columns of this row inside the block, which belong to
        # other rows' insertions, do not split it)
        runs, k = [], 0
        for c in range(c0, c1):
            if ref[c] == "-":
                k += row[c] != "-"
            elif k:
                runs.append(k)
                k = 0
        return runs + ([k] if k else [])

    split_codons, ins_stops = set(), set()
    groups = []                                      # (first col, last col + 1, focal position before the group's insertion)
    for k in range(0, n - 2, 3):
        groups.append((cols[k], cols[k + 2] + 1, k + 1))
        nxt = cols[k + 3] if k + 3 < n else len(ref)
        groups.append((cols[k + 2] + 1, nxt, k + 3))
    if cols and cols[0] > 0:
        groups.append((0, cols[0], 0))
    for c0, c1, kpos in groups:
        runs = ins_runs(c0, c1)
        if not runs:
            continue
        if ref[c0] != "-":
            split_codons.add(kpos)                   # focal codon kpos..kpos+2 holds an insertion
        if any(r % 3 for r in runs):
            continue
        bases = [row[c] for c in range(c0, c1)]
        first_ins = next(c for c in range(c0, c1) if ref[c] == "-" and row[c] != "-")
        p = sum(1 for c in range(first_ins) if ref[c] != "-")      # focal positions before the first insertion
        if any(ref[c] != "-" and row[c] == "-" for c in range(c0, c1)):
            continue
        seq = "".join(x for x in bases if x != "-")
        if any(seq[j:j + 3] in STOP for j in range(0, len(seq) - 2, 3)):
            # inside a focal codon: the codon is broken as a whole, as a plain stop codon is (cut at its first base; review
            # 2026-11-30, so that step 5a, which reports the stop at that codon, and this cut agree); between two focal codons:
            # the stretch ends at focal position p, before the insertion (= the next codon's first base, where step 5a reports it)
            ins_stops.add((kpos, True) if ref[c0] != "-" else (p + 1, False))   # (cut, inside a focal codon?)
    for k in range(0, n - 3 - (n % 3), 3):
        if k + 1 not in split_codons and "".join(row[cols[k + j]] for j in range(3)) in STOP:
            cuts.add(k + 1)
    # review 2026-11-30: the focal terminal codon region is never a break, also when inserted bases form the stop there
    ins_cuts = {c for c, _ in ins_stops if c - 1 < n - 3 - (n % 3)}
    cuts |= ins_cuts
    # Gap runs (fix 2026-11-29): a row deletion is counted in focal positions and runs on through focal-gap columns where this row
    # also has a gap (other rows' insertions); it ends at the next row base, focal or inserted. An insertion is all row bases of
    # one block of focal-gap columns. Without focal-gap columns this is exactly the earlier rule.
    shifts = []                                      # (cut position, indel position as in row_indels, insertion?)
    refpos, i = 0, 0
    while i < len(ref):
        if ref[i] != "-":
            refpos += 1
            if row[i] == "-":
                j, k = i, 0
                while j < len(ref) and row[j] == "-":
                    k += ref[j] != "-"
                    j += 1
                if k % 3:
                    shifts.append((refpos, refpos, False))
                refpos += k - 1
                i = j
                continue
        elif row[i] != "-":
            j, k = i, 0
            while j < len(ref) and ref[j] == "-":
                k += row[j] != "-"
                j += 1
            if k % 3:
                shifts.append((refpos + 1, refpos + 0.5, True))   # insertion after focal position refpos: the stretch ends at refpos
            i = j
            continue
        i += 1
    good = compensated_positions(ref, row, comp_w) if comp_w and shifts else {}
    if comp_scope != "all":
        dels = {at for _, at, ins in shifts if not ins}
        bad_spans = {good[at] for at in dels if at in good}
        good = {at: sp for at, sp in good.items() if sp not in bad_spans}
    spans = set(good.values())
    # focal-frame stops in a compensated stretch's codons, and stops read in inserted bases lying inside it (an insertion between codons
    # after focal p: cs - 1 <= p <= end), are no breaks: the row's own codons there were read and hold no stop
    between = {c for c, inside in ins_stops if not inside} - {c for c in cuts if c not in ins_cuts}
    cuts = {c for c in cuts if not any((a <= c <= b) or (c in between and a - 1 <= c - 1 <= b) for a, b in spans)}
    for cut, at, ins in shifts:
        if at not in good:
            cuts.add(cut)
    return sorted(cuts)


def codon_read(ref, row, cols, k):
    """The row's codon at the focal codon whose first focal base is cols[k] (k 0-based, a multiple of 3): the triplet on its three
    focal columns, or, when the row has bases in focal-gap columns inside the codon (stage 3 REINSERT=1), the first three row bases
    over cols[k]..cols[k+2] if every inserted run is a multiple of 3 and the three focal bases are present; None when it cannot be
    read (frameshifting insertion or a row gap). Shared by the ORF test and step 5b (review 2026-11-30: the ORF test read a start
    codon split by an insertion on its focal columns, step 5b over the row bases, so one row could be ORF-bearing and a carrier)."""
    c0, c2 = cols[k], cols[k + 2]
    runs, n = [], 0
    for c in range(c0, c2 + 1):
        if ref[c] == "-":
            n += row[c] != "-"
        elif n:
            runs.append(n)
            n = 0
    if not runs:
        return "".join(row[cols[k + j]] for j in range(3))
    if any(r % 3 for r in runs) or any(row[cols[k + j]] == "-" for j in range(3)):
        return None
    return "".join(x for x in row[c0:c2 + 1] if x != "-")[:3]


def start_read(ref, row, cols, k, starts):
    """(codon, slid) for a candidate start at the focal codon whose first focal base is cols[k]: codon_read, or (T2T 2026-12-01,
    his decision) when that is not a start, the row has its three focal bases and bases inserted inside the codon, and the row bases
    over cols[k]..cols[k+2] END in a start codon, that codon with slid = True: the inserted bases can slide to before the codon
    (same row sequence, gap placed differently; e.g. AT + TTTAAGCCTCCACTCTAT + G = ATTTTAAGCCTCCACTCT + ATG), so they lie upstream
    of the start and are neither a split start nor, for an ORF starting here, a frameshift."""
    cod = codon_read(ref, row, cols, k)
    if cod in starts:
        return cod, False
    c0, c2 = cols[k], cols[k + 2]
    if any(row[cols[k + j]] == "-" for j in range(3)) or not any(ref[c] == "-" and row[c] != "-" for c in range(c0, c2 + 1)):
        return cod, False
    tail = "".join(x for x in row[c0:c2 + 1] if x != "-")[-3:]
    return (tail, True) if tail in starts else (cod, False)


def focal_frame_orf(ref, row, starts, min_span, min_bases):
    """Contiguous measure. Returns (has_orf, span %, bases %) of the best focal-frame ORF of `row`: for every focal codon whose
    three aligned row bases form a start codon, the stretch runs from its first base to the base before the next break
    (frame_breaks), or to the CDS end; span = stretch length, bases = row bases (not '-' or N) inside it, both as % of the
    focal CDS. has_orf when some stretch reaches min_span and min_bases; else the longest stretch is reported."""
    cols = [i for i, c in enumerate(ref) if c != "-"]
    n = len(cols)
    cuts = frame_breaks(ref, row)
    based = [0]
    for c in cols:
        based.append(based[-1] + (row[c] not in "-N"))
    best = (False, 0.0, 0.0)
    for k in range(0, n - 2, 3):
        cod, slid = start_read(ref, row, cols, k, starts)
        if cod not in starts:
            continue
        s = k + 1
        # a slid start: the insertions inside this codon lie before it, so their cuts (at s + 1 or s + 2) do not end its stretch
        nxt = [c for c in cuts if c > (s + 2 if slid else s)]
        end = nxt[0] - 1 if nxt else n
        span = 100.0 * (end - s + 1) / n
        bases = 100.0 * (based[end] - based[s - 1]) / n
        ok = span >= min_span and bases >= min_bases
        if ok and not best[0]:
            best = (True, span, bases)
        elif ok == best[0] and span > best[1]:
            best = (ok, span, bases)
    return best


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("ancseq")
    ap.add_argument("aln_dir")
    ap.add_argument("--focal-species", required=True)
    ap.add_argument("--min-len", type=float, default=80.0)
    ap.add_argument("--min-cov", type=float, default=80.0)
    a = ap.parse_args()
    F = a.focal_species
    backup = a.ancseq[:-4] + ".tblastn.tsv"
    details = a.ancseq[:-4] + ".orf_length_details.tsv"
    if not os.path.exists(backup):
        if not os.path.exists(a.ancseq):
            die(f"not found: {a.ancseq}")
        shutil.copy2(a.ancseq, backup)
    src = list(csv.DictReader(open(backup), delimiter="\t"))
    if not src:
        die(f"empty: {backup}")
    fields = list(src[0].keys())
    nodes = [c for c in fields if c not in ("geneID", "Node_AncSeq_ORF")]
    lineage = sorted([n for n, c in cfg.NODE_CLADES.items() if F in c], key=lambda n: -len(cfg.NODE_CLADES[n]))
    spec = f"{F}-specific"
    min_inf = float(cfg.opt("orf_min_in_frame", 0) or 0)
    measure = cfg.OPTIONS.get("orf_frame_measure", "orf")  # absent = "orf", the fixed measure

    out, det = [], []
    changed, no_aln = 0, []
    for r in src:
        g = r["geneID"]
        gk = g[:-2] if g.endswith(".p") else g  # Phytozome IDs carry ".p" in the protein tables, not in alignments
        p = glob.glob(os.path.join(a.aln_dir, f"{F}_{gk}_*.aln"))
        if len(p) > 1:
            die(f"{len(p)} alignments for {g} in {a.aln_dir}")
        if not p:
            # stage 3 wrote no alignment for this locus, so step 4 searched nothing either: its row is kept as it is
            # (Brassicaceae 2026-11-13: 8 loci, all with an ORF in no ancestor); one with an ORF somewhere is an error
            if any(r[c] not in ("0", "0.0") for c in nodes):
                die(f"no alignment for {g} in {a.aln_dir}, but its step 4 row has an ORF in an ancestor")
            no_aln.append(g)
            out.append(dict(r))
            det.append({"geneID": g, "node": "NA", "row": "no_alignment", "orf_len_pct": "NA",
                        "orf_cov_pct": "NA", "in_frame_pct": "NA", "orf_in_frame_pct": "NA", "has_orf": "0"})
            continue
        aln = read_aln(p[0])
        ref = aln[F]
        hcols = [i for i, c in enumerate(ref) if c != "-"]
        n = len(hcols)
        starts = {"ATG", "".join(ref[hcols[k]] for k in range(3))}
        new = {"geneID": g}
        for node in nodes:
            row = aln.get(node)
            if row is None:
                new[node] = "0"
                det.append({"geneID": g, "node": node, "row": "absent", "orf_len_pct": "NA",
                            "orf_cov_pct": "NA", "in_frame_pct": "NA", "orf_in_frame_pct": "NA", "has_orf": "0"})
                continue
            # orf_min_in_frame (T2T 2026-11-13): the ancestral ORF counts only when it encodes mostly the same protein;
            # one definition of "ORF present" for dating, step 6c and step 7c. orf_frame_measure (2026-11-14) says how
            # the in-frame share is measured (see orf_call)
            has, lp, cov, inf, fr = orf_call(ref, row, a.min_len, a.min_cov, min_inf, cfg.opt("orf_count_stop"), measure)
            new[node] = "1" if has else "0"
            det.append({"geneID": g, "node": node, "row": "present", "orf_len_pct": f"{lp:.1f}",
                        "orf_cov_pct": f"{cov:.1f}", "in_frame_pct": f"{inf:.1f}", "orf_in_frame_pct": f"{fr:.1f}",
                        "has_orf": new[node]})
        new["Node_AncSeq_ORF"] = cfg.orf_node_from_cells(lambda x: new.get(x) == "1", lineage, spec)
        changed += new["Node_AncSeq_ORF"] != r["Node_AncSeq_ORF"]
        out.append(new)
    with open(a.ancseq, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, delimiter="\t")
        w.writeheader()
        w.writerows(out)
    with open(details, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(det[0]), delimiter="\t")
        w.writeheader()
        w.writerows(det)
    print(f"{os.path.basename(a.ancseq)}: length-based ORF test (>= {a.min_len:g}% length, >= {a.min_cov:g}% "
          f"coverage, any frame); ORF node changed for {changed} of {len(out)} loci"
          + (f"; {len(no_aln)} loci without an alignment kept as in step 4 ({', '.join(no_aln[:5])})" if no_aln else ""),
          file=sys.stderr)


if __name__ == "__main__":
    main()
