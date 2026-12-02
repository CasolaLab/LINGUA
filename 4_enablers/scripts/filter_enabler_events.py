#!/usr/bin/env python3
"""
filter_enabler_events.py  (stage 4, step 6b; method options drop_terminal_indels, homopolymer_needs_extant)

Remove indel events that are not evidence of a mutation from the step 6 event list before step 7 chooses enablers
(T2T mammals, his decisions 2026-11-12):
  drop_terminal_indels      an indel whose gap run, in any carrier ancestor, reaches the first or the last base of the
                            focal CDS: the ancestor has no aligned sequence there, so a deletion cannot be told from
                            unaligned flanking sequence (hand check: 4 of 4 such enabler events were unaligned starts;
                            enabler indels 1-8 nt from an end showed no excess over the background)
  homopolymer_needs_extant  an indel in a homopolymer (>= 4 identical bases within 4 nt of the event in the focal CDS, the
                            definition of annotate_evidence.py) counts only when an extant species on the side branch at one
                            of its carrier nodes (descendants of that node not descending from the next younger lineage
                            node) carries the same indel (same start, same length)
  homopolymer_support_any_outgroup  (with homopolymer_needs_extant) the supporting extant species may be any species outside
                            the clade of the lineage node just younger than the youngest carrier (i.e. outside the clade
                            that lacks the event), not only the carriers' side branches (his decision 2026-11-12; e.g. a gap
                            shared by goat and sheep supports a primate N2/N4 event when the root is not a carrier)
  compensated_indel_window  (T2T 2026-11-30, his request; W focal positions, 0/absent = off) an indel event whose frame change is
                            undone nearby in every carrier ancestor row (a deletion+insertion pair or a shifted gap, as Cactus places
                            the same bases on either side of a repeat): 2026-12-01, the event lies in a stretch of the row that returns
                            to the frame it had just before it within W focal positions and reads no stop codon in the row's own
                            codons there (local_stretches; the same definition as the ORF test with orf_ignore_compensated_indels). compensated_indel_scope "insertions" (default; insertion events, -p) or
                            "all" (deletions too). Indel positions: a deletion at its first focal position, counted in focal
                            positions through columns where both rows have gaps; an insertion (all row bases of one block of
                            focal-gap columns) at p + 0.5.
  indel_end_margin          (T2T 2026-11-30, his decision; N nt, 0/absent = off) an indel event at most N nt before the focal CDS end
                            (L - p <= N, p = the deletion's first focal position or the focal position before an insertion, L = focal
                            CDS length) is not evidence: a frameshift there changes only the last codons and the stop codon and cannot
                            disable an ORF (hand check 2026-11-30: insertions 6 and 22 nt before the stop codon).
  indel_end_margin_pct      (Brassicaceae 2026-12-01, his decision; P %, 0/absent = off) proportional version: an indel event is not
                            evidence when at least P % of the focal CDS lies upstream of it in frame (u >= P/100 * L, u = p - 1 for
                            a deletion starting at focal position p, u = p for an insertion after p). With P = 80 a frameshift that
                            leaves an 80 % ORF upstream cannot be what disabled the ORF under the 80 % ORF-length rule. A fixed
                            30 nt was 11-32 % of short Brassicaceae LSGs (hand check 2026-12-01). Reason "end_margin_pct".
  indel_end_margin_combine  "any" (default: each margin set removes on its own) or "all" (Brassicaceae default, his decision
                            2026-12-01: removed only when both indel_end_margin and indel_end_margin_pct hold, i.e. the window is
                            the smaller of N nt and (100 - P) % of the CDS; reason "end_margin_min"). On its own the 80 % rule
                            dropped 1,974 more events than 30 nt in genes of median 354 nt.
Stop events are not touched. The step 6 list is kept as all_indels_nodes_<F>.unfiltered.tsv (read from there on reruns) and
every removed event is written to indels_dir/removed_enabler_events_<F>.tsv with its reason.

Usage: python3 filter_enabler_events.py INDELS_DIR ALN_DIR --focal-species Homo_sapiens
"""
import argparse
import collections
import csv
import glob
import os
import shutil
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import lingua_config as cfg  # noqa: E402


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


def row_indels(ref, row):
    """[(position, signed length)]: deletion -L at its first focal position (runs on through columns where ref and row are both
    gaps), insertion +k at p + 0.5 (k = row bases in one block of focal-gap columns after focal position p)."""
    out, q, i, n = [], 0, 0, len(ref)
    while i < n:
        if ref[i] != "-":
            q += 1
            if row[i] == "-":
                j, L = i, 0
                while j < n and row[j] == "-":
                    L += ref[j] != "-"
                    j += 1
                out.append((q, -L))
                q += L - 1
                i = j
                continue
            i += 1
            continue
        j = i
        while j < n and ref[j] == "-":
            j += 1
        k = sum(row[x] != "-" for x in range(i, j))
        if k:
            out.append((q + 0.5, k))
        i = j
    return out


STOPS = {"TAA", "TAG", "TGA"}


def local_stretches(ref, row, W):
    """Locally compensated frameshifts of a row (T2T 2026-12-01). The row's indels (row_indels, alignment order) are scanned from the
    left: a frameshifting indel X opens a stretch that closes at the first later indel Y within W focal positions of X such that X..Y
    together change the length by a multiple of 3 (the row is back in the frame it had just before X, whatever that frame was: rows
    already shifted by a distant indel are judged locally). The stretch is stop-free when the row's own bases over the focal codons it
    touches (from the codon holding X to the codon holding Y; inserted bases after the focal base before that first codon included;
    after a closing insertion that follows a codon end, the next codon too), read as codons from the first codon's first base, hold no
    stop codon (the focal terminal codon excepted) and are a multiple of 3. Codons wholly before X (no base inserted by X and no base
    after it) are not checked and are not in the span (2026-12-01, refinement b: a stop there is a substitution, read as its own stop
    event and ORF break). Scanning resumes after Y; an X with no such Y, or whose stretch reads a stop, is not compensated and scanning
    resumes at the next indel.
    Returns [(X position, Y position, [(position, length)...], (first, last focal position of the shifted codons))] for the
    compensated (closed, stop-free) stretches; positions as in row_indels."""
    cols = [i for i, c in enumerate(ref) if c != "-"]
    n = len(cols)
    ids = row_indels(ref, row)
    out, i = [], 0
    while i < len(ids):
        o, L0 = ids[i]
        if L0 % 3 == 0:
            i += 1
            continue
        tot, j = L0, None
        for k in range(i + 1, len(ids)):
            if ids[k][0] - o > W:
                break
            tot += ids[k][1]
            if tot % 3 == 0:
                j = k
                break
        if j is None:
            i += 1
            continue
        c, Lc = ids[j]
        first = int(o) if o == int(o) else max(1, int(o))           # insertion after p: the codon holding p
        cs = 3 * ((first - 1) // 3) + 1
        # the row's own bases from the first base of codon cs on, as (focal coordinate, base): focal q -> q, inserted after q -> q + .5
        q = cs - 1
        seq = []
        for x in range(cols[cs - 2] + 1 if cs > 1 else 0, len(ref)):
            if ref[x] != "-":
                q += 1
            if row[x] != "-":
                seq.append((q if ref[x] != "-" else q + 0.5, row[x]))
        # shifted bases end before the closing deletion's first position, or with the closing insertion's last base
        last = max((k for k, (cq, _) in enumerate(seq) if (cq < c if Lc < 0 else cq <= c)), default=-1)
        term = n - 3 - (n % 3) + 1                                   # first focal position of the terminal codon region
        # 2026-12-01 (his decision, refinement b): only codons holding a shifted base are checked: a base inserted by X or any base
        # after X (coordinate >= X's position). A leading codon wholly before X reads the same with or without the indels; a stop
        # there is a stop event of its own and stays an ORF break, so it neither cancels the stretch nor lies in its span.
        u = 0
        while 3 * u + 2 < len(seq) and 3 * u <= last and all(cq < o for cq, _ in seq[3 * u:3 * u + 3]):
            u += 1
        stop = False
        for k in range(3 * u, last + 1, 3):
            cod = seq[k:k + 3]
            if len(cod) == 3 and not any(cq >= term for cq, _ in cod) and "".join(b for _, b in cod) in STOPS:
                stop = True
                break
        lastq = int(seq[last][0]) if last >= 0 else cs
        span = (cs + 3 * u, min(n, 3 * ((max(lastq, cs) - 1) // 3) + 3))
        if not stop:
            out.append((o, c, ids[i:j + 1], span))
            i = j + 1
        else:
            i += 1
    return out


def compensated_positions(ref, row, W):
    """{indel position: (first, last focal position of its stretch's codons)} for the indels of the row's compensated stretches
    (local_stretches). Shared by step 6b and the ORF test (orf_length_node.frame_breaks, option orf_ignore_compensated_indels)."""
    out = {}
    for o, c, members, span in local_stretches(ref, row, W):
        for at, L in members:
            out[at] = span
    return out


def compensated(ref, row, pos, W):
    """True when the indel event at pos (insertion: -p) lies in a compensated stretch of this row (local_stretches: the frame the
    row had just before the stretch is restored within W focal positions, with no stop codon in the row's own codons there;
    T2T 2026-12-01, replaces the pairwise rule of 2026-11-30, which called each indel of -1 +1 -1 compensated although the row
    stays out of frame after the third, and never read the codons between); None if the row has no such indel."""
    p = int(pos)
    at = (-p + 0.5) if p < 0 else p
    ins = p < 0
    if not any(x[0] == at and (x[1] > 0) == ins for x in row_indels(ref, row)):
        return None
    return at in compensated_positions(ref, row, W)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("indels_dir")
    ap.add_argument("aln_dir")
    ap.add_argument("--focal-species", required=True)
    ap.add_argument("--detail", default=None, help="indel detail table (default <indels_dir>/<F>_DNG_indels_summary.tsv)")
    a = ap.parse_args()
    F = a.focal_species
    terminal_on, homo_on = cfg.opt("drop_terminal_indels"), cfg.opt("homopolymer_needs_extant")
    any_outgroup = cfg.opt("homopolymer_support_any_outgroup")
    comp_w = int(cfg.opt("compensated_indel_window", 0) or 0)
    comp_scope = cfg.opt("compensated_indel_scope", "insertions")
    end_margin = int(cfg.opt("indel_end_margin", 0) or 0)
    end_pct = float(cfg.opt("indel_end_margin_pct", 0) or 0)
    if not 0 <= end_pct <= 100:
        die(f"indel_end_margin_pct must be 0-100, not {end_pct}")
    end_combine = cfg.opt("indel_end_margin_combine", "any")
    if end_combine not in ("any", "all"):
        die(f"indel_end_margin_combine must be any or all, not {end_combine}")
    if end_combine == "all" and not (end_margin and end_pct):
        die("indel_end_margin_combine all needs both indel_end_margin and indel_end_margin_pct")
    if comp_scope not in ("insertions", "all"):
        die(f"compensated_indel_scope must be insertions or all, not {comp_scope}")
    events_path = os.path.join(a.indels_dir, f"all_indels_nodes_{F}.tsv")
    backup = events_path[:-4] + ".unfiltered.tsv"
    detail_path = a.detail or os.path.join(a.indels_dir, f"{F}_DNG_indels_summary.tsv")
    for p in (detail_path, a.aln_dir):
        if not os.path.exists(p):
            die(f"not found: {p}")
    if not os.path.exists(backup):
        if not os.path.exists(events_path):
            die(f"not found: {events_path}")
        shutil.copy2(events_path, backup)
    events = list(csv.DictReader(open(backup), delimiter="\t"))
    fields = list(events[0].keys()) if events else ["geneID", "IndelStart_RefPos", "Nodes_indels"]

    detail = collections.defaultdict(list)
    for r in csv.DictReader(open(detail_path), delimiter="\t"):
        detail[(r["gff_transcriptID"], r["IndelStart_RefPos"])].append(r)
    lineage = sorted([n for n, c in cfg.NODE_CLADES.items() if F in c], key=lambda n: -len(cfg.NODE_CLADES[n]))
    species = set(cfg.SPECIES)

    def side_branch(node):
        i = lineage.index(node)
        younger = set(cfg.NODE_CLADES[lineage[i + 1]]) if i + 1 < len(lineage) else {F}
        return (set(cfg.NODE_CLADES[node]) - younger) & species

    def outside_non_carrier_clade(nodes):
        youngest = max((n for n in nodes if n in lineage), key=lineage.index)
        i = lineage.index(youngest)
        younger = set(cfg.NODE_CLADES[lineage[i + 1]]) if i + 1 < len(lineage) else {F}
        return species - younger

    cds_cache = {}

    aln_cache = {}

    def alignment(g):
        if g not in aln_cache:
            gk = g[:-2] if g.endswith(".p") else g
            p = glob.glob(os.path.join(a.aln_dir, f"{F}_{gk}_*.aln"))
            if len(p) != 1:
                die(f"{len(p)} alignments for {g} in {a.aln_dir}")
            aln_cache[g] = read_aln(p[0])
        return aln_cache[g]

    def focal_cds(g):
        if g not in cds_cache:
            gk = g[:-2] if g.endswith(".p") else g  # Phytozome IDs carry ".p" in the protein tables, not in alignments
            p = glob.glob(os.path.join(a.aln_dir, f"{F}_{gk}_*.aln"))
            if len(p) != 1:
                die(f"{len(p)} alignments for {g} in {a.aln_dir}")
            cds_cache[g] = read_aln(p[0])[F].replace("-", "")
        return cds_cache[g]

    kept, removed = [], []
    reasons = collections.Counter()
    for r in events:
        g, pos = r["geneID"], r["IndelStart_RefPos"]
        nodes = r["Nodes_indels"].split("|")
        rows = [x for x in detail.get((g, pos), []) if x["Species"] in nodes]
        if not rows:
            die(f"no step 14 detail rows for {g} at {pos} in {nodes}")
        why = []
        if terminal_on and any(int(x["IndelStart_RefPos"]) == 1 or int(x["IndelEnd_RefPos"]) == len(focal_cds(g))
                               for x in rows):
            why.append("terminal_gap")
        if homo_on:
            p = abs(int(pos))   # insertion events carry -p (inserted after focal position p): same window around p
            w = focal_cds(g)[max(0, p - 5):p + 4]
            if any(w[j:j + 4] == b * 4 for b in "ACGT" for j in range(len(w) - 3)):
                lens = {x["IndelLength"] for x in rows}
                carriers = {x["Species"] for x in detail[(g, pos)] if x["IndelLength"] in lens}
                if any_outgroup:
                    side = outside_non_carrier_clade(nodes)
                else:
                    side = set().union(*[side_branch(n) for n in nodes if n in lineage]) if nodes else set()
                if not carriers & side:
                    why.append("homopolymer_no_extant_support")
        hit_fixed = bool(end_margin) and len(focal_cds(g)) - abs(int(pos)) <= end_margin
        p = int(pos)
        hit_pct = bool(end_pct) and (-p if p < 0 else p - 1) * 100 >= end_pct * len(focal_cds(g))   # exact for any P (audit 2026-12-02)
        if end_combine == "all":
            if hit_fixed and hit_pct:
                why.append("end_margin_min")
        else:
            if hit_fixed:
                why.append("end_margin")
            if hit_pct:
                why.append("end_margin_pct")
        if comp_w and (comp_scope == "all" or int(pos) < 0):
            al = alignment(g)
            car = sorted({x["Species"] for x in rows})
            res = []
            for sp in car:
                if sp not in al:
                    die(f"carrier {sp} of {g} {pos} has no alignment row")
                v = compensated(al[F], al[sp], pos, comp_w)
                if v is None:
                    die(f"{g} {pos}: carrier {sp} has no such indel in the alignment")
                res.append(v)
            if res and all(res):
                why.append("compensated_nearby")
        if why:
            removed.append({**r, "reason": ",".join(why)})
            reasons[",".join(why)] += 1
        else:
            kept.append(r)
    with open(events_path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, delimiter="\t")
        w.writeheader()
        w.writerows(kept)
    with open(os.path.join(a.indels_dir, f"removed_enabler_events_{F}.tsv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields + ["reason"], delimiter="\t")
        w.writeheader()
        w.writerows(removed)
    assert len(kept) + len(removed) == len(events)
    print(f"{F}: {len(events)} indel events, {len(removed)} removed {dict(reasons)}, {len(kept)} kept", file=sys.stderr)


if __name__ == "__main__":
    main()
