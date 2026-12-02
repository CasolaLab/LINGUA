#!/usr/bin/env python3
"""
prepare_species_inputs.py

Writes the exon list for step 1 and the reference CDS FASTA for one species, as the 2026-10-06 stage 3 runner did:
unique exon coordinates in BED order, and one CDS record per BED transcript in BED order (Phytozome CDS IDs that
carry a '.p' suffix the BED IDs lack are matched without it). Stops if a transcript has no CDS.

Repeated CDS IDs (2026-12-02): an ID can occur more than once with different sequences (39 IDs in the Aethionema arabicum
annotation). The record whose length equals the transcript's BED exon total is used (0-based BED lengths end - start; if no
record matches, 1-based lengths end - start + 1). When no record or more than one record matches, the last record is used,
as before. Before this, the last record was always used, and a wrong one made step 9 drop the gene
(BED_FNA_LENGTH_MISMATCH). Choices are listed in <ref_raw_out>.repeated_ids.tsv, written only when an ID repeats.
Transcripts whose ID is unique give exactly the output of the earlier version.

Usage: python3 prepare_species_inputs.py <bed> <cds_fasta> <coords_out> <n_exons_out> <ref_raw_out>
"""
import os
import sys


def pick(recs, lens):
    """record for a repeated ID: unique length match to the BED total (0-based, then 1-based), else the last record"""
    for n in lens:
        m = [r for r in recs if len("".join(r)) == n]
        if len(m) == 1:
            return m[0], f"length_match_{n}"
    return recs[-1], "last_record"


def main():
    if len(sys.argv) != 6:
        sys.exit(__doc__)
    bed, cds_src, coords_out, n_out, ref_out = sys.argv[1:]
    exons, tx = [], []
    seen_e, seen_t = set(), set()
    blen0, blen1 = {}, {}
    for line in open(bed):
        line = line.rstrip("\n")
        if line.startswith("#") or not line:
            continue
        f = line.split("\t")
        if len(f) < 7 or not f[1].strip().isdigit():   # header line without '#'
            continue
        if (f[0], f[1], f[2]) not in seen_e:
            seen_e.add((f[0], f[1], f[2]))
            exons.append((f[0], f[1], f[2]))
        if f[6] not in seen_t:
            seen_t.add(f[6])
            tx.append(f[6])
        blen0[f[6]] = blen0.get(f[6], 0) + int(f[2]) - int(f[1])
        blen1[f[6]] = blen1.get(f[6], 0) + int(f[2]) - int(f[1]) + 1
    with open(coords_out, "w") as out:
        out.write("seq\tstart\tstop\n")
        for e in exons:
            out.write("\t".join(e) + "\n")
    open(n_out, "w").write(str(len(exons)))
    recs, k = {}, None
    for line in open(cds_src):
        line = line.strip()
        if line.startswith(">"):
            k = line[1:].split()[0]
            recs.setdefault(k, []).append([])
        elif k:
            recs[k][-1].append(line)
    seqs, log = {}, []
    want = set(tx) | {t + ".p" for t in tx}
    for k, rs in recs.items():
        if len(rs) == 1 or k not in want:
            seqs[k] = rs[-1]
            continue
        t = k[:-2] if k not in seen_t and k.endswith(".p") else k
        seqs[k], why = pick(rs, (blen0[t], blen1[t]))
        log.append(f"{k}\t{len(rs)}\t{blen0[t]}\t{len(''.join(seqs[k]))}\t{why}")
    if not log and os.path.exists(ref_out + ".repeated_ids.tsv"):
        os.remove(ref_out + ".repeated_ids.tsv")   # a log from an earlier run of this work folder (audit 2026-12-02)
    if log:
        with open(ref_out + ".repeated_ids.tsv", "w") as out:
            out.write("cds_id\trecords\tbed_length_0based\tchosen_length\tchoice\n" + "".join(x + "\n" for x in log))
        print(f"repeated CDS IDs: {len(log)} (chosen by BED length: {sum(1 for x in log if 'length_match' in x)}); "
              f"see {ref_out}.repeated_ids.tsv")
    for t in tx:
        if t not in seqs and t + ".p" in seqs:
            seqs[t] = seqs[t + ".p"]
    absent = [t for t in tx if t not in seqs]
    if absent:
        sys.exit(f"{len(absent)} transcripts missing from the CDS FASTA, e.g. {absent[:3]}")
    with open(ref_out, "w") as out:
        for t in tx:
            out.write(f">{t}\n{''.join(seqs[t])}\n")
    print(f"prepared: {len(exons)} exons for {len(tx)} transcripts")


if __name__ == "__main__":
    main()
