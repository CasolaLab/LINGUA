"""
test_merge_micro_introns.py - toy checks of scripts/merge_micro_introns.py and stage 4 scripts/remove_non_orf_focal.py (2026-11-30),
answers worked out by hand.

Toy genome chrT (60 bp). Transcripts:
  tP  + strand, exons [0,12) and [13,24): skips chrT[12] = 'C'; CDS in = ATGAAACCCGGG + TTTAAATAGXX... (see below)
  tM  - strand, exons [30,39) and [40,51): skips chrT[39]; on the minus strand the restored base sits after CDS position 11
  tT  + strand, exons [0,6), [8,12), [13,24): two micro-introns (2 bp + 1 bp) = 3 restored bases, frame shifted between them
  tN  + strand, one exon [0,24): no micro-intron, kept byte for byte
Needs samtools on PATH (or SAMTOOLS=...).
Usage: python LINGUA_t2t/stage3/tests/test_merge_micro_introns.py   (or pytest)
"""
import csv
import os
import shutil
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
S3 = os.path.join(os.path.dirname(HERE), "scripts")
S4 = os.path.join(os.path.dirname(os.path.dirname(HERE)), "4_enablers", "scripts")
SAM = os.environ.get("SAMTOOLS") or shutil.which("samtools")
RC = str.maketrans("ACGT", "TGCA")
#        0         1         2         3         4         5
#        0123456789012345678901234567890123456789012345678901234567890
G = "ATGAAACCCGGGCTTTAAATAGAAAACTACTATTTGTTTCAGGGTTTCATTTTTTTTT"
G = (G + "A" * 60)[:60]


def run(cmd):
    p = subprocess.run(cmd, capture_output=True, text=True)
    assert p.returncode == 0, p.stderr
    return p


def setup(d):
    ind = os.path.join(d, "in")
    os.makedirs(ind)
    open(os.path.join(ind, "genome.fna"), "w").write(">chrT\n" + G + "\n")
    run([SAM, "faidx", os.path.join(ind, "genome.fna")])
    bed = [("tP", "+", [(0, 12), (13, 24)]), ("tM", "-", [(30, 39), (40, 51)]), ("tT", "+", [(0, 6), (8, 12), (13, 24)]),
           ("tN", "+", [(0, 24)])]
    with open(os.path.join(ind, "Toy.bed"), "w") as fh:
        fh.write("#chrom\tchromStart\tchromEnd\tname\tscore\tstrand\tProteinID\n")
        for t, st, ex in bed:
            for s, e in ex:
                fh.write(f"chrT\t{s}\t{e}\t{t}__CDS_{s}_{e}\t0\t{st}\t{t}\n")
    cds = {}
    for t, st, ex in bed:
        s = "".join(G[a:b] for a, b in ex)
        cds[t] = s.translate(RC)[::-1] if st == "-" else s
    with open(os.path.join(ind, "cds.fna"), "w") as fh:
        for t in ("tP", "tM", "tT", "tN"):
            fh.write(f">{t}\n{cds[t]}\n")
    open(os.path.join(ind, "proteins.faa"), "w").write(">tP\nM\n")
    return ind, cds


def test_merge_and_orf_rule():
    assert SAM, "samtools not found"
    d = tempfile.mkdtemp()
    try:
        ind, cds_in = setup(d)
        out = os.path.join(d, "out")
        run([sys.executable, os.path.join(S3, "merge_micro_introns.py"), ind, out, "Toy", "--samtools", SAM])
        rows = {r["transcript"]: r for r in csv.DictReader(open(os.path.join(out, "micro_intron_merges.tsv")), delimiter="\t")}
        assert set(rows) == {"tP", "tM", "tT"}
        # tP: genome [0,24) in one exon, restored base chrT[12] = 'C' at CDS position 13
        assert rows["tP"]["restored_bases"] == "C" and rows["tP"]["restored_cds_pos"] == "13" and rows["tP"]["cds_len_out"] == "24"
        # tM: minus strand, restored base = complement of chrT[39] ('C' -> 'G'), after the 11 bases of exon [40,51)
        assert rows["tM"]["restored_bases"] == G[39].translate(RC) and rows["tM"]["restored_cds_pos"] == "12"
        # tT: 2 + 1 bp, restored at CDS 7-8 and 13 (6 bases, 2 restored, 4 bases, 1 restored)
        assert rows["tT"]["micro_intron_bp"] == "2,1" and rows["tT"]["restored_cds_pos"] == "7,13"
        assert rows["tT"]["cds_len_in"] == "21" and rows["tT"]["cds_len_out"] == "24"
        bed = [l.split("\t") for l in open(os.path.join(out, "Toy.bed")) if not l.startswith("#")]
        assert [(b[1], b[2]) for b in bed if b[6].strip() == "tP"] == [("0", "24")]
        assert [(b[1], b[2]) for b in bed if b[6].strip() == "tM"] == [("30", "51")]
        # cds: merged = genome over the merged exon; tN byte for byte
        seqs, k = {}, None
        for l in open(os.path.join(out, "cds.fna")):
            if l.startswith(">"):
                k = l[1:].strip()
                seqs[k] = ""
            else:
                seqs[k] += l.strip()
        assert seqs["tP"] == G[0:24] and seqs["tT"] == G[0:24] and seqs["tN"] == cds_in["tN"]
        assert seqs["tM"] == G[30:51].translate(RC)[::-1]
        # refuses to overwrite
        p = subprocess.run([sys.executable, os.path.join(S3, "merge_micro_introns.py"), ind, out, "Toy", "--samtools", SAM],
                           capture_output=True, text=True)
        assert p.returncode != 0
    finally:
        shutil.rmtree(d)


def test_remove_non_orf_focal():
    sys.path.insert(0, S4)
    import remove_non_orf_focal as R
    assert R.reasons("ATGAAATAG") == []
    assert R.reasons("ATGAAAGTAG") == ["length_not_multiple_of_3"]
    assert R.reasons("ATGTAAAAATAG") == ["in_frame_internal_stop"]
    assert R.reasons("ATGATAAAATAG") == []                 # TAA out of frame
    d = tempfile.mkdtemp()
    try:
        nd, ad = os.path.join(d, "nodes"), os.path.join(d, "aln")
        os.makedirs(nd)
        os.makedirs(ad)
        open(os.path.join(ad, "Toy_g1_c_1_9.aln"), "w").write(">Toy.c\nATG-AAATAG\n>N1.x\nATGCAAATAG\n")
        open(os.path.join(ad, "Toy_g2_c_1_10.aln"), "w").write(">Toy.c\nATGAAAGTAG\n>N1.x\nATGAAA-TAG\n")
        hdr = "geneID\tGene_type\tORF_Node\n"
        open(os.path.join(nd, "toy_nodes_summary_filtered.tsv"), "w").write(hdr + "g1\tDNG\tN1\ng2\tPDNG\tN1\n")
        run([sys.executable, os.path.join(S4, "remove_non_orf_focal.py"), nd, ad, "Toy", "toy"])
        kept = [r["geneID"] for r in csv.DictReader(open(os.path.join(nd, "toy_nodes_summary_filtered.tsv")), delimiter="\t")]
        rem = list(csv.DictReader(open(os.path.join(nd, "toy_non_orf_focal_removed.tsv")), delimiter="\t"))
        assert kept == ["g1"] and [(r["geneID"], r["reason"], r["focal_cds_len"]) for r in rem] == [("g2", "length_not_multiple_of_3", "10")]
        # nothing to remove: the table is not rewritten
        before = open(os.path.join(nd, "toy_nodes_summary_filtered.tsv"), "rb").read()
        run([sys.executable, os.path.join(S4, "remove_non_orf_focal.py"), nd, ad, "Toy", "toy"])
        assert open(os.path.join(nd, "toy_nodes_summary_filtered.tsv"), "rb").read() == before
    finally:
        shutil.rmtree(d)


def test_abutting_exons():
    # review 2026-11-30: exons with no gap (zero-length split) are joined with nothing to restore, not fetched as chrT:13-12
    d = tempfile.mkdtemp()
    try:
        ind = os.path.join(d, "in")
        os.makedirs(ind)
        open(os.path.join(ind, "genome.fna"), "w").write(">chrT\n" + G + "\n")
        run([SAM, "faidx", os.path.join(ind, "genome.fna")])
        bed = [("tZ", [(0, 6), (6, 12)]), ("tY", [(0, 6), (6, 12), (13, 24)])]
        with open(os.path.join(ind, "Toy.bed"), "w") as fh:
            fh.write("#chrom\tchromStart\tchromEnd\tname\tscore\tstrand\tProteinID\n")
            for t, ex in bed:
                for s, e in ex:
                    fh.write(f"chrT\t{s}\t{e}\t{t}__CDS_{s}_{e}\t0\t+\t{t}\n")
        open(os.path.join(ind, "cds.fna"), "w").write(f">tZ\n{G[:12]}\n>tY\n{G[:12] + G[13:24]}\n")
        open(os.path.join(ind, "proteins.faa"), "w").write(">tZ\nM\n>tY\nM\n")
        out = os.path.join(d, "out")
        run([sys.executable, os.path.join(S3, "merge_micro_introns.py"), ind, out, "Toy", "--samtools", SAM])
        rows = {r["transcript"]: r for r in csv.DictReader(open(os.path.join(out, "micro_intron_merges.tsv")), delimiter="\t")}
        assert set(rows) == {"tY"}                    # tZ has only a zero-length gap: kept as it is
        assert (rows["tY"]["micro_introns"], rows["tY"]["restored_bases"], rows["tY"]["restored_cds_pos"],
                rows["tY"]["exons_out"]) == ("1", "C", "13", "1")
        assert open(os.path.join(out, "Toy.bed")).read().count("tZ__CDS") == 2
    finally:
        shutil.rmtree(d)


def test_noncanonical_only():
    """--noncanonical-only (2026-12-01): an 11-bp GT-AG intron is kept as an intron and logged; a 2-bp gap is merged;
    with --min-canonical-intron 20 (2026-12-02) the 11-bp GT-AG gap is merged too"""
    assert SAM, "samtools not found"
    g = ("ATGAAA" + "GTAAGTTTCAG" + "CCCTAA" + "ATGCCC" + "TT" + "GGGTAA" + "A" * 20)
    d = tempfile.mkdtemp()
    try:
        ind = os.path.join(d, "in")
        os.makedirs(ind)
        open(os.path.join(ind, "genome.fna"), "w").write(">chrC\n" + g + "\n")
        run([SAM, "faidx", os.path.join(ind, "genome.fna")])
        bed = [("tC", [(0, 6), (17, 23)]), ("tX", [(23, 29), (31, 37)])]
        with open(os.path.join(ind, "Toy.bed"), "w") as fh:
            fh.write("#chrom\tchromStart\tchromEnd\tname\tscore\tstrand\tProteinID\n")
            for t, ex in bed:
                for a, b in ex:
                    fh.write(f"chrC\t{a}\t{b}\t{t}__CDS_{a}_{b}\t0\t+\t{t}\n")
        with open(os.path.join(ind, "cds.fna"), "w") as fh:
            for t, ex in bed:
                fh.write(f">{t}\n" + "".join(g[a:b] for a, b in ex) + "\n")
        open(os.path.join(ind, "proteins.faa"), "w").write(">tC\nMK\n")
        for flag, merged in (([], {"tC", "tX"}), (["--noncanonical-only"], {"tX"}),
                             (["--noncanonical-only", "--min-canonical-intron", "20"], {"tC", "tX"})):
            out = os.path.join(d, "out" + str(len(flag)))
            run([sys.executable, os.path.join(S3, "merge_micro_introns.py"), ind, out, "Toy", "--samtools", SAM] + flag)
            rows = {r["transcript"] for r in csv.DictReader(open(os.path.join(out, "micro_intron_merges.tsv")), delimiter="\t")}
            assert rows == merged, (flag, rows)
            exons = [l.split("\t")[1:3] for l in open(os.path.join(out, "Toy.bed")) if l.split("\t")[-1].strip() == "tC"]
            assert exons == ([["0", "23"]] if "tC" in merged else [["0", "6"], ["17", "23"]]), exons
        kept = list(csv.DictReader(open(os.path.join(d, "out1", "micro_introns_kept_canonical.tsv")), delimiter="\t"))
        assert [(k["transcript"], k["length"], k["splice_site"]) for k in kept] == [("tC", "11", "GT-AG")]
        assert not os.path.exists(os.path.join(d, "out0", "micro_introns_kept_canonical.tsv"))
        # with a 20 bp minimum the 11-bp GT-AG gap is merged and nothing is kept as canonical (2026-12-02)
        assert list(csv.DictReader(open(os.path.join(d, "out3", "micro_introns_kept_canonical.tsv")), delimiter="\t")) == []
    finally:
        shutil.rmtree(d)


if __name__ == "__main__":
    test_merge_and_orf_rule()
    test_remove_non_orf_focal()
    test_abutting_exons()
    test_noncanonical_only()
    print("ok")
