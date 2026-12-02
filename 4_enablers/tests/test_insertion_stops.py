"""Stops inside in-frame insertions (focal-gap columns put back by stage 3 REINSERT=1), orf_length_node.frame_breaks (2026-11-29)."""
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "scripts"))
from orf_length_node import codon_read, focal_frame_orf, frame_breaks  # noqa: E402
from focal_frame_stops import focal_frame_stops  # noqa: E402
from add_start_codon_events import start_codon  # noqa: E402


def test_insertion_between_codons():
    ref = "ATGAAACCC---GGGTTTTAA"
    assert frame_breaks(ref, "ATGAAACCCTAGGGGTTTTAA") == [10]
    assert frame_breaks(ref, "ATGAAACCCGCAGGGTTTTAA") == []


def test_insertion_inside_codon():
    ref = "ATGAA---ACCCGGGTTTTAA"
    assert frame_breaks(ref, "ATGAATAGACCCGGGTTTTAA") == []      # AAT AGA
    assert frame_breaks(ref, "ATGAAATAGCCCGGGTTTTAA") == [4]     # AAA TAG: the focal codon 4-6 is broken as a whole (review 2026-11-30)
    # the focal codon AAA at 4-6 is not read across the insertion: a stop formed only by focal columns would be wrong here
    assert frame_breaks("ATGTA---ACCCGGGTTTTAA", "ATGTACCCACCCGGGTTTTAA") == []   # TAC CCA, not TAA


def test_frameshifting_insertion_and_no_insertion():
    assert frame_breaks("ATGAA---ACCCGGGTTTTAA", "ATGAA--CACCCGGGTTTTAA") == [6]
    assert frame_breaks("ATGAAACCCGGGTTTTAA", "ATGAAATAACCCGGGTAA") == [7]


def test_step5a_agrees_with_frame_breaks():
    # review 2026-11-30, finding 1: a stop inside an in-frame insertion between two focal codons is a stop event at the next codon
    ref = "ATGAAACCC---GGGTTTTAA"
    row = "ATGAAACCCTAGGGGTTTTAA"
    assert frame_breaks(ref, row) == [10]
    assert focal_frame_stops(ref, row) == [(10, "TAG"), (16, "TAA")]
    assert focal_frame_stops(ref, "ATGAAACCCGCAGGGTTTTAA") == [(16, "TAA")]          # no stop in the insertion
    assert focal_frame_stops(ref, "ATGAAACCCT-AGGGTTTTAA") == [(16, "TAA")]          # frameshifting (2 bases): an indel, not a stop
    # inserted stop just before the focal stop codon: same position as the focal stop codon, which is reported once
    # (step 6b drops the focal stop position anyway)
    assert focal_frame_stops("ATGAAACCCGGG---TAA", "ATGAAACCCGGGTGATAA") == [(13, "TAA")]
    # inside a focal codon: both report the codon's first base
    ref2 = "ATGAA---ACCCGGGTTTTAA"
    assert frame_breaks(ref2, "ATGAAATAGCCCGGGTTTTAA") == [4]
    assert focal_frame_stops(ref2, "ATGAAATAGCCCGGGTTTTAA") == [(4, "TAG"), (16, "TAA")]
    # insertion after the focal stop codon (outside the CDS): not read
    assert focal_frame_stops("ATGAAATAA---", "ATGAAATAATGA") == [(7, "TAA")]


def test_split_start_codon_read_once():
    # review 2026-11-30, finding 2: a start codon split by an in-frame insertion is read the same way by the ORF test and step 5b
    ref = "A---TGAAACCCGGGTTTTAA"
    row = "ACCCTGAAACCCGGGTTTTAA"
    cols = [i for i, c in enumerate(ref) if c != "-"]
    assert codon_read(ref, row, cols, 0) == "ACC" == start_codon(ref, row, cols)
    assert focal_frame_orf(ref, row, {"ATG"}, 80, 80)[0] is False                     # no ATG at the focal start any more
    assert focal_frame_orf(ref, "A---TGAAACCCGGGTTTTAA", {"ATG"}, 80, 80)[0] is True  # no insertion: unchanged
    assert codon_read(ref, "AC-CTGAAACCCGGGTTTTAA", cols, 0) is None                   # frameshifting insertion: unreadable
    assert codon_read(ref, "ACCCT-AAACCCGGGTTTTAA", cols, 0) is None                   # focal base missing


if __name__ == "__main__":
    for name, fn in list(globals().items()):
        if name.startswith("test_"):
            fn()
    print("ok")
