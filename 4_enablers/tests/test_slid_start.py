"""Start codon split by an insertion that can slide to before it (his decision 2026-12-01; orf_length_node.start_read).

1. AT + CAT + G: the row bases ATCATG end in ATG, so the insertion lies before an intact start: ORF over the whole CDS, and step 5b
   reads ATG (no start-codon event). The first-three-bases reading (ATC) alone finds no start.
2. AT + CCAT + G (4 bases, not a multiple of 3): the same, and the frameshifting insertion does not end the ORF that starts there.
3. A + CAT + TG (the M. fascicularis XP_065389832.1 N2 case): ACATTG holds no ATG in any placement: no start."""
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "scripts"))
from orf_length_node import codon_read, focal_frame_orf, start_read  # noqa: E402

CDS = "ATGAAACCCGGGTTTAAACCCGGGTTTCCCAAAGGGTAA"


def cols(ref):
    return [i for i, c in enumerate(ref) if c != "-"]


def test_in_frame_insertion_slides():
    ref, row = "AT---" + CDS[2:], "ATCAT" + CDS[2:]
    assert codon_read(ref, row, cols(ref), 0) == "ATC"
    assert start_read(ref, row, cols(ref), 0, {"ATG"}) == ("ATG", True)
    has, span, bases = focal_frame_orf(ref, row, {"ATG"}, 80, 80)
    assert has and span == 100.0


def test_frameshifting_insertion_slides():
    ref, row = "AT----" + CDS[2:], "ATCCAT" + CDS[2:]
    assert codon_read(ref, row, cols(ref), 0) is None
    assert start_read(ref, row, cols(ref), 0, {"ATG"}) == ("ATG", True)
    has, span, bases = focal_frame_orf(ref, row, {"ATG"}, 80, 80)
    assert has and span == 100.0


def test_no_atg_in_any_placement():
    ref, row = "A---" + CDS[1:], "ACAT" + CDS[1:]
    assert start_read(ref, row, cols(ref), 0, {"ATG"}) == ("ACA", False)
    assert not focal_frame_orf(ref, row, {"ATG"}, 80, 80)[0]


if __name__ == "__main__":
    for _name, _fn in sorted(globals().items()):
        if _name.startswith("test_") and callable(_fn):
            _fn()
            print(f"{_name} PASSED")
