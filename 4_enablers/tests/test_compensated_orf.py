"""ORF test and compensated frameshifts (option orf_ignore_compensated_indels, his decision 2026-12-01).

1. A 1-nt deletion at focal 7 and a 1-base insertion after focal 12: the row is out of the focal frame over 7-12 only and its own
   codons there hold no stop, so with the option (window 10) neither is a break; without it both are. With a window of 5 (5.5
   positions apart) both stay. Scope "insertions": the stretch holds a deletion, so both stay.
2. The same pair where the row's own codons in the shifted stretch read TAA: both breaks stay (a real stop).
3. -1 at 7, +1 after 12, -1 at 16: the first two form a closed stop-free stretch, the third leaves the row out of frame: one break, 16.
4. A pair farther apart than the window: both breaks stay.
5. step 6b uses the same rule (filter_enabler_events.compensated).
6. A row already shifted by a distant 1-nt deletion at 4: a +1/-1 pair after 21 and at 25 is judged against the frame the row had
   just before it (local), so the pair is compensated and only 4 breaks (a stretch anchored to the focal frame would never close)."""
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "scripts"))
from orf_length_node import frame_breaks  # noqa: E402
import filter_enabler_events as FE  # noqa: E402

CDS = "ATGAAACCCGGGTTTAAACCCGGGTTTCCCAAAGGGTAA"     # 39 nt, no internal stop
REF = CDS[:12] + "-" + CDS[12:]                     # insertion column after focal position 12
ROW = CDS[:6] + "-" + CDS[7:12] + "C" + CDS[12:]    # deletion of focal 7, insertion of C after 12


def test_pair_within_window():
    assert frame_breaks(REF, ROW, 0, "all") == [7, 13]
    assert frame_breaks(REF, ROW, 10, "all") == []
    assert frame_breaks(REF, ROW, 10, "insertions") == [7, 13]
    assert frame_breaks(REF, ROW, 5, "all") == [7, 13]


def test_stop_in_shifted_stretch():
    cds = "ATGAAACTAAGGTTTAAACCCGGGTTTCCCAAAGGGTAA"     # focal codons CTA AGG; without focal 7 the row reads TAA
    ref = cds[:12] + "-" + cds[12:]
    row = cds[:6] + "-" + cds[7:12] + "C" + cds[12:]
    assert frame_breaks(ref, row, 10, "all") == [7, 13]
    assert FE.compensated(ref, row, "-12", 10) is False


def test_net_frameshift_after_pair():
    row = ROW[:16] + "-" + ROW[17:]                    # also delete focal 16 (alignment column 17)
    assert REF[16] != "-"
    assert frame_breaks(REF, row, 10, "all") == [16]
    assert FE.compensated(REF, row, "7", 10) is True
    assert FE.compensated(REF, row, "16", 10) is False


def test_far_pair_breaks():
    ref = CDS[:30] + "-" + CDS[30:]
    row = CDS[:3] + "-" + CDS[4:30] + "C" + CDS[30:]      # deletion at 4, insertion after 30
    assert frame_breaks(ref, row, 10, "all") == [4, 31]
    assert FE.compensated(ref, row, "4", 10) is False


def test_step6b_same_rule():
    assert FE.compensated(REF, ROW, "7", 10) is True
    assert FE.compensated(REF, ROW, "-12", 10) is True
    assert FE.compensated(REF, ROW, "-12", 5) is False
    assert FE.compensated(REF, ROW, "8", 10) is None


def test_local_pair_in_shifted_row():
    ref = CDS[:21] + "-" + CDS[21:]
    row = CDS[:3] + "-" + CDS[4:21] + "G" + CDS[21:24] + "-" + CDS[25:]   # deletion at 4, G after 21, deletion at 25
    assert frame_breaks(ref, row, 0, "all") == [4, 22, 25]
    assert frame_breaks(ref, row, 10, "all") == [4]
    assert FE.compensated(ref, row, "-21", 10) is True and FE.compensated(ref, row, "4", 10) is False


if __name__ == "__main__":
    for t in (test_pair_within_window, test_stop_in_shifted_stretch, test_net_frameshift_after_pair, test_far_pair_breaks,
              test_step6b_same_rule, test_local_pair_in_shifted_row):
        t()
    print("ok")


def test_stop_before_the_shift_refinement_b():
    """7 (2026-12-01, refinement b). A substitution makes codon 7-9 TAA; an insertion after 9 (a codon end) and a 1-nt deletion
    at 13 form a closed stretch whose shifted codons (CGG, GTT) hold no stop. TAA lies wholly before the shift, so it does not
    cancel the stretch (both indels compensated), and it stays an ORF break at 7."""
    cds = "ATGAAACAAGGGTTTAAACCCGGGTTTCCCAAAGGGTAA"
    ref = cds[:9] + "-" + cds[9:]
    row = cds[:6] + "TAA" + "C" + cds[9:12] + "-" + cds[13:]
    assert len(ref) == len(row)
    assert frame_breaks(ref, row, 0, "all") == [7, 10, 13]
    assert frame_breaks(ref, row, 10, "all") == [7]
    assert FE.compensated(ref, row, "-9", 10) is True
    assert FE.compensated(ref, row, "13", 10) is True


def test_stop_made_by_inserted_base_still_counts():
    """8. TA at 7-8 plus an inserted G after 8 reads TAG: the stop is made by the insertion, so the pair is not compensated."""
    cds = "ATGAAATACGGGTTTAAACCCGGGTTTCCCAAAGGGTAA"
    ref = cds[:8] + "-" + cds[8:]
    row = cds[:8] + "G" + cds[8:11] + "-" + cds[12:]
    assert len(ref) == len(row)
    assert FE.compensated(ref, row, "-8", 10) is False
    assert 7 in frame_breaks(ref, row, 10, "all") or 9 in frame_breaks(ref, row, 10, "all")
