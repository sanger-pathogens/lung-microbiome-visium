import pytest

from seq_utils import *


def test_reverse_complement():
    kmer = "ATGC"
    output = reverse_complement(kmer)
    assert output == "GCAT"


def test_seq_has_base_at_position_same_case():
    kmer = "AT"
    output = seq_has_base_at_position(kmer, position=1, base="T")
    assert output is True
    kmer = "TA"
    output = seq_has_base_at_position(kmer, position=1, base="T")
    assert output is False
    kmer = "at"
    output = seq_has_base_at_position(kmer, position=1, base="t")
    assert output is True
    kmer = "ta"
    output = seq_has_base_at_position(kmer, position=1, base="t")
    assert output is False


def test_seq_has_base_at_position_different_case():
    kmer = "AT"
    output = seq_has_base_at_position(kmer, position=1, base="t")
    assert output is True
    kmer = "TA"
    output = seq_has_base_at_position(kmer, position=1, base="t")
    assert output is False
    kmer = "at"
    output = seq_has_base_at_position(kmer, position=1, base="T")
    assert output is True
    kmer = "ta"
    output = seq_has_base_at_position(kmer, position=1, base="T")
    assert output is False


# TODO Parameterise this function?
def test_gc_content_around_position_within_range():
    kmer = "GGGGTGGGG"
    output = gc_content_around_position_within_range(
        kmer, position=4, gc_min=0, gc_max=99
    )
    assert output is False
    kmer = "GGGGGGGG"
    output = gc_content_around_position_within_range(
        kmer, position=4, gc_min=0, gc_max=99
    )
    assert output is False
    kmer = "GGGGTAAAA"
    output = gc_content_around_position_within_range(
        kmer, position=4, gc_min=0, gc_max=100
    )
    assert output is True
    output = gc_content_around_position_within_range(
        kmer, position=4, gc_min=1, gc_max=100
    )
    assert output is False
    output = gc_content_around_position_within_range(
        kmer, position=4, gc_min=0, gc_max=99
    )
    assert output is False
    output = gc_content_around_position_within_range(
        kmer, position=4, gc_min=0, gc_max=100, offset=2
    )
    assert output == True
    kmer = "GGGATAGAA"
    output = gc_content_around_position_within_range(
        kmer, position=4, gc_min=50, gc_max=50, offset=2
    )
    assert output == True


def test_find_subsequence():
    assert find_subsequence("AGT", "CTAGTGG") == (2, 5)
