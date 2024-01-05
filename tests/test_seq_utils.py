import pytest

from seq_utils import *


def test_reverse_complement():
    kmer = "ATGC"
    output = reverse_complement(kmer)
    assert output == "GCAT"


def test_seq_has_base_at_position():
    kmer = "AT"
    output = seq_has_base_at_position(kmer, position=1, base="T")
    assert output is True
    kmer = "GC"
    output = seq_has_base_at_position(kmer, position=1, base="T")
    assert output is False
    kmer = "AG"
    output = seq_has_base_at_position(kmer, position=1, base="T")
    assert output is False
    kmer = "GT"
    output = seq_has_base_at_position(kmer, position=1, base="T")
    assert output is True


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


def test_find_subsequences():
    assert find_subsequences("AGT", "CTAGTGG") == [(2, 5)]
    assert find_subsequences("ATCG", "ATCGATCG") == [(0, 4), (4, 8)]
    # overlapping
    assert find_subsequences("ATA", "ATATA") == [(0, 3), (2, 5)]
    assert find_subsequences("ATA", "ATCG") == []
