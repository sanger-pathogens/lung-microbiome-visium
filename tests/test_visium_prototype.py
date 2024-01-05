import pytest

from Bio import SeqIO

from visium_prototype import *


@pytest.fixture
def test_genome(tmp_path):
    fasta = tmp_path / "genome.fa"
    fasta.write_text(">genome\n" "ATCGATCG")
    return SeqIO.read(fasta, "fasta")


def test_validate_red_zone():
    assert validate_red_zone(None, None, 5) == (0, 5)
    assert validate_red_zone(2, 4, 5) == (2, 5)
    with pytest.raises(AssertionError):
        validate_red_zone(2, 4, 3)
    with pytest.raises(AssertionError):
        validate_red_zone(4, 2, 5)


def test_find_hits_in_on_target_genome(test_genome):
    result = find_hits_in_on_target_genome("ATCG", test_genome)
    assert result == [(0, 4), (4, 8), (2, 6)]
