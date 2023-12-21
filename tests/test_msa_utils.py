import pytest

from Bio import AlignIO

from msa_utils import *


@pytest.fixture
def test_multifasta(tmp_path):
    fasta = tmp_path / "multi_test.fa"
    fasta.write_text(
        ">ref\n"
        "ATGC----ATGC\n"
        ">test1\n"
        "ATTC--ATGC--\n"
        ">test2\n"
        "ATGCATTCATGC\n"
    )
    return fasta


@pytest.fixture
def test_msa(test_multifasta):
    return AlignIO.read(test_multifasta, "fasta")


def test_get_sequence_in_msa(test_msa):
    output = get_sequence_in_msa(alignment=test_msa, id="ref")
    assert output == "ATGC----ATGC"


def test_get_base_coordinates():
    seq = "ATGC"
    output = get_base_coordinates(seq)
    assert output == ["1", "2", "3", "4"]
    seq = "AT--GC"
    output = get_base_coordinates(seq)
    assert output == ["1", "2", "2", "2", "3", "4"]
    # Edge cases
    seq = "--"
    output = get_base_coordinates(seq)
    assert output == ["0", "0"]
    seq = ""
    output = get_base_coordinates(seq)
    assert output == []


def test_get_ref_position_in_msa(test_msa):
    output = get_ref_position_in_msa(test_msa, "ref")
    assert output == 0
