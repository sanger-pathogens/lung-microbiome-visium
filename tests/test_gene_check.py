import pytest

from exceptions import GeneNotFoundError
from gene_check import find_genes_in_reference, get_genes, reverse_complement


@pytest.fixture
def mab_0416c_seq():
    return "gtggacgagatcctggccagggccggaatcttccagggtgtcgaaccgagcgccgtctcggcgctgaccaagcagctacagccggttgactttccgcgcggacacacggtgttcgccgaaggcgagcctggcgaccgtctgtacatcatcatcaccggcaaggtgaagatcgggcgccgatcacccgatggccgtgagaacctactgacgatcatgggcccgtcggacatgttcggtgagctgtcgatcttcgaccccggcccccggacgtcgagcgccaccaccatcaccgaggtgcgtgccgtgtcgatggaccgggacgcactgcgcgcctggatcgccgaccgcccggagatcgccgagcagctgctgcgcgtcttggcccgccgcctgcgccgcaccaacaacaatctcgccgatttgatcttcaccgatgtgcccggccgcgtggccaagcaactgctgcagctggctcagcggttcggcacccaggagggtggcgcgctccgcgtgacgcacgacctgacgcaggaagagatcgcccagctggtaggtgcgtcccgcgagaccgtgaacaaggccctggccgatttcgcgcaccgcggctggatccgcctggagggcaagagcgtcctgatctcggactccgagcgtctggcacgccgcgcgcgttga"


@pytest.fixture
def mab_3891c_seq():
    return "atgatcacagtgttcctggtcgatgaccacgaggtagtgcgtcgtggcctggcggatctgctcgaagaggaagcggatttctcggtgatcgggcaggcctcctcggtcgccgaggcgatggcgcgcattcccgccctgcagcccgacatcgcggtgctggacattcggctgcccgacggcaatggggtggagctgtgccgtgaactacgatccaaacttccgaatctgaactgtctgatgctcacctccttcaccgatgaacacgccatgctggacgcgatcatggcgggggcaggcggttacgtcatcaaggacatcaaggggatggagctcatctccgcggtccggaccgtcggggccggacgctcgctgctggacaaccgggccgctgctgcgttgatgaacaggttgcgtgcggcggcggacaatccgtcgccgttggcgggactcaccgcacaggaacgcaccctgttggagctgatcggggagggactgactaaccgtcagattgcggagcgaatgtttctggcagagaagacggttaaaaactatgtctcgcgtctgctcaccaaactggacctcgagcgccgcacgcaggtcgcggtgctggccaccaaacttgcgcgcgaaaaccaggggctgcacggctga"


def test_get_genes(mab_0416c_seq, mab_3891c_seq):
    result = get_genes("./test_genes_valid.fa")

    assert result == {"MAB_0416c": mab_0416c_seq, "MAB_3891c": mab_3891c_seq}


def test_find_genes_in_reference_not_all_found():
    with pytest.raises(GeneNotFoundError) as e:
        find_genes_in_reference("./test_genes.fa", "./test.fa")
    assert (
        str(e.value)
        == "Genes ['not_there', 'also_not_there'] were not found in reference genome"
    )


def test_find_genes_in_reference_all_found(capsys, mab_0416c_seq, mab_3891c_seq):
    result = find_genes_in_reference("./test_genes_valid.fa", "./test.fa")
    captured = capsys.readouterr()
    assert captured.out == "validation stage successful\n"
    assert result[0]._asdict() == {
        "name": "MAB_0416c",
        "seq": mab_0416c_seq.upper(),
        "start_coord": 0,
        "end_coord": 675,
        "strand": "+",
    }
    assert result[1]._asdict() == {
        "name": "MAB_3891c",
        "seq": mab_3891c_seq.upper(),
        "start_coord": 720,
        "end_coord": 1371,
        "strand": "+",
    }


def test_reverse_complement():
    result = reverse_complement({"Name": "GGGGaaaaaaaatttatatat"})
    assert result == {"Name": "atatataaattttttttCCCC"}
