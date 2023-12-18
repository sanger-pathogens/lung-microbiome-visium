import pytest

from Gene_check import gene_presence_check, get_genes, reverse_complement


def test_get_genes():
    result = get_genes("./test_genes_valid.fa")

    assert result == {
        "MAB_0416c": "gtggacgagatcctggccagggccggaatcttccagggtgtcgaaccgagcgccgtctcggcgctgaccaagcagctacagccggttgactttccgcgcggacacacggtgttcgccgaaggcgagcctggcgaccgtctgtacatcatcatcaccggcaaggtgaagatcgggcgccgatcacccgatggccgtgagaacctactgacgatcatgggcccgtcggacatgttcggtgagctgtcgatcttcgaccccggcccccggacgtcgagcgccaccaccatcaccgaggtgcgtgccgtgtcgatggaccgggacgcactgcgcgcctggatcgccgaccgcccggagatcgccgagcagctgctgcgcgtcttggcccgccgcctgcgccgcaccaacaacaatctcgccgatttgatcttcaccgatgtgcccggccgcgtggccaagcaactgctgcagctggctcagcggttcggcacccaggagggtggcgcgctccgcgtgacgcacgacctgacgcaggaagagatcgcccagctggtaggtgcgtcccgcgagaccgtgaacaaggccctggccgatttcgcgcaccgcggctggatccgcctggagggcaagagcgtcctgatctcggactccgagcgtctggcacgccgcgcgcgttga",
        "MAB_3891c": "atgatcacagtgttcctggtcgatgaccacgaggtagtgcgtcgtggcctggcggatctgctcgaagaggaagcggatttctcggtgatcgggcaggcctcctcggtcgccgaggcgatggcgcgcattcccgccctgcagcccgacatcgcggtgctggacattcggctgcccgacggcaatggggtggagctgtgccgtgaactacgatccaaacttccgaatctgaactgtctgatgctcacctccttcaccgatgaacacgccatgctggacgcgatcatggcgggggcaggcggttacgtcatcaaggacatcaaggggatggagctcatctccgcggtccggaccgtcggggccggacgctcgctgctggacaaccgggccgctgctgcgttgatgaacaggttgcgtgcggcggcggacaatccgtcgccgttggcgggactcaccgcacaggaacgcaccctgttggagctgatcggggagggactgactaaccgtcagattgcggagcgaatgtttctggcagagaagacggttaaaaactatgtctcgcgtctgctcaccaaactggacctcgagcgccgcacgcaggtcgcggtgctggccaccaaacttgcgcgcgaaaaccaggggctgcacggctga",
    }


def test_gene_presence_check_invalid():
    result = gene_presence_check("./test_genes.fa", "./test.fa")
    assert result == (False, ["not_there", "also_not_there"])


def test_gene_presence_check_valid():
    result = gene_presence_check("./test_genes_valid.fa", "./test.fa")
    assert result == (True, ["All genes were found in the reference genome"])


def test_reverse_complement():
    result = reverse_complement({"Name": "GGGGaaaaaaaatttatatat"})
    assert result == {"Name": "atatataaattttttttCCCC"}
