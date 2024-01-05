import pytest

from gene_check import *


def test_get_genes():
    result = get_genes("./test_genes_valid.fa")

    assert result == {
        "MAB_0416c": "gtggacgagatcctggccagggccggaatcttccagggtgtcgaaccgagcgccgtctcggcgctgaccaagcagctacagccggttgactttccgcgcggacacacggtgttcgccgaaggcgagcctggcgaccgtctgtacatcatcatcaccggcaaggtgaagatcgggcgccgatcacccgatggccgtgagaacctactgacgatcatgggcccgtcggacatgttcggtgagctgtcgatcttcgaccccggcccccggacgtcgagcgccaccaccatcaccgaggtgcgtgccgtgtcgatggaccgggacgcactgcgcgcctggatcgccgaccgcccggagatcgccgagcagctgctgcgcgtcttggcccgccgcctgcgccgcaccaacaacaatctcgccgatttgatcttcaccgatgtgcccggccgcgtggccaagcaactgctgcagctggctcagcggttcggcacccaggagggtggcgcgctccgcgtgacgcacgacctgacgcaggaagagatcgcccagctggtaggtgcgtcccgcgagaccgtgaacaaggccctggccgatttcgcgcaccgcggctggatccgcctggagggcaagagcgtcctgatctcggactccgagcgtctggcacgccgcgcgcgttga",
        "MAB_3891c": "atgatcacagtgttcctggtcgatgaccacgaggtagtgcgtcgtggcctggcggatctgctcgaagaggaagcggatttctcggtgatcgggcaggcctcctcggtcgccgaggcgatggcgcgcattcccgccctgcagcccgacatcgcggtgctggacattcggctgcccgacggcaatggggtggagctgtgccgtgaactacgatccaaacttccgaatctgaactgtctgatgctcacctccttcaccgatgaacacgccatgctggacgcgatcatggcgggggcaggcggttacgtcatcaaggacatcaaggggatggagctcatctccgcggtccggaccgtcggggccggacgctcgctgctggacaaccgggccgctgctgcgttgatgaacaggttgcgtgcggcggcggacaatccgtcgccgttggcgggactcaccgcacaggaacgcaccctgttggagctgatcggggagggactgactaaccgtcagattgcggagcgaatgtttctggcagagaagacggttaaaaactatgtctcgcgtctgctcaccaaactggacctcgagcgccgcacgcaggtcgcggtgctggccaccaaacttgcgcgcgaaaaccaggggctgcacggctga",
    }


def test_reverse_complement():
    result = reverse_complement({"Name": "GGGGaaaaaaaatttatatat"})
    assert result == {"Name": "atatataaattttttttCCCC"}


def test_find_genes_in_reference_not_all_found(capsys):
    result = find_genes_in_reference("./test_genes.fa", "./test.fa")
    captured = capsys.readouterr()
    assert (
        captured.out
        == "Genes ['not_there', 'also_not_there'] were not found in reference genome\n"
    )
    assert result == {"MAB_0416c": (0, 675), "MAB_3891c": (720, 1371)}


def test_find_genes_in_reference_all_found(capsys):
    result = find_genes_in_reference("./test_genes_valid.fa", "./test.fa")
    captured = capsys.readouterr()
    assert captured.out == "validation stage successful\n"
    assert result == {"MAB_0416c": (0, 675), "MAB_3891c": (720, 1371)}


def test_find_hits_in_genes():
    genes = {"MAB_0416c": (0, 675), "MAB_3891c": (720, 1371)}
    hits = [(1, 100), (400, 500), (680, 710), (720, 1000), (1300, 1400)]
    result = find_hits_in_genes(genes, hits)
    assert result == {"MAB_0416c": [(1, 100), (400, 500)], "MAB_3891c": [(720, 1000)]}
