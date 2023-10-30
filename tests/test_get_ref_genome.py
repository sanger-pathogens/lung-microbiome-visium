import pytest

from Gene_check import gene_presence_check, get_genes


def test_get_genes():
    result = get_genes('./test_genes_valid.fa')

    assert result == {'MAB_0416c': 'gtggacgagatcctggccagggccggaatcttccagggtgtcgaaccgagcgccgtctcggcgctgaccaagcagctacagccggttgactttccgcgcggacacacggtgttcgccgaaggcgagcctggcgaccgtctgtacatcatcatcaccggcaaggtgaagatcgggcgccgatcacccgatggccgtgagaacctactgacgatcatgggcccgtcggacatgttcggtgagctgtcgatcttcgaccccggcccccggacgtcgagcgccaccaccatcaccgaggtgcgtgccgtgtcgatggaccgggacgcactgcgcgcctggatcgccgaccgcccggagatcgccgagcagctgctgcgcgtcttggcccgccgcctgcgccgcaccaacaacaatctcgccgatttgatcttcaccgatgtgcccggccgcgtggccaagcaactgctgcagctggctcagcggttcggcacccaggagggtggcgcgctccgcgtgacgcacgacctgacgcaggaagagatcgcccagctggtaggtgcgtcccgcgagaccgtgaacaaggccctggccgatttcgcgcaccgcggctggatccgcctggagggcaagagcgtcctgatctcggactccgagcgtctggcacgccgcgcgcgttga',
          'MAB_3891c': 'atgatcacagtgttcctggtcgatgaccacgaggtagtgcgtcgtggcctggcggatctgctcgaagaggaagcggatttctcggtgatcgggcaggcctcctcggtcgccgaggcgatggcgcgcattcccgccctgcagcccgacatcgcggtgctggacattcggctgcccgacggcaatggggtggagctgtgccgtgaactacgatccaaacttccgaatctgaactgtctgatgctcacctccttcaccgatgaacacgccatgctggacgcgatcatggcgggggcaggcggttacgtcatcaaggacatcaaggggatggagctcatctccgcggtccggaccgtcggggccggacgctcgctgctggacaaccgggccgctgctgcgttgatgaacaggttgcgtgcggcggcggacaatccgtcgccgttggcgggactcaccgcacaggaacgcaccctgttggagctgatcggggagggactgactaaccgtcagattgcggagcgaatgtttctggcagagaagacggttaaaaactatgtctcgcgtctgctcaccaaactggacctcgagcgccgcacgcaggtcgcggtgctggccaccaaacttgcgcgcgaaaaccaggggctgcacggctga'}


def test_gene_presence_check_invalid(capsys):
    with pytest.raises(SystemExit) as exit_info:
        gene_presence_check('./test_genes.fa','./test.fa')
    assert exit_info.value.code == 1

    captured = capsys.readouterr()
    assert captured.out == "Genes ['not_there', 'also_not_there'] were not found in reference genome\n"


def test_gene_presence_check_valid(capsys):
    gene_presence_check('./test_genes_valid.fa', './test.fa')
    captured = capsys.readouterr()
    assert captured.out == "validation stage successful\n"