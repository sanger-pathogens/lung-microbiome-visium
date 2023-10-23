import pytest

from Gene_check import gene_presence_check, get_genome_and_genes

def test_get_genome_and_genes():
    result = get_genome_and_genes('./testgenes.fa','./testref.fa')
    assert result[1] == "aaaactgcgggg"

    assert result[0] == {'GeneName1': 'aaaa', 'GeneName2': 'tttt'}


def test_gene_presence_check_invalid(capsys):
    with pytest.raises(SystemExit) as exit_info:
        gene_presence_check('./testgenes.fa','./testref.fa')
    assert exit_info.value.code == 1

    captured = capsys.readouterr()
    assert captured.out == 'Gene GeneName2 was not found in reference genome\n'


def test_gene_presence_check_valid(capsys):
    gene_presence_check('./testgenesvalid.fa', './testref.fa')
    captured = capsys.readouterr()
    assert captured.out == "validation stage successful\n"