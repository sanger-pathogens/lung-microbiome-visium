import pytest

from Gene_check import get_ref_genome, get_test_genes, gene_presence_check

@pytest.fixture()
def ref_genome():
    reference = get_ref_genome('./testref.fa')
    return reference
@pytest.fixture()
def test_genes():
    test_gene_list = get_test_genes('./testgenes.fa')
    return test_gene_list

@pytest.fixture()
def test_genes_valid():
    test_gene_valid_list = get_test_genes('./testgenesvalid.fa')
    return test_gene_valid_list

def test_get_ref_genome():
    reference = get_ref_genome('./testref.fa')
    assert reference == "aaaa"

def test_get_test_genes():
    test_gene_list = get_test_genes('./testgenes.fa')
    assert test_gene_list == ['GeneName1', 'aaaa', 'GeneName2', 'tttt']

def test_gene_presence_check(test_genes, ref_genome, capsys):
    with pytest.raises(SystemExit) as exit_info:
        gene_presence_check(test_genes, ref_genome)
    assert exit_info.value.code == 1

    captured = capsys.readouterr()
    assert captured.out == 'Gene GeneName2 was not found in reference genome\n'



def test_gene_presence_check_works(test_genes_valid, ref_genome,capsys):
    gene_presence_check(test_genes_valid, ref_genome)
    captured = capsys.readouterr()
    assert captured.out == "validation stage successful\n"