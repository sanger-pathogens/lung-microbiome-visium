import pytest

from Gene_check import gene_presence_check, get_genome_and_genes

@pytest.fixture()
def valid_gene_set():
    valid_genes = get_genome_and_genes('./testgenesvalid.fa','./testref.fa')
    return valid_genes

@pytest.fixture()
def invalid_gene_set():
    invalid_genes = get_genome_and_genes('./testgenes.fa','./testref.fa')
    return invalid_genes

# @pytest.fixture()
# def ref_genome():
#     reference = get_ref_genome('./testref.fa')
#     return reference
# @pytest.fixture()
# def test_genes():
#     test_gene_list = get_test_genes('./testgenes.fa')
#     return test_gene_list
#
# @pytest.fixture()
# def test_genes_valid():
#     test_gene_valid_list = get_test_genes('./testgenesvalid.fa')
#     return test_gene_valid_list


def test_get_ref_genome():
    reference = get_genome_and_genes('./testgenes.fa','./testref.fa')
    assert reference[1] == "aaaactgcgggg"


def test_get_test_genes():
    test_gene_list = get_genome_and_genes('./testgenes.fa','./testref.fa')
    assert test_gene_list[0] == [('GeneName1', 'aaaa'), ('GeneName2', 'tttt')]


def test_gene_presence_check(capsys):
    with pytest.raises(SystemExit) as exit_info:
        gene_presence_check('./testgenes.fa','./testref.fa')
    assert exit_info.value.code == 1

    captured = capsys.readouterr()
    assert captured.out == 'Gene GeneName2 was not found in reference genome\n'


def test_gene_presence_check_works(valid_gene_set, capsys):
    gene_presence_check('./testgenesvalid.fa', './testref.fa')
    captured = capsys.readouterr()
    assert captured.out == "validation stage successful\n"