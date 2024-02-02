import pytest

from Bio import AlignIO

from check_snps import *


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


@pytest.fixture
def test_snp_file(tmp_path):
    snp_file = tmp_path / "snp_locations.txt"
    snp_file.write_text("1\n2\n3\n4")
    return snp_file


@pytest.fixture
def test_ref_position_list():
    return ["1", "2", "3", "4", "4", "4", "4", "4", "5", "6", "7", "8"]


@pytest.fixture
def snp_dict_from_snp_file():
    return {1: None, 3: None}


@pytest.fixture
def snp_dict_from_msa():
    return {"1": [1], "3": [1, 2, 3]}


def test_get_snp_dict_from_file(test_snp_file):
    output = get_snp_dict_from_file(test_snp_file)
    assert output == {0: None, 1: None, 2: None, 3: None}


def test_generate_snp_dict_for_msa(test_msa):
    output = generate_snp_dict_for_msa(test_msa, "ref")
    # TODO Note that there is ambiguity in position 4 here as it could refer to the 4th position in the reference (constant C) or any subsequent position in the gap which are also classified under the 4th position as per get_base_coordinates() behaviour.
    assert output == {
        "3": [1],
        "4": [1, 1, 2, 2],
        "5": [1],
        "6": [1],
        "7": [1],
        "8": [1],
    }


def test_get_snps(test_msa, test_ref_position_list):
    output = get_snps(
        test_msa,
        ref_position_in_msa=0,
        msa_position=0,
        ref_position_list=test_ref_position_list,
    )
    assert output == None
    output = get_snps(
        test_msa,
        ref_position_in_msa=0,
        msa_position=1,
        ref_position_list=test_ref_position_list,
    )
    assert output == None
    output = get_snps(
        test_msa,
        ref_position_in_msa=0,
        msa_position=2,
        ref_position_list=test_ref_position_list,
    )
    assert output == ("3", 1)
    output = get_snps(
        test_msa,
        ref_position_in_msa=0,
        msa_position=5,
        ref_position_list=test_ref_position_list,
    )
    assert output == ("4", 1)


def test_get_hits_with_acceptable_snps(snp_dict_from_snp_file):
    hits = [(2, 5), (1, 5)]
    result = get_hits_with_acceptable_snps(hits, "+", snp_dict_from_snp_file, (1, 3), 0, 1)
    assert result == [(2, 5)]


def test_get_hits_with_acceptable_snps(snp_dict_from_snp_file):
    hits = [(2, 5), (1, 5)]
    result = get_hits_with_acceptable_snps(hits, "+", snp_dict_from_snp_file, (1, 3), 0, 1)
    assert result == [(2, 5)]


def test_snps_allowed(snp_dict_from_snp_file):
    kmer_range = (2, 5)
    red_zone = (1, 3)
    assert snps_allowed(kmer_range, "+", snp_dict_from_snp_file, red_zone, 1, 0) == False
    assert snps_allowed(kmer_range, "+", snp_dict_from_snp_file, red_zone, 1, 1) == True
    kmer_range = (1, 5)
    # Note that below we invert the roles of the green zone and red zone (fewer SNPs tolerated in green zone than red zone)
    assert snps_allowed(kmer_range, "+", snp_dict_from_snp_file, red_zone, 0, 1) == False


def test_get_snp_positions_in_ref_region(snp_dict_from_msa):
    output = get_snp_positions_in_ref_region(0, 2, snp_dict_from_msa)
    assert output == [1]


def test_get_snp_positions_in_ref_region(snp_dict_from_snp_file):
    assert get_snp_positions_in_ref_region(1, 4, snp_dict_from_snp_file) == [1, 3]
    assert get_snp_positions_in_ref_region(2, 4, snp_dict_from_snp_file) == [3]
    assert get_snp_positions_in_ref_region(2, 3, snp_dict_from_snp_file) == []


def test_exceeds_snps_threshold_in_region(snp_dict_from_snp_file):
    assert exceeds_snps_threshold_in_region(1, 4, snp_dict_from_snp_file, 1) == True
    assert exceeds_snps_threshold_in_region(1, 4, snp_dict_from_snp_file, 2) == False


def test_get_absolute_coordinates():
    assert get_absolute_coordinates(10, 20, 2, 5, "+") == (12, 15)
    assert get_absolute_coordinates(5, 10, 0, 3, "+") == (5, 8)


def test_get_green_zones():
    kmer_range = (2, 6)
    red_zone = (1, 3)
    assert get_green_zones(kmer_range, red_zone, "+") == [(2, 3), (5, 6)]
    red_zone = (3, 4)
    assert get_green_zones(kmer_range, red_zone, "+") == [(2, 5)]
