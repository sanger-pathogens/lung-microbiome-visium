import os
import pytest

from pathlib import Path

from visium_prototype import *

@pytest.fixture
def test_fasta(tmp_path):
    fasta = tmp_path / "test.fa"
    fasta.write_text(
        ">test\n"
        "ATGCATGC"
    )
    return fasta

@pytest.fixture
def test_pickle(tmp_path):
    pickle_db = tmp_path / "test.pickle"
    with open(pickle_db, "wb") as f:
        pickle.dump({'AT': 1, 'CA': 2, 'GC': 1, 'AG': 1, 'GT': 1}, f)
    return pickle_db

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
def test_snp_file_without_freqs(tmp_path):
    snp_file = tmp_path / "snp_locations.txt"
    snp_file.write_text("1\n2\n3\n4")
    return snp_file

@pytest.fixture
def test_snp_file_with_freqs(tmp_path):
    snp_file = tmp_path / "snp_locations.csv"
    snp_file.write_text("1,1\n2,1\n3,1\n4,1")
    return snp_file

@pytest.fixture
def test_msa(test_multifasta):
    return AlignIO.read(test_multifasta, "fasta")

@pytest.fixture
def test_ref_position_list():
    return ['1', '2', '3', '4', '4', '4', '4', '4', '5', '6', '7', '8']

@pytest.fixture
def snp_dict_from_msa():
    return {1: [1], 3: [1, 2, 3]}

@pytest.fixture
def snp_dict_from_snp_file():
    return {1: None, 3: None}

def test_run_kmer_counter(test_fasta):
    output = run_kmer_counter(2, test_fasta)
    assert output == '>test\tAT:2 CA:3 GC:2\n'
    #TODO Why does kmer-counter not identify TGs?
    #TODO Why does kmer-counter identify 3 CAs (it seems to be counting TG as CA :/ )?

def test_run_kmer_counter_large_kmer(test_fasta):
    output = run_kmer_counter(10, test_fasta)
    assert output == '>test\t\n'

def test_generate_kmer_dict():
    lines = [
        '>test1\tAT:2 CA:3 GC:2',
        '>test2\tAG:2 CA:3 GT:2'
    ]
    kmer_counter_output = '\n'.join(lines)
    output = generate_kmer_dict(kmer_counter_output)
    assert output == {
        'test1': {'AT': 2, 'CA': 3, 'GC': 2},
        'test2': {'AG': 2, 'CA': 3, 'GT': 2}
    }

def test_generate_kmer_dict():
    lines = [
        '>test1\tAT:2 CA:3 GC:2',
        '>test2\tAG:2 CA:3 GT:2'
    ]
    kmer_counter_output = '\n'.join(lines)
    output = generate_kmer_dict(kmer_counter_output)
    assert output == {
        'test1': {'AT': 2, 'CA': 3, 'GC': 2},
        'test2': {'AG': 2, 'CA': 3, 'GT': 2}
    }

def test_get_kmers():
    kmer_dict = {
        'test1': {'AT': 2, 'CA': 3, 'GC': 2},
        'test2': {'AG': 2, 'CA': 3, 'GT': 2}
    }
    output = get_kmers(kmer_dict)
    assert output == ['AT', 'CA', 'GC', 'AG', 'CA', 'GT']

def test_pickle_gen(tmp_path, caplog):
    caplog.set_level(logging.INFO)
    pickle_db_name = tmp_path / "db.pickle"
    kmer_list = ['AT', 'CA', 'GC', 'AG', 'CA', 'GT']
    output = pickle_gen(kmer_list, pickle_db_name)
    assert output is None
    assert caplog.text != ""
    assert pickle_db_name.is_file()
    with open(pickle_db_name, 'rb') as f:
        assert pickle.load(f) == {'AT': 1, 'CA': 2, 'GC': 1, 'AG': 1, 'GT': 1}

def test_retrieve_seq_by_count_from_pickle(test_pickle):
    output = retrieve_seq_by_count_from_pickle(test_pickle, count=1)
    assert output == ['AT', 'GC', 'AG', 'GT']
    output = retrieve_seq_by_count_from_pickle(test_pickle, count=2)
    assert output == ['CA']

def test_base_position_cutoff():
    kmers = ['AT', 'GC', 'AG', 'GT']
    output = base_position_cutoff(kmers, position=1, base='T')
    assert output == ['AT', 'GT']

#TODO Parameterise this function?
def test_gc_cutoffs():
    kmers = ['GGGGTGGGG']
    output = gc_cutoffs(kmers, position = 4, gc_min = 0, gc_max = 99)
    assert output == []
    kmers = ['GGGGGGGG']
    output = gc_cutoffs(kmers, position = 4, gc_min = 0, gc_max = 99)
    assert output == []
    kmers = ['GGGGTAAAA']
    output = gc_cutoffs(kmers, position = 4, gc_min = 0, gc_max = 100)
    assert output == ['GGGGTAAAA']
    output = gc_cutoffs(kmers, position = 4, gc_min = 1, gc_max = 100)
    assert output == []
    output = gc_cutoffs(kmers, position = 4, gc_min = 0, gc_max = 99)
    assert output == []
    output = gc_cutoffs(kmers, position = 4, gc_min = 0, gc_max = 100, offset = 2)
    assert output == ['GGGGTAAAA']
    kmers = ['GGGATAGAA']
    output = gc_cutoffs(kmers, position = 4, gc_min = 50, gc_max = 50, offset = 2)
    assert output == ['GGGATAGAA']

def test_get_snp_positions_in_primer():
    primer_range = (1, 5)
    snp_list = [2, 6]
    output = get_snp_positions_in_primer(primer_range, snp_list)
    assert output == {1}
    snp_list = [2, 3]
    output = get_snp_positions_in_primer(primer_range, snp_list)
    assert output == {1, 2}
    snp_list = [6]
    output = get_snp_positions_in_primer(primer_range, snp_list)
    assert output == set()
    # Edge case - duplicate coordinates...
    snp_list = [1, 1]
    output = get_snp_positions_in_primer(primer_range, snp_list)
    assert output == {0}


def test_get_sequence(test_msa):
    output = get_sequence(alignment=test_msa, id="ref")
    assert output == "ATGC----ATGC"

def test_get_base_coordinates():
    seq = "ATGC"
    output = get_base_coordinates(seq)
    assert output == ['1', '2', '3', '4']
    seq = "AT--GC"
    output = get_base_coordinates(seq)
    assert output == ['1', '2', '2', '2', '3', '4']
    # Edge cases
    seq = "--"
    output = get_base_coordinates(seq)
    assert output == ['0', '0']
    seq = ""
    output = get_base_coordinates(seq)
    assert output == []

def test_get_ref_position_in_msa(test_msa):
    output = get_ref_position_in_msa(test_msa, "ref")
    assert output == 0

def test_get_snp_dict_from_file_without_freqs(test_snp_file_without_freqs):
    output = get_snp_dict_from_file(test_snp_file_without_freqs)
    assert output == {'1': None, '2': None, '3': None, '4': None}

def test_get_snp_dict_from_file_with_freqs(test_snp_file_with_freqs):
    output = get_snp_dict_from_file(test_snp_file_with_freqs)
    assert output == {'1': 1, '2': 1, '3': 1, '4': 1}

def test_get_snps(test_msa, test_ref_position_list):
    output = get_snps(test_msa, ref_position_in_msa=0, msa_position=0, ref_position_list=test_ref_position_list)
    assert output == None
    output = get_snps(test_msa, ref_position_in_msa=0, msa_position=1, ref_position_list=test_ref_position_list)
    assert output == None
    output = get_snps(test_msa, ref_position_in_msa=0, msa_position=2, ref_position_list=test_ref_position_list)
    assert output == ('3', 1)
    output = get_snps(test_msa, ref_position_in_msa=0, msa_position=5, ref_position_list=test_ref_position_list)
    assert output == ('4', 1)

def test_generate_snp_dict_for_msa(test_multifasta):
    output = generate_snp_dict_for_msa(test_multifasta)
    #TODO Note that there is ambiguity in position 4 here as it could refer to the 4th position in the reference (constant C) or any subsequent position in the gap which are also classified under the 4th position as per get_base_coordinates() behaviour.
    assert output == {'3': [1], '4': [1, 1, 2, 2], '5': [1], '6': [1], '7': [1], '8': [1]}

def test_reverse_complement_kmer():
    kmer = "ATGC"
    output = reverse_complement_kmer(kmer)
    assert output == "GCAT"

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

def test_get_kmer_range_in_ref():
    assert get_kmer_range_in_ref("AGT", "CTAGTGG") == (2, 5)
    assert get_kmer_range_in_ref("CTG", "CTAGTGG") is None

def test_get_interval_in_kmer():
    kmer_range = (2, 5)
    assert get_interval_in_kmer(kmer_range, 1, 2) == (2, 5)
    assert get_interval_in_kmer(kmer_range, 2, 0) == (4, 4)
    assert get_interval_in_kmer(kmer_range, 2) == (2, 5)
    kmer_range = (2, 10)
    assert get_interval_in_kmer(kmer_range, 7, 2) == (7, 10)
    

def test_get_absolute_coordinates():
    assert get_absolute_coordinates(10, 2, 5) == (12, 15)
    assert get_absolute_coordinates(5, 0, 3) == (5, 8)

def test_get_green_zones():
    kmer_range = (2, 6)
    red_zone = (1, 3)
    assert get_green_zones(kmer_range, red_zone) == [(2, 3), (5, 6)]
    red_zone = (3, 4)
    assert get_green_zones(kmer_range, red_zone) == [(2, 5)]

def test_snps_allowed(snp_dict_from_snp_file):
    kmer_range = (2, 5)
    red_zone = (1, 3)
    assert snps_allowed(kmer_range, snp_dict_from_snp_file, red_zone, 1, 0) == False
    assert snps_allowed(kmer_range, snp_dict_from_snp_file, red_zone, 1, 1) == True
    kmer_range = (1, 5)
    # Note that below we invert the roles of the green zone and red zone (fewer SNPs tolerated in green zone than red zone)
    assert snps_allowed(kmer_range, snp_dict_from_snp_file, red_zone, 0, 1) == False


def test_validate_red_zone():
    assert validate_red_zone(None, None, 5) == (0, 6)
    assert validate_red_zone(2, 4, 5) == (2, 5)
    with pytest.raises(AssertionError):
        validate_red_zone(2, 4, 3)
    with pytest.raises(AssertionError):
        validate_red_zone(4, 2, 5)
