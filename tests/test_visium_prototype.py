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
def test_msa(test_multifasta):
    return AlignIO.read(test_multifasta, "fasta")

@pytest.fixture
def test_ref_position_list():
    return ['1', '2', '3', '4', '4', '4', '4', '4', '5', '6', '7', '8']

def test_run_kmer_counter(test_fasta):
    output = run_kmer_counter(2, test_fasta)
    assert output == '>test\tAT:2 CA:3 GC:2\n'
    #TODO Why does kmer-counter not identify TGs?
    #TODO Why does kmer-counter identify 3 CAs (it seems to be counting TG as CA :/ )?

def test_run_kmer_counter_large_kmer(test_fasta):
    output = run_kmer_counter(10, test_fasta)
    assert output == '>test\t\n'

def test_jellyfish_gen(test_fasta):
    jellyfish_gen(2, test_fasta)
    expected = Path("mer_counts.jf")
    assert expected.exists()
    #TODO I suppose we are more testing jellyfish than we are the jellyfish_gen function below...
    expected_content = subprocess.run(f"jellyfish dump {expected}".split(),
                                      capture_output=True,
                                      check=True,
                                      encoding='utf-8').stdout
    assert expected_content == '>2\nAT\n>1\nCA\n>2\nGC\n>2\nTG\n'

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


@pytest.mark.parametrize(
    "test_isatty, expected",
    [
        (True, "\x1b[32mA\x1b[0m\x1b[31mT\x1b[0mGC"),
        (False, "ATGC"),
    ],
)
def test_insert_character_for_colour(monkeypatch: pytest.MonkeyPatch, test_isatty: bool, expected: str) -> None:
    # Arrange
    monkeypatch.setattr(os, "isatty", lambda fd: test_isatty)
    monkeypatch.setattr("sys.stdout.isatty", lambda: test_isatty)
    monkeypatch.setattr("sys.stdout.fileno", lambda: 1)

    # Act
    kmer = 'ATGC'
    position_list = [0, 1]
    red_zone = (1, 2)
    output = insert_character_for_colour(kmer, position_list, red_zone)

    # Assert
    assert output == expected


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

def test_get_snps(test_msa, test_ref_position_list):
    output = get_snps(test_msa, ref_position_in_msa=0, msa_position=0, ref_position_list=test_ref_position_list)
    assert output == None
    output = get_snps(test_msa, ref_position_in_msa=0, msa_position=1, ref_position_list=test_ref_position_list)
    assert output == None
    output = get_snps(test_msa, ref_position_in_msa=0, msa_position=2, ref_position_list=test_ref_position_list)
    assert output == ('3', 1)
    output = get_snps(test_msa, ref_position_in_msa=0, msa_position=5, ref_position_list=test_ref_position_list)
    assert output == ('4', 1)

def test_generate_snp_dict(test_msa, test_ref_position_list):
    output = generate_snp_dict(test_msa, ref_position_in_msa=0, ref_position_list=test_ref_position_list, sequence_length=12)
    #TODO Note that there is ambiguity in position 4 here as it could refer to the 4th position in the reference (constant C) or any subsequent position in the gap which are also classified under the 4th position as per get_base_coordinates() behaviour.
    assert output == {'3': [1], '4': [1, 1, 2, 2], '5': [1], '6': [1], '7': [1], '8': [1]}
