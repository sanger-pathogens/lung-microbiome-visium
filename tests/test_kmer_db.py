import pytest

from kmer_db import *


@pytest.fixture
def test_multifasta_genes(tmp_path):
    fasta = tmp_path / "test.fa"
    fasta.write_text(">test1\n" "ATGCATGC\n" ">test2\n" "ATGCATGG")
    return fasta


@pytest.fixture
def test_pickle(tmp_path):
    pickle_db = tmp_path / "test.pickle"
    with open(pickle_db, "wb") as f:
        pickle.dump({"AT": 1, "CA": 2, "GC": 1, "AG": 1, "GT": 1}, f)
    return pickle_db


def test_generate_multifasta_kmer_dict(test_multifasta_genes):
    output = generate_multifasta_kmer_dict(4, test_multifasta_genes)
    assert output == {
        "test1": {"GCAT": 1.0, "CATG": 1.0, "ATGC": 2.0, "TGCA": 1.0},
        "test2": {"GCAT": 1.0, "ATGG": 1.0, "ATGC": 1.0, "CATG": 1.0, "TGCA": 1.0},
    }


def test_get_kmers_from_multifasta_kmer_dict():
    kmer_dict = {
        "test1": {"AT": 2, "CA": 3, "GC": 2},
        "test2": {"AG": 2, "CA": 3, "GT": 2},
    }
    output = get_kmers_from_multifasta_kmer_dict(kmer_dict)
    assert output == ["AT", "CA", "GC", "AG", "CA", "GT"]


def test_pickle_gen(tmp_path, caplog):
    caplog.set_level(logging.INFO)
    pickle_db_name = tmp_path / "db.pickle"
    kmer_list = ["AT", "CA", "GC", "AG", "CA", "GT"]
    output = pickle_gen(kmer_list, pickle_db_name)
    assert output is None
    assert caplog.text != ""
    assert pickle_db_name.is_file()
    with open(pickle_db_name, "rb") as f:
        assert pickle.load(f) == {"AT": 1, "CA": 2, "GC": 1, "AG": 1, "GT": 1}


def test_retrieve_seq_by_count_from_pickle(test_pickle):
    output = retrieve_seq_by_count_from_pickle(test_pickle, count=1)
    assert output == ["AT", "GC", "AG", "GT"]
    output = retrieve_seq_by_count_from_pickle(test_pickle, count=2)
    assert output == ["CA"]
