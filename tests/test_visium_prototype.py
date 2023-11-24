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

