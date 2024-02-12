import os
import pytest
import subprocess

from pathlib import Path


FILE_DIR = Path(__file__).parent
SCRIPT = FILE_DIR / "../src/visium_prototype.py"
INTEGRATION_TEST_DATA = FILE_DIR / "data"


class CmdArgs:
    def __init__(self, log_file, results_file):
        self.target_gene_file = f"{INTEGRATION_TEST_DATA}/gene_valid_kmer.fa"
        self.on_target_genome_file = f"{INTEGRATION_TEST_DATA}/genome.fa"
        self.db_path = f"{INTEGRATION_TEST_DATA}/off_target_db"
        self.snp_file = f"{INTEGRATION_TEST_DATA}/snps_empty.txt"
        self.kmer_size = 50
        self.position = 24
        self.base = "T"
        self.gc_min = 44
        self.gc_max = 72
        self.red_zone_start = 22
        self.red_zone_end = 29
        self.red_zone_threshold = 0
        self.green_zone_threshold = 5
        self.ref_id = ""
        self.threads = 1
        self.log_file = log_file
        self.results_file = results_file
        self.blacklist_taxon = ""
        self.blacklist_accession = ""
        self.taxon_table = ""

    def use_msa_file(self, msa_file=""):
        if hasattr(self, "snp_file"):
            del self.snp_file
        self.msa_file = msa_file

    def list(self, verbose_log=True):
        cmd_args = []
        for arg, value in vars(self).items():
            if not arg.startswith("_"):
                cmd_args.extend([f"--{arg}", str(value)])
        if verbose_log:
            cmd_args.append("--verbose_log")
        return cmd_args


@pytest.fixture
def tmp_log_file_path(tmp_path):
    yield tmp_path / "run.log"


@pytest.fixture
def tmp_results_file_path(tmp_path):
    yield tmp_path / "kmer_results.fasta"


@pytest.fixture
def args(tmp_log_file_path, tmp_results_file_path):
    yield CmdArgs(tmp_log_file_path, tmp_results_file_path)


@pytest.fixture
def run_script():
    def runner(*args):
        cmd = ["python", SCRIPT, *args]
        return subprocess.run(cmd, capture_output=True, text=True)

    yield runner


@pytest.fixture
def cd_tmpdir(tmp_path):
    os.chdir(tmp_path)


def common_assertions(args, process, success=True):
    if success:
        assert process.returncode == 0
    else:
        assert process.returncode != 0
    assert Path(args.log_file).is_file() is success
    assert Path(args.results_file).is_file() is success


def get_output_file_lines(args):
    with open(args.results_file) as f:
        return [line.rstrip("\n") for line in f.readlines()]


def test_valid_kmer(run_script, args):
    # Arrange
    args.target_gene_file = f"{INTEGRATION_TEST_DATA}/gene_valid_kmer.fa"

    # Act
    process = run_script(*args.list())

    # Assert
    common_assertions(args, process)
    assert get_output_file_lines(args) == [
        ">gene_valid_kmer_25:75 1/1 kmers out of 1",
        "GGGGGGGGGGGGAAAAAAAAAAAATAAAAAAAAAAAAGGGGGGGGGGGGG",
    ]


def test_valid_kmer_with_context(run_script, args):
    # Arrange
    args.target_gene_file = f"{INTEGRATION_TEST_DATA}/gene_valid_kmer_with_context.fa"

    # Act
    process = run_script(*args.list())

    # Assert
    common_assertions(args, process)
    assert get_output_file_lines(args) == [
        ">gene_valid_kmer_with_context_25:75 1/1 kmers out of 1",
        "GGGGGGGGGGGGAAAAAAAAAAAATAAAAAAAAAAAAGGGGGGGGGGGGG",
    ]


def test_reverse_complement(run_script, args):
    # Arrange
    args.target_gene_file = (
        f"{INTEGRATION_TEST_DATA}/gene_valid_kmer_reverse_complement.fa"
    )

    # Act
    process = run_script(*args.list())

    # Assert
    common_assertions(args, process)
    assert get_output_file_lines(args) == [
        # NOTE: The A is not the target base in the seq below, it is the T just before it!
        ">gene_reverse_complement_25:75 1/1 kmers out of 1",
        "CCCCCCCCCCCCCTTTTTTTTTTTTATTTTTTTTTTTTCCCCCCCCCCCC",
    ]


def test_invalid_gc_kmer(run_script, args):
    # Arrange
    args.target_gene_file = f"{INTEGRATION_TEST_DATA}/gene_invalid_gc_kmer.fa"

    # Act
    process = run_script(*args.list())

    # Assert
    common_assertions(args, process)
    assert get_output_file_lines(args) == []


def test_missing_target_base_kmer(run_script, args):
    # Arrange
    args.target_gene_file = f"{INTEGRATION_TEST_DATA}/gene_missing_target_base_kmer.fa"

    # Act
    process = run_script(*args.list())

    # Assert
    common_assertions(args, process)
    assert get_output_file_lines(args) == []


def test_off_target_db_kmer_fwd(run_script, args):
    # Arrange
    args.target_gene_file = f"{INTEGRATION_TEST_DATA}/gene_off_target_db_kmer_fwd.fa"

    # Act
    process = run_script(*args.list())

    # Assert
    common_assertions(args, process)
    assert get_output_file_lines(args) == []


def test_off_target_db_kmer_rev(run_script, args):
    # Arrange
    args.target_gene_file = f"{INTEGRATION_TEST_DATA}/gene_off_target_db_kmer_rev.fa"

    # Act
    process = run_script(*args.list())

    # Assert
    common_assertions(args, process)
    assert get_output_file_lines(args) == []


def test_duplicate_valid_kmers_within_gene(run_script, args):
    # Arrange
    args.target_gene_file = (
        f"{INTEGRATION_TEST_DATA}/gene_duplicate_valid_kmers_within_gene.fa"
    )

    # Act
    process = run_script(*args.list())

    # Assert
    common_assertions(args, process)
    assert get_output_file_lines(args) == [
        ">gene_within_gene_duplicate_valid_kmers_100:150 1/2 kmers out of 2",
        "GGGGGGGGGGGGCAAAAAAAAAAATAAAAAAAAAAACGGGGGGGGGGGGG",
        ">gene_within_gene_duplicate_valid_kmers_150:200 2/2 kmers out of 2",
        "GGGGGGGGGGGGCAAAAAAAAAAATAAAAAAAAAAACGGGGGGGGGGGGG",
    ]


def test_duplicate_valid_kmers_between_gene(run_script, args):
    # Arrange
    args.target_gene_file = (
        f"{INTEGRATION_TEST_DATA}/gene_duplicate_valid_kmers_between_gene.fa"
    )

    # Act
    process = run_script(*args.list())

    # Assert
    common_assertions(args, process)
    assert get_output_file_lines(args) == []


def test_duplicate_valid_kmers_in_on_target_ref(run_script, args):
    # Arrange
    args.target_gene_file = (
        f"{INTEGRATION_TEST_DATA}/gene_duplicate_valid_kmers_in_on_target_ref.fa"
    )

    # Act
    process = run_script(*args.list())

    # Assert
    common_assertions(args, process)
    assert get_output_file_lines(args) == []


def test_red_zone_snps_invalid_kmer(run_script, args):
    # Arrange
    args.target_gene_file = f"{INTEGRATION_TEST_DATA}/gene_valid_kmer.fa"
    args.snp_file = f"{INTEGRATION_TEST_DATA}/snps_red_zone.txt"
    args.red_zone_threshold = 0

    # Act
    process = run_script(*args.list())

    # Assert
    common_assertions(args, process)
    assert get_output_file_lines(args) == []


def test_red_zone_snps_valid_kmer(run_script, args):
    # Arrange
    args.target_gene_file = f"{INTEGRATION_TEST_DATA}/gene_valid_kmer.fa"
    args.snp_file = f"{INTEGRATION_TEST_DATA}/snps_red_zone.txt"
    args.red_zone_threshold = 1

    # Act
    process = run_script(*args.list())

    # Assert
    common_assertions(args, process)
    assert get_output_file_lines(args) == [
        ">gene_valid_kmer_25:75 1/1 kmers out of 1",
        "GGGGGGGGGGGGAAAAAAAAAAAATAAAAAAAAAAAAGGGGGGGGGGGGG",
    ]


def test_green_zone_snps_invalid_kmer(run_script, args):
    # Arrange
    args.target_gene_file = f"{INTEGRATION_TEST_DATA}/gene_valid_kmer.fa"
    args.snp_file = f"{INTEGRATION_TEST_DATA}/snps_green_zone.txt"
    args.green_zone_threshold = 5

    # Act
    process = run_script(*args.list())

    # Assert
    common_assertions(args, process)
    assert get_output_file_lines(args) == []


def test_green_zone_snps_valid_kmer(run_script, args):
    # Arrange
    args.target_gene_file = f"{INTEGRATION_TEST_DATA}/gene_valid_kmer.fa"
    args.snp_file = f"{INTEGRATION_TEST_DATA}/snps_green_zone.txt"
    args.green_zone_threshold = 6

    # Act
    process = run_script(*args.list())

    # Assert
    common_assertions(args, process)
    assert get_output_file_lines(args) == [
        ">gene_valid_kmer_25:75 1/1 kmers out of 1",
        "GGGGGGGGGGGGAAAAAAAAAAAATAAAAAAAAAAAAGGGGGGGGGGGGG",
    ]


def test_reverse_complement_green_zone_snps_invalid_kmer(run_script, args):
    # Arrange
    args.target_gene_file = (
        f"{INTEGRATION_TEST_DATA}/gene_valid_kmer_reverse_complement.fa"
    )
    args.snp_file = f"{INTEGRATION_TEST_DATA}/snps_green_zone.txt"
    args.green_zone_threshold = 5
    args.red_zone_start = 1
    args.red_zone_end = 6
    args.red_zone_threshold = 6

    # Act
    process = run_script(*args.list())

    # Assert
    common_assertions(args, process)
    assert get_output_file_lines(args) == []


def test_reverse_complement_red_zone_snps_invalid_kmer(run_script, args):
    # Arrange
    args.target_gene_file = (
        f"{INTEGRATION_TEST_DATA}/gene_valid_kmer_reverse_complement.fa"
    )
    args.snp_file = f"{INTEGRATION_TEST_DATA}/snps_red_zone_asymmetric.txt"
    args.red_zone_start = 45
    args.red_zone_end = 50
    args.red_zone_threshold = 0

    # Act
    process = run_script(*args.list())

    # Assert
    common_assertions(args, process)
    assert get_output_file_lines(args) == []
