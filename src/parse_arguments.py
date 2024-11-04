import argparse
from pathlib import Path


DEFAULT_BLAST_CONFIG = (
    Path(__file__).parent.joinpath("../config/blast_params.json").resolve()
)


def add_required_args(parser: argparse.ArgumentParser) -> None:
    required_args = parser.add_argument_group("Required arguments")
    required_args.add_argument(
        "--target_gene_file",
        required=True,
        help="A file containing a set of target genes in multi fasta format.",
    )
    required_args.add_argument(
        "--on_target_genome_file",
        required=True,
        help="A reference genome (fasta) for your target organism",
    )
    required_args.add_argument(
        "--db_path",
        required=True,
        help="Path to a directory containing off-target jellyfish databases",
    )


def add_snp_file_args(parser: argparse.ArgumentParser) -> None:
    snp_file_args = parser.add_argument_group(
        "SNP file arguments", "Please provide either --snp_file or --msa_file"
    )
    snp_file_options = snp_file_args.add_mutually_exclusive_group(required=True)
    snp_file_options.add_argument(
        "--snp_file", help="File containing 1-based SNP locations in provided genome"
    )
    snp_file_options.add_argument(
        "--msa_file",
        help="Multiple sequence alignment from pangenome analysis pipeline",
    )
    snp_file_args.add_argument("--ref_id", help="Reference ID in MSA file")


def add_kmer_args(parser: argparse.ArgumentParser) -> None:
    kmer_args = parser.add_argument_group("Kmer arguments")
    kmer_args.add_argument(
        "--kmer_size",
        default=50,
        type=int,
        help="Specified length of kmer",
    )
    kmer_args.add_argument(
        "--position",
        # TODO Should we make this position a 1-based index (like we have for the red_zone and genomic coords in general)
        default=24,
        type=int,
        help="0-based position for targeted base (usually the halfway point of the probe)",
    )
    kmer_args.add_argument(
        "--base", default="T", help="Base used as target in chosen position in probe"
    )
    kmer_args.add_argument(
        "--gc_min",
        default=44,
        type=float,
        help="Minimum allowed GC %% on either side of the chosen base",
    )
    kmer_args.add_argument(
        "--gc_max",
        default=72,
        type=float,
        help="Maximum allowed GC %% on either side of the chosen base",
    )


def add_snp_zone_args(parser: argparse.ArgumentParser) -> None:
    snp_zone_args = parser.add_argument_group("SNP zone arguments")
    snp_zone_args.add_argument(
        "--red_zone_start",
        type=int,
        help="Start (inclusive, 1-based) of the zone where red_zone_threshold SNPs are allowed",
    )
    snp_zone_args.add_argument(
        "--red_zone_end",
        type=int,
        help="End (inclusive, 1-based) of the zone where red_zone_threshold SNPs are allowed",
    )
    snp_zone_args.add_argument(
        "--red_zone_threshold",
        type=int,
        default=0,
        help="Number of SNPs allowed in red zone (red_zone_start, red_zone_end)",
    )
    snp_zone_args.add_argument(
        "--green_zone_threshold",
        type=int,
        default=5,
        help="Number of SNPs allowed on each side of the red zone",
    )


def add_taxonomy_args(parser: argparse.ArgumentParser) -> None:
    taxonomy_args = parser.add_argument_group("Taxonomy arguments")
    taxonomy_args.add_argument(
        "--blacklist_taxon",
        help="File containing GTDB taxonomies to exclude from off-target search, use with --taxon_table",
    )
    taxonomy_args.add_argument(
        "--blacklist_accession",
        help="File containing accessions to exclude from off-target search",
    )
    taxonomy_args.add_argument(
        "--taxon_table",
        help="Translation table linking accession to taxonomy, required if using --blacklist_taxon",
    )
    taxonomy_args.add_argument(
        "--accepted_off_target_hits",
        type=int,
        default=0,
        help="Accepted off-target hits before failing a kmer",
    ),
    taxonomy_args.add_argument(
        "--cap_off_target_hits",
        type=int,
        default=0,
        help="Stop searching for off targets after N matches set to 0 for uncapped",
    ),


def add_blast_args(parser: argparse.ArgumentParser) -> None:
    blast_args = parser.add_argument_group("BLAST arguments")
    blast_args.add_argument(
        "--blastdb",
        nargs="*",
        help="One or more paths to (nucleotide) BLAST databases to search for kmers",
    )
    blast_args.add_argument(
        "--blast_output", default="blast_results", help="File to output BLAST results"
    )
    blast_args.add_argument(
        "--blast_config",
        default=DEFAULT_BLAST_CONFIG,
        help="JSON file of parameters to be used with blastn",
    )


def add_general_args(parser: argparse.ArgumentParser) -> None:
    general_args = parser.add_argument_group("General arguments")
    general_args.add_argument(
        "--threads",
        default=16,
        type=int,
        help="How many parallel processes to use to query jellyfish k-mer databases",
    )
    general_args.add_argument(
        "--results_file", default="kmer_results.fasta", help="File to output results"
    )
    general_args.add_argument(
        "--log_file", default="run.log", help="File to output kmer comparison log"
    )
    general_args.add_argument(
        "--verbose_log",
        action="store_true",
        help="Include filtering result for every kmer in log in addition to summary",
    ),
    general_args.add_argument(
        "--translate_off_target",
        action="store_true",
        help="Show the species for off target hits. WARNING: This option can add to runtime.",
    ),
    general_args.add_argument(
        "--progress_bar",
        action="store_false",
        help="Show the progress bar showing off target database searches",
    ),
    general_args.add_argument(
        "--ncbi_help_email",
        default="pathdevg@sanger.ac.uk",
        help="Email required by NCBI to assist or contact user based on issues with DB searches",
    )

def validate_taxonomy_args(args: argparse.Namespace, parser: argparse.ArgumentParser) -> None:
    """Validate taxonomy-related arguments."""
             
    if (args.cap_off_target_hits != 0 and 
        args.cap_off_target_hits < args.accepted_off_target_hits):
        parser.error(
            f"cap_off_target_hits ({args.cap_off_target_hits}) must be greater "
            f"than or equal to accepted_off_target_hits ({args.accepted_off_target_hits}), "
            "or 0 for uncapped"
        )

def parse_arguments() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Probe design tool",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    add_required_args(parser)
    add_snp_file_args(parser)
    add_kmer_args(parser)
    add_snp_zone_args(parser)
    add_taxonomy_args(parser)
    add_blast_args(parser)
    add_general_args(parser)

    args = parser.parse_args()

    validate_taxonomy_args(args, parser)

    return args
