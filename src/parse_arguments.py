import argparse


def parse_arguments() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Probe design tool",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    parser.add_argument(
        "--target_gene_file",
        default="MAB_genes.fa",
        help="A file containing a set of target genes in multi fasta format.",
    )
    parser.add_argument(
        "--on_target_genome_file",
        default="M_ab.fa",
        help="A reference genome for your target organism to verify position of target gene.",
    )
    parser.add_argument(
        "--kmer_size", default=50, help="Specified length of kmer (default = 50)"
    )
    parser.add_argument(
        "--position",
        default=24,
        help="Position for targeted base (usually the halfway point of the probe)",
    )
    parser.add_argument(
        "--base", default="T", help="Base used as target in chosen position in probe"
    )
    parser.add_argument(
        "--gc_min",
        default=44,
        help="Minimum allowed GC %% on either side of the chosen base",
    )
    parser.add_argument(
        "--gc_max",
        default=72,
        help="Maximum allowed GC %% on either side of the chosen base",
    )
    parser.add_argument(
        "--snp_file", help="Optional file containing SNP locations in provided MSA"
    )
    parser.add_argument(
        "--red_zone_start",
        type=int,
        help="Start (inclusive) of the zone where red_zone_threshold SNPs are allowed",
    )
    parser.add_argument(
        "--red_zone_end",
        type=int,
        help="End (inclusive) of the zone where red_zone_threshold SNPs are allowed",
    )
    parser.add_argument(
        "--red_zone_threshold",
        type=int,
        default=0,
        help="Number of SNPs allowed in red zone (red_zone_start, red_zone_end)",
    )
    parser.add_argument(
        "--green_zone_threshold",
        type=int,
        default=5,
        help="Number of SNPs allowed on each side of the red zone",
    )
    default_msa_file = "/lustre/scratch125/pam/teams/team216/sd28/lung-microbiome-visium/pangenome_out/ppanggolin_output_DATE2023-09-01_HOUR12.54.01_PID187635/msa/all_genome_alignment.aln"
    parser.add_argument(
        "--msa_file",
        default=default_msa_file,
        help="Multiple sequence alignment from pangenome analysis pipeline",
    )
    parser.add_argument("--ref_id", help="Reference ID in MSA file")
    parser.add_argument(
        "--db_path",
        default="/lustre/scratch127/pam/others/jellyfish_db/results/",
        help="Path to database created with jelly generator",
    )
    parser.add_argument(
        "--threads",
        default=16,
        help="How many parallel processes to use to query jellyfish databases",
    )
    parser.add_argument(
        "--log_file", default="run.log", help="File to output kmer comparison log"
    )
    parser.add_argument(
        "--results_file", default="kmer_results.txt", help="File to output results"
    )
    return parser.parse_args()
