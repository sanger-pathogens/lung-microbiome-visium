#!/usr/bin/env python3

import argparse
import logging
from pathlib import Path

from Bio import AlignIO, SeqIO

from check_snps import (
    get_snp_dict_from_file,
    generate_snp_dict_for_msa,
    get_hits_with_acceptable_snps,
)
from gene_check import find_genes_in_reference, find_hits_in_genes
from kmer_db import generate_kmer_db, retrieve_seq_by_count_from_pickle
from off_target import get_off_target_hits
from parse_arguments import parse_arguments
from seq_utils import (
    reverse_complement,
    seq_has_base_at_position,
    gc_content_around_position_within_range,
    find_subsequences,
)


def validate_red_zone(start: int, end: int, kmer_size: int) -> tuple[int, int]:
    """
    Validate red zone parameters

    Red zone parameters should give a closed (inclusive) interval [start, end], but the function will return a
    range interval [start, end + 1).
    """
    if start is None:
        start = 0
    if end is None:
        end = kmer_size - 1
    assert start < end
    assert end <= kmer_size
    return (start, end + 1)


def set_up_logging(log_file) -> None:
    logfile = Path(".") / log_file
    fh = logging.FileHandler(logfile, mode="w")
    fh.setLevel(logging.DEBUG)
    sh = logging.StreamHandler()
    sh.setLevel(logging.WARNING)
    logging.basicConfig(
        level=logging.DEBUG,
        format="%(asctime)s - %(levelname)s - %(message)s",
        datefmt="%Y-%m-%d %H:%M:%S",
        handlers=[fh, sh],
    )


def find_hits_in_on_target_genome(
    kmer: str, genome: SeqIO.SeqRecord
) -> list[tuple[int, int]]:
    genome = str(genome.seq)
    hits = find_subsequences(kmer, genome)
    kmer = reverse_complement(kmer)
    hits.extend(find_subsequences(kmer, genome))
    return hits


def kmer_passes_filters(
    kmer: str,
    args: argparse.Namespace,
    on_target_genome: SeqIO.SeqRecord,
    gene_coords: dict[str, tuple[int, int]],
    jelly_db_files: list,
    snp_dict: dict,
) -> bool:
    # TODO pass in validated args
    if not seq_has_base_at_position(kmer, args.position, args.base):
        logging.info(f"kmer does not have target base: {kmer}")
        return False

    if not gc_content_around_position_within_range(
        kmer, args.position, gc_min=args.gc_min, gc_max=args.gc_max
    ):
        logging.info(f"kmer does not have gc content within specified range: {kmer}")
        return False

    kmer_on_target_hits = find_hits_in_on_target_genome(kmer, on_target_genome)
    kmer_hits_in_genes = find_hits_in_genes(gene_coords, kmer_on_target_hits)
    if len(kmer_hits_in_genes) == 0:
        logging.info(f"kmer was not found in on-target seqeunces: {kmer}")
        return False
    elif len(kmer_hits_in_genes) > 1:
        logging.info(f"kmer found in multiple genes: {kmer}")
        return False
    else:
        [(target_gene, kmer_hits_in_target_gene)] = kmer_hits_in_genes.items()
    if len(kmer_hits_in_target_gene) < len(kmer_on_target_hits):
        logging.info(f"kmer found outside genes: {kmer}")
        return False

    kmer_off_target_hits = get_off_target_hits(args.threads, kmer, jelly_db_files)
    if kmer_off_target_hits:
        logging.info(
            f"kmer failed as it was in off target(s) {kmer_off_target_hits} : {kmer}"
        )
        return False

    red_zone = validate_red_zone(args.red_zone_start, args.red_zone_end, args.kmer_size)
    acceptable_hits = get_hits_with_acceptable_snps(
        kmer_hits_in_target_gene,
        snp_dict,
        red_zone,
        args.green_zone_threshold,
        args.red_zone_threshold,
    )
    if not acceptable_hits:
        logging.info(f"kmer has too many snps: {kmer}")
        return False

    logging.info(
        f"kmer with acceptable number of snps found for {target_gene} at {acceptable_hits}: {kmer}"
    )
    return True


def get_unique_kmers(kmer_size: int, target_gene_file: str) -> list:
    # move to kmer db?
    pickle_db_name = Path(target_gene_file).with_suffix(".pickle")
    if not Path(pickle_db_name).is_file():
        generate_kmer_db(pickle_db_name, kmer_size, target_gene_file)
    else:
        print(
            f"using pre-generated pickle file containing db of kmers {pickle_db_name}"
        )
    return retrieve_seq_by_count_from_pickle(pickle_db_name, 1)


def main() -> None:
    args = parse_arguments()
    set_up_logging(args.log_file)
    on_target_genome = SeqIO.read(args.on_target_genome_file, "fasta")
    try:
        gene_coords = find_genes_in_reference(
            args.target_gene_file, args.on_target_genome_file
        )
    except GeneNotFoundError as e:
        logging.error(str(e.value))
    jelly_db_files = list(Path(args.db_path).rglob("*.jf"))
    if args.snp_file:
        snp_dict = get_snp_dict_from_file(args.snp_file)
    else:
        ref_id = args.ref_id
        if ref_id is None:
            ref_id = open(args.msa_file).readline().replace(">", "").rstrip()
        alignment = AlignIO.read(args.msa_file, "fasta")
        snp_dict = generate_snp_dict_for_msa(alignment, ref_id)

    unique_kmers = get_unique_kmers(args.kmer_size, args.target_gene_file)

    primer_candidates = set()
    with open(args.log_file, "w") as file:
        print(f"{len(unique_kmers)} kmers to check")
        for count, kmer in enumerate(unique_kmers, 1):
            logging.info(f"checking {kmer} {count}/{len(unique_kmers)}")
            if kmer_passes_filters(
                kmer, args, on_target_genome, gene_coords, jelly_db_files, snp_dict
            ):
                primer_candidates.add(kmer)

    with open(args.results_file, "w") as f:
        logging.info(f"Writing primer candidates to file: {args.results_file}")
        f.writelines(f"{kmer}\n" for kmer in primer_candidates)


if __name__ == "__main__":
    main()
