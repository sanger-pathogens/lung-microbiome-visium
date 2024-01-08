#!/usr/bin/env python3

import argparse
import logging
from pathlib import Path
from collections import namedtuple

from Bio import AlignIO, SeqIO

from kmer_db import generate_kmer_db, retrieve_seq_by_count_from_pickle, find_kmers, convert_to_named_tuples
from off_target import get_off_target_hits
from parse_arguments import parse_arguments
from seq_utils import (
    reverse_complement,
    seq_has_base_at_position,
    gc_content_around_position_within_range,
    find_subsequence,
)
from check_snps import get_snp_dict_from_file, generate_snp_dict_for_msa, snps_allowed
from jellyfish_utils import count_jellyfish, query_jellyfish_from_table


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


def check_on_target_genome(
    kmer: str, genome: SeqIO.SeqRecord
) -> tuple[int, int]:
    start, end = find_subsequence(kmer, genome.seq)
    if start == -1:
        kmer = reverse_complement(kmer)
        start, end = find_subsequence(kmer, genome.seq)
    return start, end


def kmer_passes_filters(
    kmer_tuple: tuple,
    args: argparse.Namespace,
    jelly_db_files: list,
    snp_dict: dict,
    on_target_jelly_hash: dict,
) -> bool:
    # TODO pass in validated args
    if not seq_has_base_at_position(kmer_tuple.kmer, args.position, args.base):
        logging.info(f"kmer does not have target base: {kmer_tuple.kmer}")
        return False
    if not gc_content_around_position_within_range(
        kmer_tuple.kmer, args.position, gc_min=args.gc_min, gc_max=args.gc_max
    ):
        logging.info(f"kmer does not have gc content within specified range: {kmer_tuple.kmer}")
        return False

    on_target_hit = query_jellyfish_from_table(kmer_tuple.kmer, on_target_jelly_hash)
    if on_target_hit != kmer_tuple.count:
        logging.info(f"kmer was not found in on-target seqeunces: {kmer_tuple.kmer}")
        return False

    red_zone = validate_red_zone(args.red_zone_start, args.red_zone_end, args.kmer_size)
    if not snps_allowed(
        kmer_tuple.start,
        args.kmer_size,
        snp_dict,
        red_zone,
        args.green_zone_threshold,
        args.red_zone_threshold,
    ):
        logging.info(f"kmer has too many snps: {kmer_tuple.kmer}")
        return False

    return start_coord

def kmer_not_in_off_target(
    start_and_kmer: tuple,
    threads: int,
    jelly_db_files: list,
) -> bool:
    start_coord, kmer = start_and_kmer
    kmer_off_target_hits = get_off_target_hits(threads, kmer, jelly_db_files)
    if kmer_off_target_hits:
        logging.info(
            f"kmer failed as it was in off target(s) {kmer_off_target_hits} : {kmer.kmer}"
        )
        return False

    logging.info(f"kmer with acceptable number of snps and no copies in the off targets found at {start_coord}: {kmer.kmer}")
    return True

def get_sorted_kmers(kmer_size: int, target_gene_file: str) -> list:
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
    on_target_jelly_hash = count_jellyfish(on_target_genome, args.kmer_size, 1024, 5)
    jelly_db_files = list(Path(args.db_path).rglob("*.jf"))
    if args.snp_file:
        snp_dict = get_snp_dict_from_file(args.snp_file)
    else:
        ref_id = args.ref_id
        if ref_id is None:
            ref_id = open(args.msa_file).readline().replace(">", "").rstrip()
        alignment = AlignIO.read(args.msa_file, "fasta")
        snp_dict = generate_snp_dict_for_msa(alignment, ref_id)

    kmers_dict = find_kmers(args.target_gene_file, args.kmer_size)

    sorted_kmers = convert_to_named_tuples(kmers_dict)

    filtered_kmers = []
    primer_candidates = set()
    with open(args.log_file, "w") as file:
        print(f"{len(sorted_kmers)} total kmers to check")
        logging.info(f"checking {len(sorted_kmers)} kmers")
        for count, kmer in enumerate(sorted_kmers, 1):
            start_coord = kmer_passes_filters(
                kmer, args, jelly_db_files, snp_dict, on_target_jelly_hash
            )
            if start_coord:
                filtered_kmers.append(tuple((start_coord, kmer)))
        
        logging.info(f"--------- checking filtered kmers ---------")

        print(f"{len(filtered_kmers)} kmers passed filtering")

        for count, position_and_kmer in enumerate(filtered_kmers, 1):
            logging.info(f"checking {position_and_kmer[1]} {count}/{len(filtered_kmers)}")
            print(f"{count}/{len(filtered_kmers)}")
            if kmer_not_in_off_target(
                position_and_kmer, args.threads, jelly_db_files
            ):
                primer_candidates.add(position_and_kmer[1])

    with open(args.results_file, "w") as f:
        logging.info(f"Writing primer candidates to file: {args.results_file}")
        f.writelines(f"{kmer}\n" for kmer in primer_candidates)


if __name__ == "__main__":
    main()
