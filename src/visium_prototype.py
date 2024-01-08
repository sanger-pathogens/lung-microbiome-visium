#!/usr/bin/env python3

import argparse
import logging
from pathlib import Path
from collections import namedtuple

from Bio import AlignIO, SeqIO

from check_snps import (
    get_snp_dict_from_file,
    generate_snp_dict_for_msa,
    get_hits_with_acceptable_snps,
)
from gene_check import find_genes_in_reference
from kmer_db import (
    generate_kmer_db,
    retrieve_seq_by_count_from_pickle,
    find_kmers,
    convert_to_named_tuples,
)
from off_target import get_off_target_hits
from parse_arguments import parse_arguments
from seq_utils import (
    reverse_complement,
    seq_has_base_at_position,
    gc_content_around_position_within_range,
    find_subsequence,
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


def get_kmer_candidates(args: argparse.Namespace) -> list:
    # TODO pass in validated args
    on_target_genome = SeqIO.read(args.on_target_genome_file, "fasta")
    jelly_db_files = list(Path(args.db_path).rglob("*.jf"))
    if args.snp_file:
        snp_dict = get_snp_dict_from_file(args.snp_file)
    else:
        ref_id = args.ref_id
        if ref_id is None:
            ref_id = open(args.msa_file).readline().replace(">", "").rstrip()
        alignment = AlignIO.read(args.msa_file, "fasta")
        snp_dict = generate_snp_dict_for_msa(alignment, ref_id)

    try:
        genes = find_genes_in_reference(
            args.target_gene_file, args.on_target_genome_file
        )
    except GeneNotFoundError as e:
        logging.error(str(e.value))

    filtered_kmers = []
    for gene in genes:
        kmers_dict = find_kmers(gene.seq, args.kmer_size)

        sorted_kmers = convert_to_named_tuples(kmers_dict, gene.start_coord, gene.name)

        print(f"{len(sorted_kmers)} total kmers to check")
        logging.info(f"checking {len(sorted_kmers)} kmers")
        for count, kmer in enumerate(sorted_kmers, 1):
            if kmer_passes_filters(
                kmer, args, on_target_genome, jelly_db_files, snp_dict
            ):
                filtered_kmers.append(kmer)

    logging.info(f"--------- checking filtered kmers ---------")

    print(f"{len(filtered_kmers)} kmers passed filtering")

    kmer_candidates = []
    for count, kmer in enumerate(filtered_kmers, 1):
        logging.info(f"checking {kmer.kmer} {count}/{len(filtered_kmers)}")
        print(f"{count}/{len(filtered_kmers)}")
        if kmer_not_in_off_target(kmer, args.threads, jelly_db_files):
            kmer_candidates.append(kmer)
    return kmer_candidates


def get_coords_in_on_target_genome(
    kmer: str, genome: SeqIO.SeqRecord
) -> tuple[int, int]:
    start, end = find_subsequence(kmer, genome.seq)
    if start == -1:
        kmer = reverse_complement(kmer)
        start, end = find_subsequence(kmer, genome.seq)
    return start, end


def kmer_passes_filters(
    kmer_tuple: namedtuple,
    args: argparse.Namespace,
    on_target_genome: SeqIO.SeqRecord,
    jelly_db_files: list,
    snp_dict: dict,
) -> bool:
    if not seq_has_base_at_position(kmer_tuple.kmer, args.position, args.base):
        logging.info(f"kmer does not have target base: {kmer_tuple.kmer}")
        return False
    if not gc_content_around_position_within_range(
        kmer_tuple.kmer, args.position, gc_min=args.gc_min, gc_max=args.gc_max
    ):
        logging.info(
            f"kmer does not have gc content within specified range: {kmer_tuple.kmer}"
        )
        return False

    start_coord, end_coord = get_coords_in_on_target_genome(
        kmer_tuple.kmer, on_target_genome
    )
    if start_coord == -1:
        logging.info(f"kmer was not found in on-target seqeunces: {kmer_tuple.kmer}")
        return False

    red_zone = validate_red_zone(args.red_zone_start, args.red_zone_end, args.kmer_size)
    acceptable_hits = get_hits_with_acceptable_snps(
        kmer_tuple.coords,
        snp_dict,
        red_zone,
        args.green_zone_threshold,
        args.red_zone_threshold,
    )
    if not acceptable_hits:
        logging.info(f"kmer has too many snps: {kmer_tuple.kmer}")
        return False

    kmer_tuple.accepted_hits.extend(acceptable_hits)
    return True


def kmer_not_in_off_target(
    kmer: namedtuple,
    threads: int,
    jelly_db_files: list,
) -> bool:
    kmer_off_target_hits = get_off_target_hits(threads, kmer, jelly_db_files)
    if kmer_off_target_hits:
        logging.info(
            f"kmer failed as it was in off target(s) {kmer_off_target_hits} : {kmer.kmer}"
        )
        return False

    logging.info(
        f"kmer with acceptable number of snps and no copies in the off targets found at {kmer.accepted_hits}: {kmer.kmer}"
    )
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

    with open(args.log_file, "w") as file:
        kmer_candidates = get_kmer_candidates(args)
        logging.info(f"Writing kmer candidates to file: {args.results_file}")

    with open(args.results_file, "w") as f:
        f.writelines(f"{kmer.kmer}\n" for kmer in kmer_candidates)


if __name__ == "__main__":
    main()
