#!/usr/bin/env python3

import argparse
import json
import logging
from pathlib import Path
from collections import namedtuple, defaultdict, OrderedDict

from Bio import AlignIO, SeqIO
from Bio.Application import ApplicationError
from Bio.SeqRecord import SeqRecord
from Bio.Seq import Seq

from blacklist import create_accession_blacklist, create_taxon_blacklist
from blast_search import search_blastdb

from check_snps import (
    get_snp_dict_from_file,
    generate_snp_dict_for_msa,
    get_hits_with_acceptable_snps,
)
from gene_check import find_genes_in_reference
from kmer_db import (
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
from check_snps import get_snp_dict_from_file, generate_snp_dict_for_msa, snps_allowed
from jellyfish_utils import count_jellyfish, query_jellyfish_from_table
from taxon_translate import accession2taxid, taxonid2taxonname
from exceptions import GeneNotFoundError

def calculate_pool_size(requested_threads: int) -> int:
        return requested_threads * 3

def validate_red_zone(start: int, end: int, kmer_size: int) -> tuple[int, int]:
    """
    Validate red zone parameters

    Red zone parameters should give a closed (inclusive) interval [start, end], but the function will return a
    range interval [start - 1, end).
    """
    if start is None:
        start = 1
    if end is None:
        end = kmer_size
    assert start < end
    assert end <= kmer_size
    return (start - 1, end)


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


def get_kmer_candidates(args: argparse.Namespace, jelly_db_files: list) -> list:
    # TODO pass in validated args
    on_target_genome = SeqIO.read(args.on_target_genome_file, "fasta")
    on_target_jelly_hash = count_jellyfish(on_target_genome, args.kmer_size, 1024, 5)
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
        logging.error(str(e))

    filtered_kmers = []
    for gene in genes:
        kmers_dict = find_kmers(gene.seq, args.kmer_size)

        sorted_kmers = convert_to_named_tuples(
            kmers_dict, gene.start_coord, gene.end_coord, gene.name, gene.strand
        )

        print(f"{len(sorted_kmers)} total kmers to check in {gene.name}")
        logging.info(f"checking {len(sorted_kmers)} kmers for {gene.name}")
        fail_reason = defaultdict(int)
        for kmer in sorted_kmers:
            filter_result = kmer_filter_status(
                kmer, args, jelly_db_files, snp_dict, on_target_jelly_hash
            )
            if filter_result == "Passes":
                filtered_kmers.append(kmer)
            else:
                fail_reason[filter_result] += 1

        accepted_count = log_by_gene(fail_reason, gene.name, len(sorted_kmers))
        logging.info(
            f"{accepted_count} being checked against off-targets for {gene.name}"
        )

    logging.info(f"--------- checking filtered kmers ---------")

    print(f"{len(filtered_kmers)} kmers passed filtering")

    pool_size = calculate_pool_size(args.threads)

    kmer_candidates = []
    for count, kmer in enumerate(filtered_kmers, 1):
        logging.info(f"checking {kmer.kmer} {count}/{len(filtered_kmers)}")
        print(f"{count}/{len(filtered_kmers)}")
        if kmer_has_acceptable_off_targets(
            kmer,
            args.translate_off_target,
            args.progress_bar,
            args.ncbi_help_email,
            pool_size,
            jelly_db_files,
            args.accepted_off_target_hits,
            args.cap_off_target_hits,
        ):
            kmer_candidates.append(kmer)
    return kmer_candidates


def on_target_reporting(on_target_hits: int, kmer_tuple: namedtuple):
    match on_target_hits:
        case _ if on_target_hits == 0:
            logging.info(
                f"kmer from input {kmer_tuple.gene} was not found in on-target seqeunces entirely: {kmer_tuple.kmer} {on_target_hits}"
            )

        case _ if on_target_hits > kmer_tuple.count:
            logging.info(
                f"kmer from {kmer_tuple.gene} was found outside of the target gene in on-target seqeunces: {kmer_tuple.kmer} {on_target_hits}"
            )

        case _ if on_target_hits < kmer_tuple.count:
            logging.info(
                f"kmer from {kmer_tuple.gene} was found less often then in the target gene alone - is input correct: {kmer_tuple.kmer} {on_target_hits}"
            )


def log_by_gene(fail_reasons: dict, gene, total_kmers):
    logging.info(f"from {total_kmers} in {gene}")
    for failed_on, count in fail_reasons.items():
        logging.info(f"{failed_on}: {count}/{total_kmers}")
        total_kmers -= count
    return total_kmers


def kmer_filter_status(
    kmer_tuple: namedtuple,
    args: argparse.Namespace,
    jelly_db_files: list,
    snp_dict: dict,
    on_target_jelly_hash: dict,
) -> bool:
    if not seq_has_base_at_position(kmer_tuple.kmer, args.position, args.base):
        if args.verbose_log:
            logging.info(
                f"kmer from {kmer_tuple.gene} does not have target base: {kmer_tuple.kmer}"
            )
        return f"Incorrect target base {args.base}"
    if not gc_content_around_position_within_range(
        kmer_tuple.kmer, args.position, gc_min=args.gc_min, gc_max=args.gc_max
    ):
        if args.verbose_log:
            logging.info(
                f"kmer from {kmer_tuple.gene} does not have gc content within specified range: {kmer_tuple.kmer}"
            )
        return f"Incorrect_GC_content {args.gc_min}-{args.gc_max}"

    on_target_check = query_jellyfish_from_table(kmer_tuple.kmer, on_target_jelly_hash)
    if on_target_check != kmer_tuple.count:
        on_target_reporting(on_target_check, kmer_tuple)
        return "Not located in target reference"

    red_zone = validate_red_zone(args.red_zone_start, args.red_zone_end, args.kmer_size)
    acceptable_hits = get_hits_with_acceptable_snps(
        kmer_tuple.coords,
        kmer_tuple.strand,
        snp_dict,
        red_zone,
        args.green_zone_threshold,
        args.red_zone_threshold,
    )
    if not acceptable_hits:
        logging.info(
            f"kmer from {kmer_tuple.gene} has too many snps: {kmer_tuple.kmer}"
        )
        return "Above acceptable number of SNPS"

    kmer_tuple.accepted_hits.extend(acceptable_hits)
    return "Passes"


def kmer_has_acceptable_off_targets(
    kmer: namedtuple,
    translate_off_target: bool,
    progress_bar: bool,
    ncbi_help_email: str,
    processes: int,
    jelly_db_files: list,
    accepted_off_target_hits: int,
    cap_off_target_hits: int,
) -> bool:
    kmer_off_target_hits = get_off_target_hits(
        processes, kmer, jelly_db_files, progress_bar, cap_off_target_hits
    )
    if len(kmer_off_target_hits) > accepted_off_target_hits:
        taxa = {}
        for accession, count in kmer_off_target_hits:
            if translate_off_target:
                off_target_name = taxonid2taxonname(
                    accession2taxid(accession), ncbi_help_email
                )
            else:
                off_target_name = accession
            taxa[off_target_name] = count
        formatted_off_target = ", ".join(f"{k}:{v}" for k, v in taxa.items())
        logging.info(
            f"kmer failed as it was seen {len(taxa)} times in off target(s) {formatted_off_target} : {kmer.kmer}"
        )
        return False

    logging.info(
        f"kmer with acceptable number of snps and copies in the off targets found between {kmer.accepted_hits}: {kmer.kmer}"
    )
    return True


def format_seq_records(kmer_candidates: list):
    record_list = []
    for kmer in kmer_candidates:
        # as there can be multiple hits and so multiple coords you have to loop over these seperately!
        per_kmer_count = 1
        for hit in kmer.accepted_hits:
            start, end = hit
            header = f"{kmer.gene}_{start}:{end}"
            record_of_count = (
                f"{per_kmer_count}/{len(kmer.accepted_hits)} kmers out of {kmer.count}"
            )
            record = SeqRecord(
                Seq(str(kmer.kmer)), id=header, description=record_of_count
            )
            record_list.append(record)
            per_kmer_count += 1
    return record_list


def main() -> None:
    args = parse_arguments()
    set_up_logging(args.log_file)

    jelly_db_file_list = list(Path(args.db_path).rglob("*.jf"))

    if any([args.blacklist_taxon, args.blacklist_accession]):
        master_blacklist = []
        if args.blacklist_accession:
            print("removing blacklisted accessions from off-target")
            master_blacklist.extend(
                create_accession_blacklist(args.blacklist_accession, Path(args.db_path))
            )
        if args.blacklist_taxon:
            print("removing blacklisted taxa from off-target")
            master_blacklist.extend(
                create_taxon_blacklist(
                    args.blacklist_taxon, args.taxon_table, Path(args.db_path)
                )
            )

        jelly_db_file_list = [
            path for path in jelly_db_file_list if path not in master_blacklist
        ]

    with open(args.log_file, "w") as file:
        kmer_candidates = get_kmer_candidates(args, jelly_db_file_list)
        logging.info(
            f"Writing {len(kmer_candidates)} kmer candidates to file: {args.results_file}"
        )

    seq_records = format_seq_records(kmer_candidates)

    print(f"{len(seq_records)} being output to file {args.results_file}")
    with open(args.results_file, "w") as f:
        SeqIO.write(seq_records, f, "fasta")

    with open(args.blast_config) as f:
        blast_config = json.load(f)

    if args.blastdb:
        print(f"Searching candidate kmers against BLAST database(s): {args.blastdb}")
        try:
            search_blastdb(
                args.results_file, args.blastdb, args.blast_output, blast_config
            )
            print(f"BLAST results output to {args.blast_output}")
        except ApplicationError as e:
            logging.error(str(e))


if __name__ == "__main__":
    main()
