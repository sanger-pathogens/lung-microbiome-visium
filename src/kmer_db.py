from collections import Counter
from pathlib import Path
import pickle
import logging

import kcounter
from Bio import SeqIO


def generate_kmer_db(pickle_db_name, kmer_size, target_gene_file) -> None:
    print(f"generating pickle db of kmers from {target_gene_file}")
    kmer_dict = generate_multifasta_kmer_dict(kmer_size, target_gene_file)
    kmers_for_db = get_kmers_from_multifasta_kmer_dict(kmer_dict)
    print("writing pickle DB")
    pickle_gen(kmers_for_db, pickle_db_name)


def generate_multifasta_kmer_dict(kmer_length: int, fasta: Path) -> dict[dict]:
    """
    Create dictionary of kmer counts for kmers of a given length from the given (multi)fasta
    """
    record_kmer_dict = {}
    with open(fasta) as f:
        seq_records = SeqIO.parse(f, "fasta")
        for record in seq_records:
            record_kmers = kcounter.count_kmers(str(record.seq), kmer_length)
            record_kmer_dict[record.id] = record_kmers
    return record_kmer_dict


def get_kmers_from_multifasta_kmer_dict(kmer_dict: dict) -> list:
    """
    Return list of kmers from kmer dictionary

    Note: includes kmers with within-gene counts > 1
    """
    kmers = []
    for seq_id, kmer_dict_for_seq_id in kmer_dict.copy().items():
        for kmer, count in kmer_dict_for_seq_id.items():
            kmers.append(kmer)
    return kmers


def pickle_gen(kmer_list: list, pickle_db_name: Path):
    """
    Create pickled dictionary of kmer counts from a given kmer list

    It is much quicker to regenerate kmer_list from a pickle file.
    Dictionary saved to pickle_db_name path.
    Note: kmer counts now inform whether kmers appear in > 1 gene/target sequence
    """
    kmer_dict = dict(Counter(kmer_list))
    with open(pickle_db_name, "wb") as pickle_file:
        pickle.dump(kmer_dict, pickle_file)
    logging.info(f"{pickle_db_name} was brined to perfection")


def retrieve_seq_by_count_from_pickle(pickle_db_name: Path, count: int) -> dict:
    """
    Load list of kmers from pickle file at path pickle_db_name

    Helpful for skipping generation of kmers from scratch.
    """
    pickled_kmers = []
    with open(pickle_db_name, "rb") as f:
        load_dict = pickle.load(f)
        for key, value in load_dict.items():
            if value == count:
                pickled_kmers.append(key)
    return pickled_kmers
