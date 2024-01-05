from collections import Counter, namedtuple
from pathlib import Path
import pickle
import logging
import gzip

from Bio import SeqIO

def find_kmers(file:str, kmer:int):
    '''
    Retrieve the kmer, and start positions in a given string sequence.

    :params seq: string sequence to be queried
    :params kmer: kmer length
    :returns: Dict of Kmers as keys and their start positions as values (normally one can be multiple)
    '''

    kmerdict= {}
    
    seq_records = SeqIO.parse(file, 'fasta')

    for record in seq_records:
        # count k-mers
        for i in range((len(record.seq) - kmer) + 1):
            k = str(record.seq[i:i+kmer])
            if k not in kmerdict:
                kmerdict[k] = i
            else:
                kmerdict.update({k: i})

    return kmerdict

def convert_to_named_tuples(kmer_dict: dict):
    '''
    Take in a kmer dictionary of kmer as key and start positions as values

    :params Dict: kmer dict of kmer : start positions
    :returns: List of namedtuples in the pattern 
    (kmer=kmer of specified length, start=start position in sequence, gene=gene name, count=total count)
    '''

    kmerlist = []

    kmer_tuple = namedtuple("kmers_tuple", ("kmer", "start", "gene", "count"))
    for kmer,start in kmer_dict.items():
        if type(start) == int:
            count = 1
        else:
            count = len(start)
        kmerlist.append(kmer_tuple(kmer, start, "gene", count))

    return kmerlist


def generate_kmer_db(pickle_db_name, kmer_size, target_gene_file) -> None:
    print(f"generating pickle db of kmers from {target_gene_file}")
    kmer_list = find_kmers(target_gene_file, kmer_size)

#def pickle_gen(kmer_list: list, pickle_db_name: Path):
#    """
#    Create pickled dictionary of kmer counts from a given kmer list
#
#    It is much quicker to regenerate kmer_list from a pickle file.
#    Dictionary saved to pickle_db_name path.
#    Note: kmer counts now inform whether kmers appear in > 1 gene/target sequence
#    """
#    with open(pickle_db_name, "wb") as pickle_file:
#        pickle.dump(kmer_list, pickle_file)
#    logging.info(f"{pickle_db_name} was brined to perfection")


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
