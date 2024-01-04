from collections import Counter, namedtuple
from pathlib import Path
import pickle
import logging
import gzip

from Bio import SeqIO

def find_kmers(file:str, kmer:int):
    '''
    Retrieve the kmer, start position in the genome and sequence/gene of origin from sequences in the given multifasta file.

    :params file: path to a (gzipped) fasta file to scan for k-mers
    :params kmer: kmer length
    :returns: List of namedtuples in the pattern gene(kmer=kmer of specified length, start=start position in sequence, gene=gene name)
    '''

    kmerlist = []
    kmer_tuple = namedtuple("kmers_tuple", ("kmer", "start", "gene"))
    
    f = gzip.open(file, 'rt') if file.endswith('.gz') else open(file, 'r')

    seq = ""
    for line in f:
        line = line.strip()
        if line.startswith(">"):
            gene = line.split(" ")[0][1:]
            if seq:
                # count k-mers
                for i in range((len(seq) - kmer) + 1):
                    k = seq[i:i+kmer]
                    kmerlist.append(kmer_tuple(k, i, gene))
                seq = ""
        else:
            seq += line.replace("*","")
    # Count last sequence mercat had this but im scared to delete but seems to just count last gene twice?
    #for i in range((len(seq) - kmer) + 1):
    #    k = seq[i:i+kmer]
    #    kmerlist.append(kmer_tuple(k, i))

    f.close()

    return kmerlist

def generate_kmer_db(pickle_db_name, kmer_size, target_gene_file) -> None:
    print(f"generating pickle db of kmers from {target_gene_file}")
    kmer_list = find_kmers(target_gene_file, kmer_size)
    print("writing pickle DB")
    pickle_gen(kmer_list, pickle_db_name)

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
