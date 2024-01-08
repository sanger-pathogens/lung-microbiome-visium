from collections import Counter, namedtuple, defaultdict
from pathlib import Path
import pickle
import logging
import gzip


def find_kmers(seq: str, kmer_size: int):
    """
    Retrieve the kmer, and start positions in a given string sequence.

    :params seq: string sequence to be queried
    :params kmer_size: kmer length
    :returns: Dict of Kmers as keys and their start positions as values (normally one can be multiple)
    """
    kmerdict = defaultdict(list)

    # count k-mers
    for i in range((len(seq) - kmer_size) + 1):
        k = seq[i : i + kmer_size]
        kmerdict[k].append(i)

    return kmerdict


def convert_to_named_tuples(kmer_dict: dict, gene_start_coord: int, gene_name: str):
    """
    Take in a kmer dictionary of kmer as key and start positions as values

    :params kmer_dict: kmer dict of kmer : start positions
    :params gene_start_coord: start coord of gene that kmers are within
    :returns: List of namedtuples in the pattern
    (kmer=kmer of specified length, coords=coords of kmer occurrences, gene=gene name, count=total count, accepted_hits=list to be filled with coords of accepted kmer occurrences)
    """

    kmerlist = []

    kmer_tuple = namedtuple(
        "kmers_tuple", ("kmer", "coords", "gene", "count", "accepted_hits")
    )
    for kmer, starts in kmer_dict.items():
        coords = []
        for start in starts:
            coords.append(
                (gene_start_coord + start, gene_start_coord + start + len(kmer))
            )
        kmerlist.append(kmer_tuple(kmer, coords, gene_name, len(coords), []))

    return kmerlist
