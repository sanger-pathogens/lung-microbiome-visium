import dna_jellyfish as jellyfish
from Bio import SeqIO
from pathlib import Path
import argparse


def count_jellyfish(reference_genome: Path, kmer_size: int, hash_size: int, bits: int):
    """
    hash size 1024, bits 5
    """
    print("calculating hash table for reference genome")
    jellyfish.MerDNA.k(kmer_size)
    h = jellyfish.HashCounter(hash_size, bits)
    mers = jellyfish.string_mers(str(reference_genome.seq))
    for m in mers:
        h.add(m, 1)
    return h

def query_jellyfish_from_file(kmer_db: Path, kmer: str):
    """
    Count number of times kmer was found in the given jellyfish DB

    :param kmer_db: path to jellyfish database
    :param kmer: sequence to search for in the given kmer_db
    :returns: number of times kmer was found in kmer_db (0 = not found)
    """
    qf = jellyfish.QueryMerFile(str(kmer_db))
    mer = jellyfish.MerDNA(str(kmer))
    mer.canonicalize()
    if qf[mer] != 0:
        return [kmer_db.stem, qf[mer]]

def query_jellyfish_from_table(kmer: str, h: dict):
    """
    Count number of times kmer was found in the given jellyfish DB

    :param kmer_db: path to jellyfish database
    :param kmer: sequence to search for in the given kmer_db
    :returns: number of times kmer was found in kmer_db (0 = not found)
    """
    mer = jellyfish.MerDNA(str(kmer))
    mer.canonicalize()
    if h[mer] != 0:
        print(h[mer])
        return h[mer]
