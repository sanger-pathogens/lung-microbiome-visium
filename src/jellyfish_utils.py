import dna_jellyfish as jellyfish
from Bio import SeqIO
from pathlib import Path
import argparse

def count_jellyfish(reference_genome: Path, args: argparse.Namespace):
    jellyfish.MerDNA.k(args.kmer_size)
    h = jellyfish.HashCounter(1024, 5)
    fasta_sequences = SeqIO.parse(open(reference_genome),'fasta')
    for fasta in fasta_sequences:
        mers = jellyfish.string_mers(str(fasta.seq))
        for m in mers:
            h.add(m, 1)
    return reference_genome.stem, h

def query_jellyfish(kmer_db: Path, kmer: str):
    """
    Count number of times kmer was found in the given jellyfish DB

    :param kmer_db: path to jellyfish database
    :param kmer: sequence to search for in the given kmer_db
    :returns: number of times kmer was found in kmer_db (0 = not found)
    """
    qf = jellyfish.QueryMerFile(str(kmer_db))
    mer = jellyfish.MerDNA(kmer)
    mer.canonicalize()
    if qf[mer] != 0:
        return [kmer_db.stem, qf[mer]]