from Bio import SeqIO
from Bio.SeqIO.FastaIO import FastaIterator
import logging
logging.getLogger().setLevel(logging.DEBUG)


def fasta_reader(filename):
    with open(filename) as handle:
        for record in FastaIterator(handle):
            yield record


def create_gene_dict(filename):
    gene_dict = dict()
    for entry in fasta_reader(filename):
        gene_dict[str(entry.id)] = str(entry.seq)
    return gene_dict


def validate_reference(gene_dict, whole_genome):
    for gene,seq in gene_dict.items():
        if seq not in str(whole_genome.seq.lower()):
            logging.error(f"{gene} not in reference!")
            raise SystemExit(1)


gene_dict = create_gene_dict("test_genes.fa")
whole_genome = SeqIO.read("test.fa", "fasta")

validate_reference(gene_dict,whole_genome)

