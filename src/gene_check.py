from collections import namedtuple

from Bio.Seq import Seq

from exceptions import GeneNotFoundError


def get_genes(test_gene_file):
    """
    This function retrieves and parses a file containing genes being tested and a reference genome.

    :param str test_gene_file: The path to the file containing genes being tested in FASTA format.

    :return: A dictionary containing gene names and their sequences.
    :rtype: dict

    """

    # This part of the function takes the fasta file that contains the genes whose presence is being tested against the
    # reference genome and returns them as a list of individual gene names and genes

    # list of gene names and gene sequences
    gene_dict = {}
    # name of gene
    gene_name = None
    # for multi-line gene sequences, can then be joined when completed
    gene_sequence = []

    with open(test_gene_file) as test:
        for line in test:
            line = line.strip()

            if line.startswith(">"):
                # if a line starts with '>', it's assumed to be a gene name and saves the previous gene if there was one
                if gene_name is not None:
                    gene_dict[gene_name] = "".join(gene_sequence)
                    gene_sequence = []
                gene_name = line.split()[0].lstrip(">").strip()
            else:
                # if it's not a gene name, it's part of the gene sequence.
                gene_sequence.append(line)

        # append the last gene in the file.
        if gene_name is not None:
            gene_dict[gene_name] = "".join(gene_sequence)

    return gene_dict


def reverse_complement(my_dict):
    def reverse_string(string):
        return string[::-1]

    new_dict = {}
    for keys, values in my_dict.items():
        sequence = Seq(values)
        complement = sequence.reverse_complement()
        new_dict[keys] = str(complement)
    return new_dict


def find_genes_in_reference(
    test_gene_file: str, reference_genome_file: str
) -> namedtuple:
    """
    This function finds genes from a test file in a reference genome file using the get_genes function and returns a list of named tuples of gene names, sequences, coordinates and strands.

    Parameters:
        - test_gene_file (str): Path to the file containing genes being tested.
        - reference_genome (str): Path to the file containing the reference genome.

    Raises:
        - GeneNotFoundError if any genes can't be found in the reference
    """
    test = get_genes(test_gene_file)
    ref = get_genes(reference_genome_file)
    test_complement = reverse_complement(test)

    gene_tuple = namedtuple("gene_tuple", ("name", "seq", "start_coord", "end_coord", "strand"))

    genes = []
    failed_genes = []
    for genome_name, genome_sequence in ref.items():
        for gene_name, gene_sequence in test.items():  # Loop over dictionary
            start = genome_sequence.lower().find(gene_sequence.lower())
            strand = "+"
            if start == -1:
                start = genome_sequence.lower().find(test_complement[gene_name].lower())
                strand = "-"
                if start == -1:
                    failed_genes.append(gene_name)
                    continue
            end = start + len(gene_sequence)
            genes.append(gene_tuple(gene_name, gene_sequence.upper(), start, end, strand))

    if failed_genes:
        raise GeneNotFoundError(
            f"Genes {failed_genes} were not found in reference genome"
        )
    else:
        print("validation stage successful")

    return genes
