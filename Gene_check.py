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

            if line.startswith('>'):
                # if a line starts with '>', it's assumed to be a gene name and saves the previous gene if there was one
                if gene_name is not None:
                    gene_dict[gene_name] = ''.join(gene_sequence)
                    gene_sequence = []
                gene_name = line.split()[0].lstrip('>').strip()
            else:
                # if it's not a gene name, it's part of the gene sequence.
                gene_sequence.append(line)

        # append the last gene in the file.
        if gene_name is not None:
            gene_dict[gene_name] = ''.join(gene_sequence)

    return gene_dict


def gene_presence_check(test_gene_file, reference_genome_file):
    """
    This function compares genes from a test file to a reference genome file using the get_genome_and_genes function.

    Parameters:
        - test_gene_file (str): Path to the file containing genes being tested.
        - reference_genome (str): Path to the file containing the reference genome.

    Raises:
        - ValueError if any genes are invalid, returns true if all valid
    """
    test = get_genes(test_gene_file)
    ref = get_genes(reference_genome_file)
    valid = True

    failed_genes = []
    for genome_name, genome_sequence in ref.items():
        for gene_name, gene_sequence in test.items():  # Loop over dictionary
            if gene_sequence not in genome_sequence:
                failed_genes.append(gene_name)
                valid = False

    if not valid:
        error_message = f"Genes {failed_genes} were not found in reference genome"
        raise ValueError(error_message)
    else:
        print("validation stage successful")

    return valid
