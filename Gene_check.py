def get_genome_and_genes(test_gene_file, reference_genome):
    """
    This function retrieves and parses a file containing genes being tested and a reference genome.

    :param str test_gene_file: string formatted path to file containing genes being tested
    :param str reference_genome: string formatted path to file containing reference genome

    :return: A tuple containing two elements:
        - `gene_list`: List of tuples, where each tuple contains a gene name and its sequence.
        - `ref_string`: String containing the entire reference genome.

    :rtype: tuple[list[tuple], str]
    """

    # This part of the function takes the fasta file that contains the genes whose presence is being tested against the
    # reference genome and returns them as a list of individual gene names and genes

    # list of gene names and gene sequences
    gene_list = []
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
                    gene_list.append((gene_name, ''.join(gene_sequence)))
                    gene_sequence = []
                gene_name = line.lstrip('>').strip()
            else:
                # if it's not a gene name, it's part of the gene sequence.
                gene_sequence.append(line)

        # append the last gene in the file.
        if gene_name is not None:
            gene_list.append((gene_name, ''.join(gene_sequence)))

    # This part of the function takes the fasta file that contains the reference genome and returns the reference genome
    # as a string.

    with open(reference_genome) as ref:
        ref_string = ''
        for lines in ref:
            if lines[0] != '>':
                ref_string += lines.rstrip('\n')

    return gene_list, ref_string


def gene_presence_check(test_gene_file, reference_genome):
    """
    This function compares genes from a test file to a reference genome file using the get_genome_and_genes function.

    Parameters:
        - test_gene_file (str): Path to the file containing genes being tested.
        - reference_genome (str): Path to the file containing the reference genome.

    Raises:
        - SystemExit:
            - 0: Exits with code 0 when all genes are present in the reference genome.
            - 1: Exits with code 1 if a gene is not found in the reference genome.
    """
    genome_and_genes = get_genome_and_genes(test_gene_file, reference_genome)
    test = genome_and_genes[0]
    ref = genome_and_genes[1]
    count = 0
    for gene in test:
        if gene[1] not in ref:
            gene_name = gene[0]
            error_message = f"Gene {gene_name} was not found in reference genome"
            print(error_message)
            raise SystemExit(1)
        count += 1
    print("validation stage successful")