def get_genome_and_genes(test_gene_file, reference_genome):
    """
    This part of the function takes the fasta file that contains the genes whose presence is being tested against the
    reference genome and returns them as a list of individual gene names and genes.
    """
    # open file
    with open(test_gene_file) as test:
        # set initial variable values
        gene_string = ''
        gene_list = []
        # iterates through each line in file
        for lines in test:
            # finds beginning of gene name
            if lines.startswith('>'):
                # checks gene string is empty (mainly applies to first round of lines)
                if gene_string:
                    # appends entire gene removing newline characters
                    gene_list.append(gene_string.rstrip('\n'))
                    # resets gene string to empty
                    gene_string = ''
                # extracts gene name
                for letters in lines:
                    # this check prevents the storage of any trailing characters after the gene name
                    if letters != ' ':
                        gene_string += letters
                    # breaks and exits loop once first space character is found
                    else:
                        break
                # removes leading > and any newline character from gene name and appends to gene list
                gene_list.append(gene_string.strip('>').rstrip('\n'))
                # resets gene string
                gene_string = ''
            else:
                # appends line to gene list given it is a new line of a gene
                gene_string += lines
        gene_list.append(gene_string.rstrip('\n'))

    """
    This part of the function takes the fasta file that contains the reference genome and returns the reference genome 
    as a string.
    """
    with open(reference_genome) as ref:
        ref_string = ''
        for lines in ref:
            if lines[0] != '>':
                ref_string += lines.rstrip('\n')

    return gene_list, ref_string


def gene_presence_check(test_gene_file, reference_genome):
    """
    This function takes the path to the genes being tested and the reference genome being used, extracting the data
    using the get_genome_and_genes function. It sets the test and ref variables to the test and ref outputs.
    It iterates over the genes in the test list and checks if they exist in the reference genome. It will
    exit with a code 0 if all genes are present in the reference or with a 1 if it encounters one test gene that
    is not present.
    :param test_gene_file:
    :param reference_genome:
    :return:
    """
    genome_and_genes = get_genome_and_genes(test_gene_file, reference_genome)
    test = genome_and_genes[0]
    ref = genome_and_genes[1]
    count = 0
    for gene in test:
        if (count % 2) != 0:
            if gene not in ref:
                gene_name = test[count - 1]
                error_message = f"Gene {gene_name} was not found in reference genome"
                print(error_message)
                raise SystemExit(1)
        count += 1
    print("validation stage successful")