def get_test_genes(test_gene_file):
    """
    This function takes the fasta file that contains the genes whose presence is being tested against the reference
    genome and returns them as a list of individual gene names and genes.
    :param test_gene_file:
    :return gene_list:
    """
    with open(test_gene_file) as test:
        gene_string = ''
        gene_list = []
        for lines in test:
            if lines.startswith('>'):
                if gene_string != '':
                    gene_list.append(gene_string.rstrip('\n'))
                    gene_string = ''
                for letters in lines:
                    if letters != ' ':
                        gene_string += letters
                    else:
                        break
                gene_list.append(gene_string.strip('>').rstrip('\n'))
                gene_string = ''
            else:
                gene_string += lines
        gene_list.append(gene_string.rstrip('\n'))
    return gene_list

def get_ref_genome(reference_genome):
    """
    This function takes the fasta file that contains the reference genome and returns the reference genome as a string.
    :param reference_genome:
    :return ref_string:
    """
    with open(reference_genome) as ref:
        ref_string = ''
        for lines in ref:
            if lines[0] != '>':
                ref_string += lines.rstrip('\n')
    return ref_string

def gene_presence_check(test,ref):
    """
    This function takes a list of strings containing genes being tested and their name; and a reference genome as a
    string. It iterates over the genes in the test list and checks if they exist in the reference genome. It will
    exit with a code 0 if all genes are present in the reference or with a 1 if it encounters one test gene that
    is not present.
    :param test:
    :param ref:
    :return:
    """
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




if __name__ == "__main__":
    test_genes = get_test_genes('test_genes.fa')
    ref_genome = get_ref_genome('test.fa')
    results = gene_presence_check(test_genes, ref_genome)
