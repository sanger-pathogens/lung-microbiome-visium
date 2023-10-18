def get_test_genes(test_gene_file):
    with open(test_gene_file) as test:
        gene_string = ''
        gene_list = []
        for lines in test:
            if lines[0] == '>':
                if gene_string != '':
                    gene_list.append(gene_string.replace('\n', ''))
                    gene_string = ''
                for letters in lines:
                    if letters != ' ':
                         gene_string += letters
                    if letters == ' ':
                        break
                gene_list.append(gene_string.replace('>', '').replace('\n', ''))
                gene_string = ''
            if lines[0] != '>':
                gene_string += lines
        gene_list.append(gene_string.replace('\n', ''))
    return gene_list

def get_ref_genome(reference_genome):
    with open(reference_genome) as ref:
        ref_string = ''
        for lines in ref:
            if lines[0] != '>':
                ref_string += lines.replace('\n', '')
    return ref_string

def gene_presence_check(test,ref):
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
