import subprocess


def run_kmer_counter(kmer_length, fasta):
    cmd = '/lustre/scratch125/pam/teams/team216/sd28/visium_work/kmer-counter/kmer-counter --fasta --k=%d %s' % (kmer_length, fasta)
    output = subprocess.check_output(cmd, shell=True)
    return output


def generate_kmer_dict(cmd_output):
    result = {}
    for line in cmd_output.splitlines():
        line = line.decode('utf-8')
        (header, counts) = line.strip().split('\t')
        header = header[1:]
        kmers = dict((k,int(v)) for (k,v) in [d.split(':') for d in counts.split(' ')])
        result[header] = kmers
    return result


def get_kmers(d, position, base):
    for k, v in d.copy().items():
        if isinstance(v, dict):
            get_kmers(v, position, base)
        else:
            if k[position] == base:
                print(k)


kmers = run_kmer_counter(50, "./MAB_genes.fa")
#kmers = run_kmer_counter(50, "./pao1_genesprobedesign.fasta")
kmer_dict = generate_kmer_dict(kmers)
selected_kmers = get_kmers(kmer_dict, 24, "T")
