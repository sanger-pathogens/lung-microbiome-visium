#!/usr/bin/env python3

from pathlib import Path
import subprocess
from Bio.SeqUtils import gc_fraction
import dna_jellyfish as jellyfish
from collections import Counter
import pickle

#use kmer counter to return a table of kmers of specified length from supplied fasta
def run_kmer_counter(kmer_length, fasta):
    cmd = f'./kmer-counter/kmer-counter --fasta --k={kmer_length} {fasta}'
    output = subprocess.check_output(cmd, shell=True)
    return output

#use jellyfish to return a table of kmers of specified length from supplied fasta
def jellyfish_gen(kmer_length, fasta):
    cmd = f'jellyfish count -m {kmer_length} -s 100M -t 1 {fasta}'
    output = subprocess.check_output(cmd, shell=True)
    return output

#Take output from kmer-counter and put into a dictionary's for each entry in multifasta
def generate_kmer_dict(cmd_output):
    result = {}
    for line in cmd_output.splitlines():
        line = line.decode('utf-8')
        (header, counts) = line.strip().split('\t')
        header = header[1:]
        kmers = dict((k,int(v)) for (k,v) in [d.split(':') for d in counts.split(' ')])
        result[header] = kmers
    return result

#loop through dictionary of dictionarys and generate list of kmers for downstream processing
def get_kmers(d, returned_kmers):
    for k, v in d.copy().items():
        if isinstance(v, dict):
            get_kmers(v, returned_kmers)
        else:
            returned_kmers.append(k)
    return returned_kmers

#save a snapshot of the kmer_list as it is much quicker to regen from a pickle file
def pickle_gen(kmer_list, pickle_db_name):
    kmer_dict = dict(Counter(kmer_list))
    pickle_file = open(pickle_db_name, "wb")
    pickle.dump(kmer_dict, pickle_file)
    pickle_file.close()
    return f"{pickle_db_name} was brined to perfection"

#load back the pickle file
def retrieve_pickle(pickle_db_name, count, from_pickle):
    with open(pickle_db_name, "rb") as file:
        load_dict = pickle.load(file)
        for key, value in load_dict.items():
            if value == count:
                from_pickle.append(key)
    return from_pickle

#select where base i.e. T is in position i.e. 25 on the kmer and add to blank list if true
def base_position_cutoff(kmers, position, base, returned_kmers):
    for kmer in kmers:
        if kmer[position] == base:
            returned_kmers.append(kmer)
    return returned_kmers

#select where GC either side of the position i.e. 25 on the kmer is within acceptable bounds as defined by gc_min (44) and gc_max (77)
def gc_cutoffs(kmers, position, gc_min, gc_max, returned_kmers):
    for kmer in kmers:
        first_half, second_half = gc_fraction(kmer[:position]), gc_fraction(kmer[position+1:])
        if first_half * 100 and second_half * 100 in range(gc_min, gc_max):
            returned_kmers.append(kmer)
    return returned_kmers

target_gene_file = "MAB_genes.fa"

kmer_size, position, base  = 50, 24, "T"

gc_min, gc_max = 44, 72

pickle_db_name = f"{Path(target_gene_file).stem}.pickle"

#Jellyfish
#kmers = jellyfish_gen(kmer_size, target_gene_file)

#If pickle file path exists use it if not make a new one! Name is based off of input file name without extension + .pickle
if not Path(pickle_db_name).is_file():
    print(f"generating pickle db of kmers from {target_gene_file}")
    kmers = run_kmer_counter(kmer_size, target_gene_file)
    kmer_dict = generate_kmer_dict(kmers)
    returned_kmers = []
    kmers_for_db = get_kmers(kmer_dict, returned_kmers)
    print('writing pickle DB')
    pickle_gen(kmers_for_db, pickle_db_name)
else:
    print(f"using pre-generated pickle file {pickle_db_name}")
#run each of the filters in turn re-setting the list inbetween
from_pickle = []
unique_kmer = retrieve_pickle(pickle_db_name, 1, from_pickle)
print("selecting kmers that have base {base} in position {position} with gc between {gc_min} and {gc_max}")
returned_kmers = []
target_base_kmers = base_position_cutoff(unique_kmer, position, base, returned_kmers)
returned_kmers = []
gc_calculated = gc_cutoffs(target_base_kmers, position, gc_min, gc_max, returned_kmers)
#return all kmers that survived all filters
print(*gc_calculated, sep='\n')