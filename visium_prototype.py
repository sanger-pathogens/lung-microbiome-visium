#!/usr/bin/env python3

from pathlib import Path
import subprocess
from Bio import SeqIO
from Bio.SeqUtils import gc_fraction
import dna_jellyfish as jellyfish
from collections import Counter
import pickle
from termcolor import colored

#use kmer counter to return a table of kmers of specified length from supplied fasta
def run_kmer_counter(kmer_length, fasta):
    cmd = f"./kmer-counter/kmer-counter --fasta --k {kmer_length} {fasta}"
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
#also iterate through the keys in the kmer dictionary and remove those which have duplcates (i.e. not counted only once)
def pickle_gen(kmer_list, pickle_db_name):
    kmer_dict = dict(Counter(kmer_list))
    single_count_kmer_db = {kmer_str:count for kmer_str, count in kmer_dict.items() if count == 1}
    pickle_file = open(pickle_db_name, "wb")
    pickle.dump(single_count_kmer_db, pickle_file)
    pickle_file.close()
    print(f"{pickle_db_name} was brined to perfection")

#load back the pickle file checkpoint if starting from later
def retrieve_seq_by_count_from_pickle(pickle_db_name, count, from_pickle):
    pickled_kmers = from_pickle.copy()
    with open(pickle_db_name, "rb") as file:
        load_dict = pickle.load(file)
        for key, value in load_dict.items():
            if value == count:
                pickled_kmers.append(key)
    return pickled_kmers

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

#compare coordinates covered my primer and identify if any land on common SNP spots
#Currently not used as the colour method is nice for testing however this will also determine if too many SNP's on either side
#Maybe a flag to print to terminal with colour or print to file using this method?
def snp_checker(primer_range, snp_list):
    snp_count_first_half = 0
    snp_count_second_half = 0
    for snp in snp_list:
        if primer_range[0] <= snp <= primer_range[1]-24:
            snp_count_first_half +=1
        if primer_range[1]-25 <= snp <= primer_range[1]:
            snp_count_second_half +=1
    if snp_count_first_half or snp_count_second_half >= 5:
        return False
    else:
        return True

#Use the kmer and list of positions to replace bases with coloured versions depending on location in primer
#red if in the center of the string i.e. not accepted or green where up to 5 can be allowed
def insert_character_for_colour(kmer, position_list):
    kmer_build = []
    for i,letter in enumerate(kmer):
        if i in position_list:
            if 21 <= i <= 28:
                kmer_build.append( colored(letter, 'red'))
            else:
                kmer_build.append( colored(letter, 'green'))
        else:
            kmer_build.append(letter)
    return ''.join(kmer_build)

#Count the number of snps in the primer according to mapping SNP info and call highligher function returning this coloured string
#as well as the total SNP count so the user can determine if its useable as a probe
def snp_highlighter(kmer, primer_range, snp_list):
    position_list = []
    snp_count = 0
    for snp in snp_list:
        if primer_range[0] <= snp <= primer_range[1]:
            position_list.append(snp-primer_range[0])
            snp_count +=1
    coloured_kmer = insert_character_for_colour(kmer, position_list)
    return snp_count, coloured_kmer

#Simple query function for off target jellyfish DB searches the jelly DB for a match for the primer either returns a 0 if it isn't present (no match)
#or a count based on how many matches there are.
def query_jellyfish(kmer_db, kmer):
    qf = jellyfish.QueryMerFile(kmer_db)
    mer = jellyfish.MerDNA(kmer)
    mer.canonicalize()
    return qf[mer]

target_gene_file = "MAB_genes.fa"

whole_organism_file = "M_ab.fa"

whole_off_target_organism_file = "Pseudomonas_aeruginosa_PAO1_v2.fa"

snp_info = "MAB_5perc"

kmer_size, position, base  = 50, 24, "T"

gc_min, gc_max = 44, 72

pickle_db_name = f"{Path(target_gene_file).stem}.pickle"

snp_file = "./MAB_5perc"

whole_fasta = SeqIO.read(whole_organism_file, "fasta")

off_target_fasta = SeqIO.read(whole_off_target_organism_file, "fasta")

accepted_snps = 5

#If pickle file path exists use it if not make a new one! Name is based off of input file name without extension + .pickle
if not Path(pickle_db_name).is_file():
    print(f"generating pickle db of kmers from {target_gene_file}")
    kmers = run_kmer_counter(kmer_size, target_gene_file)
    kmer_dict = generate_kmer_dict(kmers)
    kmers_for_db = get_kmers(kmer_dict, [])
    print('writing pickle DB')
    pickle_gen(kmers_for_db, pickle_db_name)
else:
    print(f"using pre-generated pickle file {pickle_db_name}")
#run each of the filters in turn re-setting the list inbetween
unique_kmer = retrieve_seq_by_count_from_pickle(pickle_db_name, 1, [])
print(f"selecting kmers that have base {base} in position {position} with gc between {gc_min} and {gc_max}")
target_base_kmers = base_position_cutoff(unique_kmer, position, base, [])
gc_calculated = gc_cutoffs(target_base_kmers, position, gc_min, gc_max, [])


snp_list = []
with open(snp_file, "r") as snp_locations:
    for snp in snp_locations:
        snp_list.append(int(snp.strip()))
snp_locations.close()


#take all kmers that survived all filters and ensure they exist in the target but not off target
#post error if they are in the off target or if they have too likely to have snps affecting function
for kmer in gc_calculated:
    position_in_target = whole_fasta.seq.lower().find(kmer.lower())
    position_in_off_target = query_jellyfish("mer_counts.jf", kmer)
    primer_range = [position_in_target, position_in_target+50]
    snp_check_output = snp_highlighter(kmer, primer_range, snp_list)
    if position_in_target != -1 and position_in_off_target == 0 and snp_check_output[0] <= accepted_snps:
        print(f"{snp_check_output[1]} was found in target at position: {position_in_target} with accectable snps {snp_check_output[0]}")
    if position_in_off_target != 0:
        print(f"{snp_check_output[1]} failed as it was in off target")
    if snp_check_output[0] > accepted_snps:
        print(f"{snp_check_output[1]} was found at position: {position_in_target} but had too many snps: {snp_check_output[0]}")