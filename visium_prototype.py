#!/usr/bin/env python3

from pathlib import Path
import subprocess
from Bio import SeqIO
from Bio.SeqUtils import gc_fraction
import dna_jellyfish as jellyfish
from collections import Counter
import pickle
from termcolor import colored
from argparser import Parser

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

#compare coordinates covered my primer and identify if any land on common SNP spots
def snp_checker(primer_range, snp_list):
    snp_count = 0
    for snp in snp_list:
        if primer_range[0] <= snp <= primer_range[1]:
            snp_count +=1
    return snp_count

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

def snp_highlighter(kmer, primer_range, snp_list):
    position_list = []
    snp_count = 0
    for snp in snp_list:
        if primer_range[0] <= snp <= primer_range[1]:
            position_list.append(snp-primer_range[0])
            snp_count +=1
    coloured_kmer = insert_character_for_colour(kmer, position_list)
    return snp_count, coloured_kmer


if __name__ == "__main__":

    args = Parser.arg_parser()

    args.target_gene_file = "MAB_genes.fa"

    args.on_target_genome_file = "M_ab.fa"

    args.off_target_genome_file = "Pseudomonas_aeruginosa_PAO1_v2.fa"

    args.kmer_size, position, base  = 50, 24, "T"

    args.gc_min, args.gc_max = 44, 72

    pickle_db_name = f"{Path(args.target_gene_file).stem}.pickle"

    args.snp_file = "./MAB_5perc"

    whole_fasta = SeqIO.read(args.on_target_genome_file, "fasta")

    off_target_fasta = SeqIO.read(args.off_target_genome_file, "fasta")

    args.accepted_snps = 5

    #If pickle file path exists use it if not make a new one! Name is based off of input file name without extension + .pickle
    if not Path(pickle_db_name).is_file():
        print(f"generating pickle db of kmers from {args.target_gene_file}")
        kmers = run_kmer_counter(args.kmer_size, args.target_gene_file)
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
    print(f"selecting kmers that have base {base} in position {position} with gc between {args.gc_min} and {args.gc_max}")
    returned_kmers = []
    target_base_kmers = base_position_cutoff(unique_kmer, position, base, returned_kmers)
    returned_kmers = []
    gc_calculated = gc_cutoffs(target_base_kmers, position, args.gc_min, args.gc_max, returned_kmers)


    snp_list = []
    print("checking master file for chosen primers")
    with open(args.snp_file, "r") as snp_locations:
        for snp in snp_locations:
            snp_list.append(int(snp.strip()))
    snp_locations.close()


    #take all kmers that survived all filters and ensure they exist in the target but not off target
    #post error if they are in the off target or if they have too likely to have snps affecting function
    for kmer in gc_calculated:
        position_in_target = whole_fasta.seq.lower().find(kmer.lower())
        position_in_off_target = off_target_fasta.seq.lower().find(kmer.lower())
        primer_range = [position_in_target, position_in_target+50]
        snp_check_output = snp_highlighter(kmer, primer_range, snp_list)
        if position_in_target != -1 and position_in_off_target == -1 and snp_check_output[0] <= args.accepted_snps:
            print(f"{snp_check_output[1]} was found in target at position: {position_in_target} with accectable snps {snp_check_output[0]}")
        if position_in_off_target != -1:
            print(f"{snp_check_output[1]} failed as it was in off target")
        if snp_check_output[0] > args.accepted_snps:
            print(f"{snp_check_output[1]} was found at position: {position_in_target} but had too many snps: {snp_check_output[0]}")