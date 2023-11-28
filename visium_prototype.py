#!/usr/bin/env python3

from pathlib import Path
import subprocess
from Bio.Align import MultipleSeqAlignment
from Bio import SeqIO, AlignIO
from Bio.SeqUtils import gc_fraction
import dna_jellyfish as jellyfish
from collections import Counter
import pickle
from termcolor import colored
import argparse
import logging


def run_kmer_counter(kmer_length: int, fasta: Path) -> str:
    """
    Run kmer-counter to return a table of kmers of specified length from the supplied fasta
    """
    cmd = f"kmer-counter --fasta --k {kmer_length} {fasta}"
    output = subprocess.check_output(cmd.split(), encoding='utf-8')
    return output


def jellyfish_gen(kmer_length: int, fasta: Path):
    """
    Run jellyfish to generate a file mer_counts.jf to allow retrieval of kmers of specified length from the supplied fasta
    """
    cmd = f"jellyfish count -m {kmer_length} -s 100M -t 1 {fasta}"
    subprocess.run(cmd.split(), capture_output=True, check=True)


def generate_kmer_dict(cmd_output: str) -> dict:
    """
    Convert kmer-counter output into dictionary
    """
    result = {}
    for line in cmd_output.splitlines():
        (header, counts) = line.strip().split("\t")
        header = header[1:]
        kmers = dict(
            (k, int(v)) for (k, v) in [d.split(":") for d in counts.split(" ")]
        )
        result[header] = kmers
    return result


def get_kmers(kmer_dict: dict) -> list:
    """
    Return list of kmers from kmer dictionary

    Note: includes kmers with within-gene counts > 1
    """
    kmers = []
    for seq_id, kmer_dict_for_seq_id in kmer_dict.copy().items():
        for kmer, count in kmer_dict_for_seq_id.items():
            kmers.append(kmer)
    return kmers


def pickle_gen(kmer_list: list, pickle_db_name: Path):
    """
    Create pickled dictionary of kmer counts from a given kmer list

    It is much quicker to regenerate kmer_list from a pickle file.
    Dictionary saved to pickle_db_name path.
    Note: kmer counts now inform whether kmers appear in > 1 gene/target sequence
    """
    kmer_dict = dict(Counter(kmer_list))
    with open(pickle_db_name, "wb") as pickle_file:
        pickle.dump(kmer_dict, pickle_file)
    logging.info(f"{pickle_db_name} was brined to perfection")


def retrieve_seq_by_count_from_pickle(pickle_db_name: Path, count: int) -> dict:
    """
    Load list of kmers from pickle file at path pickle_db_name

    Helpful for skipping generation of kmers from scratch.
    """
    pickled_kmers = []
    with open(pickle_db_name, "rb") as f:
        load_dict = pickle.load(f)
        for key, value in load_dict.items():
            if value == count:
                pickled_kmers.append(key)
    return pickled_kmers


def base_position_cutoff(kmers: list, position: int, base: str) -> list:
    """
    Return list of kmers that have a given base, e.g. T, in given position, e.g. 25
    """
    returned_kmers = []
    for kmer in kmers:
        if kmer[position] == base:
            returned_kmers.append(kmer)
    return returned_kmers


# TODO Should we make GC interval open or closed, i.e. exclusive or inclusive of endpoints
def gc_cutoffs(kmers: list, position: int, gc_min: int, gc_max: int) -> list:
    """
    Select kmers where GC either side of position, e.g. 25, is within acceptable bounds as GC percentage [gc_min, gc_max], e.g. (44, 77)
    """
    returned_kmers = []
    for kmer in kmers:
        first_half = gc_fraction(kmer[:position])
        second_half = gc_fraction(kmer[position + 1 :])
        print(first_half, second_half)
        if gc_min <= (first_half * 100) <= gc_max and gc_min <= (second_half * 100) <= gc_max:
            returned_kmers.append(kmer)
    return returned_kmers


def get_snp_positions_in_primer(primer_range: tuple[int, int], snp_list: list) -> set:
    """
    Return positions of SNP sites within the given primer_range.

    :param primer_range: A tuple of starting and ending coordinates for a primer
    :param snp_list: A list of coordinates for SNP sites
    """
    snp_positions = set()
    for snp in snp_list:
        if primer_range[0] <= snp <= primer_range[1]:
            snp_positions.add(snp - primer_range[0])
    return snp_positions


def insert_character_for_colour(kmer: str, position_list: list, red_zone: tuple[int, int]) -> str:
    """
    Replace bases with coloured versions depending on location in primer

    :param position_list: list of positions to be coloured
    :param red_zone: pair of positions in kmer defining the zone where bases would be coloured red, elsewhere green
    """
    assert red_zone[0] <= red_zone[1], "Invalid red_zone - first coordinate must be less or equal to second"
    assert not red_zone[0] < 0
    assert not red_zone[1] > len(kmer)
    kmer_build = []
    for i, letter in enumerate(kmer):
        if i in position_list:
            if red_zone[0] <= i <= red_zone[1]:
                kmer_build.append(colored(letter, "red"))
            else:
                kmer_build.append(colored(letter, "green"))
        else:
            kmer_build.append(letter)
    return "".join(kmer_build)


def query_jellyfish(kmer_db: Path, kmer: str):
    """
    Count number of times kmer was found in the given jellyfish DB

    :param kmer_db: path to jellyfish database
    :param kmer: sequence to search for in the given kmer_db
    :returns: number of times kmer was found in kmer_db (0 = not found)
    """
    qf = jellyfish.QueryMerFile(kmer_db)
    mer = jellyfish.MerDNA(kmer)
    mer.canonicalize()
    return qf[mer]


def get_sequence(alignment: Bio.Align.MultipleSeqAlignment, id: str) -> str:
    """
    Extract sequence by id from a MSA (multifasta)
    """
    for seq in alignment:
        if seq.id == id:
            return seq.seq


def get_base_coordinates(sequence: str) -> list[int]:
    """
    Return coordinates of bases in sequence, ignoring gaps
    """
    ref_positions_list = list()
    position = 0
    for base in sequence:
        if base != "-":
            position += 1
        ref_positions_list.append(str(position))
    return ref_positions_list


def get_ref_position_in_msa(sequence: Bio.Align.MultipleSeqAlignment, ref_id: str) -> int:
    """
    Return the ordinal of the sequence with ref_id in the given multifasta
    """
    i = 0
    for seq in sequence:
        if seq.id == ref_id:
            return i
        i += 1


def get_snps(alignment: Bio.Align.MultipleSeqAlignment, ref_position_in_msa: int, msa_position: int, ref_position_list: list) -> tuple[int, int]:
    """
    Check how many SNPs there are at a given position in the MSA
    """
    sequences = alignment[:, msa_position]
    ref_base = sequences[ref_position_in_msa]

    ref_position = ref_position_list[msa_position]

    snp_count = len(sequences) - sequences.count(ref_base)
    if snp_count != 0:
        return ref_position, snp_count


def generate_snp_dict(alignment: Bio.Align.MultipleSeqAlignment, ref_position_in_msa: int, ref_position_list: list, sequence_length: int) -> dict[int, list[int]]:
    """
    Construct dictionary of SNP positions and counts for a given MSA
    """
    #TODO sequence_length can be deduced from alignment and ref_position_in_msa
    snp_dict = dict()
    for i in range(sequence_length):
       snps = get_snps(alignment, ref_position_in_msa, i, ref_position_list)
       if snps:
            # to account for gaps, store the position in a list; multiple occurence of the same position 
            # (signaling a gapin the reference) will be stared as multiple items of a list
            snp_dict.setdefault(snps[0], []).append(snps[1])
            # Oli:
            # if it does exist i.e. there is a gap in the ref, then add to the SNP count that is there already
            # I don't think we should compare for SNPs where there is a gap in the ref alignment, so I've commented this out
            # But if you do want to do this, comment it back in :)
            # Florent:
            # a gap in the reference means an insertion in the other sequences, which would definitely be detrimental
            # to hybridisation of probes; this should be reported, but ideally in a different way.
            # I'll make the dict value be a list which length will be the length of the indel + 1.
            # NB: the issue with this is it's not symetric as insertion in the reference sequence
            # (resulting to contiguous gap positions in other sequences) will not be sotred the same way...
            # meaning that it won't report the occurence of solid stretches of several deleted nucleotides,
            # which would be a notable blocker to probe hybridisation
            # so ultimately, indels should be reported separately, and k-mers filtered on a separate criterion.
    return snp_dict

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    parser.add_argument("--target_gene_file", default = "MAB_genes.fa", help = "A file containing a set of target genes in multi fasta format.")
    parser.add_argument("--on_target_genome_file", default = "M_ab.fa", help = "A reference genome for your target organism to verify position of target gene.")
    parser.add_argument("--off_target_kmer_db", default = "mer_counts.jf", help = "A jellyfish kmer DB file containing off target references to check against.")
    parser.add_argument("--kmer_size", default = 50, help = "Specified length of kmer (default = 50)")
    parser.add_argument("--position", default = 24, help = "Position for targeted base (usually the halfway point of the probe)")
    parser.add_argument("--base", default = "T", help = "Base used as target in chosen position in probe")
    parser.add_argument("--gc_min", default = 44, help = "Minimum allowed GC %% on either side of the chosen base")
    parser.add_argument("--gc_max", default = 72, help = "Maximum allowed GC %% on either side of the chosen base")
    parser.add_argument("--snp_file", default = "./MAB_5perc", help = "File containing SNP locations in provided MSA (soon to be removed)")
    parser.add_argument("--accepted_snps", default = 5, help = "Number of SNP's allowed on either side of the chosen base")
    default_msa_file = "/lustre/scratch125/pam/teams/team216/sd28/lung-microbiome-visium/pangenome_out/ppanggolin_output_DATE2023-09-01_HOUR12.54.01_PID187635/msa/all_genome_alignment.aln"
    parser.add_argument("--msa_file", default = default_msa_file, help = "Multiple sequence alignment from pangenome analysis pipeline")
    parser.add_argument("--ref_id", help = "Reference ID in MSA file")
    parser.add_argument("--results_file", default = "results.txt", help = "File to output results")
    args = parser.parse_args()

    pickle_db_name = Path(args.target_gene_file).with_suffix(".pickle")

    whole_fasta = SeqIO.read(args.on_target_genome_file, "fasta")

    #If pickle file path exists use it if not make a new one! Name is based off of input file name without extension + .pickle
    if not Path(pickle_db_name).is_file():
        print(f"generating pickle db of kmers from {args.target_gene_file}")
        kmers = run_kmer_counter(args.kmer_size, args.target_gene_file)
        kmer_dict = generate_kmer_dict(kmers)
        kmers_for_db = get_kmers(kmer_dict)
        print('writing pickle DB')
        pickle_gen(kmers_for_db, pickle_db_name)
    else:
        print(f"using pre-generated pickle file {pickle_db_name}")
    #run each of the filters in turn
    unique_kmer = retrieve_seq_by_count_from_pickle(pickle_db_name)
    print(f"selecting kmers that have base {args.base} in position {args.position} with gc between {args.gc_min} and {args.gc_max}")
    target_base_kmers = base_position_cutoff(unique_kmer, args.position, args.base)
    gc_calculated = gc_cutoffs(target_base_kmers, args.position, args.gc_min, args.gc_max)


    snp_list = []
    with open(args.snp_file, "r") as snp_locations:
        for snp in snp_locations:
            snp_list.append(int(snp.strip()))


    alignment = AlignIO.read(args.msa_file, "fasta")

    ref_id = args.ref_id
    if ref_id is None:
        ref_id = open(args.msa_file).readline().replace('>', '').rstrip()

    ref_sequence = get_sequence(alignment, ref_id)
    ref_coords = get_base_coordinates(ref_sequence)
    ref_position = get_ref_position_in_msa(alignment, ref_id)
    snp_dict = generate_snp_dict(alignment, ref_position, ref_coords, len(ref_sequence))


    #take all kmers that survived all filters and ensure they exist in the target but not off target
    #post error if they are in the off target or if they have too likely to have snps affecting function
    primer_candidates = set()
    for kmer in gc_calculated:
        position_in_target = whole_fasta.seq.lower().find(kmer.lower())
        position_in_off_target = query_jellyfish(args.off_target_kmer_db, kmer)
        snp_positions_in_primer = get_snp_positions_in_primer(position_in_target, snp_list)
        num_snps_in_primer = len(snp_positions_in_primer)
        coloured_kmer = insert_character_for_colour(kmer, snp_positions_in_primer, red_zone=(21, 28))  # TODO red_zone should be provided as script param

        if position_in_target != -1:
            logging.info(f"kmer was not found in on-target seqeunces: {coloured_kmer}")
            continue
        if position_in_off_target != 0:
            logging.info(f"kmer was found in off-target seqeunces: {coloured_kmer}")
            continue
        if num_snps_in_primer <= args.accepted_snps:
            logging.info(f"kmer with acceptable number of snps found at {position_in_target}: {coloured_kmer}")
            # TODO Currently, acceptable kmers are those with fewer than x snps in general, but there are zones of acceptability.
            # Need to move away from visual assessment based on colour.
            primer_candidates.add(kmer)
        else:
            logging.info(f"kmer with unacceptable number of snps found at {position_in_target}: {coloured_kmer}")

    with open(args.results_file, "w") as f:
        logging.info(f"Writing primer candidates to file: {args.results_file}")
        f.writelines(f"{kmer}\n" for kmer in primer_candidates)
