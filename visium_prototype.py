#!/usr/bin/env python3

from pathlib import Path
import subprocess
from Bio.Align import MultipleSeqAlignment
from Bio import SeqIO, AlignIO
from Bio.SeqUtils import gc_fraction
from Bio.Seq import Seq
import dna_jellyfish as jellyfish
from collections import Counter
import pickle
import argparse
import logging
from itertools import repeat
import istarmap
from multiprocessing import Pool
from tqdm import tqdm
from typing import Optional
import csv
import kcounter


def generate_multifasta_kmer_dict(kmer_length: int, fasta: Path) -> dict[dict]:
    """
    Create dictionary of kmer counts for kmers of a given length from the given (multi)fasta
    """
    record_kmer_dict = {}
    with open(fasta) as f:
        seq_records = SeqIO.parse(f, "fasta")
        for record in seq_records:
            record_kmers = kcounter.count_kmers(str(record.seq), kmer_length)
            record_kmer_dict[record.id] = record_kmers
    return record_kmer_dict


def get_kmers_from_multifasta_kmer_dict(kmer_dict: dict) -> list:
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
def gc_cutoffs(
    kmers: list, position: int, offset: int = None, gc_min: int = 0, gc_max: int = 100
) -> list:
    """
    Select kmers where GC either side of position, e.g. 25, is within acceptable bounds as GC percentage [gc_min, gc_max], e.g. (44, 77)

    :param kmers: list of kmers to filter based on GC content
    :param position: position of central base about which you want to compute GC content (the central base itself will not be used in the computation)
    :param offset: number of bases to consider either side of central base, creating a zone for GC content computation
    :param gc_min: minimum acceptable GC content (default: 0)
    :param gc_max: maximum acceptable GC content (default: 100)
    """
    assert gc_min >= 0
    assert gc_max <= 100
    assert gc_min <= gc_max
    returned_kmers = []
    for kmer in kmers:
        if offset is None:
            left_limit = 0
            right_limit = len(kmer)
        else:
            left_limit = position - offset
            right_limit = position + offset
        first_half = gc_fraction(kmer[left_limit:position])
        second_half = gc_fraction(kmer[position + 1 : right_limit + 1])
        if (
            gc_min <= (first_half * 100) <= gc_max
            and gc_min <= (second_half * 100) <= gc_max
        ):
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


def reverse_complement_kmer(kmer: str) -> str:
    """
    Return the reverse complement of the given kmer
    """
    complement = Seq(kmer).reverse_complement()
    return str(complement)


def query_jellyfish(kmer_db: Path, kmer: str):
    """
    Count number of times kmer was found in the given jellyfish DB

    :param kmer_db: path to jellyfish database
    :param kmer: sequence to search for in the given kmer_db
    :returns: number of times kmer was found in kmer_db (0 = not found)
    """
    qf = jellyfish.QueryMerFile(str(kmer_db))
    mer = jellyfish.MerDNA(kmer)
    mer.canonicalize()
    if qf[mer] != 0:
        return [kmer_db.stem, qf[mer]]


def get_sequence(alignment: MultipleSeqAlignment, id: str) -> str:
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


def get_ref_position_in_msa(sequence: MultipleSeqAlignment, ref_id: str) -> int:
    """
    Return the ordinal of the sequence with ref_id in the given multifasta
    """
    i = 0
    for seq in sequence:
        if seq.id == ref_id:
            return i
        i += 1


def get_snp_dict_from_file(snp_file: str) -> dict[str, int]:
    """
    Reads a file of SNP locations and frequencies into a dict

    :param snp_file: Path to a file of SNP locations and optional frequencies
    """
    # TODO file validation
    snp_dict = {}
    with open(snp_file, newline="") as snp_locations:
        reader = csv.DictReader(snp_locations, fieldnames=["location", "frequency"])
        for snp in reader:
            snp_location = snp["location"]
            snp_frequency = snp["frequency"]
            if snp_frequency is None:
                snp_dict[snp_location] = snp_frequency
            else:
                snp_dict[snp_location] = int(snp_frequency)
    return snp_dict


def get_snps(
    alignment: MultipleSeqAlignment,
    ref_position_in_msa: int,
    msa_position: int,
    ref_position_list: list,
) -> tuple[str, int]:
    """
    Check how many SNPs there are at a given position in the MSA
    """
    sequences = alignment[:, msa_position]
    ref_base = sequences[ref_position_in_msa]

    ref_position = ref_position_list[msa_position]

    snp_count = len(sequences) - sequences.count(ref_base)
    if snp_count != 0:
        return ref_position, snp_count


def generate_snp_dict_for_msa(
    msa_file: str, ref_id: Optional[str] = None
) -> dict[str, list[int]]:
    """
    Construct dictionary of SNP positions and counts for a given MSA
    """
    # TODO refactor
    if ref_id is None:
        ref_id = open(msa_file).readline().replace(">", "").rstrip()
    alignment = AlignIO.read(msa_file, "fasta")
    ref_sequence = get_sequence(alignment, ref_id)
    ref_coords = get_base_coordinates(ref_sequence)
    ref_position = get_ref_position_in_msa(alignment, ref_id)

    snp_dict = dict()
    for i in range(len(ref_sequence)):
        snps = get_snps(alignment, ref_position, i, ref_coords)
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


def get_snp_positions_in_ref_region(start: int, end: int, snp_dict: dict) -> bool:
    """
    Returns SNP coordinates in reference within a given region
    """
    assert start <= end

    return [position for position in range(start, end) if str(position) in snp_dict]


def exceeds_snps_threshold_in_region(
    start: int, end: int, snp_dict: dict, threshold: int
) -> bool:
    """
    Returns true if the number of SNP positions in the given region exceeds the given threshold
    """
    assert start <= end
    assert threshold >= 0

    snp_positions = get_snp_positions_in_ref_region(start, end, snp_dict)
    if len(snp_positions) > threshold:
        return True
    return False


# TODO We could probably make use of https://pyinterval.readthedocs.io/en/latest/guide.html to simplify the logic of creating zones
def get_kmer_range_in_ref(kmer: str, ref: str) -> tuple[int, int] | None:
    """
    Return the range of coordinates of the given kmer in the given reference, or None if the kmer is not a substring.
    """
    start = ref.lower().find(kmer.lower())
    end = start + len(kmer)
    if start == -1:
        return None
    return start, end


def get_interval_in_kmer(
    kmer_range: tuple[int, int], position: int, offset: int = None
) -> tuple[int, int]:
    """
    Return the coordinates of a genomic interval centred on position with offset bases either side

    :param kmer_range: range of absolute coordinates of kmer in reference
    :param position: position of base (relative to the start of the kmer) about which you wish to create a interval
    :param offset: number of bases to consider either side of base in position
    """
    start, end = kmer_range
    assert start + position < end, "Given position exceeds end of kmer"
    if offset is None:
        return start, end
    position_in_ref = start + position
    left_limit = position_in_ref - offset
    right_limit = position_in_ref + offset
    if left_limit < start:
        left_limit = start
    if right_limit > end:
        right_limit = end
    return left_limit, right_limit


def get_absolute_coordinates(abs_start: int, start: int, end: int) -> tuple[int, int]:
    """
    Return the coordinates of (start, end) as a genomic interval

    :param abs_start: coordinate of the start of a region of interest in reference
    :param start: start of the interval relative to the given abs_start
    :param end: end of the interval relative to the given abs_start
    """
    assert start < end
    interval_start = abs_start + start
    interval_end = abs_start + end
    return interval_start, interval_end


def get_green_zones(
    kmer_range: tuple[int, int], red_zone: tuple[int, int]
) -> list[tuple[int, int]]:
    kmer_start, kmer_end = kmer_range
    red_zone_start, red_zone_end = get_absolute_coordinates(
        kmer_range[0], red_zone[0], red_zone[1]
    )
    if red_zone_start == kmer_start:
        return [(red_zone_end, kmer_end)]
    elif red_zone_end == kmer_end:
        return [(kmer_start, red_zone_start)]
    else:
        return [(kmer_start, red_zone_start), (red_zone_end, kmer_end)]


def snps_allowed(
    kmer_range: tuple[int, int],
    snp_dict: dict,
    red_zone: tuple[int, int],
    green_zone_threshold: int,
    red_zone_threshold: int = 0,
) -> bool:
    """
    Determines whether SNPS in the kmer are within thresholds
    """
    abs_red_zone_start, abs_red_zone_end = get_absolute_coordinates(
        kmer_range[0], red_zone[0], red_zone[1]
    )
    abs_green_zones = get_green_zones(kmer_range, red_zone)
    if exceeds_snps_threshold_in_region(
        abs_red_zone_start, abs_red_zone_end, snp_dict, threshold=red_zone_threshold
    ):
        return False
    for green_zone in abs_green_zones:
        green_zone_start, green_zone_end = green_zone
        if exceeds_snps_threshold_in_region(
            green_zone_start, green_zone_end, snp_dict, threshold=green_zone_threshold
        ):
            return False
    return True


def validate_red_zone(start: int, end: int, kmer_size: int) -> tuple[int, int]:
    """
    Validate red zone parameters

    Red zone parameters should give a closed (inclusive) interval [start, end], but the function will return a
    range interval [start, end + 1).
    """
    if start is None:
        start = 0
    if end is None:
        end = kmer_size
    assert start < end
    assert end <= kmer_size
    return (start, end + 1)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.ArgumentDefaultsHelpFormatter
    )
    parser.add_argument(
        "--target_gene_file",
        default="MAB_genes.fa",
        help="A file containing a set of target genes in multi fasta format.",
    )
    parser.add_argument(
        "--on_target_genome_file",
        default="M_ab.fa",
        help="A reference genome for your target organism to verify position of target gene.",
    )
    parser.add_argument(
        "--kmer_size", default=50, help="Specified length of kmer (default = 50)"
    )
    parser.add_argument(
        "--position",
        default=24,
        help="Position for targeted base (usually the halfway point of the probe)",
    )
    parser.add_argument(
        "--base", default="T", help="Base used as target in chosen position in probe"
    )
    parser.add_argument(
        "--gc_min",
        default=44,
        help="Minimum allowed GC %% on either side of the chosen base",
    )
    parser.add_argument(
        "--gc_max",
        default=72,
        help="Maximum allowed GC %% on either side of the chosen base",
    )
    parser.add_argument(
        "--snp_file", help="Optional file containing SNP locations in provided MSA"
    )
    parser.add_argument(
        "--red_zone_start",
        type=int,
        help="Start (inclusive) of the zone where red_zone_threshold SNPs are allowed",
    )
    parser.add_argument(
        "--red_zone_end",
        type=int,
        help="End (inclusive) of the zone where red_zone_threshold SNPs are allowed",
    )
    parser.add_argument(
        "--red_zone_threshold",
        type=int,
        default=0,
        help="Number of SNPs allowed in red zone (red_zone_start, red_zone_end)",
    )
    parser.add_argument(
        "--green_zone_threshold",
        type=int,
        default=5,
        help="Number of SNPs allowed on each side of the red zone",
    )
    default_msa_file = "/lustre/scratch125/pam/teams/team216/sd28/lung-microbiome-visium/pangenome_out/ppanggolin_output_DATE2023-09-01_HOUR12.54.01_PID187635/msa/all_genome_alignment.aln"
    parser.add_argument(
        "--msa_file",
        default=default_msa_file,
        help="Multiple sequence alignment from pangenome analysis pipeline",
    )
    parser.add_argument("--ref_id", help="Reference ID in MSA file")
    parser.add_argument(
        "--db_path",
        default="/lustre/scratch127/pam/others/jellyfish_db/results/",
        help="Path to database created with jelly generator",
    )
    parser.add_argument(
        "--threads",
        default=16,
        help="How many parallel processes to use to query jellyfish databases",
    )
    parser.add_argument(
        "--log_file", default="run.log", help="File to output kmer comparison log"
    )
    parser.add_argument(
        "--results_file", default="kmer_results.txt", help="File to output results"
    )
    args = parser.parse_args()

    logfile = Path(".") / args.log_file
    fh = logging.FileHandler(logfile, mode="w")
    fh.setLevel(logging.DEBUG)
    sh = logging.StreamHandler()
    sh.setLevel(logging.WARNING)

    logging.basicConfig(
        level=logging.DEBUG,
        format="%(asctime)s - %(levelname)s - %(message)s",
        datefmt="%Y-%m-%d %H:%M:%S",
        handlers=[fh, sh],
    )
    ### INPUT PARSING
    jelly_db_files = list(Path(args.db_path).rglob("*.jf"))

    pickle_db_name = Path(args.target_gene_file).with_suffix(".pickle")

    whole_fasta = SeqIO.read(args.on_target_genome_file, "fasta")

    # If pickle file path exists use it if not make a new one! Name is based off of input file name without extension + .pickle
    if not Path(pickle_db_name).is_file():
        print(f"generating pickle db of kmers from {args.target_gene_file}")
        kmer_dict = generate_multifasta_kmer_dict(args.kmer_size, args.target_gene_file)
        kmers_for_db = get_kmers_from_multifasta_kmer_dict(kmer_dict)
        print("writing pickle DB")
        pickle_gen(kmers_for_db, pickle_db_name)
    else:
        print(
            f"using pre-generated pickle file containing db of kmers {pickle_db_name}"
        )
    # run each of the filters in turn
    unique_kmer = retrieve_seq_by_count_from_pickle(pickle_db_name, 1)
    print(
        f"selecting kmers that have base {args.base} in position {args.position} with gc between {args.gc_min} and {args.gc_max}"
    )
    target_base_kmers = base_position_cutoff(unique_kmer, args.position, args.base)
    gc_calculated = gc_cutoffs(
        target_base_kmers, args.position, gc_min=args.gc_min, gc_max=args.gc_max
    )

    if args.snp_file:
        snp_dict = get_snp_dict_from_file(args.snp_file)
    else:
        snp_dict = generate_snp_dict_for_msa(args.msa_file, args.ref_id)

    # take all kmers that survived all filters and ensure they exist in the target but not off target
    # post error if they are in the off target or if they have too likely to have snps affecting function
    primer_candidates = set()
    with open(args.log_file, "w") as file:
        print(f"{len(gc_calculated)} kmers to compare")

        for count, kmer in enumerate(gc_calculated, 1):
            # will it find more than 1?
            position_in_target = whole_fasta.seq.lower().find(kmer.lower())
            if position_in_target == -1:
                kmer = reverse_complement_kmer(kmer)
                position_in_target = whole_fasta.seq.lower().find(kmer.lower())

            print(f"starting comparison on {kmer} {count}/{len(gc_calculated)}")
            position_in_off_target = []
            with Pool(args.threads) as pool:
                for result in tqdm(
                    pool.istarmap(query_jellyfish, zip(jelly_db_files, repeat(kmer))),
                    total=len(jelly_db_files),
                ):
                    position_in_off_target.append(result)
            remove_none = [i for i in position_in_off_target if i]

            kmer_range = get_kmer_range_in_ref(kmer, whole_fasta.seq)
            red_zone = validate_red_zone(
                args.red_zone_start, args.red_zone_end, args.kmer_size
            )

            if position_in_target == -1:
                logging.info(
                    f"{count} kmer was not found in on-target seqeunces: {kmer}"
                )
                continue
            elif remove_none:
                logging.info(
                    f"{count} failed as it was in off target {remove_none} : {kmer}"
                )
                continue
            elif snps_allowed(
                kmer_range,
                snp_dict,
                red_zone,
                args.green_zone_threshold,
                args.red_zone_threshold,
            ):
                logging.info(
                    f"kmer with acceptable number of snps found at {position_in_target}: {kmer}"
                )
                primer_candidates.add(kmer)

    with open(args.results_file, "w") as f:
        logging.info(f"Writing primer candidates to file: {args.results_file}")
        f.writelines(f"{kmer}\n" for kmer in primer_candidates)
