import csv

from Bio.Align import MultipleSeqAlignment

from msa_utils import get_sequence_in_msa, get_base_coordinates, get_ref_position_in_msa


def get_snp_dict_from_file(snp_file: str) -> dict[int, int]:
    """
    Reads a file of SNP locations and frequencies into a dict

    :param snp_file: Path to a file of SNP locations and optional frequencies
    """
    # TODO file validation
    snp_dict = {}
    with open(snp_file, newline="") as snp_locations:
        reader = csv.DictReader(snp_locations, fieldnames=["location", "frequency"])
        for snp in reader:
            snp_location = int(snp["location"]) - 1  # make 0-based
            snp_frequency = snp["frequency"]
            if snp_frequency is None:
                snp_dict[snp_location] = snp_frequency
            else:
                snp_dict[snp_location] = int(snp_frequency)
    return snp_dict


def generate_snp_dict_for_msa(
    alignment: MultipleSeqAlignment, ref_id: str
) -> dict[str, list[int]]:
    """
    Construct dictionary of SNP positions and counts for a given MSA
    """
    ref_sequence = get_sequence_in_msa(alignment, ref_id)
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


def get_hits_with_acceptable_snps(
    hits: list[tuple[int, int]],
    strand: str,
    snp_dict: dict[str, list[int]],
    red_zone: tuple[int, int],
    green_zone_threshold: int,
    red_zone_threshold: int,
) -> list[tuple[int, int]]:
    acceptable_hits = []
    """
    Takes a list of kmer coords and returns those that have SNPS within the given thresholds
    """
    for hit in hits:
        if snps_allowed(
            hit,
            strand,
            snp_dict,
            red_zone,
            green_zone_threshold,
            red_zone_threshold,
        ):
            acceptable_hits.append(hit)
    return acceptable_hits


def snps_allowed(
    kmer_range: tuple[int, int],
    strand: str,
    snp_dict: dict,
    red_zone: tuple[int, int],
    green_zone_threshold: int,
    red_zone_threshold: int = 0,
) -> bool:
    """
    Determines whether SNPS in the kmer are within thresholds
    """
    abs_red_zone_start, abs_red_zone_end = get_absolute_coordinates(
        kmer_range[0], kmer_range[1], red_zone[0], red_zone[1], strand
    )
    abs_green_zones = get_green_zones(kmer_range, red_zone, strand)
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


def get_snp_positions_in_ref_region(start: int, end: int, snp_dict: dict) -> bool:
    """
    Returns SNP coordinates in reference within a given region
    """
    assert start <= end

    return [position for position in range(start, end) if position in snp_dict]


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


def get_absolute_coordinates(abs_start: int, abs_end: int, start: int, end: int, strand: str) -> tuple[int, int]:
    """
    Return the coordinates of (start, end) as a genomic interval

    :param abs_start: coordinate of the start of a region of interest in reference
    :param start: start of the interval relative to the given abs_start
    :param end: end of the interval relative to the given abs_start
    :param strand: strand that the region is on, if negative start from the end
    """
    assert start < end
    if strand == "+":
        interval_start = abs_start + start
        interval_end = abs_start + end
    else:
        interval_start = abs_end - end
        interval_end = abs_end - start
    return interval_start, interval_end


def get_green_zones(
    kmer_range: tuple[int, int], red_zone: tuple[int, int], strand: str
) -> list[tuple[int, int]]:
    kmer_start, kmer_end = kmer_range
    red_zone_start, red_zone_end = get_absolute_coordinates(
        kmer_start, kmer_end, red_zone[0], red_zone[1], strand
    )
    if (red_zone_start, red_zone_end) == (kmer_start, kmer_end):
        return []
    elif red_zone_start == kmer_start:
        return [(red_zone_end, kmer_end)]
    elif red_zone_end == kmer_end:
        return [(kmer_start, red_zone_start)]
    else:
        return [(kmer_start, red_zone_start), (red_zone_end, kmer_end)]
