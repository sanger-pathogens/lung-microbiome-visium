import re

from Bio.Align import MultipleSeqAlignment
from Bio.Seq import Seq
from Bio.SeqUtils import gc_fraction


def reverse_complement(seq: str) -> str:
    """
    Return the reverse complement of the given sequence
    """
    complement = Seq(seq).reverse_complement()
    return str(complement)


def seq_has_base_at_position(seq: str, position: int, base: str) -> bool:
    """
    Return true if seq has the given base, e.g. T, in given position, e.g. 25 and false if not
    """
    if seq[position] == base:
        return True
    return False


# TODO Should we make GC interval open or closed, i.e. exclusive or inclusive of endpoints
def gc_content_around_position_within_range(
    seq: str, position: int, offset: int = None, gc_min: int = 0, gc_max: int = 100
) -> bool:
    """
    Return true if GC content either side of position, e.g. 25, is within acceptable bounds as GC percentage [gc_min, gc_max], e.g. (44, 77)

    :param seq: seq to assess based on GC content
    :param position: position of central base about which you want to compute GC content (the central base itself will not be used in the computation)
    :param offset: number of bases to consider either side of central base, creating a zone for GC content computation
    :param gc_min: minimum acceptable GC content (default: 0)
    :param gc_max: maximum acceptable GC content (default: 100)
    """
    assert gc_min >= 0
    assert gc_max <= 100
    assert gc_min <= gc_max
    if offset is None:
        left_limit = 0
        right_limit = len(seq)
    else:
        left_limit = position - offset
        right_limit = position + offset
    first_half = gc_fraction(seq[left_limit:position])
    second_half = gc_fraction(seq[position + 1 : right_limit + 1])
    if (
        gc_min <= (first_half * 100) <= gc_max
        and gc_min <= (second_half * 100) <= gc_max
    ):
        return True
    return False


# TODO We could probably make use of https://pyinterval.readthedocs.io/en/latest/guide.html to simplify the logic of creating zones
def find_subsequences(seq: str, ref: str) -> list[tuple[int, int]]:
    """
    Return coordinates of occurrences of the given seq in the given reference
    """
    hits = []
    for hit in re.finditer(f"(?=({seq.lower()}))", ref.lower()):
        hits.append((hit.start(), hit.start() + len(seq)))
    return hits
