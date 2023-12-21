from Bio.Align import MultipleSeqAlignment


def get_sequence_in_msa(alignment: MultipleSeqAlignment, id: str) -> str:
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
