from Bio import AlignIO


def get_sequence(alignment, id):
    # used to extract reference sequence from the MSA
    for seq in alignment:
        if seq.id == id:
            return seq.seq


def get_base_coordinates(sequence):
    # store positional coords in a list, don't increment position for gaps in the ref sequence
    ref_positions_list = list()
    position = 0
    for base in sequence:
        if base != "-":
            position += 1
        ref_positions_list.append(str(position))
    return ref_positions_list


def get_ref_position_in_msa(sequence, ref_id):
    # find what sequence is the ref sequence in the MSA
    i = 0
    for seq in sequence:
        if seq.id == ref_id:
            return i
        i += 1


def get_snps(alignment, ref_position_in_msa, msa_position, ref_position_list):
    # scan the MSA and use string comparison to check how many SNPs there are across each base in the MSA
    sequences = alignment[:, msa_position]
    ref_base = sequences[ref_position_in_msa]

    ref_position = ref_position_list[msa_position]

    snp_count = len(sequences) - sequences.count(ref_base)
    if snp_count != 0:
        return ref_position, snp_count


def generate_snp_dict(alignment, ref_position_in_msa, ref_position_list, sequence_length):
    # generate snp dict {'ref_position':snp_count}
    snp_dict = dict()
    for i in range(0, sequence_length):
       snps = get_snps(alignment, ref_position_in_msa, i, ref_position_list)
       if snps:
            # to account for gaps, if the position does not already exist, add it to the dict
            if not snp_dict.get(snps[0]):
                snp_dict[snps[0]] = snps[1]
            # if it does exist i.e. there is a gap in the ref, then add to the SNP count that is there already
            # I don't think we should compare for SNPs where there is a gap in the ref alignment, so I've commented this out
            # But if you do want to do this, comment it back in :)
            #else:
            #    snp_dict_count = snp_dict[snps[0]] + snps[1]
            #    snp_dict[snps[0]] = snp_dict_count
    return snp_dict


msa_file = "tiny_msa.fa"

alignment = AlignIO.read(msa_file, "fasta")

ref_sequence = get_sequence(alignment, "ref")
ref_coords = get_base_coordinates(ref_sequence)
ref_position = get_ref_position_in_msa(alignment, "ref")
snp_dict = generate_snp_dict(alignment, ref_position, ref_coords, len(ref_sequence))
print(snp_dict)


