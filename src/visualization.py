from termcolor import colored


def insert_character_for_colour(
    kmer: str, position_list: list, red_zone: tuple[int, int]
) -> str:
    """
    Replace bases with coloured versions depending on location in primer

    :param position_list: list of positions to be coloured
    :param red_zone: pair of positions in kmer defining the zone where bases would be coloured red, elsewhere green
    """
    assert (
        red_zone[0] <= red_zone[1]
    ), "Invalid red_zone - first coordinate must be less or equal to second"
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
