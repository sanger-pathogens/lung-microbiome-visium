#!/usr/bin/env python3

from collections import defaultdict
from pathlib import Path

taxon_list = "/lustre/scratch126/pam/teams/team230/sd28/lung-microbiome-visium/db/jelly_generator/taxonomy_table.tsv"

base_path = "/lustre/scratch127/pam/others/jellyfish_db/results/"

def contstruct_db_paths(db_list: list, db_base: Path):
    path_list = []
    for accession in db_list:
        list_accession = accession.split('_')
        first_three = list_accession[2][:3]
        second_tree = list_accession[2][3:6]
        remove_dot = list_accession[2].split(".")
        file_name = "".join([list_accession[1], "_", remove_dot[0], ".jf"])
        new_path = Path(db_base, list_accession[1], first_three, second_tree, file_name)
        path_list.append(new_path)
    return path_list 



def remove_blacklisted_paths(jelly_db_files: list, taxon_blacklist: Path, taxon_table):
    with open(taxon_blacklist) as file:
        blacklist = [line.rstrip() for line in file]

    acccessions_in_list = defaultdict(list)

    with open(taxon_table) as table:
        for line in table:
            accession, taxon = line.split("\t")
            acccessions_in_list[taxon.rstrip()].append(accession)

    accessions_to_remove = []    

    for species_to_remove in set(blacklist):
        for i in acccessions_in_list[species_to_remove]:
            accessions_to_remove.append(i)

    blacklist_pathlist = contstruct_db_paths(accessions_to_remove, base_path)

    cleaned_pathlist = [path for path in jelly_db_files if path not in blacklist_pathlist]

    return cleaned_pathlist
