from collections import defaultdict
from pathlib import Path

def contstruct_db_paths(db_list: list, db_base: Path):
    """
    the stored jf files have a set pattern of removing the first identfier (RS_)
    using the start of the accession as a first directory (GCA)
    then breaking the first 6 numbers of the accession identifier into two segements of three
    i.e. 001662 becomes 001/662/

    params: List of accessions to construct paths for
    params: Base path to the database
    returns a list of constucted paths to be excluded from the jellyfish database if they exist
    """
    path_list = []
    for accession in db_list:
        accession_parts = accession.split('_')
        accession_segment = accession_parts[1][:6]
        first_three, second_three = accession_segment[:3], accession_segment[3:6]
        file_name = f"{accession_parts[0]}_{accession_parts[1].split('.')[0]}.jf"
        new_path = db_base / accession_parts[0] / first_three / second_three / file_name
        path_list.append(new_path)
    return path_list 

def create_taxon_blacklist(taxon_blacklist: Path, taxon_table: Path, base_path: Path):
    """
    Basic funtion to take the list of jellyfish db files and a list of taxon's to exclude from the list

    params: list of paths being considered for the off target checks
    params: a file containing taxonomy hierarchy paths that will be excluded from the above list before checking the off target
    These taxonomy hierarchy paths can be generated from https://gtdb.ecogenomic.org/ by searching on multiple fields 
    and look like:
    
    d__Bacteria;p__Bacteroidota;c__Kapabacteria;o__Kapabacteriales;f__NICIL-2;g__NICIL-2;s__NICIL-2 sp002898675

    params: a table used with jellyfish_generator that associates taxon_ID to the taxon identifier
    params: the base folder path to which the jellyfish databases are saved to

    returns: a list of paths to jf databases with the provided taxons to be excluded removed
    """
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
            #In order to remove the start _ from taxon table i.e. RS_ this helps
            #line up to normal accession assembly input
            just_accession = "_".join(i.split("_")[1:])
            accessions_to_remove.append(just_accession)

    blacklist_pathlist = contstruct_db_paths(accessions_to_remove, base_path)

    return blacklist_pathlist

def create_accession_blacklist(accession_blacklist: Path, base_path: Path):
    """
    Basic funtion to take the list of jellyfish db files and a list of taxon's to exclude from the list

    params: a file containing accessions to be excluded before checking the off target

    params: a table used with jellyfish_generator that associates taxon_ID to the taxon identifier
    params: the base folder path to which the jellyfish databases are saved to

    returns: a list of paths to jf databases with the provided taxons to be excluded removed
    """
    with open(accession_blacklist) as file:
        blacklist = [line.rstrip() for line in file]   

    blacklist_pathlist = contstruct_db_paths(set(blacklist), base_path)

    return blacklist_pathlist