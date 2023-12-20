from itertools import repeat
from multiprocessing import Pool

import dna_jellyfish as jellyfish
from pathlib import Path
from tqdm import tqdm

import istarmap


def get_off_target_hits(threads: str, kmer: str, jelly_db_files: list) -> list:
    position_in_off_target = []
    with Pool(threads) as pool:
        for result in tqdm(
            pool.istarmap(query_jellyfish, zip(jelly_db_files, repeat(kmer))),
            total=len(jelly_db_files),
        ):
            position_in_off_target.append(result)
    return [i for i in position_in_off_target if i]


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
