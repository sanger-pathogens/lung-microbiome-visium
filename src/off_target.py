from itertools import repeat
from multiprocessing import Pool

from pathlib import Path
from tqdm import tqdm

import istarmap
from jellyfish_utils import query_jellyfish_from_file


def get_off_target_hits(threads: str, kmer: str, jelly_db_files: list, progress_bar: bool) -> list:
    position_in_off_target = []
    with Pool(threads) as pool:
        for result in tqdm(
            pool.istarmap(query_jellyfish_from_file, zip(jelly_db_files, repeat(kmer.kmer))),
            total=len(jelly_db_files),
            disable=progress_bar,
        ):
            position_in_off_target.append(result)
    return [i for i in position_in_off_target if i]
