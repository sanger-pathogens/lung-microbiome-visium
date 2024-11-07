import logging

from itertools import repeat
from multiprocessing import Pool

from pathlib import Path
from tqdm import tqdm

import istarmap
from jellyfish_utils import query_jellyfish_from_file

def get_off_target_hits(
    pool_size: int, 
    kmer: str, 
    jelly_db_files: list, 
    progress_bar: bool, 
    max_hits:int,
    ) -> list:
    """
    Query jellyfish database files for off-target hits with a limit.
    
    Args:
        threads: Number of threads to use
        kmer: Kmer sequence to query
        jelly_db_files: List of jellyfish database files
        progress_bar: Whether to show progress bar
        max_hits: Maximum number of hits to return before stopping
        
    Returns:
        List of hit positions, capped at max hits
    """
    position_in_off_target = []
    hit_count = 0

    with Pool(processes=pool_size) as pool:
        for result in tqdm(
            pool.istarmap(query_jellyfish_from_file, zip(jelly_db_files, repeat(kmer.kmer))),
            total=len(jelly_db_files),
            disable=progress_bar,
        ):
            if not result:
                continue

            position_in_off_target.append(result)

            # Skip hit counting if there's no max_hits limit
            if max_hits <= 0:
                continue

            hit_count += 1
            if hit_count >= max_hits:
                logging.info(f"Stopping early as max hits ({max_hits}) reached.")
                break

    return [i for i in position_in_off_target if i]
