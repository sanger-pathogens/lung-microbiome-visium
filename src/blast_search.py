import subprocess
import logging

def search_blastdb(
    kmer_fasta: str, blastdbs: list[str], output_file: str, config: dict
) -> None:
    """
    Execute BLAST search using subprocess instead of Biopython's BLAST wrapper.
    
    Args:
        kmer_fasta (str): Path to the query FASTA file
        blastdbs (List[str]): List of BLAST database paths
        output_file (str): Path to the output file
        config (Dict): Configuration dictionary containing BLAST parameters
    """
    db_path = " ".join(blastdbs)
    cmd = [
        "blastn",
        "-query", kmer_fasta,
        "-db", db_path,
        "-out", output_file,
        "-outfmt", str(config.get("outfmt", 0))
    ]
    
    for key, value in config.items():
        if key != "outfmt":
            if isinstance(value, bool):
                if value:
                    cmd.append(f"-{key}")
            else:
                cmd.extend([f"-{key}", str(value)])
    
    try:
        # Execute the BLAST command
        result = subprocess.run(
            cmd,
            check=True,
            text=True,
            capture_output=True
        )
        
        if result.stderr:
            logging.info(f"BLAST stderr output: \n{result.stderr}")
            
    except subprocess.CalledProcessError as e:
        raise RuntimeError(f"BLAST search failed with error: {e.stderr}")