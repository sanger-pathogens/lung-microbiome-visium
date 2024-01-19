from Bio.Blast.Applications import NcbiblastnCommandline


def search_blastdb(kmer_fasta: str, blastdb: str, output_file: str) -> None:
    command = NcbiblastnCommandline(query=kmer_fasta, db=blastdb, out=output_file)
    command()
