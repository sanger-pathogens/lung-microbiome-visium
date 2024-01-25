from Bio.Blast.Applications import NcbiblastnCommandline


def search_blastdb(
    kmer_fasta: str, blastdbs: list[str], output_file: str, config: dict
) -> None:
    blastdbs = " ".join(blastdbs)
    command = NcbiblastnCommandline(
        query=kmer_fasta,
        db=f"'{blastdbs}'",
        out=output_file,
        outfmt=config.get("outfmt", 0),
    )
    command()
