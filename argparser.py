import argparse
import logging
import os
from pathlib import Path


class Parser:
    @classmethod
    def arg_parser(cls, vargs=None):
        parser = argparse.ArgumentParser(
            prog="visium_prototype",
            description=__doc__,
            formatter_class=argparse.ArgumentDefaultsHelpFormatter,
        )

        required = parser.add_argument_group("required")
        required.add_argument(
            "-i",
            "--target-gene-file",
            required=True,
            type=cls.validate_file,
            help="Path to multifasta file containing sequences from which probes will be generated",
        )
        required.add_argument(
            "--on-target-genome-file",  # whole_organism_file
            required=True,
            type=cls.validate_file,
            help="Path to fasta file containing a complete genome from which the target gene file is derived",
        )
        required.add_argument(
            "--off-target-genome-file",  # whole_off_target_organism_file
            required=True,
            type=cls.validate_file,
            help="Path to fasta file containing a complete genome of an off-target organism",
        )
        required.add_argument(
            "-s",
            "--snp-file",  # snp_file
            required=True,
            type=cls.validate_file,
            help="Path to file containing a list of SNP positions to help inform probe design",
        )

        optional = parser.add_argument_group("optional")
        optional.add_argument(
            "--accepted_snps",  # accepted_snps
            default=5,
            type=int,
            help="Number of SNPs accepted in outer probe regions", #TODO Probe regions could also be customised?
        )
        optional.add_argument(
            "--gc-min",  # gc_min
            default=0,
            type=cls.validate_gc_content,
            help="Minimum GC content for the probe",
        )
        optional.add_argument(
            "--gc-max",  # gc_max
            default=100,
            type=cls.validate_gc_content,
            help="Maximum GC content for the probe",
        )
        optional.add_argument(
            "-k",
            "--kmer-size",  # kmer-size
            default = 50,
            type=int,
            help="Size of k-mer (or probe)",
        )
        optional.add_argument(
            "-l",
            "--base-limits",  # position, base
            type=cls.validate_file,
            help="Path to file containing a list of positions in the probe (counting from 1) and corresponding base (A,T,G,C) that must exist in that position",
        ) 
        optional.add_argument(
            "-o",
            "--output_dir",
            default=os.getcwd(),
            type=cls.validate_dir,
            help="Directory in which to output files",
        )
        optional.add_argument(
            "-v",
            "--verbosity",
            action="count",
            default=1,
            help="Use the option multiple times to increase output verbosity",
        )

        args = parser.parse_args(vargs)

        # Set log_level arg
        if args.verbosity >= 2:
            args.log_level = logging.DEBUG
        elif args.verbosity >= 1:
            args.log_level = logging.INFO
        else:
            args.log_level = logging.WARN

        return args

    @staticmethod
    def validate_file(filepath: str):
        filepath = Path(filepath)
        if not filepath.is_file():
            raise argparse.ArgumentTypeError(
                f"input file does not exist or is not a file: {filepath}"
            )
        return filepath.resolve()

    @staticmethod
    def validate_percent(percent: float):
        if (0 <= percent <= 100):
            return True
        else:
            return False
    
    @staticmethod
    def validate_gc_content(percent: float):
        if not Parser.validate_percent(percent):
            raise argparse.ArgumentTypeError(
                f"given GC content percentage is not valid (should be in range [0,100]): {percent}"
            )

    @staticmethod
    def validate_dir(path: str):
        try:
            os.makedirs(path, exist_ok=True)
        except OSError as err:
            raise argparse.ArgumentTypeError(f"cannot create dir: {str(err)}")
        return Path(path).resolve()
