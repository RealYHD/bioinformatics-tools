import argparse
import vcfpy
import os
import csv

def filter_for_quality(input: str, output: str, qc: float, direction: int):
    with open(output, "w") as output_csv_file:
        csv_writer = csv.writer(output_csv_file)
        csv_writer.writerow(["Chromosome:Position", "File", "Quality"])
        for vcf_file in os.listdir(input):
            if os.path.splitext(vcf_file) != ".vcf":
                continue
            with vcfpy.Reader.from_path(vcf_file) as vcf_reader:
                for vcf_record in vcf_reader:
                    if min(max(qc - vcf_record.QUAL, 1), -1) == direction:
                        csv_writer.writerow([vcf_record.CHROM, vcf_file, vcf_record.QUAL])


if __name__ == "__main__":
    arg_parser = argparse.ArgumentParser()
    arg_parser.add_argument(
        "I",
        type=str,
    )
    arg_parser.add_argument(
        "O",
        type=str,
    )
    arg_parser.add_argument(
        "QC",
        type=float,
    )
    arg_parser.add_argument(
        "D",
        type=int,
    )
    parsed_args = arg_parser.parse_args()
    filter_for_quality(parsed_args.I, parsed_args.O, parsed_args.QC, parsed_args.D)