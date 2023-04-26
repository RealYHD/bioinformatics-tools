from collections import OrderedDict, defaultdict
import csv
import json
from logging import error
from time import sleep
from Bio import Entrez
import os
import requests
import vcfpy
import re
import numpy as np
from scipy.stats import fisher_exact

complements = {"A": "T", "T": "A", "C": "G", "G": "C"}
session_cache = {}


def get_or_calc(key: str, calc):
    if key not in session_cache:
        session_cache[key] = calc(key)
    else:
        print('Using cached value for "{0}".'.format(key))
    return session_cache[key]


def filter_for_snv(vcf_file_path: str, output_dir: str):
    print('Filtering for only SNVs on "{0}".'.format(vcf_file_path))
    out_ext = os.path.splitext(os.path.basename(vcf_file_path))
    output_path = os.path.join(output_dir, out_ext[0] + "-snv" + out_ext[1])
    if os.path.isfile(output_path):
        print('Skipping "{0}" as file exists.'.format(output_path))
        return output_path
    vcf_reader = vcfpy.Reader.from_path(vcf_file_path)
    written_header = vcf_reader.header.copy()
    written_header.add_filter_line(
        OrderedDict([("ID", "SNV"), ("Description", "SNVs only.")])
    )
    vcf_writer = vcfpy.Writer.from_path(output_path, written_header)
    for record in vcf_reader:
        if not record.is_snv():
            continue
        vcf_writer.write_record(record)
    vcf_reader.close()
    vcf_writer.close()
    return output_path


def prioritize_high_coverage(vcf_file_path: str, output_dir: str, high: 30, low: 10):
    print(
        'Filtering for coverage of "{0}" or greater on "{1}".'.format(
            high, vcf_file_path
        )
    )
    out_ext = os.path.splitext(os.path.basename(vcf_file_path))
    output_path = os.path.join(output_dir, out_ext[0] + "-dp" + out_ext[1])
    if os.path.isfile(output_path):
        print('Skipping "{0}" as file exists.'.format(output_path))
        return output_path
    vcf_reader = vcfpy.Reader.from_path(vcf_file_path)
    written_header = vcf_reader.header.copy()
    written_header.add_filter_line(
        OrderedDict(
            [
                ("ID", "DP{0}".format(high)),
                ("Description", "Coverage >= {0}".format(high)),
            ]
        )
    )
    written_header.add_filter_line(
        OrderedDict(
            [
                ("ID", "DP{0}".format(low)),
                ("Description", "Coverage >= {0}".format(low)),
            ]
        )
    )
    vcf_writer = vcfpy.Writer.from_path(output_path, written_header)
    highCoverageCount = 0
    lowCoverageRecords = []
    for record in vcf_reader:
        coverage = sum(c.data.get("DP", 0) for c in record.calls)
        if coverage >= high:
            highCoverageCount += 1
            vcf_writer.write_record(record)
        elif coverage >= low:
            lowCoverageRecords.append(record)
    if highCoverageCount == 0:
        print(
            "High coverage filter of {0} results in no results. Using low filter of "
            '"{1}" or greater.'.format(high, low)
        )
        for lowCoverageRecord in lowCoverageRecords:
            vcf_writer.write_record(lowCoverageRecord)
        if len(lowCoverageRecords):
            print(
                'NOTICE: VCF file "{0}" had no variances with '
                "coverage of {1} or more.".format(os.path.basename(vcf_file_path), low)
            )
    vcf_reader.close()
    vcf_writer.close()
    return output_path


def filter_qc(vcf_file_path: str, output_dir: str, min_qc: float):
    print(
        'Filtering for quality of {0} or greater on "{1}".'.format(
            min_qc, os.path.basename(vcf_file_path)
        )
    )
    out_ext = os.path.splitext(os.path.basename(vcf_file_path))
    output_path = os.path.join(output_dir, out_ext[0] + "-qc" + out_ext[1])
    if os.path.isfile(output_path):
        print('Skipping "{0}" as file exists.'.format(output_path))
        return output_path
    vcf_reader = vcfpy.Reader.from_path(vcf_file_path)
    written_header = vcf_reader.header.copy()
    written_header.add_filter_line(
        OrderedDict(
            [
                ("ID", "QC{0}".format(min_qc)),
                ("Description", "QUAL >= {0}".format(min_qc)),
            ]
        )
    )
    vcf_writer = vcfpy.Writer.from_path(output_path, written_header)
    for record in vcf_reader:
        if record.QUAL >= min_qc:
            vcf_writer.write_record(record)
    vcf_reader.close()
    vcf_writer.close()
    return output_path


def shift_position_by_annotation(vcf_file_path: str, output_dir: str):
    print(
        'Calculating dbSNP positions and accounting for complements on "{0}".'.format(
            os.path.basename(vcf_file_path)
        )
    )
    out_ext = os.path.splitext(os.path.basename(vcf_file_path))
    output_path = os.path.join(output_dir, out_ext[0] + "-snp_loc" + out_ext[1])
    if os.path.isfile(output_path):
        print('Skipping "{0}" as file exists.'.format(output_path))
        return output_path
    vcf_reader = vcfpy.Reader.from_path(vcf_file_path)
    written_header = vcf_reader.header.copy()
    written_header.add_info_line(
        OrderedDict(
            [
                ("ID", "SNP_LOC"),
                ("Number", 1),
                ("Type", "Integer"),
                (
                    "Description",
                    "The dbSNP hg38 chromosomal position of the polymorphism.",
                ),
            ]
        )
    )
    vcf_writer = vcfpy.Writer.from_path(output_path, written_header)
    for record in vcf_reader:
        gene_pos = record.CHROM.split(":", 1)[1]
        gene_pos = gene_pos.split("-", 1)[0]
        mut_pos = 0
        if gene_pos[0] == "c":
            print(
                '"{0}" is using complements on reference {1} with variant at {2}. '
                "Calculating complement instead.".format(
                    os.path.basename(vcf_file_path), record.CHROM, record.POS
                )
            )
            gene_pos = gene_pos.replace("c", "")
            mut_pos = int(gene_pos) - record.POS + 1
        else:
            mut_pos = int(gene_pos) + record.POS - 1
        record.INFO["SNP_LOC"] = mut_pos
        vcf_writer.write_record(record)
    vcf_reader.close()
    vcf_writer.close()
    return output_path


def fetch_chromosomes(vcf_file_path: str, output_dir: str, contact_email: str):
    def fetch_chromosome_from_ncbi(accession) -> str:
        search_handle = Entrez.esearch(db="nucleotide", retmax=2, term=accession)
        summary_handle = Entrez.esummary(
            db="nucleotide", id=Entrez.read(search_handle)["IdList"][0]
        )
        search_handle.close()
        summary = Entrez.read(summary_handle)
        summary_handle.close()
        chrom_title = str(summary[0]["Title"])
        chromosome = re.search(
            r"Homo sapiens chromosome (\d+|\w+), GRCh38\.p\d+ Primary Assembly",
            chrom_title,
        ).group(1)
        return str(chromosome)

    print(
        'Fetching respective human chromosomes on "{0}".'.format(
            os.path.basename(vcf_file_path)
        )
    )
    out_ext = os.path.splitext(os.path.basename(vcf_file_path))
    output_path = os.path.join(output_dir, out_ext[0] + "-hg38_chr" + out_ext[1])
    if os.path.isfile(output_path):
        print('Skipping "{0}" as file exists.'.format(output_path))
        return output_path
    Entrez.email = contact_email
    vcf_reader = vcfpy.Reader.from_path(vcf_file_path)
    written_header = vcf_reader.header.copy()
    written_header.add_info_line(
        OrderedDict(
            [
                ("ID", "Hg38_Chr"),
                ("Number", 1),
                ("Type", "String"),
                ("Description", "The chromosome in Hg38 version of the human genome."),
            ]
        )
    )
    vcf_writer = vcfpy.Writer.from_path(output_path, written_header)
    for record in vcf_reader:
        accession = record.CHROM.split(":", 1)[0]
        record.INFO["Hg38_Chr"] = get_or_calc(accession, fetch_chromosome_from_ncbi)
        vcf_writer.write_record(record)
    vcf_reader.close()
    vcf_writer.close()
    return output_path


def fetch_rsid_and_consequence(vcf_file_path: str, output_dir: str, contact_email: str):
    print(
        'Fetching respective rsID and consequences on "{0}".'.format(
            os.path.basename(vcf_file_path)
        )
    )
    out_ext = os.path.splitext(os.path.basename(vcf_file_path))
    output_path = os.path.join(output_dir, out_ext[0] + "-rsid" + out_ext[1])
    if os.path.isfile(output_path):
        print('Skipping "{0}" as file exists.'.format(output_path))
        return output_path
    Entrez.email = contact_email
    vcf_reader = vcfpy.Reader.from_path(vcf_file_path)
    written_header = vcf_reader.header.copy()
    written_header.add_info_line(
        OrderedDict(
            [
                ("ID", "rsID"),
                ("Number", 1),
                ("Type", "String"),
                ("Description", "The rsID associated with the chromosomal position."),
            ]
        )
    )
    written_header.add_info_line(
        OrderedDict(
            [
                ("ID", "CSQ"),
                ("Number", 1),
                ("Type", "String"),
                ("Description", "The known consequences of the polymorphism."),
            ]
        )
    )
    vcf_writer = vcfpy.Writer.from_path(output_path, written_header)

    for record in vcf_reader:
        search_query = "{position}[POSITION] AND {chromosome}[CHR]".format(
            position=record.INFO["SNP_LOC"], chromosome=record.INFO["Hg38_Chr"]
        )
        search_handle = Entrez.esearch(db="snp", retmax=5, term=search_query)
        search_result_ids = Entrez.read(search_handle)["IdList"]
        rsid_found = False
        for search_result_id in search_result_ids:
            search_handle.close()
            summary_handle = None
            entrez_read = None

            for i in range(3):
                try:
                    summary_handle = Entrez.esummary(db="snp", id=search_result_id)
                    entrez_read = Entrez.read(summary_handle)
                except Exception:
                    print(
                        "NOTICE: Entrez reading had an error retreiving data for "
                        "chromosome {0} at {1}. Retrying in 5 seconds...".format(
                            record.INFO["Hg38_Chr"], record.INFO["SNP_LOC"]
                        )
                    )
                sleep(5)
            if not entrez_read:
                error("NOTICE: Could not retrieve useable data. Aborting.")
                exit(1)

            summary = entrez_read["DocumentSummarySet"]["DocumentSummary"][0]
            if summary["SNP_CLASS"] != "snv":
                print(
                    "Skipping non-snv result id {0} from NCBI.".format(search_result_id)
                )
                continue
            alternative_spdis = (
                [summary["SPDI"]]
                if "," not in summary["SPDI"]
                else summary["SPDI"].split(",")
            )
            gene_pos = record.CHROM.split(":", 1)[1]
            gene_pos = gene_pos.split("-", 1)[0]
            if gene_pos[0] == "c":
                print(
                    'Using complements for {0} in file "{1}".'.format(
                        record.CHROM, os.path.basename(vcf_file_path)
                    )
                )
            for alt_spdi in alternative_spdis:
                ref_alt = re.search(r"[\w\d\.]+:\d+:(\w):(\w)", alt_spdi)
                ref = ref_alt.group(1)
                alt = ref_alt.group(2)
                if gene_pos[0] == "c":
                    ref = complements[ref]
                    alt = complements[alt]
                if record.REF == ref and record.ALT[0].value == alt:
                    conseq_priorities = [
                        "missense_variant",
                        "synonymous_variant",
                        "3_prime_UTR_variant",
                        "5_prime_UTR_variant",
                        "coding_sequence_variant",
                        "2KB_upstream_variant",
                        "non_coding_transcript_variant",
                        "intron_variant",
                        "genic_upstream_transcript_variant",
                        "upstream_transcript_variant",
                        "genic_downstream_transcript_variant",
                    ]
                    consequence_priorities_dict = {}
                    cons_priority_counter = 0
                    for priority in conseq_priorities:
                        consequence_priorities_dict[priority] = cons_priority_counter
                        cons_priority_counter += 1

                    record.INFO["rsID"] = summary["SNP_ID"]
                    consequences_str = str(summary["FXN_CLASS"])
                    consequences = (
                        consequences_str.split(",")
                        if "," in str(summary["FXN_CLASS"])
                        else [consequences_str]
                    )
                    print("Satisfactory rsID of {0} found.".format(record.INFO["rsID"]))
                    sorted_consequences = sorted(
                        consequences, key=lambda d: consequence_priorities_dict[d]
                    )
                    record.INFO["CSQ"] = ", ".join(sorted_consequences)
                    rsid_found = True
                    break
            if not rsid_found:
                record.INFO["rsID"] = "UNDEFINED"
                record.INFO["CSQ"] = "NO RSID"
            else:
                break
        vcf_writer.write_record(record)
    vcf_reader.close()
    vcf_writer.close()
    return output_path


def generate_summary_count_dict(
    vcf_input_dir: str, patient_sexes: str, summary_dict_out: str
):
    summary_snps = {}
    summary_dict = {"snps": summary_snps}
    print(
        'Generating summary JSON for all files in "{0}".'.format(
            os.path.basename(vcf_input_dir)
        )
    )
    if os.path.isfile(summary_dict_out):
        print('Skipping as "{0}" exists already.'.format(summary_dict_out))
        return

    sample_genders = {}
    with open(patient_sexes, "r") as patient_sex_fd:
        csv_reader = csv.reader(patient_sex_fd)
        index_of_sample_title = None
        index_of_gender = None
        for row in csv_reader:
            if index_of_sample_title is None and index_of_gender is None:
                index_of_sample_title = row.index("sample")
                index_of_gender = row.index("sex")
                continue
            if row[index_of_sample_title] in sample_genders and sample_genders[
                row[index_of_sample_title]
            ] != ("male" if row[index_of_gender] else "female"):
                raise Exception("Two different genders for same sample ID detected.")
            sample_genders[row[index_of_sample_title]] = (
                "male" if int(row[index_of_gender]) else "female"
            )

    male_samples_used = set()
    female_samples_used = set()
    for input_file in os.listdir(vcf_input_dir):
        if os.path.splitext(input_file)[1] != ".vcf":
            continue
        sample_id = re.match(
            r"(.+)-qc-snv-dp-snp_loc-hg38_chr-rsid\.vcf", os.path.basename(input_file)
        ).group(1)
        vcf_file_path = os.path.join(vcf_input_dir, input_file)
        vcf_reader = vcfpy.Reader.from_path(vcf_file_path)
        if sample_genders[sample_id] == "male":
            male_samples_used.add(sample_id)
        else:
            female_samples_used.add(sample_id)
        for record in vcf_reader:
            if "rsID" not in record.INFO:
                print(
                    "NOTICE: No rsID detected for {0} at {1}.".format(
                        record.CHROM, record.POS
                    )
                )
                continue
            if "gene_position" not in summary_dict:
                summary_dict["gene_position"] = record.CHROM.split(":")[1]
            if "chromosome" not in summary_dict:
                summary_dict["chromosome"] = record.INFO["Hg38_Chr"]
            gene_pos = record.CHROM.split(":", 1)[1]
            gene_pos = gene_pos.split("-", 1)[0]

            rsid = record.INFO["rsID"]
            ref = record.REF
            alt = record.ALT[0].value
            if gene_pos[0] == "c":
                ref = complements[ref]
                alt = complements[alt]
            if rsid not in summary_snps:
                summary_snps[rsid] = {
                    "genotypes": {},
                    "ref": ref,
                    "alt": alt,
                    "chrom": record.INFO["Hg38_Chr"],
                    "location": record.INFO["SNP_LOC"],
                    "consequences": record.INFO["CSQ"],
                    "male": {"genotypes": {}},
                    "female": {"genotypes": {}},
                }

            for c in record.calls:
                gt = list(c.gt_bases)
                if gene_pos[0] == "c":
                    gt[0] = complements[gt[0]]
                    gt[1] = complements[gt[1]]
                gt = sorted(gt)

                gt_key = gt[0] + "|" + gt[1]
                if gt_key not in summary_snps[rsid]["genotypes"]:
                    summary_snps[rsid]["genotypes"][gt_key] = 0
                summary_snps[rsid]["genotypes"][gt_key] += 1
                if (
                    gt_key
                    not in summary_snps[rsid][sample_genders[sample_id]]["genotypes"]
                ):
                    summary_snps[rsid][sample_genders[sample_id]]["genotypes"][
                        gt_key
                    ] = 0
                summary_snps[rsid][sample_genders[sample_id]]["genotypes"][gt_key] += 1

    vcf_reader.close()
    patient_count = len(os.listdir(vcf_input_dir))
    male_count = len(male_samples_used)
    female_count = len(female_samples_used)
    for rsid in summary_snps.keys():
        rsid_dict = summary_snps[rsid]
        total_mut = 0
        for gt in rsid_dict["genotypes"].keys():
            total_mut += rsid_dict["genotypes"][gt]
        rsid_dict["genotypes"][rsid_dict["ref"] + "|" + rsid_dict["ref"]] = (
            patient_count - total_mut
        )
        rsid_dict = summary_snps[rsid]["male"]
        total_mut = 0
        for gt in rsid_dict["genotypes"].keys():
            total_mut += rsid_dict["genotypes"][gt]
        rsid_dict["genotypes"][
            summary_snps[rsid]["ref"] + "|" + summary_snps[rsid]["ref"]
        ] = (male_count - total_mut)
        rsid_dict = summary_snps[rsid]["female"]
        total_mut = 0
        for gt in rsid_dict["genotypes"].keys():
            total_mut += rsid_dict["genotypes"][gt]
        rsid_dict["genotypes"][
            summary_snps[rsid]["ref"] + "|" + summary_snps[rsid]["ref"]
        ] = (female_count - total_mut)

    with open(summary_dict_out, "w") as dict_out:
        json.dump(summary_dict, dict_out, indent=4)


def calc_allele_counts(summary_dict_loc: str, summary_dict_out: str):
    print(
        'Calculating experimental allele frequencies for "{0}".'.format(
            os.path.basename(summary_dict_loc)
        )
    )
    if os.path.isfile(summary_dict_out):
        print('Skipping as "{0}" exists already.'.format(summary_dict_out))
        return
    summary_dict = {}
    summary_snps = {}
    with open(summary_dict_loc) as json_data:
        summary_dict = json.load(json_data)
        summary_snps = summary_dict["snps"]
    for rsid in summary_snps.keys():
        # ALL
        rsid_dict = summary_snps[rsid]
        genotypes = rsid_dict["genotypes"]
        alleles_dict = {}
        allele_majority = {
            "major": {"count": None, "allele": None},
            "minor": {"count": None, "allele": None},
        }
        rsid_dict["alleles"] = {"counts": alleles_dict}
        rsid_dict["alleles"]["majority"] = allele_majority
        for genotype in genotypes.keys():
            alleles = genotype.split("|")
            for allele in alleles:
                if allele not in alleles_dict:
                    alleles_dict[allele] = 0
                alleles_dict[allele] += genotypes[genotype]
        sorted_alleles = sorted(
            rsid_dict["alleles"]["counts"].items(), key=lambda v: v[1], reverse=True
        )
        allele_majority["major"]["allele"] = sorted_alleles[0][0]
        allele_majority["major"]["count"] = sorted_alleles[0][1]
        if len(sorted_alleles) > 1:
            allele_majority["minor"]["allele"] = sorted_alleles[1][0]
            allele_majority["minor"]["count"] = sorted_alleles[1][1]

        # MALE
        rsid_dict = summary_snps[rsid]["male"]
        genotypes = rsid_dict["genotypes"]
        alleles_dict = {}
        allele_majority = {
            "major": {"count": None, "allele": None},
            "minor": {"count": None, "allele": None},
        }
        rsid_dict["alleles"] = {"counts": alleles_dict}
        rsid_dict["alleles"]["majority"] = allele_majority
        for genotype in genotypes.keys():
            alleles = genotype.split("|")
            for allele in alleles:
                if allele not in alleles_dict:
                    alleles_dict[allele] = 0
                alleles_dict[allele] += genotypes[genotype]
        sorted_alleles = sorted(
            rsid_dict["alleles"]["counts"].items(), key=lambda v: v[1], reverse=True
        )
        allele_majority["major"]["allele"] = sorted_alleles[0][0]
        allele_majority["major"]["count"] = sorted_alleles[0][1]
        if len(sorted_alleles) > 1:
            allele_majority["minor"]["allele"] = sorted_alleles[1][0]
            allele_majority["minor"]["count"] = sorted_alleles[1][1]

        # FEMALE
        rsid_dict = summary_snps[rsid]["female"]
        genotypes = rsid_dict["genotypes"]
        alleles_dict = {}
        allele_majority = {
            "major": {"count": None, "allele": None},
            "minor": {"count": None, "allele": None},
        }
        rsid_dict["alleles"] = {"counts": alleles_dict}
        rsid_dict["alleles"]["majority"] = allele_majority
        for genotype in genotypes.keys():
            alleles = genotype.split("|")
            for allele in alleles:
                if allele not in alleles_dict:
                    alleles_dict[allele] = 0
                alleles_dict[allele] += genotypes[genotype]
        sorted_alleles = sorted(
            rsid_dict["alleles"]["counts"].items(), key=lambda v: v[1], reverse=True
        )
        allele_majority["major"]["allele"] = sorted_alleles[0][0]
        allele_majority["major"]["count"] = sorted_alleles[0][1]
        if len(sorted_alleles) > 1:
            allele_majority["minor"]["allele"] = sorted_alleles[1][0]
            allele_majority["minor"]["count"] = sorted_alleles[1][1]

    with open(summary_dict_out, "w") as dict_out:
        json.dump(summary_dict, dict_out, indent=4)


def fetch_1kgenome_counts(
    summary_dict_loc: str, summary_dict_out: str, population_code: str
):
    print(
        "Fetching 1K Genome population genetics for summary"
        ' dictionary at "{0}".'.format(os.path.basename(summary_dict_loc))
    )
    if os.path.isfile(summary_dict_out):
        print('Skipping as "{0}" exists already.'.format(summary_dict_out))
        return

    summary_dict = {}
    summary_snps = {}
    with open(summary_dict_loc) as json_data:
        summary_dict = json.load(json_data)
        summary_snps = summary_dict["snps"]

    variant_data_url = (
        r"https://rest.ensembl.org/variation/human/rs{rsid}?"
        + r"content-type=application/json;pops=1;genotypes=1"
    )
    population_data_url = (
        r"https://rest.ensembl.org/info/variation/populations/human/{pop_code}?"
        + r"content-type=application/json"
    )

    for rsid in summary_snps.keys():
        variant_response = requests.get(variant_data_url.format(rsid=rsid)).json()
        variant_attempts = 0
        while "genotypes" not in variant_response:
            variant_response = requests.get(variant_data_url.format(rsid=rsid)).json()
            sleep(5)
            variant_attempts += 1
            if variant_attempts > 5:
                raise Exception("Could not retrieve proper data")

        population_response = requests.get(
            population_data_url.format(pop_code=population_code)
        ).json()
        sample_gender_map = {}
        if len(population_response) > 1:
            print("Warning, unused data in population response...")
        for pop_sample in population_response[0]["individuals"]:
            gender = pop_sample["gender"]
            name = pop_sample["name"]
            if name in sample_gender_map:
                raise Exception("Sample name duplicate in sample gender.")
            sample_gender_map[name] = gender

        if len(variant_response["genotypes"]) == 0:
            print(f"WARNING: rs{rsid} has no genotype data.")
            summary_snps[rsid]["control"] = {}
            summary_snps[rsid]["control"]["gt"] = "Error"
            summary_snps[rsid]["control"]["allele"] = "Error"
            continue

        allele_counts = {"male": 0, "female": 0, "total": 0}
        allele_majority = {
            "male": {
                "major": {"count": None, "freq": None, "allele": None},
                "minor": {"count": None, "freq": None, "allele": None},
            },
            "female": {
                "major": {"count": None, "freq": None, "allele": None},
                "minor": {"count": None, "freq": None, "allele": None},
            },
            "major": {"count": None, "freq": None, "allele": None},
            "minor": {"count": None, "freq": None, "allele": None},
        }
        results = defaultdict(lambda: defaultdict(dict))
        for genotype_data in variant_response["genotypes"]:
            genotype = genotype_data["genotype"]
            if "|" not in genotype:
                genotype = genotype + "|" + genotype
            genotype = "|".join(sorted(genotype.split("|")))
            sample = genotype_data["sample"]
            gender = genotype_data["gender"].lower()
            if sample not in sample_gender_map:
                continue

            if genotype in results[gender]["gt"]:
                results[gender]["gt"][genotype] += 1
            else:
                results[gender]["gt"][genotype] = 1
            if genotype in results["gt"]:
                results["gt"][genotype] += 1
            else:
                results["gt"][genotype] = 1

            alleles = genotype.split("|")
            for allele in alleles:
                if allele not in results[gender]["allele"]:
                    results[gender]["allele"][allele] = 0
                results[gender]["allele"][allele] += 1
                allele_counts[gender] += 1
                if allele not in results["allele"]:
                    results["allele"][allele] = 0
                results["allele"][allele] += 1
                allele_counts["total"] += 1

        # ALL
        sorted_alleles = sorted(
            results["allele"].items(), key=lambda d: d[1], reverse=True
        )
        allele_majority["major"]["allele"] = sorted_alleles[0][0]
        allele_majority["major"]["count"] = sorted_alleles[0][1]
        allele_majority["major"]["freq"] = sorted_alleles[0][1] / allele_counts["total"]
        if len(sorted_alleles) > 1:
            allele_majority["minor"]["allele"] = sorted_alleles[1][0]
            allele_majority["minor"]["count"] = sorted_alleles[1][1]
            allele_majority["minor"]["freq"] = (
                sorted_alleles[1][1] / allele_counts["total"]
            )

        # MALE
        sorted_alleles = sorted(
            results["male"]["allele"].items(), key=lambda d: d[1], reverse=True
        )
        allele_majority["male"]["major"]["allele"] = sorted_alleles[0][0]
        allele_majority["male"]["major"]["count"] = sorted_alleles[0][1]
        allele_majority["male"]["major"]["freq"] = (
            sorted_alleles[0][1] / allele_counts["male"]
        )
        if len(sorted_alleles) > 1:
            allele_majority["male"]["minor"]["allele"] = sorted_alleles[1][0]
            allele_majority["male"]["minor"]["count"] = sorted_alleles[1][1]
            allele_majority["male"]["minor"]["freq"] = (
                sorted_alleles[1][1] / allele_counts["male"]
            )

        # FEMALE
        sorted_alleles = sorted(
            results["female"]["allele"].items(), key=lambda d: d[1], reverse=True
        )
        allele_majority["female"]["major"]["allele"] = sorted_alleles[0][0]
        allele_majority["female"]["major"]["count"] = sorted_alleles[0][1]
        allele_majority["female"]["major"]["freq"] = (
            sorted_alleles[0][1] / allele_counts["female"]
        )
        if len(sorted_alleles) > 1:
            allele_majority["female"]["minor"]["allele"] = sorted_alleles[1][0]
            allele_majority["female"]["minor"]["count"] = sorted_alleles[1][1]
            allele_majority["female"]["minor"]["freq"] = (
                sorted_alleles[1][1] / allele_counts["female"]
            )

        summary_snps[rsid]["control"] = results
        summary_snps[rsid]["control"]["majority"] = allele_majority

    with open(summary_dict_out, "w") as dict_out:
        json.dump(summary_dict, dict_out, indent=4)


def fishers_exact_test(summary_dict_loc: str, summary_dict_out: str):
    print("Beginning significance testing...")
    if os.path.isfile(summary_dict_out):
        print(
            'Skipping fisher\'s exact test as "{0}" exists already.'.format(
                summary_dict_out
            )
        )
        return
    summary_snps = {}
    summary_dict = {}
    with open(summary_dict_loc) as json_data:
        summary_dict = json.load(json_data)
        summary_snps = summary_dict["snps"]

    for rsid in summary_snps.keys():
        rsid_dict = summary_snps[rsid]
        if "Error" not in rsid_dict["control"]["gt"]:
            print("Calculating P-value of {0}.".format(rsid))
            columns = [
                "A|A",
                "A|T",
                "A|C",
                "A|G",
                "T|T",
                "C|T",
                "G|T",
                "C|C",
                "C|G",
                "G|G",
            ]
            cont_table_all = np.array(
                [[0, 0, 0, 0, 0, 0, 0, 0, 0, 0], [0, 0, 0, 0, 0, 0, 0, 0, 0, 0]]
            )
            cont_table_male = np.array(
                [[0, 0, 0, 0, 0, 0, 0, 0, 0, 0], [0, 0, 0, 0, 0, 0, 0, 0, 0, 0]]
            )
            cont_table_female = np.array(
                [[0, 0, 0, 0, 0, 0, 0, 0, 0, 0], [0, 0, 0, 0, 0, 0, 0, 0, 0, 0]]
            )
            allele_ind_all = 0
            allele_ind_male = 0
            allele_ind_female = 0
            for gt in columns:
                if gt in rsid_dict["control"]["gt"] or gt in rsid_dict["genotypes"]:
                    cont_table_all[0, allele_ind_all] = (
                        rsid_dict["genotypes"][gt]
                        if gt in rsid_dict["genotypes"]
                        else 0
                    )
                    cont_table_all[1, allele_ind_all] = (
                        rsid_dict["control"]["gt"][gt]
                        if gt in rsid_dict["control"]["gt"]
                        else 0
                    )
                    allele_ind_all += 1

                if (
                    gt in rsid_dict["control"]["male"]["gt"]
                    or gt in rsid_dict["male"]["genotypes"]
                ):
                    cont_table_male[0, allele_ind_male] = (
                        rsid_dict["male"]["genotypes"][gt]
                        if gt in rsid_dict["male"]["genotypes"]
                        else 0
                    )
                    cont_table_male[1, allele_ind_male] = (
                        rsid_dict["control"]["male"]["gt"][gt]
                        if gt in rsid_dict["control"]["male"]["gt"]
                        else 0
                    )
                    allele_ind_male += 1

                if (
                    gt in rsid_dict["control"]["female"]["gt"]
                    or gt in rsid_dict["female"]["genotypes"]
                ):
                    cont_table_female[0, allele_ind_female] = (
                        rsid_dict["female"]["genotypes"][gt]
                        if gt in rsid_dict["female"]["genotypes"]
                        else 0
                    )
                    cont_table_female[1, allele_ind_female] = (
                        rsid_dict["control"]["female"]["gt"][gt]
                        if gt in rsid_dict["control"]["female"]["gt"]
                        else 0
                    )
                    allele_ind_female += 1

            cont_table_all = np.delete(
                cont_table_all,
                np.argwhere(np.all(cont_table_all[..., :] == 0, axis=0)),
                axis=1,
            )
            cont_table_male = np.delete(
                cont_table_male,
                np.argwhere(np.all(cont_table_male[..., :] == 0, axis=0)),
                axis=1,
            )
            cont_table_female = np.delete(
                cont_table_female,
                np.argwhere(np.all(cont_table_female[..., :] == 0, axis=0)),
                axis=1,
            )

            nrows_all, ncols_all = cont_table_all.shape
            if nrows_all != 2:
                error("FATAL: Rows not equal to 2 (is {0}).".format(ncols_all))
                print(cont_table_all)
                exit(1)
            p = "Not 2x2"
            if ncols_all == 2:
                print(
                    "Performing Fisher's exact test for genotypes with "
                    "{0}x{1} table.".format(nrows_all, ncols_all)
                )
                p = fisher_exact(cont_table_all)[1]
            else:
                print(
                    "NOTICE: Skipping genotype p-value calculation as table is no "
                    "longer 2x2."
                )
            rsid_dict["gt_pval"] = p

            nrows_male, ncols_male = cont_table_male.shape
            if nrows_male != 2:
                error("FATAL: Rows not equal to 2 (is {0}).".format(ncols_male))
                print(cont_table_male)
                exit(1)
            p = "Not 2x2"
            if ncols_male == 2:
                print(
                    "Performing Fisher's exact test for genotypes with "
                    "{0}x{1} table.".format(nrows_male, ncols_male)
                )
                p = fisher_exact(cont_table_male)[1]
            else:
                print(
                    "NOTICE: Skipping genotype p-value calculation as table is no "
                    "longer 2x2."
                )
            rsid_dict["male"]["gt_pval"] = p

            nrows_female, ncols_female = cont_table_female.shape
            if nrows_female != 2:
                error("FATAL: Rows not equal to 2 (is {0}).".format(ncols_female))
                print(cont_table_female)
                exit(1)
            p = "Not 2x2"
            if ncols_female == 2:
                print(
                    "Performing Fisher's exact test for genotypes with "
                    "{0}x{1} table.".format(nrows_female, ncols_female)
                )
                p = fisher_exact(cont_table_female)[1]
            else:
                print(
                    "NOTICE: Skipping genotype p-value calculation as table is no "
                    "longer 2x2."
                )
            rsid_dict["female"]["gt_pval"] = p
        else:
            print("NOTICE: Missing control genotype data. Skipping.")
            rsid_dict["gt_pval"] = "Missing control genotype data."
            rsid_dict["male"]["gt_pval"] = "Missing control genotype data."
            rsid_dict["female"]["gt_pval"] = "Missing control genotype data."
        if (
            "Error" not in rsid_dict["control"]["allele"]
        ):  # TODO Check if error path is correct
            columns = ["A", "C", "G", "T"]
            cont_table_all = np.array([[0, 0, 0, 0], [0, 0, 0, 0]])
            allele_ind_all = 0
            cont_table_male = np.array([[0, 0, 0, 0], [0, 0, 0, 0]])
            allele_ind_male = 0
            cont_table_female = np.array([[0, 0, 0, 0], [0, 0, 0, 0]])
            allele_ind_female = 0

            # ALL
            for allele in columns:
                if (
                    allele in rsid_dict["control"]["allele"]
                    or allele in rsid_dict["alleles"]["counts"]
                ):
                    cont_table_all[0, allele_ind_all] = (
                        rsid_dict["alleles"]["counts"][allele]
                        if allele in rsid_dict["alleles"]["counts"]
                        else 0
                    )
                    cont_table_all[1, allele_ind_all] = (
                        rsid_dict["control"]["allele"][allele]
                        if allele in rsid_dict["control"]["allele"]
                        else 0
                    )
                    allele_ind_all += 1
            cont_table_all = np.delete(
                cont_table_all,
                np.argwhere(np.all(cont_table_all[..., :] == 0, axis=0)),
                axis=1,
            )

            # MALE
            for allele in columns:
                if (
                    allele in rsid_dict["control"]["male"]["allele"]
                    or allele in rsid_dict["male"]["alleles"]["counts"]
                ):
                    cont_table_male[0, allele_ind_male] = (
                        rsid_dict["male"]["alleles"]["counts"][allele]
                        if allele in rsid_dict["male"]["alleles"]["counts"]
                        else 0
                    )
                    cont_table_male[1, allele_ind_male] = (
                        rsid_dict["control"]["male"]["allele"][allele]
                        if allele in rsid_dict["control"]["male"]["allele"]
                        else 0
                    )
                    allele_ind_male += 1
            cont_table_male = np.delete(
                cont_table_male,
                np.argwhere(np.all(cont_table_male[..., :] == 0, axis=0)),
                axis=1,
            )

            # FEMALE
            for allele in columns:
                if (
                    allele in rsid_dict["control"]["female"]["allele"]
                    or allele in rsid_dict["female"]["alleles"]["counts"]
                ):
                    cont_table_female[0, allele_ind_female] = (
                        rsid_dict["female"]["alleles"]["counts"][allele]
                        if allele in rsid_dict["female"]["alleles"]["counts"]
                        else 0
                    )
                    cont_table_female[1, allele_ind_female] = (
                        rsid_dict["control"]["female"]["allele"][allele]
                        if allele in rsid_dict["control"]["female"]["allele"]
                        else 0
                    )
                    allele_ind_female += 1
            cont_table_female = np.delete(
                cont_table_female,
                np.argwhere(np.all(cont_table_female[..., :] == 0, axis=0)),
                axis=1,
            )

            # ALL
            nrows_all, ncols_all = cont_table_all.shape
            if nrows_all != 2:
                error("FATAL: Rows not equal to 2 (is {0}).".format(ncols_all))
                print(cont_table_all)
                exit(1)
            p = "Not 2x2"
            if ncols_all == 2:
                print(
                    "Performing Fisher's exact test with {0}x{1} table.".format(
                        nrows_all, ncols_all
                    )
                )
                p = fisher_exact(cont_table_all)[1]
            else:
                print(
                    "NOTICE: Skipping genotype p-value calculation as table is"
                    " no longer 2x2."
                )
            rsid_dict["alleles"]["pval"] = p

            # MALE
            nrows_male, ncols_male = cont_table_male.shape
            if nrows_male != 2:
                error("FATAL: Rows not equal to 2 (is {0}).".format(ncols_male))
                print(cont_table_male)
                exit(1)
            p = "Not 2x2"
            if ncols_male == 2:
                print(
                    "Performing Fisher's exact test with {0}x{1} table.".format(
                        nrows_male, ncols_male
                    )
                )
                p = fisher_exact(cont_table_male)[1]
            else:
                print(
                    "NOTICE: Skipping genotype p-value calculation as table is"
                    " no longer 2x2."
                )
            rsid_dict["male"]["alleles"]["pval"] = p

            # FEMALE
            nrows_female, ncols_female = cont_table_female.shape
            if nrows_female != 2:
                error("FATAL: Rows not equal to 2 (is {0}).".format(ncols_female))
                print(cont_table_female)
                exit(1)
            p = "Not 2x2"
            if ncols_female == 2:
                print(
                    "Performing Fisher's exact test with {0}x{1} table.".format(
                        nrows_female, ncols_female
                    )
                )
                p = fisher_exact(cont_table_female)[1]
            else:
                print(
                    "NOTICE: Skipping genotype p-value calculation as table is"
                    " no longer 2x2."
                )
            rsid_dict["female"]["alleles"]["pval"] = p

        else:
            print("NOTICE: Missing control allele data. Skipping.")
            rsid_dict["alleles"]["pval"] = "Missing control allele data."
            rsid_dict["male"]["alleles"]["pval"] = "Missing control allele data."
            rsid_dict["female"]["alleles"]["pval"] = "Missing control allele data."
    with open(summary_dict_out, "w") as dict_out:
        json.dump(summary_dict, dict_out, indent=4)


def convert_to_csv_all(summary_dict_loc: str, csv_out: str):
    print('Converting "{0}" to CSV formatted summary.'.format(summary_dict_loc))
    summary_snps = {}
    summary_dict = {}
    with open(summary_dict_loc) as json_data:
        summary_dict = json.load(json_data)
        summary_snps = summary_dict["snps"]

    name_no_ext, ext = os.path.splitext(csv_out)
    with open(name_no_ext + "_short" + ext, "w") as csv_writer_fd:
        csv_shortened_writer = csv.writer(csv_writer_fd)
        genotypes = next(iter(summary_snps.items()))[1]["genotypes"].values()
        total_genotypes = 0
        for gt in genotypes:
            total_genotypes += gt
        shortened_header = [
            "Gene/SNP",
            "Location",
            "Position in Gene",
            "MA",
            "sA/H1N1 (n={0}) MAC (%)".format(total_genotypes),
            "sA/H1N1 vs. GBR P-val",
            "Adjusted P-val",
        ]
        csv_shortened_writer.writerow(shortened_header)
        for rsid in summary_snps.keys():
            rsid_dict = summary_snps[rsid]
            control_errored = rsid_dict["control"]["gt"] == "Error"
            control_majority = (
                rsid_dict["control"]["majority"] if not control_errored else "Error"
            )
            allele_sum = 0
            for allele, allele_c in rsid_dict["alleles"]["counts"].items():
                allele_sum += allele_c
            row = [
                "/{0}".format(rsid),
                "Chr{0}:{1}".format(rsid_dict["chrom"], rsid_dict["location"]),
                rsid_dict["consequences"],
                rsid_dict["alleles"]["majority"]["minor"]["allele"],
                f'{rsid_dict["alleles"]["majority"]["minor"]["count"]} '
                "({0}%)".format(
                    round(
                        (rsid_dict["alleles"]["majority"]["minor"]["count"] * 100)
                        / allele_sum,
                        1,
                    )
                ),
                control_majority["minor"]["count"]
                if not control_errored
                else "Error"
                + " "
                + str(
                    100 * control_majority["minor"]["freq"]
                    if not control_errored
                    else 0
                )
                + "%",
                rsid_dict["alleles"]["pval"],
                "",
            ]
            csv_shortened_writer.writerow(row)

    with open(csv_out, "w", newline="") as csv_writer:
        csv_writer = csv.writer(csv_writer)
        header = [
            "Gene/SNP",
            "Location",
            "Consequence",
            "Experimental Freq.",
            "Control Freq.",
            "P-val",
        ]
        csv_writer.writerow(header)
        for rsid in summary_snps.keys():
            rsid_dict = summary_snps[rsid]
            if rsid == "UNDEFINED":
                continue
            if "Error" == rsid_dict["control"]["gt"]:
                print(
                    "NOTICE: skipping {0} due to control group data error. "
                    "Check data for Chr{1} at position {2}.".format(
                        rsid, rsid_dict["chrom"], rsid_dict["location"]
                    )
                )
                continue
            print("Building summary section for {0}.".format(rsid))
            csv_writer.writerow(
                [
                    "rs{0}".format(rsid),
                    "Chr{0}:{1}".format(rsid_dict["chrom"], rsid_dict["location"]),
                    "",
                    "",
                    "",
                    "",
                ]
            )

            total_gt = 0
            for gt in rsid_dict["genotypes"].keys():
                total_gt += rsid_dict["genotypes"][gt]

            total_ctrl_gt = 0
            for control_gt in rsid_dict["control"]["gt"].keys():
                total_ctrl_gt += rsid_dict["control"]["gt"][control_gt]

            gt_rows_dict = {}
            for gt in rsid_dict["genotypes"].keys():
                gt_rows_dict[gt] = [
                    gt,
                    "",
                    "",
                    "{0} ({1}%)".format(
                        rsid_dict["genotypes"][gt],
                        round((rsid_dict["genotypes"][gt] * 100 / total_gt), 2),
                    ),
                    "0 (0%)",
                    "",
                ]
            for c_gt in rsid_dict["control"]["gt"]:
                if c_gt not in gt_rows_dict:
                    c_gt_disp = c_gt
                    gt_rows_dict[c_gt] = [c_gt_disp, "", "", "0 (0%)", "", ""]
                gt_rows_dict[c_gt][4] = "{0} ({1}%)".format(
                    rsid_dict["control"]["gt"][c_gt],
                    round((rsid_dict["control"]["gt"][c_gt] * 100 / total_ctrl_gt), 2),
                )
            gt_row_keys = list(gt_rows_dict.keys())
            for i in range(len(gt_row_keys)):
                row = gt_rows_dict[gt_row_keys[i]]
                if i == 0:
                    row[2] = rsid_dict["consequences"].split(", ")[0].replace("_", " ")
                elif i == len(gt_row_keys) - 1:
                    row[5] = rsid_dict["gt_pval"]
                csv_writer.writerow(row)

            total_alleles = 0
            for allele in rsid_dict["alleles"]["counts"].keys():
                count = rsid_dict["alleles"]["counts"][allele]
                total_alleles += count

            total_c_alleles = 0
            for c_allele_count in rsid_dict["control"]["allele"].keys():
                total_c_alleles += rsid_dict["control"]["allele"][c_allele_count]

            allele_rows_dict = {}
            for allele in rsid_dict["alleles"]["counts"].keys():
                allele_count = rsid_dict["alleles"]["counts"][allele]
                allele_rows_dict[allele] = [
                    allele,
                    "",
                    "",
                    "{0} ({1}%)".format(
                        allele_count, round(allele_count * 100 / total_alleles, 2)
                    ),
                    "0 (0%)",
                    "",
                ]
            for c_allele in rsid_dict["control"]["allele"].keys():
                c_allele_count = rsid_dict["control"]["allele"][c_allele]
                if c_allele not in allele_rows_dict:
                    allele_rows_dict[c_allele] = [c_allele, "", "", "0 (0%)", "", ""]
                allele_rows_dict[c_allele][4] = "{0} ({1}%)".format(
                    c_allele_count, round(c_allele_count * 100 / total_c_alleles, 2)
                )
                if c_allele == rsid_dict["control"]["majority"]["minor"]["allele"]:
                    allele_rows_dict[c_allele][0] += " (MAF)"

            allele_order_dict = {}
            for inc_allele in allele_rows_dict.keys():
                count = re.search(
                    r"(\d+) \(\d+\.?\d*%\)", allele_rows_dict[inc_allele][3]
                ).group(1)
                count = int(count)
                allele_order_dict[inc_allele] = count
            ordered_alleles = sorted(
                list(allele_order_dict.items()), key=lambda d: d[1]
            )
            allele_rows_dict[ordered_alleles[-1][0]][5] = rsid_dict["alleles"]["pval"]
            for allele, count in ordered_alleles:
                csv_writer.writerow(allele_rows_dict[allele])


def convert_to_csv_male(summary_dict_loc: str, csv_out: str):
    gender = "male"
    print('Converting "{0}" to CSV formatted summary.'.format(summary_dict_loc))
    summary_snps = {}
    summary_dict = {}
    with open(summary_dict_loc) as json_data:
        summary_dict = json.load(json_data)
        summary_snps = summary_dict["snps"]

    name_no_ext, ext = os.path.splitext(csv_out)
    with open(name_no_ext + "_short" + ext, "w") as csv_writer_fd:
        csv_shortened_writer = csv.writer(csv_writer_fd)
        genotypes = next(iter(summary_snps.items()))[1][gender]["genotypes"].values()
        total_genotypes = 0
        for gt in genotypes:
            total_genotypes += gt
        shortened_header = [
            "Gene/SNP",
            "Location",
            "Position in Gene",
            "MA",
            "sA/H1N1 (n={0}) MAC (%)".format(total_genotypes),
            "sA/H1N1 vs. GBR P-val",
            "Adjusted P-val",
        ]
        csv_shortened_writer.writerow(shortened_header)
        for rsid in summary_snps.keys():
            rsid_dict = summary_snps[rsid]
            control_errored = rsid_dict["control"]["gt"] == "Error"
            control_majority = (
                rsid_dict["control"]["majority"][gender]
                if not control_errored
                else "Error"
            )
            allele_sum = 0
            for allele, allele_c in rsid_dict[gender]["alleles"]["counts"].items():
                allele_sum += allele_c
            row = [
                "/{0}".format(rsid),
                "Chr{0}:{1}".format(rsid_dict["chrom"], rsid_dict["location"]),
                rsid_dict["consequences"],
                rsid_dict[gender]["alleles"]["majority"]["minor"]["allele"],
                f'{rsid_dict[gender]["alleles"]["majority"]["minor"]["count"]} '
                "({0}%)".format(
                    round(
                        (
                            rsid_dict[gender]["alleles"]["majority"]["minor"]["count"]
                            if rsid_dict[gender]["alleles"]["majority"]["minor"][
                                "count"
                            ]
                            is not None
                            else 0 * 100
                        )
                        / allele_sum,
                        1,
                    )
                ),
                control_majority["minor"]["count"]
                if not control_errored
                else "Error"
                + " "
                + str(
                    100 * control_majority["minor"]["freq"]
                    if not control_errored
                    else 0
                )
                + "%",
                rsid_dict[gender]["alleles"]["pval"],
                "",
            ]
            csv_shortened_writer.writerow(row)

    with open(csv_out, "w", newline="") as csv_writer_fd:
        csv_detailed_writer = csv.writer(csv_writer_fd)
        detailed_header = [
            "Gene/SNP",
            "Location",
            "Consequence",
            "Experimental Freq.",
            "Control Freq.",
            "P-val",
        ]
        csv_detailed_writer.writerow(detailed_header)
        for rsid in summary_snps.keys():
            rsid_dict = summary_snps[rsid]
            if rsid == "UNDEFINED":
                continue
            if "Error" == rsid_dict["control"]["gt"]:
                print(
                    "NOTICE: skipping {0} due to control group data error for males. "
                    "Check data for Chr{1} at position {2}.".format(
                        rsid, rsid_dict["chrom"], rsid_dict["location"]
                    )
                )
                continue
            print(
                "Building summary section for {0} with only male samples.".format(rsid)
            )
            csv_detailed_writer.writerow(
                [
                    "rs{0}".format(rsid),
                    "Chr{0}:{1}".format(rsid_dict["chrom"], rsid_dict["location"]),
                    "",
                    "",
                    "",
                    "",
                ]
            )

            total_gt = 0
            for gt in rsid_dict["male"]["genotypes"].keys():
                total_gt += rsid_dict["male"]["genotypes"][gt]

            total_ctrl_gt = 0
            for control_gt in rsid_dict["control"]["male"]["gt"].keys():
                total_ctrl_gt += rsid_dict["control"]["male"]["gt"][control_gt]

            gt_rows_dict = {}
            if total_gt and total_ctrl_gt:
                for gt in rsid_dict["male"]["genotypes"].keys():
                    gt_rows_dict[gt] = [
                        gt,
                        "",
                        "",
                        "{0} ({1}%)".format(
                            rsid_dict["male"]["genotypes"][gt],
                            round(
                                (rsid_dict["male"]["genotypes"][gt] * 100 / total_gt), 2
                            ),
                        ),
                        "0 (0%)",
                        "",
                    ]
                for c_gt in rsid_dict["control"]["male"]["gt"]:
                    if c_gt not in gt_rows_dict:
                        gt_rows_dict[c_gt] = [c_gt, "", "", "0 (0%)", "", ""]
                    gt_rows_dict[c_gt][4] = "{0} ({1}%)".format(
                        rsid_dict["control"]["male"]["gt"][c_gt],
                        round(
                            (
                                rsid_dict["control"]["male"]["gt"][c_gt]
                                * 100
                                / total_ctrl_gt
                            ),
                            2,
                        ),
                    )
                gt_row_keys = list(gt_rows_dict.keys())
                for i in range(len(gt_row_keys)):
                    row = gt_rows_dict[gt_row_keys[i]]
                    if i == 0:
                        row[2] = (
                            rsid_dict["consequences"].split(", ")[0].replace("_", " ")
                        )
                    elif i == len(gt_row_keys) - 1:
                        row[5] = rsid_dict["male"]["gt_pval"]
                    csv_detailed_writer.writerow(row)
            else:
                print(
                    f"Warning: Skipping {rsid} genotype conversions due to "
                    "lacking data..."
                )

            total_alleles = 0
            for allele in rsid_dict["male"]["alleles"]["counts"].keys():
                count = rsid_dict["male"]["alleles"]["counts"][allele]
                total_alleles += count

            total_c_alleles = 0
            for c_allele_count in rsid_dict["control"]["male"]["allele"].keys():
                total_c_alleles += rsid_dict["control"]["male"]["allele"][
                    c_allele_count
                ]

            allele_rows_dict = {}
            if total_alleles and total_c_alleles:
                for allele in rsid_dict["male"]["alleles"]["counts"].keys():
                    allele_count = rsid_dict["male"]["alleles"]["counts"][allele]
                    allele_rows_dict[allele] = [
                        allele,
                        "",
                        "",
                        "{0} ({1}%)".format(
                            allele_count, round(allele_count * 100 / total_alleles, 2)
                        ),
                        "0 (0%)",
                        "",
                    ]
                for c_allele in rsid_dict["control"]["male"]["allele"].keys():
                    c_allele_count = rsid_dict["control"]["male"]["allele"][c_allele]
                    if c_allele not in allele_rows_dict:
                        allele_rows_dict[c_allele] = [
                            c_allele,
                            "",
                            "",
                            "0 (0%)",
                            "",
                            "",
                        ]
                    allele_rows_dict[c_allele][4] = "{0} ({1}%)".format(
                        c_allele_count, round(c_allele_count * 100 / total_c_alleles, 2)
                    )
                    if (
                        c_allele
                        == rsid_dict["control"]["majority"]["male"]["minor"]["allele"]
                    ):
                        allele_rows_dict[c_allele][0] += " (MAF)"
            else:
                print(
                    f"Warning: Skipping {rsid} allele conversions due to "
                    "lacking data..."
                )

            allele_order_dict = {}
            for inc_allele in allele_rows_dict.keys():
                count = re.search(
                    r"(\d+) \(\d+\.?\d*%\)", allele_rows_dict[inc_allele][3]
                ).group(1)
                count = int(count)
                allele_order_dict[inc_allele] = count
            if len(allele_order_dict):
                ordered_alleles = sorted(
                    list(allele_order_dict.keys()), key=lambda d: allele_order_dict[d]
                )
                allele_rows_dict[ordered_alleles[-1]][5] = rsid_dict["male"]["alleles"][
                    "pval"
                ]
                for allele in ordered_alleles:
                    csv_detailed_writer.writerow(allele_rows_dict[allele])


def convert_to_csv_female(summary_dict_loc: str, csv_out: str):
    gender = "female"
    print('Converting "{0}" to CSV formatted summary.'.format(summary_dict_loc))
    summary_snps = {}
    summary_dict = {}
    with open(summary_dict_loc) as json_data:
        summary_dict = json.load(json_data)
        summary_snps = summary_dict["snps"]

    name_no_ext, ext = os.path.splitext(csv_out)
    with open(name_no_ext + "_short" + ext, "w") as csv_writer_fd:
        csv_shortened_writer = csv.writer(csv_writer_fd)
        genotypes = next(iter(summary_snps.items()))[1][gender]["genotypes"].values()
        total_genotypes = 0
        for gt in genotypes:
            total_genotypes += gt
        shortened_header = [
            "Gene/SNP",
            "Location",
            "Position in Gene",
            "MA",
            "sA/H1N1 (n={0}) MAC (%)".format(total_genotypes),
            "sA/H1N1 vs. GBR P-val",
            "Adjusted P-val",
        ]
        csv_shortened_writer.writerow(shortened_header)
        for rsid in summary_snps.keys():
            rsid_dict = summary_snps[rsid]
            control_errored = rsid_dict["control"]["gt"] == "Error"
            control_majority = (
                rsid_dict["control"]["majority"][gender]
                if not control_errored
                else "Error"
            )
            allele_sum = 0
            for allele, allele_c in rsid_dict[gender]["alleles"]["counts"].items():
                allele_sum += allele_c
            row = [
                "/{0}".format(rsid),
                "Chr{0}:{1}".format(rsid_dict["chrom"], rsid_dict["location"]),
                rsid_dict["consequences"],
                rsid_dict[gender]["alleles"]["majority"]["minor"]["allele"],
                f'{rsid_dict[gender]["alleles"]["majority"]["minor"]["count"]} '
                "({0}%)".format(
                    round(
                        (
                            rsid_dict[gender]["alleles"]["majority"]["minor"]["count"]
                            if rsid_dict[gender]["alleles"]["majority"]["minor"][
                                "count"
                            ]
                            is not None
                            else 0 * 100
                        )
                        / allele_sum,
                        1,
                    )
                ),
                control_majority["minor"]["count"]
                if not control_errored
                else "Error"
                + " "
                + str(
                    100 * control_majority["minor"]["freq"]
                    if not control_errored
                    else 0
                )
                + "%",
                rsid_dict[gender]["alleles"]["pval"],
                "",
            ]
            csv_shortened_writer.writerow(row)

    with open(csv_out, "w", newline="") as csv_writer:
        csv_writer = csv.writer(csv_writer)
        header = [
            "Gene/SNP",
            "Location",
            "Consequence",
            "Experimental Freq.",
            "Control Freq.",
            "P-val",
        ]
        csv_writer.writerow(header)
        for rsid in summary_snps.keys():
            rsid_dict = summary_snps[rsid]
            if rsid == "UNDEFINED":
                continue
            if "Error" == rsid_dict["control"]["gt"]:
                print(
                    "NOTICE: skipping {0} due to control group data error for females. "
                    "Check data for Chr{1} at position {2}.".format(
                        rsid, rsid_dict["chrom"], rsid_dict["location"]
                    )
                )
                continue
            print(
                "Building summary section for {0} with only female samples.".format(
                    rsid
                )
            )
            csv_writer.writerow(
                [
                    "rs{0}".format(rsid),
                    "Chr{0}:{1}".format(rsid_dict["chrom"], rsid_dict["location"]),
                    "",
                    "",
                    "",
                    "",
                ]
            )

            total_gt = 0
            for gt in rsid_dict[gender]["genotypes"].keys():
                total_gt += rsid_dict[gender]["genotypes"][gt]

            total_ctrl_gt = 0
            for control_gt in rsid_dict["control"][gender]["gt"].keys():
                total_ctrl_gt += rsid_dict["control"][gender]["gt"][control_gt]

            gt_rows_dict = {}
            if total_gt and total_ctrl_gt:
                for gt in rsid_dict["female"]["genotypes"].keys():
                    gt_rows_dict[gt] = [
                        gt,
                        "",
                        "",
                        "{0} ({1}%)".format(
                            rsid_dict["female"]["genotypes"][gt],
                            round(
                                (rsid_dict["female"]["genotypes"][gt] * 100 / total_gt),
                                2,
                            ),
                        ),
                        "0 (0%)",
                        "",
                    ]
                for c_gt in rsid_dict["control"]["female"]["gt"]:
                    if c_gt not in gt_rows_dict:
                        gt_rows_dict[c_gt] = [c_gt, "", "", "0 (0%)", "", ""]
                    gt_rows_dict[c_gt][4] = "{0} ({1}%)".format(
                        rsid_dict["control"]["female"]["gt"][c_gt],
                        round(
                            (
                                rsid_dict["control"]["female"]["gt"][c_gt]
                                * 100
                                / total_ctrl_gt
                            ),
                            2,
                        ),
                    )
                gt_row_keys = list(gt_rows_dict.keys())
                for i in range(len(gt_row_keys)):
                    row = gt_rows_dict[gt_row_keys[i]]
                    if i == 0:
                        row[2] = (
                            rsid_dict["consequences"].split(", ")[0].replace("_", " ")
                        )
                    elif i == len(gt_row_keys) - 1:
                        row[5] = rsid_dict["female"]["gt_pval"]
                    csv_writer.writerow(row)
            else:
                print(
                    f"Warning: Skipping {rsid} genotype conversions due to "
                    "lacking data..."
                )

            total_alleles = 0
            for allele in rsid_dict["female"]["alleles"]["counts"].keys():
                count = rsid_dict["female"]["alleles"]["counts"][allele]
                total_alleles += count

            total_c_alleles = 0
            for c_allele_count in rsid_dict["control"]["female"]["allele"].keys():
                total_c_alleles += rsid_dict["control"]["female"]["allele"][
                    c_allele_count
                ]

            allele_rows_dict = {}
            if total_alleles and total_c_alleles:
                for allele in rsid_dict["female"]["alleles"]["counts"].keys():
                    allele_count = rsid_dict["female"]["alleles"]["counts"][allele]
                    allele_rows_dict[allele] = [
                        allele,
                        "",
                        "",
                        "{0} ({1}%)".format(
                            allele_count, round(allele_count * 100 / total_alleles, 2)
                        ),
                        "0 (0%)",
                        "",
                    ]
                for c_allele in rsid_dict["control"]["female"]["allele"].keys():
                    c_allele_count = rsid_dict["control"]["female"]["allele"][c_allele]
                    if c_allele not in allele_rows_dict:
                        allele_rows_dict[c_allele] = [
                            c_allele,
                            "",
                            "",
                            "0 (0%)",
                            "",
                            "",
                        ]
                    allele_rows_dict[c_allele][4] = "{0} ({1}%)".format(
                        c_allele_count, round(c_allele_count * 100 / total_c_alleles, 2)
                    )
                    if (
                        c_allele
                        == rsid_dict["control"]["majority"]["female"]["minor"]["allele"]
                    ):
                        allele_rows_dict[c_allele][0] += " (MAF)"
            else:
                print(
                    f"Warning: Skipping {rsid} allele conversions due to "
                    "lacking data..."
                )

            allele_order_dict = {}
            for inc_allele in allele_rows_dict.keys():
                count = re.search(
                    r"(\d+) \(\d+\.?\d*%\)", allele_rows_dict[inc_allele][3]
                ).group(1)
                count = int(count)
                allele_order_dict[inc_allele] = count
            if len(allele_order_dict):
                ordered_alleles = sorted(
                    list(allele_order_dict.keys()), key=lambda d: allele_order_dict[d]
                )
                allele_rows_dict[ordered_alleles[-1]][5] = rsid_dict["female"][
                    "alleles"
                ]["pval"]
                for allele in ordered_alleles:
                    csv_writer.writerow(allele_rows_dict[allele])


if __name__ == "__main__":
    if os.path.exists("./input"):
        if not os.path.isdir("./output"):
            os.mkdir("./output")
        if not os.path.isdir("./intermediate"):
            os.mkdir("./intermediate")
        for input_file in os.listdir("./input"):
            if os.path.splitext(input_file)[1] != ".vcf":
                continue
            qc_out = filter_qc(
                os.path.join("./input", input_file), "./intermediate", 20
            )
            snv_out = filter_for_snv(qc_out, "./intermediate")
            dp_out = prioritize_high_coverage(snv_out, "./intermediate", 30, 10)
            pos_out = shift_position_by_annotation(dp_out, "./intermediate")
            chrom_fetch_out = fetch_chromosomes(
                pos_out, "./intermediate", "yh.deng@mail.utoronto.ca"
            )
            fetch_rsid_out = fetch_rsid_and_consequence(
                chrom_fetch_out, "./output", "yh.deng@mail.utoronto.ca"
            )
        summary_dict_loc = "summary_dictionary.json"
        generate_summary_count_dict(
            "./output", "gender_coding.csv", "./intermediate/summary_count.json"
        )
        calc_allele_counts(
            "./intermediate/summary_count.json",
            "./intermediate/summary_with_allele_counts.json",
        )
        fetch_1kgenome_counts(
            "./intermediate/summary_with_allele_counts.json",
            "./intermediate/summary_with_1kgenome.json",
            "1000GENOMES:phase_3:GBR",
        )
        # We got rid of fetch 1kgenome alelles
        fishers_exact_test(
            "./intermediate/summary_with_1kgenome.json",
            "./output/summary_dict.json",
        )
        convert_to_csv_all("./output/summary_dict.json", "summary_all.csv")
        convert_to_csv_male("./output/summary_dict.json", "summary_male.csv")
        convert_to_csv_female("./output/summary_dict.json", "summary_female.csv")
