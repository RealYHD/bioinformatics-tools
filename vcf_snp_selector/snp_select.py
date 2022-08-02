from genericpath import isdir, isfile
import os
import vcfpy


def filter_for_snv(vcf_file_path: str, output_path: str):
    vcf_reader = vcfpy.Reader.from_path(vcf_file_path)
    written_header = vcf_reader.header.copy()
    written_header.add_filter_line(vcfpy.OrderedDict(
        [("ID", "SNV"), ("Description", "SNVs only.")]))
    vcf_writer = vcfpy.Writer.from_path(output_path, written_header)
    for record in vcf_reader:
        if not record.is_snv():
            continue
        vcf_writer.write_record(record)
    vcf_reader.close()
    vcf_writer.close()


def prioritize_high_coverage(vcf_file_path: str, output_path: str, high: 30, low: 10):
    vcf_reader = vcfpy.Reader.from_path(vcf_file_path)
    written_header = vcf_reader.header.copy()
    written_header.add_filter_line(vcfpy.OrderedDict(
        [("ID", "DP{0}".format(high)), ("Description", "Coverage >= {0}".format(high))]))
    written_header.add_filter_line(vcfpy.OrderedDict(
        [("ID", "DP{0}".format(low)), ("Description", "Coverage >= {0}".format(low))]))
    vcf_writer = vcfpy.Writer.from_path(output_path, written_header)
    highCoverageCount = 0
    lowCoverageRecords = []
    for record in vcf_reader:
        coverage = sum(c.data.get('DP', 0) for c in record.calls)
        if coverage < high:
            highCoverageCount += 1
            vcf_writer.write_record(record)
        elif coverage > low:
            lowCoverageRecords.append(record)
    if highCoverageCount == 0:
        for lowCoverageRecord in lowCoverageRecords:
            vcf_writer.write_record(lowCoverageRecord)
    vcf_reader.close()
    vcf_writer.close()


def filter_qc(vcf_file_path: str, output_path: str, min_qc: float):
    vcf_reader = vcfpy.Reader.from_path(vcf_file_path)
    written_header = vcf_reader.header.copy()
    written_header.add_filter_line(vcfpy.OrderedDict(
        [("ID", "Q{0}".format(min_qc)), ("Description", "Coverage >= {0}".format(min_qc))]))
    vcf_writer = vcfpy.Writer.from_path(output_path, written_header)
    for record in vcf_reader:
        if record.qual >= min_qc:
            vcf_writer.write_record(record)
    vcf_reader.close()
    vcf_writer.close()


if __name__ == "__main__":
    if os.path.exists("./input"):
        if not os.path.isdir("./output"):
            os.mkdir("./output")
        for input_file in os.listdir("./input"):
            filter_for_snv(os.path.join("./input", input_file), os.path.join(
                "./output", os.path.basename(input_file) + "_snv-only"))
