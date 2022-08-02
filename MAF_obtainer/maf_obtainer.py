import requests
import csv


VARIATION_URL = r"https://rest.ensembl.org/variation/human/{rsID}?content-type=application/json;pops=1"

rsids_file = open("rsids.txt")
output_file = open("mafs.csv", "w", newline='')

csv_writer = csv.writer(output_file)

csv_header = [
    "rsID",
    "Minor allele",
    "Minor allele count",
    "MAF",
    "Major allele",
    "Major allele count",
    "Major allele freq.",
    "A",
    "T",
    "C",
    "G"
]
row_indices = {
    "rsid": 0,
    "minor_allele": 1,
    "minor_count": 2,
    "maf": 3,
    "major_allele": 4,
    "major_count": 5,
    "major_freq": 6,
    "a": 7,
    "t": 8,
    "c": 9,
    "g": 10
}


csv_writer.writerow(csv_header)

for rsid in rsids_file:
    rsid = rsid.replace("\n", "")
    rsid = rsid.replace(" ", "")
    row = [rsid, "N/A", -1, -1, "N/A", -1, -1, 0, 0, 0, 0]
    print("Getting MAF for {0}...".format(rsid))
    response = requests.get(VARIATION_URL.format(rsID=rsid)).json()
    if ("populations" in response):
        for pop in response["populations"]:
            if pop["population"] == "1000GENOMES:phase_3:GBR":
                row[row_indices[pop["allele"].lower()]] = pop["allele_count"]
                if (pop["allele_count"] > row[row_indices["major_count"]]):
                    row[row_indices["minor_allele"]
                        ] = row[row_indices["major_allele"]]
                    row[row_indices["minor_count"]
                        ] = row[row_indices["major_count"]]
                    row[row_indices["maf"]] = row[row_indices["major_freq"]]

                    row[row_indices["major_allele"]] = pop["allele"]
                    row[row_indices["major_count"]] = pop["allele_count"]
                    row[row_indices["major_freq"]] = pop["frequency"]

                    if (row[row_indices["minor_count"]] == -1):
                        row[row_indices["minor_count"]] = 0
                        row[row_indices["maf"]] = 0

                    print("Found new major allele {0} with count of {1}.".format(
                        row[row_indices["major_allele"]], row[row_indices["major_count"]]))
                    print("Minor allele now {0} with count of {1}.".format(
                        row[row_indices["minor_allele"]], row[row_indices["minor_count"]]))
                elif (pop["allele_count"] > row[row_indices["minor_count"]]):
                    row[row_indices["minor_allele"]] = pop["allele"]
                    row[row_indices["minor_count"]] = pop["allele_count"]
                    row[row_indices["maf"]] = pop["frequency"]
                    print("Found new minor allele {0} with count of {1}.".format(
                        row[row_indices["minor_allele"]], row[row_indices["minor_count"]]))
    else:
        print("No population data for {0}.".format(rsid))
    row[row_indices["minor_allele"]] += " (MAF)"
    csv_writer.writerow(row)

rsids_file.close()
output_file.close()
