from distutils.log import error
import requests
import csv

VARIATION_URL = r"https://rest.ensembl.org/variation/human/{rsID}?population_genotypes=1;content-type=application/json"

rsids_file = open("rsids.txt")
output_file = open("gt_counts.csv", "w", newline='')
csv_writer = csv.writer(output_file)

csv_header = [
    "rsID",
    "A|A",
    "A|T",
    "A|C",
    "A|G",
    "T|T",
    "T|C",
    "T|G",
    "C|C",
    "C|G",
    "G|G"
]
csv_writer.writerow(csv_header)
genotype_indices = {
    "A|A": 0,
    "A|T": 1,
    "T|A": 1,
    "A|C": 2,
    "C|A": 2,
    "A|G": 3,
    "G|A": 3,
    "T|T": 4,
    "T|C": 5,
    "C|T": 5,
    "T|G": 6,
    "G|T": 6,
    "C|C": 7,
    "C|G": 8,
    "G|C": 8,
    "G|G": 9
}
for rsid in rsids_file:
    rsid = rsid.replace("\n", "")
    rsid = rsid.replace(" ", "")
    print("Getting population genotypes for {0}...".format(rsid))
    response = requests.get(VARIATION_URL.format(rsID=rsid))
    gt_counts = [0, 0, 0, 0, 0, 0, 0, 0, 0, 0]
    resp_json = response.json()
    if ("population_genotypes" in resp_json):
        gbr_found = False
        for genotype_data in resp_json["population_genotypes"]:
            if genotype_data["population"] == "1000GENOMES:phase_3:GBR":
                gbr_found = True
                gt = genotype_data["genotype"]
                if (len(gt) > 1):
                    gt_count = genotype_data["count"]
                    if not gt_counts[genotype_indices[gt]] == 0:
                        error("Duplicate genotype counts detected.")
                        exit(1)
                    gt_counts[genotype_indices[genotype_data["genotype"]]] = gt_count
                    print("Genotype {0} found with count {1}.".format(
                        gt, gt_count))
                else:
                    print(
                        "Skipping non-diploid data on {0} on genotype of {1}".format(rsid, gt))

        if not gbr_found:
            print("Could not find GBR population data for {0}.".format(rsid))
    else:
        for gt_ind in range(len(gt_counts)):
            gt_counts[gt_ind] = "N/A"
        print(
            "Unable to find \"population_genotypes\" for \"{0}\".".format(rsid))
    row = [rsid]
    row.extend(gt_counts)
    csv_writer.writerow(row)

rsids_file.close()
output_file.close()
