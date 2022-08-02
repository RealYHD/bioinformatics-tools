import csv
from distutils.log import error
import numpy as np
from scipy.stats import fisher_exact

output_file = open("fishers_pval.csv", "w", newline='')
csv_writer = csv.writer(output_file)
row_header = ["rsid", "p-val"]
csv_writer.writerow(row_header)

cohort_alleles_csv = open("tlr8_cohort_alleles.csv", newline='')
cohort_csv_reader = csv.reader(cohort_alleles_csv)

gbr_alleles_csv = open("gbr_alleles.csv", newline='')
gbr_csv_reader = csv.reader(gbr_alleles_csv)

gbr_alleles = {}
gbr_indices = None

print("Beginning discovery...")
for row in gbr_csv_reader:
    if gbr_indices is None:
        print("setting up indices for control data...")
        gbr_indices = {}
        for i in range(len(row)):
            gbr_indices[row[i].lower()] = i
    else:
        gbr_alleles[row[gbr_indices["rsid"]].strip()] = {
            "a": int(row[gbr_indices["a"]]),
            "t": int(row[gbr_indices["t"]]),
            "c": int(row[gbr_indices["c"]]),
            "g": int(row[gbr_indices["g"]]),
        }
gbr_alleles_csv.close()

print("Beginning significance testing...")
cohort_indices = None
for row in cohort_csv_reader:
    if cohort_indices is None:
        print("setting up indices for cohort data...")
        cohort_indices = {}
        for i in range(len(row)):
            cohort_indices[row[i].lower()] = i
    else:
        rsid = row[cohort_indices["rsid"]].strip()
        print("Calculating P-value of {0}".format(rsid))
        csv_row = [rsid, 0]
        if (not rsid in gbr_alleles):
            print("Could not find GBR data for {0}.".format(rsid))
            csv_row[1] = "Could not find associated GBR data."
        elif rsid.lower() == "undefined":
            print("Skipped undefined rsid.")
            csv_row[1] = "Skipped."
        else:
            possible_alleles = ["a", "t", "c", "g"]
            cont_table = np.array([[0, 0, 0, 0], [0, 0, 0, 0]])
            allele_ind = 0
            for allele in possible_alleles:
                cohort = int(row[cohort_indices[allele]])
                gbr = int(gbr_alleles[rsid][allele])
                cont_table[0, allele_ind] = cohort
                cont_table[1, allele_ind] = gbr
                allele_ind += 1
            cont_table = np.delete(cont_table, np.argwhere(
                np.all(cont_table[..., :] == 0, axis=0)), axis=1)
            nrows, ncols = cont_table.shape
            if (ncols == 2):
                if (nrows != 2):
                    error("Rows not equal to 2 (is {0}).".format(ncols))
                    print(cont_table)
                    exit(1)
                oddsr, p = fisher_exact(cont_table)
                csv_row[1] = p
            else:
                print("{0} does not have a 2x2 contingency table.".format(rsid))
                csv_row[1] = "Not a 2x2 table."
        csv_writer.writerow(csv_row)
output_file.close()
cohort_alleles_csv.close()
