import requests
import csv


VARIATION_URL = r"https://api.ncbi.nlm.nih.gov/variation/v0/refsnp/{rsID}"

rsids_file = open("rsids.txt")
output_file = open("severity.csv", "w", newline='')

csv_writer = csv.writer(output_file)

csv_header = [
    "rsID",
    "Severity",
]
row_indices = {
    "rsid": 0,
    "severity": 1,
}


csv_writer.writerow(csv_header)

for rsid in rsids_file:
    rsid = rsid.replace("\n", "")
    rsid = rsid.replace(" ", "")
    row = [rsid, ""]
    print("Getting consequence for {0}...".format(rsid))
    response = requests.get(VARIATION_URL.format(
        rsID=rsid.replace("rs", "")))
    if not response.ok:
        print("No NCBI dbSNP response for {0}. Skipping.".format(rsid))
        continue
    response_data = response.json()
    consequence_set = set()
    if ("primary_snapshot_data" in response_data):
        allele_annotations = response_data["primary_snapshot_data"]["allele_annotations"]
        for allele_annotation in allele_annotations:
            assembly_annotations = allele_annotation["assembly_annotation"]
            for assembly_annotation in assembly_annotations:
                genes = assembly_annotation["genes"]
                for gene in genes:
                    rnas = gene["rnas"]
                    for rna in rnas:
                        sequence_ontologies = rna["sequence_ontology"]
                        if "protein" in rna:
                            for protein_ontology in rna["protein"]["sequence_ontology"]:
                                consequence_set.add(protein_ontology["name"])
                        for seq_ontology in sequence_ontologies:
                            consequence_set.add(seq_ontology["name"])
        for consequence in consequence_set:
            row[row_indices["severity"]] += consequence
            row[row_indices["severity"]] += " & "
        row[row_indices["severity"]] = row[row_indices["severity"]][:-3]
    else:
        print("No primary snapshot data for {0}.".format(rsid))
        row[row_indices["severity"]] = "No data."
    csv_writer.writerow(row)

rsids_file.close()
output_file.close()
