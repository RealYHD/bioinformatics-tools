import requests
import csv


VARIATION_URL = r"https://api.ncbi.nlm.nih.gov/variation/v0/refsnp/{rsID}"

rsids_file = open("rsids.txt")
output_file = open("positions.csv", "w", newline='')

csv_writer = csv.writer(output_file)

csv_header = [
    "rsID",
    "From",
    "Position",
    "To",
]
row_indices = {
    "rsid": 0,
    "from": 1,
    "pos": 2,
    "to": 3
}


csv_writer.writerow(csv_header)

for rsid in rsids_file:
    rsid = rsid.replace("\n", "")
    rsid = rsid.replace(" ", "")
    data = requests.get(VARIATION_URL.format(
        rsID=rsid.replace("rs", ""))).json()
    movements = data["primary_snapshot_data"]
# TODO: Not done.

rsids_file.close()
output_file.close()
