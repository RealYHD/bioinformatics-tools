import csv
import argparse

def main()

if __name__ == "__main__":
    argparser = argparse.ArgumentParser("csvfilter", description="Filters a CSV based on checking if the value of a column for a row exists in another file.")
    argparser.add_argument(
        "csv",
        help="The CSV to perform filtering on",
        type=str,
        metavar="C",
    )
    argparser.add_argument(
        "o",
        help="Output file path.",
        type=str,
        metavar="O"
    )
    argparser.add_argument(
        "-l",
        "--filter-list",
        type=str,
        required=False,
    )
    argparser.add_argument(
        "-i",
        "--include",
        type=str,
        required=False,
        nargs="0+"
    )