#!/usr/bin/env python3

import argparse
import csv
import os
import re
from typing import Iterable


def find_all_candidates(input_dir: str, regex: str, recursive: bool):
    results = []
    for subitem in os.listdir(input_dir):
        subitem_path = os.path.join(input_dir, subitem)
        match = re.match(regex, subitem)
        if not match:
            continue
        if os.path.isdir(subitem_path) and recursive:
            results.extend(find_all_candidates(input_dir, regex, recursive))
        else:
            results.append((subitem_path, subitem, match))
    return results


def print_all_results(results: Iterable[tuple[str, str, re.Match]]):
    for result in results:
        print(result)


def rename(
    csv_path: str,
    candidates: Iterable[tuple[str, str, re.Match]],
    current: str,
    become: str,
):
    replacement_dict = {}
    with open(csv_path, "r") as csv_fd:
        reader = csv.reader(csv_fd)
        current_col_ind = None
        become_col_ind = None
        for row in reader:
            if current_col_ind is None and become_col_ind is None:
                current_col_ind = row.index(current)
                become_col_ind = row.index(become)
                continue
            if (
                row[current_col_ind] in replacement_dict
                and replacement_dict[row[current_col_ind]] != row[become_col_ind]
            ):
                raise Exception("Duplicate current key.")
            replacement_dict[row[current_col_ind]] = row[become_col_ind]
    for subitem_path, subitem, match in candidates:
        os.rename(
            subitem_path,
            os.path.join(
                os.path.dirname(subitem_path),
                re.sub(match.re, replacement_dict[match.group(1)], subitem),
            ),
        )


def main():
    argparser = argparse.ArgumentParser(
        "massrenamer", "Rename all files by using a CSV as a dictionary."
    )
    argparser.add_argument(
        "input_dir",
        help="The directory containing the items that is to be renamed.",
        metavar="I",
    )
    argparser.add_argument(
        "regex",
        help="The regex to apply to each file name. The first capture group is used to "
        "perform the replacement.",
        metavar="R",
    )
    argparser.add_argument(
        "csv",
        help="The CSV to use as the dictionary for the substitutions in file name.",
        metavar="C",
    )
    argparser.add_argument(
        "current",
        help="The column header to look for the text matched by the regex.",
        metavar="F",
    )
    argparser.add_argument(
        "become", help="The column header to replace the regex match.", metavar="T"
    )
    argparser.add_argument(
        "-r",
        "--recursive",
        help="Perform renaming action recursively",
        action="store_true",
    )

    args = argparser.parse_args()
    candidates = find_all_candidates(args.input_dir, args.regex, args.recursive)
    rename(args.csv, candidates, args.current, args.become)


if __name__ == "__main__":
    main()
