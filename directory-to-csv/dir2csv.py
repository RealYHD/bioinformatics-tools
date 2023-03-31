#!/usr/bin/env python3

import csv
import os
import argparse
import re


def scan(path: str, recursive: bool, regex: str):
    results = []
    for item in os.listdir(path):
        item_path = os.path.join(path, item)
        if os.path.isdir(item_path):
            results.extend(scan(item_path, recursive, regex))
        else:
            match = re.match(regex, item_path)
            if not match:
                continue
            entry = match.group(1)
            if match.group(1):
                results.append(entry)
    return results


def generate_csv(output_path: str, entries: list[str]):
    with open(output_path, "w") as out_fd:
        writer = csv.writer(out_fd)
        for entry in entries:
            writer.writerow([entry])


def main():
    parser = argparse.ArgumentParser(
        "dir2csv",
        description="All items in a directory into a CSV (optionally filtered by REGEX)",
    )
    parser.add_argument(
        "directory",
        help="The directory to convert to a CSV.",
        type=str,
        metavar="D",
    )
    parser.add_argument("output", help="The output file.", type=str, metavar="O")
    parser.add_argument(
        "-r", "--recursive", help="List items recursively.", action="store_true"
    )
    parser.add_argument(
        "-e",
        "--regex",
        help="Only add items that match the regex to the CSV. The first user-defined capture group is used as the entry in the resulting CSV.",
        type=str,
        default=r"^.+\/([\w,\s -.]+)\/?$",
    )

    args = parser.parse_args()
    entries = scan(args.directory, args.recursive, args.regex)
    generate_csv(args.output, entries)


if __name__ == "__main__":
    main()
