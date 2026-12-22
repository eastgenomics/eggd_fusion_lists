"""
Check the Solid and Haemonc whitelist files are well formed.

For each file it checks:
    - the header is exactly as expected
    - every row has the right number of tab-separated columns
    - no cell is empty or contains a space
    - no row appears more than once

Example:
    python3 scripts/validate_lists.py \\
        --solid lists/solid_whitelist_v1.0.0.tsv \\
        --haemonc lists/haemonc_whitelist_v1.0.0.tsv

Prints every problem found. Exits with status 1 if there are any, 0 if not.
"""

import argparse
import sys

EXPECTED_HEADER = {
    "solid": ["partner_gene_5prime", "driver_gene_3prime"],
    "haemonc": ["Gene"],
}


def check_file(path, expected_header):
    """Return a list of problems found in one file."""
    with open(path, encoding="utf-8") as f:
        lines = [line.rstrip("\n") for line in f]

    if not lines:
        return [f"{path}: file is empty"]

    problems = []
    header = lines[0].split("\t")
    if header != expected_header:
        problems.append(f"{path}: expected header {expected_header}, found {header}")

    seen = {}  # row -> list of line numbers it appears on
    for line_no, line in enumerate(lines[1:], start=2):
        cells = line.split("\t")
        if len(cells) != len(expected_header):
            problems.append(f"{path} line {line_no}: expected {len(expected_header)} column(s), "
                            f"found {len(cells)}")
        for cell in cells:
            if cell.strip() == "":
                problems.append(f"{path} line {line_no}: empty cell")
            elif " " in cell:
                problems.append(f"{path} line {line_no}: space in {cell!r}")
        seen.setdefault(line, []).append(line_no)

    # Duplicates: one problem per repeated row, listing every line it is on
    for line, line_nos in seen.items():
        if len(line_nos) > 1:
            row = line.replace("\t", " / ")
            problems.append(f"{path}: duplicate row '{row}' on lines "
                            f"{', '.join(map(str, line_nos))}")
    return problems


def main():
    parser = argparse.ArgumentParser(description="Check the whitelist files are well formed.")
    parser.add_argument("--solid", default="lists/solid_whitelist_v1.0.0.tsv",
                        help="Solid whitelist (TSV)")
    parser.add_argument("--haemonc", default="lists/haemonc_whitelist_v1.0.0.tsv",
                        help="Haemonc whitelist (TSV)")
    args = parser.parse_args()

    all_problems = []
    for path, team in [(args.solid, "solid"), (args.haemonc, "haemonc")]:
        problems = check_file(path, EXPECTED_HEADER[team])
        print(f"{path}: {'OK' if not problems else f'{len(problems)} problem(s)'}")
        for p in problems:
            print(f"    {p}")
        all_problems += problems

    sys.exit(1 if all_problems else 0)


if __name__ == "__main__":
    main()
