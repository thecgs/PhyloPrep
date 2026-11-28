#!/usr/bin/env python3
"""Convert SonicParanoid flat.ortholog_groups.tsv to the PhyloPrep standard."""
from __future__ import annotations
import argparse
import sys
from pathlib import Path
from lib.orthogroup_table import parse_matrix_table, write_standard_table


def main(argv=None):
    parser = argparse.ArgumentParser(description="Convert SonicParanoid groups to the PhyloPrep TSV standard.", add_help=False,
                                     epilog="Examples:\n  sonicparanoid_to_orthogroups.py -i flat.ortholog_groups.tsv -o sonic.tsv")
    required = parser.add_argument_group("required arguments"); optional = parser.add_argument_group("optional arguments")
    required.add_argument("-i", "--input", required=True, metavar="TSV", help="SonicParanoid flat.ortholog_groups.tsv.")
    required.add_argument("-o", "--output", required=True, metavar="TSV", help="Standard Orthogroup TSV.")
    optional.add_argument("-h", "--help", action="help", help="Show this help message and exit.")
    optional.add_argument("-v", "--version", action="version", version="v1.0.0")
    args = parser.parse_args(argv)
    try:
        taxa, groups = parse_matrix_table(Path(args.input), metadata_columns=1, header_comment=False, group_prefix="SPG")
        write_standard_table(Path(args.output), taxa, groups, inputs=[args.input])
    except (OSError, ValueError) as error:
        print(f"sonicparanoid_to_orthogroups: {error}", file=sys.stderr)
        return 2
    print(f"SonicParanoid groups converted: {len(groups)}")
    return 0

if __name__ == "__main__":
    raise SystemExit(main())
