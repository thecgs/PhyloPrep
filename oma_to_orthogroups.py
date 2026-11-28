#!/usr/bin/env python3
"""Convert OMA Standalone OrthologousGroups.txt to the PhyloPrep TSV standard."""
from __future__ import annotations
import argparse
import sys
from pathlib import Path
from lib.orthogroup_table import parse_prefixed_tab_groups, write_standard_table


def main(argv=None):
    parser = argparse.ArgumentParser(description="Convert OMA OrthologousGroups.txt to the PhyloPrep TSV standard.", add_help=False,
                                     epilog="Examples:\n  oma_to_orthogroups.py -i OrthologousGroups.txt -o oma.tsv")
    required = parser.add_argument_group("required arguments"); optional = parser.add_argument_group("optional arguments")
    required.add_argument("-i", "--input", required=True, metavar="GROUPS", help="OMA Output/OrthologousGroups.txt.")
    required.add_argument("-o", "--output", required=True, metavar="TSV", help="Standard Orthogroup TSV.")
    optional.add_argument("--taxon-separator", default="|", help="Genome/gene separator in members (default: '|').")
    optional.add_argument("--strip-taxon-prefix", action="store_true", help="Write gene IDs without the leading genome prefix.")
    optional.add_argument("-h", "--help", action="help", help="Show this help message and exit.")
    optional.add_argument("-v", "--version", action="version", version="v1.0.0")
    args = parser.parse_args(argv)
    try:
        taxa, groups = parse_prefixed_tab_groups(Path(args.input), separator=args.taxon_separator, strip_prefix=args.strip_taxon_prefix)
        write_standard_table(Path(args.output), taxa, groups, inputs=[args.input])
    except (OSError, ValueError) as error:
        print(f"oma_to_orthogroups: {error}", file=sys.stderr)
        return 2
    print(f"OMA groups converted: {len(groups)}")
    return 0

if __name__ == "__main__":
    raise SystemExit(main())
