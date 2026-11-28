#!/usr/bin/env python
# coding: utf-8
"""Convert PhyloPrep's simplified two-sequence AXT format to FASTA."""

import argparse

from lib.msap_io import atomic_output, check_output_path


def read_axt(infile):
    """Read the >reference|target plus two sequence lines written by fasta2axt.py."""
    with open(infile, encoding='utf-8') as handle:
        lines = [line.strip() for line in handle if line.strip()]
    if len(lines) != 3 or not lines[0].startswith('>'):
        raise ValueError('AXT input must contain one >reference|target header and two sequence lines')
    names = lines[0][1:].split('|')
    if len(names) != 2 or not all(names):
        raise ValueError('AXT header must be >reference|target')
    if len(lines[1]) != len(lines[2]):
        raise ValueError('AXT sequence lengths differ')
    return names, lines[1:]


def axt2fasta(infile, outfile=None):
    check_output_path(outfile, [infile])
    names, sequences = read_axt(infile)
    with atomic_output(outfile, inputs=[infile]) as handle:
        for name, sequence in zip(names, sequences):
            handle.write(f'>{name}\n{sequence}\n')


def main(argv=None):
    parser = argparse.ArgumentParser(
        description='Convert a simplified two-sequence AXT alignment to FASTA.', add_help=False,
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog='Examples:\n  axt2fasta.py -i pairwise.axt -o pairwise.fasta')
    required = parser.add_argument_group('required arguments')
    optional = parser.add_argument_group('optional arguments')
    required.add_argument('-i', '--input', metavar='AXT', required=True, help='Input AXT from fasta2axt.py.')
    optional.add_argument('-o', '--output', metavar='FASTA', default=None, help='Output FASTA file (default: stdout).')
    optional.add_argument('-h', '--help', action='help', help='Show this help message and exit.')
    optional.add_argument('-v', '--version', action='version', version='v1.0.0')
    args = parser.parse_args(argv)
    axt2fasta(args.input, args.output)


if __name__ == '__main__':
    main()
