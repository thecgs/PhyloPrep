#!/usr/bin/env python
# coding: utf-8
"""Convert an interleaved or sequential NEXUS alignment to FASTA."""

import argparse

from Bio import AlignIO, SeqIO

from lib.msap_io import atomic_output, check_output_path


def nex2fasta(infile, outfile=None):
    """Read one NEXUS alignment; Biopython detects matrix layout automatically."""
    check_output_path(outfile, [infile])
    alignment = AlignIO.read(infile, 'nexus')
    if not len(alignment):
        raise ValueError('No sequences found in input NEXUS alignment')
    with atomic_output(outfile, inputs=[infile]) as handle:
        SeqIO.write(alignment, handle, 'fasta')


def main(argv=None):
    parser = argparse.ArgumentParser(
        description='Convert an interleaved or sequential NEXUS alignment to FASTA.', add_help=False,
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog='Examples:\n  nex2fasta.py -i alignment.nex -o alignment.fasta')
    required = parser.add_argument_group('required arguments')
    optional = parser.add_argument_group('optional arguments')
    required.add_argument('-i', '--input', metavar='NEXUS', required=True, help='Input NEXUS alignment.')
    optional.add_argument('-o', '--output', metavar='FASTA', default=None, help='Output FASTA file (default: stdout).')
    optional.add_argument('-h', '--help', action='help', help='Show this help message and exit.')
    optional.add_argument('-v', '--version', action='version', version='v1.0.0')
    args = parser.parse_args(argv)
    nex2fasta(args.input, args.output)


if __name__ == '__main__':
    main()
