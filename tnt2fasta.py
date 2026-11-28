#!/usr/bin/env python
# coding: utf-8
"""Convert a sequential TNT XREAD DNA or protein matrix to FASTA."""

import argparse

from lib.msap_io import atomic_output, check_output_path


def read_tnt(infile):
    """Read the non-interleaved XREAD form written by fasta2tnt.py."""
    lines = open(infile, encoding='utf-8').read().splitlines()
    xread = next((index for index, line in enumerate(lines) if line.strip().lower() == 'xread'), None)
    if xread is None:
        raise ValueError('No XREAD matrix found in TNT input')
    index = xread + 1
    while index < len(lines) and not lines[index].strip():
        index += 1
    if index < len(lines) and lines[index].lstrip().startswith("'"):
        index += 1
    while index < len(lines) and not lines[index].strip():
        index += 1
    if index == len(lines):
        raise ValueError('TNT XREAD matrix has no dimensions line')
    fields = lines[index].split()
    if len(fields) != 2 or not all(field.isdigit() for field in fields):
        raise ValueError('TNT XREAD dimensions must be: nchar ntax')
    nchar, ntax = map(int, fields)
    records = []
    for line in lines[index + 1:]:
        text = line.strip()
        if not text:
            continue
        if text == ';':
            break
        fields = text.split()
        if len(fields) != 2:
            raise ValueError('TNT XREAD rows must contain a taxon ID and one complete sequence')
        name, sequence = fields
        if len(sequence) != nchar:
            raise ValueError(f'{name}: sequence length {len(sequence)} does not match nchar={nchar}')
        records.append((name, sequence))
    if len(records) != ntax:
        raise ValueError(f'TNT XREAD contains {len(records)} taxa, expected ntax={ntax}')
    if len({name for name, _ in records}) != len(records):
        raise ValueError('TNT XREAD contains duplicate taxon IDs')
    return records


def tnt2fasta(infile, outfile=None):
    check_output_path(outfile, [infile])
    records = read_tnt(infile)
    with atomic_output(outfile, inputs=[infile]) as handle:
        for name, sequence in records:
            handle.write(f'>{name}\n{sequence}\n')


def main(argv=None):
    parser = argparse.ArgumentParser(
        description='Convert a sequential TNT XREAD matrix to FASTA.', add_help=False,
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog='Examples:\n  tnt2fasta.py -i alignment.tnt -o alignment.fasta')
    required = parser.add_argument_group('required arguments')
    optional = parser.add_argument_group('optional arguments')
    required.add_argument('-i', '--input', metavar='TNT', required=True, help='Input sequential TNT XREAD matrix.')
    optional.add_argument('-o', '--output', metavar='FASTA', default=None, help='Output FASTA file (default: stdout).')
    optional.add_argument('-h', '--help', action='help', help='Show this help message and exit.')
    optional.add_argument('-v', '--version', action='version', version='v1.0.0')
    args = parser.parse_args(argv)
    tnt2fasta(args.input, args.output)


if __name__ == '__main__':
    main()
