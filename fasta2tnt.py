#!/usr/bin/env python
# coding: utf-8

"""Convert an aligned FASTA matrix to TNT/Hennig86 XREAD format."""

import argparse
import re
from pathlib import Path

from fasta2nex import prepare_records
from lib.msap_io import atomic_output, check_output_path


_SAFE_TAXON = re.compile(r"[A-Za-z_][A-Za-z0-9_.-]*\Z")


def write_tnt(matrix, handle, seqtype='DNA', gaps='missing'):
    """Write a sequential TNT XREAD matrix without loading sequences into memory."""
    if seqtype not in {'DNA', 'protein'}:
        raise ValueError("seqtype must be 'DNA' or 'protein'")
    if gaps not in {'missing', 'state'}:
        raise ValueError("gaps must be 'missing' or 'state'")
    identifiers = [identifier for identifier, _, _ in matrix.records]
    invalid = [identifier for identifier in identifiers if not _SAFE_TAXON.fullmatch(identifier)]
    if invalid:
        raise ValueError('TNT taxon IDs must start with a letter or underscore and contain only '
                         f'letters, digits, _, . or -: {invalid[0]!r}')
    datatype = 'dna' if seqtype == 'DNA' else 'prot'
    handle.write(f'nstates {datatype};\n')
    handle.write(f'nstates {"nogaps" if gaps == "missing" else "gaps"};\n')
    handle.write("xread\n'FASTA alignment'\n")
    handle.write(f'{matrix.length} {len(matrix.records)}\n')
    for index, identifier in enumerate(identifiers):
        handle.write(f'{identifier} ')
        for chunk in matrix.chunks(index):
            handle.write(chunk)
        handle.write('\n')
    handle.write(';\n')
    handle.write('proc/;\n')


def fasta2tnt(infile, outfile=None, seqtype='DNA', gaps='missing', changes_report=None):
    """Convert an aligned DNA or protein FASTA to TNT's native matrix format."""
    check_output_path(outfile, inputs=[infile])
    directory = Path(outfile).absolute().parent if outfile else None
    matrix, changes = prepare_records(infile, seqtype, directory)
    try:
        if changes:
            if changes_report is None:
                if outfile is None:
                    raise ValueError('Use --changes-report when normalizing input while writing TNT to stdout')
                changes_report = str(outfile) + '.sequence_changes.tsv'
            check_output_path(changes_report, inputs=[infile, outfile])
        with atomic_output(outfile, inputs=[infile]) as handle:
            write_tnt(matrix, handle, seqtype, gaps)
        if changes:
            changes.publish(changes_report)
    finally:
        matrix.close()
        changes.close()


def main(argv=None):
    parser = argparse.ArgumentParser(
        description='Convert an aligned FASTA matrix to TNT XREAD format.',
        formatter_class=argparse.RawDescriptionHelpFormatter,
        add_help=False,
        epilog="""Examples:
  fasta2tnt.py -i alignment.fasta -o alignment.tnt -st DNA

Note: TNT reads this as a sequential XREAD matrix. Gaps are missing data by default.""",
    )
    required = parser.add_argument_group('required arguments')
    optional = parser.add_argument_group('optional arguments')
    required.add_argument('-i', '--input', metavar='FASTA', required=True, help='Input aligned FASTA.')
    optional.add_argument('-o', '--output', metavar='TNT', default=None,
                        help='Output TNT file (default: stdout).')
    optional.add_argument('-st', '--seqtype', choices=['DNA', 'protein'], default='DNA',
                        help='TNT character type (default: %(default)s).')
    optional.add_argument('--gaps', choices=['missing', 'state'], default='missing',
                        help='Treat gaps as missing data or an additional state (default: %(default)s).')
    optional.add_argument('--changes-report', metavar='TSV',
                        help='Audit TSV; defaults to OUTPUT.sequence_changes.tsv when edits occur.')
    optional.add_argument('-h', '--help', action='help', help='Show this help message and exit.')
    optional.add_argument('-v', '--version', action='version', version='v1.0.0')
    args = parser.parse_args(argv)
    fasta2tnt(args.input, args.output, args.seqtype, args.gaps, args.changes_report)


if __name__ == '__main__':
    main()
