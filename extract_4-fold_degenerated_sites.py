#!/usr/bin/env python
# coding: utf-8

import argparse
import tempfile
from pathlib import Path
from lib.msap_matrix import AlignmentSpool, CHUNK_SIZE
from Bio.Data import CodonTable
from collections import defaultdict
from lib.msap_io import atomic_output, check_output_path
from lib.msap_partitions import (codon_position_partitions, iqtree_partition_path, read_locus_partitions,
                             write_iqtree_partitions)

def get_four_fold_codons(genetic_code=1):
    """
    Return a set containing all four-fold degenerate codons.
    """
    codon_table = CodonTable.unambiguous_dna_by_id[genetic_code]

    # amino acid -> {first_two_bases: count}
    aa_prefix_count = defaultdict(lambda: defaultdict(int))

    for codon, aa in codon_table.forward_table.items():
        aa_prefix_count[aa][codon[:2]] += 1

    four_fold_codons = set()

    for codon, aa in codon_table.forward_table.items():
        if aa_prefix_count[aa][codon[:2]] == 4:
            four_fold_codons.add(codon)

    return four_fold_codons
    
def extract_four_fold_site(infile, outfile, genetic_code=1, fourfold_missing_policy='ignore-missing', partition=None):
    """Intersect qualifying codons in bounded blocks, then stream third bases."""
    if fourfold_missing_policy not in {'ignore-missing', 'require-all'}:
        raise ValueError('Invalid fourfold missing-codon policy')
    check_output_path(outfile, [infile])
    partition_outfile = iqtree_partition_path(outfile) if partition else None
    if partition_outfile:
        check_output_path(partition_outfile, [infile, partition])
    directory = Path(outfile).absolute().parent
    four_fold_codons = get_four_fold_codons(genetic_code)
    prefix_codes = {prefix: index + 1 for index, prefix in enumerate(sorted({codon[:2] for codon in four_fold_codons}))}
    with AlignmentSpool(infile, codon=True, directory=directory,
                        transform=lambda _, chunk, offset: chunk.upper().replace('U', 'T')) as matrix, \
            tempfile.TemporaryFile(mode='w+b', dir=directory) as mask:
        positions = [record[1] for record in matrix.records]
        source_partitions = read_locus_partitions(partition, matrix.length) if partition else None
        if source_partitions:
            # Four-fold candidates are whole codons, so each locus must be too.
            codon_position_partitions(source_partitions)
        for start in range(0, matrix.length, CHUNK_SIZE):
            size = min(CHUNK_SIZE, matrix.length - start)
            references = bytearray(size // 3)
            observed = bytearray(size // 3)
            keep = bytearray([1]) * (size // 3)
            for index in range(len(matrix.records)):
                matrix.file.seek(positions[index])
                chunk = matrix.file.read(size)
                positions[index] = matrix.file.tell()
                for site, pos in enumerate(range(0, size, 3)):
                    if not keep[site]:
                        continue
                    codon = chunk[pos:pos + 3]
                    if codon == '???' and fourfold_missing_policy == 'ignore-missing':
                        continue
                    if codon not in four_fold_codons:
                        keep[site] = 0
                        continue
                    prefix = prefix_codes[codon[:2]]
                    if not references[site]:
                        references[site] = prefix
                    elif prefix != references[site]:
                        keep[site] = 0
                        continue
                    if observed[site] < 2:
                        observed[site] += 1
            if fourfold_missing_policy == 'ignore-missing':
                for site, count in enumerate(observed):
                    if count < 2:
                        keep[site] = 0
            mask.write(keep)
        derived_partitions = None
        if source_partitions:
            retained = [0] * len(source_partitions)
            partition_index = 0
            partition_end = source_partitions[0][2] // 3
            codon_index = 0
            mask.seek(0)
            while True:
                keep = mask.read(CHUNK_SIZE // 3)
                if not keep:
                    break
                for retain in keep:
                    codon_index += 1
                    while codon_index > partition_end:
                        partition_index += 1
                        partition_end = source_partitions[partition_index][2] // 3
                    if retain:
                        retained[partition_index] += 1
            derived_partitions = []
            start = 1
            for (name, _, _), length in zip(source_partitions, retained):
                if length:
                    derived_partitions.append((name, start, start + length - 1))
                    start += length
        with atomic_output(outfile, inputs=[infile]) as out:
            for index, (identifier, _, _) in enumerate(matrix.records):
                out.write(f'>{identifier}\n')
                mask.seek(0)
                for chunk in matrix.chunks(index):
                    keep = mask.read(len(chunk) // 3)
                    out.write(''.join(chunk[site * 3 + 2] for site, retain in enumerate(keep) if retain))
                out.write('\n')
        if partition_outfile:
            write_iqtree_partitions(partition_outfile, derived_partitions, inputs=[infile, partition])
    return None

if __name__ == '__main__':
    parser = argparse.ArgumentParser(
        description="Extract third positions from four-fold degenerate codon sites in a codon FASTA alignment.",
        add_help=False,
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""Examples:
  extract_4-fold_degenerated_sites.py -i supermatrix.fasta -o fourfold.fasta -p supermatrix_part_iqtree.txt -g 1

The genetic-code table uses NCBI IDs (default: 1).""",
    )
    required = parser.add_argument_group('required arguments')
    optional = parser.add_argument_group('optional arguments')
    required.add_argument('-i', '--input', metavar='CODON_FASTA', help='Input codon alignment in FASTA format.', required=True)
    required.add_argument('-o', '--output', metavar='FASTA', help='Output four-fold-site alignment in FASTA format.', required=True)
    optional.add_argument('-g', '--genetic_code', '--genetic-code', metavar='TABLE', default=1, type=int,
                          help='NCBI genetic-code table (default: 1).')
    optional.add_argument('--fourfold-missing-policy', choices=['ignore-missing', 'require-all'], default='ignore-missing',
                          help='ignore-missing ignores only complete ??? codons and requires at least two observed taxa; require-all requires every taxon to qualify. NNN, gaps and partial missing codons exclude a site in both modes (default: %(default)s).')
    optional.add_argument('-p', '--partition', metavar='GET_SUPERGENES_PARTITION',
                          help='Partition file produced by get_supergenes.py; writes an IQ-TREE partition for retained four-fold sites.')
    optional.add_argument('-h', '--help', action='help', help="Show program's help message and exit.")
    optional.add_argument('-v', '--version', action='version', version='v1.1.0', help="Show program's version number and exit.")
    args = parser.parse_args()
    extract_four_fold_site(infile=args.input, outfile=args.output, genetic_code=args.genetic_code,
                          fourfold_missing_policy=args.fourfold_missing_policy, partition=args.partition)
