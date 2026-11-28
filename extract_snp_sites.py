#!/usr/bin/env python
# coding: utf-8
"""Select SNP, constant, or parsimony-informative sites from a DNA alignment."""

import argparse
import tempfile
from pathlib import Path

from lib.msap_io import atomic_output, check_output_path
from lib.msap_matrix import AlignmentSpool, CHUNK_SIZE
from lib.msap_partitions import iqtree_partition_path, read_locus_partitions, write_iqtree_partitions


BASES = "ACGT"
BASE_INDEX = {base: index for index, base in enumerate(BASES)}
def _site_kind(characters):
    """Return observed-state mask and capped per-state counts for one block."""
    size = len(characters[0])
    masks = bytearray(size)
    counts = bytearray(size * 4)  # Counts above two cannot change PIS status.
    for sequence in characters:
        for position, character in enumerate(sequence):
            index = BASE_INDEX.get(character)
            if index is None:
                continue
            masks[position] |= 1 << index
            offset = position * 4 + index
            if counts[offset] < 2:
                counts[offset] += 1
    return masks, counts


def _keep_site(mode, mask, counts, offset):
    states = mask.bit_count()
    if mode == "snp":
        return states >= 2
    return sum(count >= 2 for count in counts[offset:offset + 4]) >= 2


def extract_sites(infile, outfile, mode="snp", partition=None):
    """Write selected columns and return A,C,G,T counts of removed constant sites."""
    if mode not in {"snp", "pis"}:
        raise ValueError(f"Unknown selection mode: {mode}")
    check_output_path(outfile, [infile])
    partition_outfile = iqtree_partition_path(outfile) if partition else None
    if partition_outfile:
        check_output_path(partition_outfile, [infile, partition])

    directory = Path(outfile).absolute().parent
    with AlignmentSpool(infile, directory=directory,
                        transform=lambda _, chunk, __: chunk.upper().replace("U", "T")) as matrix, \
            tempfile.TemporaryFile(mode="w+b", dir=directory) as mask_file:
        constants = [0, 0, 0, 0]
        source_partitions = read_locus_partitions(partition, matrix.length) if partition else None
        positions = [record[1] for record in matrix.records]
        for start in range(0, matrix.length, CHUNK_SIZE):
            size = min(CHUNK_SIZE, matrix.length - start)
            block = []
            for index in range(len(matrix.records)):
                matrix.file.seek(positions[index])
                sequence = matrix.file.read(size)
                positions[index] = matrix.file.tell()
                block.append(sequence)
            states, counts = _site_kind(block)
            if mode == "snp":
                for state_mask in states:
                    if state_mask.bit_count() == 1:
                        constants[state_mask.bit_length() - 1] += 1
            keep = bytearray(size)
            for position, state_mask in enumerate(states):
                keep[position] = _keep_site(mode, state_mask, counts, position * 4)
            mask_file.write(keep)

        derived_partitions = None
        if source_partitions:
            retained_lengths = []
            mask_file.seek(0)
            for _, start, end in source_partitions:
                remaining = end - start + 1
                retained = 0
                while remaining:
                    chunk = mask_file.read(min(remaining, CHUNK_SIZE))
                    if len(chunk) != min(remaining, CHUNK_SIZE):
                        raise OSError("Incomplete site-selection mask")
                    retained += sum(chunk)
                    remaining -= len(chunk)
                retained_lengths.append(retained)
            derived_partitions = []
            start = 1
            for (name, _, _), length in zip(source_partitions, retained_lengths):
                if length:
                    derived_partitions.append((name, start, start + length - 1))
                    start += length

        with atomic_output(outfile, inputs=[infile]) as handle:
            for index, (identifier, _, _) in enumerate(matrix.records):
                handle.write(f">{identifier}\n")
                mask_file.seek(0)
                for chunk in matrix.chunks(index):
                    keep = mask_file.read(len(chunk))
                    handle.write("".join(base for base, selected in zip(chunk, keep) if selected))
                handle.write("\n")
        if partition_outfile:
            write_iqtree_partitions(partition_outfile, derived_partitions, inputs=[infile, partition])
    return tuple(constants) if mode == "snp" else None


def main(argv=None):
    parser = argparse.ArgumentParser(
        description="Select SNP or parsimony-informative sites from a DNA FASTA alignment.",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        add_help=False,
        epilog="""Examples:
  extract_snp_sites.py -i alignment.fasta -o snps.fasta -m snp

Notes: SNP and PIS ignore gaps, N, ? and IUPAC ambiguity. SNP mode prints only
the A,C,G,T counts of removed constant sites for IQ-TREE -fconst.""",
    )
    required = parser.add_argument_group("required arguments")
    optional = parser.add_argument_group("optional arguments")
    required.add_argument("-i", "--input", metavar="FASTA", required=True,
                        help="Input DNA alignment in FASTA format.")
    required.add_argument("-o", "--output", metavar="FASTA", required=True,
                        help="Filtered alignment in FASTA format.")
    optional.add_argument("-m", "--mode", choices=("snp", "pis"), default="snp",
                        help="snp removes constant sites; pis keeps PIS (default: %(default)s).")
    optional.add_argument("-p", "--partition", metavar="GET_SUPERGENES_PARTITION",
                        help="Partition file from get_supergenes.py; writes matching IQ-TREE partitions for retained sites.")
    optional.add_argument("-h", "--help", action="help", help="Show this help message and exit.")
    optional.add_argument("-v", "--version", action="version", version="v1.0.0")
    args = parser.parse_args(argv)
    result = extract_sites(args.input, args.output, args.mode, args.partition)
    if result is not None:
        print(",".join(map(str, result)))


if __name__ == "__main__":
    main()
