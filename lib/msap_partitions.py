"""Read and write locus partitions used by the derived codon matrices."""

import re
from pathlib import Path

from lib.msap_io import atomic_output


_PARTITION = re.compile(r"^\s*(?:charset\s+)?([^=\s]+)\s*=\s*(\d+)\s*-\s*(\d+)\s*;\s*$", re.IGNORECASE)


def read_locus_partitions(path, alignment_length):
    """Read contiguous gene ranges from a get_supergenes partition file.

    Both ``*_part_iqtree.txt`` and ``*_partition_finder.cfg.txt`` emitted by
    get_supergenes are accepted.  Ranges must cover the source alignment once,
    in order, so derived coordinates cannot silently refer to another matrix.
    """
    path = Path(path)
    partitions = []
    with path.open(encoding='utf-8') as handle:
        for line in handle:
            match = _PARTITION.match(line)
            if match:
                name, start, end = match.groups()
                partitions.append((name, int(start), int(end)))
    if not partitions:
        raise ValueError(f"{path}: no gene partitions found")
    if len({name for name, _, _ in partitions}) != len(partitions):
        raise ValueError(f"{path}: duplicate partition names")
    expected = 1
    for name, start, end in partitions:
        if start != expected or end < start:
            raise ValueError(f"{path}: partitions must be ordered, contiguous ranges (invalid {name} = {start}-{end})")
        expected = end + 1
    if expected - 1 != alignment_length:
        raise ValueError(
            f"{path}: partition ranges end at {expected - 1}, but the input alignment has {alignment_length} sites"
        )
    return partitions


def codon_position_partitions(partitions):
    """Convert nucleotide locus ranges to coordinates in one codon-position matrix."""
    result = []
    expected = 1
    for name, start, end in partitions:
        if (start - 1) % 3 or end % 3:
            raise ValueError(f"Partition {name} = {start}-{end} does not begin and end on codon boundaries")
        length = (end - start + 1) // 3
        result.append((name, expected, expected + length - 1))
        expected += length
    return result


def iqtree_partition_path(alignment_path):
    """Use the same suffix convention as get_supergenes.py."""
    return str(Path(alignment_path).with_suffix('')) + '_part_iqtree.txt'


def write_iqtree_partitions(path, partitions, inputs=()):
    """Write IQ-TREE/NEXUS charset definitions for an already-derived matrix."""
    with atomic_output(path, inputs=inputs) as handle:
        print('#nexus\nbegin sets;', file=handle)
        for name, start, end in partitions:
            print(f'    charset {name} = {start}-{end};', file=handle)
        names = [name for name, _, _ in partitions]
        if names:
            print(f"    charpartition my_genes = :{', :'.join(names)};", file=handle)
        print('end;', file=handle)
