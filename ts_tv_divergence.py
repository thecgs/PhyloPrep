#!/usr/bin/env python
# coding: utf-8
"""Calculate pairwise transition/transversion rates and plot them against divergence."""

import argparse
import csv
import math
import os
import tempfile
from itertools import combinations
from pathlib import Path

from lib.msap_io import atomic_output, check_output_path
from lib.msap_matrix import AlignmentSpool, CHUNK_SIZE


BASES = set('ACGT')
TRANSITIONS = {('A', 'G'), ('G', 'A'), ('C', 'T'), ('T', 'C')}
CODON_DATASETS = {'NT1': (0,), 'NT2': (1,), 'NT3': (2,), 'NT12': (0, 1)}
DATASET_LABELS = {'NT': 'Nucleotide sites', 'NT1': '1st codon', 'NT2': '2nd codon',
                  'NT3': '3rd codon', 'NT12': '1st + 2nd codon'}


def k80_distance(transition_rate, transversion_rate):
    """Return K80 distance, or None when multiple hits make it undefined."""
    first = 1 - 2 * transition_rate - transversion_rate
    second = 1 - 2 * transversion_rate
    if first <= 0 or second <= 0:
        return None
    return -0.5 * math.log(first) - 0.25 * math.log(second)


def output_paths(prefix):
    prefix = Path(prefix)
    return {
        'pairs': Path(f'{prefix}.pairs.tsv'),
        'summary': Path(f'{prefix}.summary.tsv'),
        'xia_iss': Path(f'{prefix}.xia_iss.tsv'),
        'svg': Path(f'{prefix}.transition_transversion.svg'),
        'png': Path(f'{prefix}.transition_transversion.png'),
    }


def _pair_result(matrix, left, right, offsets, distance_model):
    """Stream one pair through a matrix and calculate rates for selected offsets."""
    _, left_pos, _ = matrix.records[left]
    _, right_pos, _ = matrix.records[right]
    valid = transitions = transversions = 0
    for start in range(0, matrix.length, CHUNK_SIZE):
        size = min(CHUNK_SIZE, matrix.length - start)
        matrix.file.seek(left_pos + start)
        left_chunk = matrix.file.read(size)
        matrix.file.seek(right_pos + start)
        right_chunk = matrix.file.read(size)
        for position, (base_left, base_right) in enumerate(zip(left_chunk, right_chunk)):
            if offsets is not None and position % 3 not in offsets:
                continue
            if base_left not in BASES or base_right not in BASES:
                continue
            valid += 1
            if base_left == base_right:
                continue
            if (base_left, base_right) in TRANSITIONS:
                transitions += 1
            else:
                transversions += 1
    if not valid:
        return valid, transitions, transversions, None, None, None, 'no_comparable_sites'
    transition_rate = transitions / valid
    transversion_rate = transversions / valid
    if distance_model == 'p':
        distance, status = transition_rate + transversion_rate, 'ok'
    else:
        distance = k80_distance(transition_rate, transversion_rate)
        status = 'ok' if distance is not None else 'k80_undefined'
    return valid, transitions, transversions, transition_rate, transversion_rate, distance, status


def _binomial_entropy_component(sample_size, probability):
    """Expected -p*log2(p) contribution of one state at full saturation."""
    if probability <= 0 or probability >= 1:
        return 0.0
    result = 0.0
    for count in range(1, sample_size + 1):
        log_probability = (math.lgamma(sample_size + 1) - math.lgamma(count + 1)
                           - math.lgamma(sample_size - count + 1)
                           + count * math.log(probability)
                           + (sample_size - count) * math.log1p(-probability))
        result += math.exp(log_probability) * (-(count / sample_size) * math.log2(count / sample_size))
    return result


def xia_iss(matrix, offsets):
    """Calculate Xia's observed entropy-based Iss from complete A/C/G/T sites.

    Xia's topology-specific critical values (Iss.c) are derived from tree
    simulations and are intentionally not approximated by this script.
    """
    taxa = len(matrix.records)
    complete_sites, entropy_sum = 0, 0.0
    global_counts = [0, 0, 0, 0]
    base_index = {'A': 0, 'C': 1, 'G': 2, 'T': 3}
    for start in range(0, matrix.length, CHUNK_SIZE):
        size = min(CHUNK_SIZE, matrix.length - start)
        block = []
        for _, position, _ in matrix.records:
            matrix.file.seek(position + start)
            block.append(matrix.file.read(size))
        for position in range(size):
            if offsets is not None and position % 3 not in offsets:
                continue
            counts = [0, 0, 0, 0]
            for sequence in block:
                base = sequence[position]
                if base not in base_index:
                    counts = None
                    break
                counts[base_index[base]] += 1
            if counts is None:
                continue
            complete_sites += 1
            for index, count in enumerate(counts):
                global_counts[index] += count
                if count:
                    fraction = count / taxa
                    entropy_sum -= fraction * math.log2(fraction)
    if not complete_sites:
        return {'taxa': taxa, 'complete_sites': 0, 'mean_entropy': None, 'hfss': None,
                'iss': None, 'status': 'no_complete_acgt_sites'}
    frequencies = [count / sum(global_counts) for count in global_counts]
    hfss = sum(_binomial_entropy_component(taxa, frequency) for frequency in frequencies)
    return {'taxa': taxa, 'complete_sites': complete_sites,
            'mean_entropy': entropy_sum / complete_sites, 'hfss': hfss,
            'iss': (entropy_sum / complete_sites) / hfss if hfss else None,
            'status': 'ok' if hfss else 'zero_global_entropy'}


def calculate(infile, prefix, seqtype='nucl', distance_model='k80'):
    """Calculate every taxon pair and write TSV outputs; return plot-ready paths."""
    if seqtype not in {'nucl', 'codon'}:
        raise ValueError("seqtype must be 'nucl' or 'codon'")
    paths = output_paths(prefix)
    for destination in paths.values():
        check_output_path(destination, [infile])
    datasets = {'NT': None} if seqtype == 'nucl' else CODON_DATASETS
    with AlignmentSpool(infile, codon=seqtype == 'codon', directory=paths['pairs'].absolute().parent,
                        transform=lambda _, chunk, __: chunk.upper().replace('U', 'T')) as matrix:
        if len(matrix.records) < 2:
            raise ValueError('At least two taxa are required')
        rows = []
        xia_rows = []
        for dataset, offsets in datasets.items():
            xia_rows.append({'dataset': DATASET_LABELS[dataset], **xia_iss(matrix, offsets)})
            for left, right in combinations(range(len(matrix.records)), 2):
                values = _pair_result(matrix, left, right, offsets, distance_model)
                rows.append({
                    'dataset': DATASET_LABELS[dataset],
                    'taxon_1': matrix.records[left][0],
                    'taxon_2': matrix.records[right][0],
                    'comparable_sites': values[0],
                    'transitions': values[1],
                    'transversions': values[2],
                    'transition_rate': values[3],
                    'transversion_rate': values[4],
                    'divergence': values[5],
                    'distance_model': distance_model,
                    'status': values[6],
                })
    fields = ['dataset', 'taxon_1', 'taxon_2', 'comparable_sites', 'transitions', 'transversions',
              'transition_rate', 'transversion_rate', 'divergence', 'distance_model', 'status']
    with atomic_output(paths['pairs'], inputs=[infile]) as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter='\t', lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)
    with atomic_output(paths['summary'], inputs=[infile]) as handle:
        fields = ['dataset', 'pair_count', 'pairs_with_comparable_sites', 'pairs_with_defined_distance',
                  'mean_transition_rate', 'mean_transversion_rate', 'mean_divergence']
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter='\t', lineterminator='\n')
        writer.writeheader()
        for dataset in datasets:
            subset = [row for row in rows if row['dataset'] == DATASET_LABELS[dataset]]
            comparable = [row for row in subset if row['comparable_sites']]
            defined = [row for row in comparable if row['divergence'] is not None]
            average = lambda key: (sum(row[key] for row in defined) / len(defined)) if defined else None
            writer.writerow({
                'dataset': DATASET_LABELS[dataset],
                'pair_count': len(subset),
                'pairs_with_comparable_sites': len(comparable),
                'pairs_with_defined_distance': len(defined),
                'mean_transition_rate': average('transition_rate'),
                'mean_transversion_rate': average('transversion_rate'),
                'mean_divergence': average('divergence'),
            })
    with atomic_output(paths['xia_iss'], inputs=[infile]) as handle:
        handle.write('# Xia entropy-based substitution-saturation summary (entropy is measured in bits, log2).\n')
        handle.write('# mean_entropy: observed mean Shannon entropy across complete alignment sites.\n')
        handle.write('# hfss: expected mean entropy for fully saturated sites, given the observed overall base frequencies and number of taxa.\n')
        handle.write('# iss: mean_entropy / hfss; lower values indicate less substitution saturation.\n')
        handle.write('# Only sites with an unambiguous A, C, G, or T in every taxon are included.\n')
        handle.write('# Iss.c critical values and P values require topology-specific simulations and are not reported here.\n')
        fields = ['dataset', 'taxa', 'complete_sites', 'mean_entropy', 'hfss', 'iss', 'status']
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter='\t', lineterminator='\n')
        writer.writeheader()
        for row in xia_rows:
            writer.writerow(row)
    return paths


def render_plot(paths):
    """Render one panel per dataset with matplotlib."""
    try:
        import matplotlib
        matplotlib.use('Agg')
        import matplotlib.pyplot as plt
    except ImportError as error:
        raise RuntimeError('Plotting requires Python matplotlib') from error
    with paths['pairs'].open(encoding='utf-8', newline='') as handle:
        rows = list(csv.DictReader(handle, delimiter='\t'))
    datasets = list(dict.fromkeys(row['dataset'] for row in rows))
    valid = []
    for row in rows:
        try:
            divergence = float(row['divergence'])
            transition = float(row['transition_rate'])
            transversion = float(row['transversion_rate'])
        except (TypeError, ValueError):
            continue
        if all(math.isfinite(value) for value in (divergence, transition, transversion)):
            valid.append((row['dataset'], divergence, transition, transversion))
    if not valid:
        raise ValueError('No pair has a defined divergence distance to plot')
    with tempfile.TemporaryDirectory(prefix='.ts-tv-plot-', dir=paths['svg'].absolute().parent) as directory:
        directory = Path(directory)
        svg, png = directory / 'plot.svg', directory / 'plot.png'
        columns = min(2, len(datasets))
        rows_count = math.ceil(len(datasets) / columns)
        matplotlib.rcParams.update({
            'font.family': 'sans-serif', 'font.sans-serif': ['Arial', 'Helvetica', 'DejaVu Sans'],
            'font.size': 9, 'pdf.fonttype': 42, 'svg.fonttype': 'none',
            'axes.spines.top': False, 'axes.spines.right': False,
        })
        figure, axes = plt.subplots(rows_count, columns, figsize=(4.2 * columns, 3.25 * rows_count),
                                    squeeze=False, constrained_layout=True)
        distance_model = next(row['distance_model'] for row in rows)
        for axis, dataset in zip(axes.flat, datasets):
            points = [(distance, transition, transversion) for label, distance, transition, transversion in valid
                      if label == dataset]
            if points:
                distances, transitions, transversions = zip(*points)
                axis.scatter(distances, transitions, s=17, alpha=.7, color='#2878B5', label='Transition', linewidths=0)
                axis.scatter(distances, transversions, s=17, alpha=.7, color='#D95F02', label='Transversion', linewidths=0)
            axis.set_title(dataset, fontweight='normal')
            axis.set_xlabel(f'Pairwise divergence ({distance_model})')
            axis.set_ylabel('Proportion of comparable sites')
            axis.legend(loc='best', fontsize=8)
        for axis in axes.flat[len(datasets):]:
            axis.remove()
        figure.savefig(svg, bbox_inches='tight')
        figure.savefig(png, dpi=300, bbox_inches='tight')
        plt.close(figure)
        os.replace(svg, paths['svg'])
        os.replace(png, paths['png'])


def main(argv=None):
    parser = argparse.ArgumentParser(
        description='Calculate pairwise transition/transversion rates versus genetic divergence.', add_help=False,
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""Examples:
  ts_tv_divergence.py -i alignment.fasta -o saturation -st nucl
  ts_tv_divergence.py -i codon.fasta -o codon-saturation -st codon

Note: gaps, N, ? and IUPAC ambiguity are excluded pairwise. Codon mode writes
1st, 2nd, 3rd and 1st + 2nd codon results. Xia Iss uses complete A/C/G/T sites;
topology-specific Iss.c critical values are not inferred.""",
    )
    required = parser.add_argument_group('required arguments')
    optional = parser.add_argument_group('optional arguments')
    required.add_argument('-i', '--input', metavar='FASTA', required=True, help='Input aligned nucleotide FASTA.')
    required.add_argument('-o', '--output', metavar='PREFIX', required=True, help='Output prefix for TSV and plot files.')
    optional.add_argument('-st', '--seqtype', choices=['nucl', 'codon'], default='nucl',
                          help='Alignment type; codon calculates NT1, NT2, NT3 and NT12 (default: %(default)s).')
    optional.add_argument('--distance', choices=['k80', 'p'], default='k80',
                          help='Divergence x-axis: K80-corrected or p-distance (default: %(default)s).')
    optional.add_argument('-h', '--help', action='help', help='Show this help message and exit.')
    optional.add_argument('-v', '--version', action='version', version='v1.0.0')
    args = parser.parse_args(argv)
    paths = calculate(args.input, args.output, args.seqtype, args.distance)
    render_plot(paths)
    print('\n'.join(str(path) for path in paths.values()))


if __name__ == '__main__':
    main()
