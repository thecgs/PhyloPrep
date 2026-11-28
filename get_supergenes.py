#!/usr/bin/env python
# coding: utf-8

import os
import sys
import argparse
import csv
import re
import tempfile
from pathlib import Path
from collections import OrderedDict
from contextlib import ExitStack
from Bio import SeqIO
from lib.msap_progress import task_progress, task_label, progress_context, current_progress, heartbeat
from lib.msap_io import atomic_output, expand_input_paths, check_output_path, NoGenesIncludedError
from rename_taxa import read_mapping, normalized_taxon_id

def tidy_name(file):
    # Strip only the current PhyloPrep alignment suffix.
    file = re.sub(
        r'\.(?:mafft|muscle|clustalw2|prank|macse)\.(?:nucl|codon|prot)(?:\.trimmed)?\.aln\.fasta$',
        '', os.path.basename(file),
    ).replace('.', '_').replace('-', '_')

    file = re.sub(r'[^A-Za-z0-9_]', '_', file)
    if not file or not file[0].isalpha():
        file = 'gene_' + file
    return file


def _taxon_id(identifier, mapping):
    """Return an optionally mapped FASTA identifier."""
    if mapping is None:
        return identifier
    normalized = normalized_taxon_id(identifier)
    taxon = mapping.get(normalized, normalized)
    if not taxon or any(char.isspace() for char in taxon):
        raise ValueError(f"{identifier}: mapped taxon ID is empty or contains whitespace: {taxon!r}")
    return taxon


def read_alignment(file, mapping=None):
    """Read one FASTA alignment and validate its IDs and sequence lengths."""
    sequences = {}
    expected_length = None
    for record in SeqIO.parse(file, "fasta"):
        heartbeat()
        taxon = _taxon_id(record.id, mapping)
        if taxon in sequences:
            raise ValueError(f"{file}: duplicate sequence ID after mapping: {taxon}")
        if expected_length is None:
            expected_length = len(record.seq)
        if len(record.seq) != expected_length:
            raise ValueError(f"{file}: {record.id} has length {len(record.seq)}, expected {expected_length}")
        sequences[taxon] = str(record.seq)
    if expected_length is None:
        return None, "empty alignment"
    if expected_length == 0:
        return None, "zero-column alignment"
    return sequences, None


def scan_alignment(file, mapping=None):
    """Validate one record at a time, retaining identifiers but no sequences."""
    taxa = []
    seen = set()
    length = None
    for record in SeqIO.parse(file, "fasta"):
        heartbeat()
        taxon = _taxon_id(record.id, mapping)
        if taxon in seen:
            raise ValueError(f"{file}: duplicate sequence ID after mapping: {taxon}")
        seen.add(taxon)
        taxa.append(taxon)
        if length is None:
            length = len(record.seq)
        if len(record.seq) != length:
            raise ValueError(f"{file}: {record.id} has length {len(record.seq)}, expected {length}")
    return taxa, length


class TaxonSpool:
    """Append taxon fragments to temporary files with a bounded handle cache."""
    chunk_size = 65536

    def __init__(self, directory, taxa):
        self.paths = {taxon: Path(directory) / str(i) for i, taxon in enumerate(taxa)}
        self.handles = OrderedDict()

    def append(self, taxon, sequence, length):
        handle = self.handles.pop(taxon, None)
        if handle is None:
            if len(self.handles) >= 32:
                _, oldest = self.handles.popitem(last=False)
                oldest.close()
            handle = self.paths[taxon].open('a', encoding='utf-8')
        self.handles[taxon] = handle
        if sequence is not None:
            handle.write(sequence)
        else:
            # Do not allocate an entire missing-gene sequence.
            while length:
                count = min(length, self.chunk_size)
                handle.write('?' * count)
                length -= count

    def close(self):
        for handle in self.handles.values():
            handle.close()
        self.handles.clear()

    def write_outputs(self, prefix, taxa, length, write_phylip):
        self.close()
        progress = current_progress()
        if progress:
            progress.total, progress.unit = len(taxa), 'taxa'
            progress.update(task_label(progress, 'Writing supermatrix'), completed=0)
        with ExitStack() as stack:
            fasta = stack.enter_context(atomic_output(prefix + '.fasta'))
            phylip = stack.enter_context(atomic_output(prefix + '.phy')) if write_phylip else None
            if phylip:
                phylip.write(f'{len(taxa)} {length}\n')
            for index, taxon in enumerate(taxa, 1):
                fasta.write(f'>{taxon}\n')
                if phylip:
                    phylip.write(taxon + ' ')
                with self.paths[taxon].open(encoding='utf-8') as source:
                    while True:
                        chunk = source.read(self.chunk_size)
                        if not chunk:
                            break
                        fasta.write(chunk)
                        heartbeat()
                        if phylip:
                            phylip.write(chunk)
                fasta.write('\n')
                if phylip:
                    phylip.write('\n')
                # In Pyodide these files also occupy memory; release each one
                # as its final outputs are written instead of keeping all spools.
                self.paths[taxon].unlink()
                if progress:
                    progress.update(task_label(progress, f'Writing supermatrix: {taxon}'), completed=index,
                                    force=index == len(taxa))


def get_supergenes(infiles, prefix, missing_taxa="pad-gaps", input_lists=(), write_phylip=True,
                   mapping=None):
    """Create a supermatrix while handling taxa missing from individual genes."""
    infiles = list(infiles)
    progress = task_progress('get_supergenes', len(infiles))
    with progress_context(progress):
        try:
            return _concatenate(infiles, prefix, missing_taxa, input_lists, write_phylip, progress, mapping)
        except (OSError, ValueError):
            progress.update(task_label(progress, 'Failed'), status='failed')
            raise
        except KeyboardInterrupt:
            progress.update(task_label(progress, 'Cancelled'), status='cancelled')
            raise


def _concatenate(infiles, prefix, missing_taxa, input_lists, write_phylip, progress, mapping):
    destinations = [prefix + suffix for suffix in
                    (".report.tsv", ".missing.tsv", "_partition_finder.cfg.txt", "_part_iqtree.txt", ".fasta")]
    if write_phylip:
        destinations.append(prefix + ".phy")
    for i, destination in enumerate(destinations):
        check_output_path(destination, infiles + list(input_lists) + destinations[:i])
    alignments = []
    taxa_order = []
    taxa_seen = set()
    report_rows = []
    warned_large_taxon_count = False

    # First pass retains only locus lengths and the global taxon order.
    # Inputs are expected to remain unchanged throughout concatenation.
    progress.update(task_label(progress, 'Scanning loci'), completed=0)
    for index, file in enumerate(infiles, 1):
        progress.update(task_label(progress, f'Scanning loci: {Path(file).name}'), completed=index - 1, force=False)
        if os.path.getsize(file) == 0:
            report_rows.append((file, "skipped", "empty file"))
            continue
        taxa, length = scan_alignment(file, mapping=mapping)
        if not taxa or not length:
            report_rows.append((file, "skipped", "empty alignment" if not taxa else "zero-column alignment"))
            continue
        for taxon in taxa:
            if taxon not in taxa_seen:
                taxa_order.append(taxon)
                taxa_seen.add(taxon)
        if len(taxa_order) > 1000 and not warned_large_taxon_count:
            if mapping is None:
                print(
                    f"WARNING: already detected more than 1,000 unique FASTA IDs while scanning loci. "
                    "These may be gene IDs rather than taxon IDs; did you omit -m/--mapping/--map TAXA.tsv?",
                    file=sys.stderr,
                )
            else:
                print(
                    "WARNING: already detected more than 1,000 mapped taxon IDs. "
                    "Check mapping-table coverage if this is more taxa than expected.",
                    file=sys.stderr,
                )
            warned_large_taxon_count = True
        alignments.append((file, length))

    progress.update(task_label(progress, 'Scan complete'), completed=len(infiles))
    progress.total = len(alignments)
    progress.update(task_label(progress, 'Concatenating loci'), completed=0)
    # A single locus is loaded at a time in the second pass. Spools use actual
    # disk on the CLI and reduce duplicated Python strings in browser MEMFS.
    with atomic_output(prefix + '.missing.tsv', inputs=infiles) as missing_report, \
            tempfile.TemporaryDirectory(prefix='.supergenes-', dir=Path(prefix).absolute().parent) as directory:
        missing_writer = csv.writer(missing_report, delimiter='\t')
        missing_writer.writerow(['locus', 'taxon', 'start', 'end', 'length', 'fill_character'])
        matrix_length = 0
        spool = TaxonSpool(directory, taxa_order)
        try:
            selected_alignments = []
            for index, (file, alignment_length) in enumerate(alignments, 1):
                progress.update(task_label(progress, f'Concatenating loci: {Path(file).name}'), completed=index - 1, force=False)
                # Preserve the original one-argument call when no mapping is
                # requested.  Besides avoiding needless work, this keeps the
                # public helper friendly to callers that wrap/replace it.
                if mapping is None:
                    sequences, error = read_alignment(file)
                else:
                    sequences, error = read_alignment(file, mapping=mapping)
                if error:
                    raise ValueError(f"{file}: {error}")
                if len(next(iter(sequences.values()))) != alignment_length:
                    raise ValueError(f"{file}: alignment length differs from the first pass ({alignment_length})")
                missing = [taxon for taxon in taxa_order if taxon not in sequences]
                if missing and missing_taxa == "skip-gene":
                    reason = "missing taxa: " + ", ".join(missing)
                    report_rows.append((file, "skipped", reason))
                    print(f"Skipping {file}: {reason}", file=sys.stderr)
                    del sequences
                    progress.update(completed=index, status='skipped', force=index == len(alignments))
                    continue
                report_rows.append((file, "padded" if missing else "included",
                                    "missing taxa: " + ", ".join(missing) if missing else ""))
                selected_alignments.append((file, alignment_length))
                for taxon in missing:
                    missing_writer.writerow([tidy_name(file), taxon, matrix_length + 1,
                                             matrix_length + alignment_length, alignment_length, '?'])
                for taxon in taxa_order:
                    spool.append(taxon, sequences.get(taxon), alignment_length)
                matrix_length += alignment_length
                del sequences
                progress.update(completed=index, status='included', force=index == len(alignments))
            spool.close()
            _write_supermatrix_products(prefix, report_rows, selected_alignments,
                                        taxa_order, spool, write_phylip)
        finally:
            spool.close()
    progress.update(task_label(progress, f'Complete: {len(selected_alignments)} loci; {len(taxa_order)} taxa; {matrix_length} sites'))
    return None


def _write_supermatrix_products(prefix, report_rows, selected_alignments, taxa_order, spool, write_phylip):
    report_file = prefix + ".report.tsv"
    with atomic_output(report_file) as report:
        print("gene\tstatus\tdetails", file=report)
        for file, status, details in report_rows:
            print(f"{file}\t{status}\t{details}", file=report)

    if not selected_alignments:
        raise NoGenesIncludedError(
            "No genes were included in the supermatrix. "
            f"See {report_file}; use --missing-taxa pad-gaps to retain genes "
            "with missing taxa."
        )

    partition_names = {}
    for file, _ in selected_alignments:
        partition_names.setdefault(tidy_name(file), []).append(file)
    duplicate_partitions = {
        name: files for name, files in partition_names.items() if len(files) > 1
    }
    if duplicate_partitions:
        details = "; ".join(
            f"{name}: {', '.join(files)}"
            for name, files in duplicate_partitions.items()
        )
        raise ValueError(
            "Duplicate partition names after filename normalization: " + details
        )

    partition_path = prefix + "_partition_finder.cfg.txt"
    iqtree_path = prefix + '_part_iqtree.txt'
    #part_raxml = open('part_raxml.txt', 'w')

    with atomic_output(partition_path) as partition, atomic_output(iqtree_path) as part_iqtree:
      print(f"""## ALIGNMENT FILE ##
alignment = {os.path.basename(prefix)+".phy"};

## BRANCHLENGTHS: linked | unlinked ##
branchlengths = linked;

## MODELS OF EVOLUTION: all | allx | mrbayes | beast | gamma | gammai | <list> ##
models = mrbayes;

## MODEL SELECCTION: AIC | AICc | BIC #
model_selection = BIC;

## DATA BLOCKS: see manual for how to define ##
[data_blocks]    
""", file=partition)
    
      print("#nexus\nbegin sets;", file=part_iqtree)
    
      for n, (file, alignment_length) in enumerate(selected_alignments):
        if n==0:
            start_pos = 1
            end_pos = alignment_length
        else:
            start_pos = end_pos + 1
            end_pos = end_pos + alignment_length
        
        print(f"{tidy_name(file)} = {start_pos}-{end_pos};", file=partition)
        #print(f"DNA, {tidy_name(file)} = {start_pos}-{end_pos}", file=part_raxml)
        print(f"    charset {tidy_name(file)} = {start_pos}-{end_pos};", file=part_iqtree)
      included_files = [file for file, _ in selected_alignments]
    # Keep the empty model prefix for the user's IQ-TREE -m MFP workflow.
      print(f"    charpartition my_genes = :{', :'.join([tidy_name(file) for file in included_files])};\nend;", file=part_iqtree)
      print(f"#partition my_genes = {len(included_files)} : {', '.join([tidy_name(file) for file in included_files])};\n#end;", file=partition)
      print("""
## SCHEMES, search: all | user | greedy | rcluster | rclusterf | kmeans ##
[schemes]
search = greedy;    
""", file=partition)

    supermatrix_length = sum(length for _, length in selected_alignments)
    spool.write_outputs(prefix, taxa_order, supermatrix_length, write_phylip)
    return None
    
    
if __name__ == '__main__':
    parser = argparse.ArgumentParser(
        description="Build a supermatrix and partition files from FASTA alignments.",
        add_help=False,
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""Examples:
  get_supergenes.py -i gene1.fasta gene2.fasta -p supermatrix
  get_supergenes.py -i gene1.fasta gene2.fasta -p supermatrix \\
      --missing-taxa pad-gaps
  get_supergenes.py -i gene1.fasta gene2.fasta -p supermatrix -m taxa.tsv""",
    )
    required = parser.add_argument_group('required arguments')
    optional = parser.add_argument_group('optional arguments')
    required.add_argument('-i', '--input', metavar='FASTA|LIST',
                          help='FASTA files and/or path-list files (one FASTA path per line).', nargs='+', required=True)
    required.add_argument('-p', '--prefix', metavar='PREFIX', required=True,
                          help='Prefix for supermatrix, partition, and report files.')
    optional.add_argument('-m', '--mapping', '--map', metavar='TSV',
                          help='Two-column ID mapping table used to rename FASTA IDs to taxon IDs before concatenation.')
    optional.add_argument('--missing-taxa', choices=['skip-gene', 'pad-gaps'],
                          default='pad-gaps',
                          help='Missing-taxon policy: skip-gene excludes incomplete loci; pad-gaps fills absent sequences with ? (default: pad-gaps).')
    optional.add_argument('--no-phylip', action='store_true',
                          help='Skip PHYLIP output when a downstream converter will generate it.')
    optional.add_argument('-h', '--help', action='help', 
                          help="Show program's help message and exit.")
    optional.add_argument('-v', '--version', action='version', version='v1.1.0',
                          help="Show program's version number and exit.")
    args = parser.parse_args()
    try:
        mapping = read_mapping(args.mapping) if args.mapping else None
        get_supergenes(infiles=expand_input_paths(args.input), prefix=args.prefix,
                       missing_taxa=args.missing_taxa,
                       input_lists=[*args.input, *([args.mapping] if args.mapping else [])],
                       write_phylip=not args.no_phylip, mapping=mapping)
    except (OSError, ValueError) as error:
        print(f"get_supergenes: {error}", file=sys.stderr)
        sys.exit(3 if isinstance(error, NoGenesIncludedError) else 2)
    
