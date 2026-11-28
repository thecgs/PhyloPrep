import subprocess
import sys
from pathlib import Path


SCRIPT = Path(__file__).parents[1] / 'rename_taxa.py'


def test_pathlist_renames_loci_into_output_directory(tmp_path):
    first, second = tmp_path / 'first.fa', tmp_path / 'second.fa'
    first.write_text('>gene_a\nAAA\n')
    second.write_text('>gene_b\nCCC\n')
    pathlist, mapping, output = tmp_path / 'loci.pathlist', tmp_path / 'taxa.tsv', tmp_path / 'renamed'
    pathlist.write_text(f'{first}\n{second}\n')
    mapping.write_text('gene_a\tSpecies_A\ngene_b\tSpecies_B\n')
    result = subprocess.run([sys.executable, str(SCRIPT), '-i', str(pathlist), '-o', str(output),
                             '-m', str(mapping)], capture_output=True, text=True)
    assert result.returncode == 0, result.stderr
    assert (output / 'first.fa').read_text() == '>Species_A\nAAA\n'
    assert (output / 'second.fa').read_text() == '>Species_B\nCCC\n'
