import subprocess
import sys
from pathlib import Path


REPO = Path(__file__).resolve().parents[1]


def run(*args, cwd):
    return subprocess.run([sys.executable, str(REPO / 'fasta2tnt.py'), *map(str, args)],
                          cwd=cwd, capture_output=True, text=True)


def test_tnt_writer_creates_dna_xread_matrix(tmp_path):
    source, output = tmp_path / 'in.fa', tmp_path / 'out.tnt'
    source.write_text('>taxon_a\nACGU?-\n>taxon_b\nACGT--\n')
    result = run('-i', source, '-o', output, cwd=tmp_path)
    assert result.returncode == 0, result.stderr
    assert output.read_text() == (
        'nstates dna;\n'
        'nstates nogaps;\n'
        "xread\n'FASTA alignment'\n6 2\n"
        'taxon_a ACGT?-\n'
        'taxon_b ACGT--\n;\n'
        'proc/;\n'
    )


def test_tnt_writer_supports_protein_and_gap_state(tmp_path):
    source, output = tmp_path / 'in.fa', tmp_path / 'out.tnt'
    source.write_text('>a\nMA-\n>b\nMX-\n')
    result = run('-i', source, '-o', output, '-st', 'protein', '--gaps', 'state', cwd=tmp_path)
    assert result.returncode == 0, result.stderr
    assert output.read_text().startswith('nstates prot;\nnstates gaps;\n')
    assert output.read_text().endswith(';\nproc/;\n')


def test_tnt_writer_rejects_unsafe_taxon_id(tmp_path):
    source = tmp_path / 'in.fa'
    source.write_text('>123\nAC\n>b\nAC\n')
    result = run('-i', source, cwd=tmp_path)
    assert result.returncode != 0
    assert 'TNT taxon IDs' in result.stderr
