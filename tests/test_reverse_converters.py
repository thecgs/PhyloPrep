import subprocess
import sys
from pathlib import Path

import pytest


REPO = Path(__file__).resolve().parents[1]


def run(script, *args, cwd):
    return subprocess.run([sys.executable, str(REPO / script), *map(str, args)],
                          cwd=cwd, capture_output=True, text=True)


@pytest.mark.parametrize('layout', ['interleaved', 'sequential'])
def test_nexus_to_fasta_reads_both_layouts(tmp_path, layout):
    source, output = tmp_path / 'in.nex', tmp_path / 'out.fa'
    body = ('a ACG\nb A-G\n\na TT\nb T-\n' if layout == 'interleaved'
            else 'a ACGTT\nb A-GT-\n')
    interleave = ' interleave' if layout == 'interleaved' else ''
    source.write_text(f'#NEXUS\nbegin data;\ndimensions ntax=2 nchar=5;\nformat datatype=dna missing=? gap=-{interleave};\nmatrix\n{body};\nend;\n')
    result = run('nex2fasta.py', '-i', source, '-o', output, cwd=tmp_path)
    assert result.returncode == 0, result.stderr
    assert output.read_text() == '>a\nACGTT\n>b\nA-GT-\n'


def test_phylip_axt_and_tnt_to_fasta(tmp_path):
    phy, axt, tnt = tmp_path / 'in.phy', tmp_path / 'in.axt', tmp_path / 'in.tnt'
    phy.write_text('2 4\na ACGT\nb A-GT\n')
    axt.write_text('>a|b\nACGT\nA-GT\n')
    tnt.write_text("nstates dna;\nxread\n'example'\n4 2\na ACGT\nb A-GT\n;\n")
    for script, source in [('phy2fasta.py', phy), ('axt2fasta.py', axt), ('tnt2fasta.py', tnt)]:
        output = tmp_path / f'{script}.fa'
        result = run(script, '-i', source, '-o', output, cwd=tmp_path)
        assert result.returncode == 0, result.stderr
        assert output.read_text() == '>a\nACGT\n>b\nA-GT\n'


def test_tnt_requires_declared_matrix_size(tmp_path):
    source = tmp_path / 'bad.tnt'
    source.write_text('xread\n3 2\na ACT\n;\n')
    result = run('tnt2fasta.py', '-i', source, cwd=tmp_path)
    assert result.returncode != 0
    assert 'expected ntax=2' in result.stderr
