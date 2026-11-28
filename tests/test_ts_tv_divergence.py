import csv
import subprocess
import sys
from pathlib import Path


REPO = Path(__file__).resolve().parents[1]


def run(*args, cwd):
    return subprocess.run([sys.executable, str(REPO / 'ts_tv_divergence.py'), *map(str, args)],
                          cwd=cwd, capture_output=True, text=True)


def test_codon_mode_writes_all_codon_position_datasets_and_plots(tmp_path):
    source, prefix = tmp_path / 'codon.fa', tmp_path / 'saturation'
    source.write_text('>a\nACGACG\n>b\nATGATG\n>c\nGCGGCG\n')
    result = run('-i', source, '-o', prefix, '-st', 'codon', '--distance', 'p', cwd=tmp_path)
    assert result.returncode == 0, result.stderr
    rows = list(csv.DictReader((tmp_path / 'saturation.pairs.tsv').open(), delimiter='\t'))
    assert {row['dataset'] for row in rows} == {'1st codon', '2nd codon', '3rd codon', '1st + 2nd codon'}
    assert len(rows) == 12  # 3 taxon pairs × 4 datasets
    assert (tmp_path / 'saturation.summary.tsv').exists()
    xia_path = tmp_path / 'saturation.xia_iss.tsv'
    xia_text = xia_path.read_text()
    assert '# mean_entropy: observed mean Shannon entropy' in xia_text
    assert '# hfss: expected mean entropy for fully saturated sites' in xia_text
    assert '# iss: mean_entropy / hfss' in xia_text
    xia = list(csv.DictReader((line for line in xia_text.splitlines() if not line.startswith('#')), delimiter='\t'))
    assert [row['dataset'] for row in xia] == ['1st codon', '2nd codon', '3rd codon', '1st + 2nd codon']
    assert 'note' not in xia[0]
    assert (tmp_path / 'saturation.transition_transversion.svg').stat().st_size > 1000
    assert (tmp_path / 'saturation.transition_transversion.png').stat().st_size > 1000


def test_ambiguous_and_missing_characters_are_excluded_pairwise(tmp_path):
    source, prefix = tmp_path / 'alignment.fa', tmp_path / 'result'
    source.write_text('>a\nACGN-\n>b\nATGTA\n')
    result = run('-i', source, '-o', prefix, '--distance', 'p', cwd=tmp_path)
    assert result.returncode == 0, result.stderr
    row = next(csv.DictReader((tmp_path / 'result.pairs.tsv').open(), delimiter='\t'))
    assert row['comparable_sites'] == '3'
    assert row['transitions'] == '1'
    assert row['transversions'] == '0'
