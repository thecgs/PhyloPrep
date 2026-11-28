import subprocess
import sys
from pathlib import Path


REPO = Path(__file__).resolve().parents[1]


def run(*args, cwd):
    return subprocess.run([sys.executable, str(REPO / "extract_snp_sites.py"), *map(str, args)],
                          cwd=cwd, text=True, capture_output=True)


def test_selects_snp_and_pis_sites(tmp_path):
    source = tmp_path / "alignment.fa"
    # Columns: A constant, C/G SNP, A/C PIS, A/N constant-after-missing, all missing.
    source.write_text(">a\nACAA-\n>b\nAGCA-\n>c\nACAN-\n>d\nAGCN-\n")
    expected = {"snp": ["CA", "GC", "CA", "GC"], "pis": ["CA", "GC", "CA", "GC"]}
    for mode, sequences in expected.items():
        output = tmp_path / f"{mode}.fa"
        result = run("-i", source, "-o", output, "-m", mode, cwd=tmp_path)
        assert result.returncode == 0, result.stderr
        lines = output.read_text().splitlines()
        assert lines[1::2] == sequences


def test_snp_mode_counts_constant_sites_after_ignoring_missing_and_ambiguity(tmp_path):
    source = tmp_path / "alignment.fa"
    # The final A/R/N column is constant after ignoring N and IUPAC ambiguity.
    source.write_text(">a\nACGTA\n>b\nACGTR\n>c\nACGTN\n")
    output = tmp_path / "snps.fa"
    result = run("-i", source, "-o", output, cwd=tmp_path)
    assert result.returncode == 0, result.stderr
    assert result.stdout == "2,1,1,1\n"
    assert result.stderr == ""


def test_constant_mode_is_not_available(tmp_path):
    source = tmp_path / "alignment.fa"
    source.write_text(">a\nA\n>b\nA\n")
    result = run("-i", source, "-o", tmp_path / "out.fa", "-m", "constant", cwd=tmp_path)
    assert result.returncode != 0
    assert "invalid choice" in result.stderr


def test_selected_sites_write_matching_locus_partitions(tmp_path):
    source, partition, output = tmp_path / 'alignment.fa', tmp_path / 'source.txt', tmp_path / 'snps.fa'
    source.write_text('>a\nAAAAA\n>b\nAGAGA\n>c\nAGAGA\n')
    partition.write_text('#nexus\nbegin sets;\ncharset gene_a = 1-2;\ncharset gene_b = 3-5;\nend;\n')
    result = run('-i', source, '-o', output, '-p', partition, cwd=tmp_path)
    assert result.returncode == 0, result.stderr
    assert (tmp_path / 'snps_part_iqtree.txt').read_text() == (
        '#nexus\nbegin sets;\n'
        '    charset gene_a = 1-1;\n'
        '    charset gene_b = 2-2;\n'
        '    charpartition my_genes = :gene_a, :gene_b;\nend;\n'
    )
