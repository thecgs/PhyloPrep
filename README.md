# PhyloPrep

PhyloPrep prepares FASTA data for phylogenomic analyses. It supports multiple-sequence alignment, codon-aware preprocessing, quality control, taxon renaming, supermatrix construction, site filtering, saturation/4DTV summaries, and common alignment-format conversions.

## Web tutorial and example data

Open [PhyloPrep Web](https://thecgs.github.io/PhyloPrep/) or its [web tutorial](https://thecgs.github.io/PhyloPrep/tutorial.html) for a tool-by-tool guide to inputs, outputs, modes, and result interpretation. The tutorial page also provides a **Load example** button for each web tool and direct links for downloading its example inputs. The downloaded files are static files under [`site/examples/`](site/examples/), so their original names and extensions (for example, `.fasta`, `.axt`, `.tnt`, and `.oma.txt`) are retained.

The bundled example is a 13-gene vertebrate mitochondrial dataset:

- `site/examples/raw-mitochondrial-loci/`: original, unaligned CDS FASTA files.
- `site/examples/aligned-mitochondrial-loci/`: corresponding MAFFT codon alignments.
- `site/examples/demo-map.tsv`: original sequence ID → taxon-name mapping.
- `site/examples/demo-supergene.fasta`: mapped 13-gene supermatrix.

Use raw loci as input to `phyloprep.py` or `MSAP_batch.py`; use aligned loci or the supermatrix for QC, concatenation, site extraction, 4DTV, saturation, and format conversion.

## Installation

Python 3.8+ and Biopython are required. MAFFT is the default aligner.

```bash
conda create -n phyloprep python=3.11 biopython mafft
conda activate phyloprep
git clone https://github.com/thecgs/PhyloPrep.git
cd PhyloPrep
```

Optional programs are MUSCLE, PRANK, ClustalW2, trimAl, MACSE, and OrthoFinder. Install only the programs needed for the modes you use.

### Singularity / Apptainer image

`Singularity.def` builds a self-contained Ubuntu 22.04 image with Python, Biopython, MAFFT, MUSCLE, PRANK, ClustalW2, trimAl, MACSE, OrthoFinder, FastTree, IQ-TREE, and BLAST+. Building requires SingularityCE or Apptainer, sufficient disk space, and internet access for the base image and software downloads.

```bash
# Run from the repository root. Root or a configured fakeroot build is usually required.
sudo ./build_singularity.sh phyloprep.sif

# Verify the completed image.
singularity test phyloprep.sif

# The image entry point is phyloprep.py.
singularity run phyloprep.sif -i genes.pathlist -o results -st codon -j 8 -t 1

# Use exec to call another bundled program.
singularity exec phyloprep.sif get_supergenes.py -i alignments/*.fasta -p supergene
```

Replace `singularity` with `apptainer` where appropriate. The current working directory is normally bound into the container, so relative input and output paths work as usual.

## Quick start

```bash
# Align, QC, and build matrices from multiple CDS loci.
python phyloprep.py -i genes.pathlist -o results -st codon -g 1 -j 8 -t 1

# Vertebrate mitochondrial CDS use genetic code 2.
python phyloprep.py -i site/examples/raw-mitochondrial-loci/*.fasta \
  -m site/examples/demo-map.tsv -o mito-results -st codon -g 2 --notrim

# Run only the batch alignment stage.
python MSAP_batch.py -i genes.pathlist -o alignments -st codon -g 1 -j 8

# Concatenate already aligned loci. Use -m when FASTA headers are gene IDs.
python get_supergenes.py -i alignments/*.fasta -p supergene \
  -m taxa.tsv --missing-taxa pad-gaps
```

Use `python SCRIPT.py --help` for each script's complete option list and examples.

## Input conventions

- **FASTA alignment:** every record in one alignment has the same aligned length.
- **Pathlist:** one FASTA path per line; blank lines and lines beginning with `#` are ignored.
- **Mapping TSV (`-m`):** two tab-separated columns: `original_ID<TAB>taxon_name`.
- **Codon data:** must be in reading frame. Select the biological NCBI genetic code with `-g`; vertebrate mitochondrial genes use `-g 2`.
- **Partition file (`-p`):** use the IQ-TREE partition file emitted by `get_supergenes.py` when extracting codon positions, SNP/PIS sites, or four-fold-degenerate sites from a supermatrix.

## Main commands

| Task | Command |
| --- | --- |
| Full preparation workflow | `phyloprep.py` |
| Batch alignment | `MSAP_batch.py` |
| Locus QC | `alignment_qc.py` |
| Concatenate loci and write partitions | `get_supergenes.py` |
| Rename FASTA IDs | `rename_taxa.py` |
| Codon positions / four-fold / SNP-PIS | `split_codon_seqence_alignment.py`, `extract_4-fold_degenerated_sites.py`, `extract_snp_sites.py` |
| 4DTV and saturation | `calulate_4dtv_and_correction.py`, `ts_tv_divergence.py` |
| Orthogroup import/extraction | `extract_orthofinder_orthogroups.py` and OMA/OrthoMCL/Proteinortho/SonicParanoid adapters |
| Format conversion | `fasta2axt.py`, `fasta2nex.py`, `fasta2phy.py`, `fasta2tnt.py`, `axt2fasta.py`, `nex2fasta.py`, `phy2fasta.py`, `tnt2fasta.py` |

`phyloprep.py`, `MSAP_batch.py`, and `get_supergenes.py` create audit and pathlist files. Failed loci are recorded and excluded from downstream pathlists rather than silently entering the final matrix.

## Web interface

The public web interface is <https://thecgs.github.io/PhyloPrep/>. Its static source is in [`site/`](site/), and it can be built and previewed locally; supported workflows run in the browser and do not upload inputs to a server.

The deployed page provides an **Offline package** download with the Pyodide runtime and packages, browser aligners, scripts, and examples. Extract the archive and serve its `site/` directory over localhost; see [`site/README.md`](site/README.md) for instructions. Interrupted batch and pipeline tasks can restore their settings and reuse verified per-locus checkpoints when the same inputs and output folder are selected again.

The verified browser MAFFT/MUSCLE WebAssembly files are stored in `site/aligners/`; ordinary local preview and Pages deployment reuse them. Rebuild them only when intentionally upgrading the pinned aligner sources or Emscripten version.

```bash
# Build the browser engine after installing its JavaScript dependencies.
node site/build-engine.mjs

# Serve the static site locally, then open http://127.0.0.1:8000.
# The --cors flag allows the browser alignment worker to load its WASM files.
npx --yes http-server site -p 8000 -c-1 --cors
```

See [`site/README.md`](site/README.md) for local preview and deployment details.

## Tests

```bash
python -m pytest -q
node site/options-test.mjs
node site/smoke-test.mjs
```

## License and citation

Please cite the PhyloPrep repository and the alignment, tree-inference, and orthology programs used in your analysis. Keep generated audit tables, mapping files, partitions, and command records with the final matrices for reproducibility.
