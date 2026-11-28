// Example assets are versioned under site/examples/ and served as static files.
const example = (files, options = {}, outputName = undefined) => ({ files, options, outputName });
const supergene = 'demo-supergene.fasta';
const genes = ['ATP6', 'ATP8', 'COX1', 'COX2', 'COX3', 'CYTB', 'ND1', 'ND2', 'ND3', 'ND4', 'ND4L', 'ND5', 'ND6'];
const rawLoci = genes.map(gene => `raw-mitochondrial-loci/${gene}.fasta`);
const alignedLoci = genes.map(gene => `aligned-mitochondrial-loci/${gene}.fasta`);
const examples = {
  // The bundled 13-gene data are vertebrate mitochondrial CDSs.  Every
  // example that interprets codons must therefore use NCBI table 2.
  "phyloprep.py": example({ inputs: rawLoci, mapping: ['demo-map.tsv'] }, { seqtype: 'codon', genetic_code: '2', notrim: true }, 'example-pipeline'),
  "MSAP_batch.py": example({ inputs: rawLoci }, { seqtype: 'codon', genetic_code: '2', notrim: true }, 'example-batch'),
  "extract_orthofinder_orthogroups.py": example({ orthogroups: ['demo.Orthogroups.tsv'], sequences: ['orthogroup-sequences/Danio_rerio.fasta', 'orthogroup-sequences/Gallus_gallus.fasta', 'orthogroup-sequences/Homo_sapiens.fasta', 'orthogroup-sequences/Mus_musculus.fasta', 'orthogroup-sequences/Xenopus_tropicalis.fasta'] }),
  "oma_to_orthogroups.py": example({ input: ['demo.oma.txt'] }), "orthomcl_to_orthogroups.py": example({ input: ['demo.orthomcl.txt'] }),
  "proteinortho_to_orthogroups.py": example({ input: ['demo.proteinortho.tsv'] }), "sonicparanoid_to_orthogroups.py": example({ input: ['demo.sonicparanoid.tsv'] }),
  "split_codon_seqence_alignment.py": example({ input: [supergene], partition: ['demo_part_iqtree.txt'] }), "AA2Codon.py": example({ cds: ['demo-cds.fasta'], protaln: ['demo-protein.aln.fasta'] }, { validate_translation: true, genetic_code: '2' }),
  "alignment_qc.py": example({ inputs: alignedLoci }, { seqtype: 'codon', genetic_code: '2', min_length: '30', max_gap_ratio: '1', max_n_ratio: '1' }, 'example-qc'),
  "calulate_4dtv_and_correction.py": example({ inputs: [supergene] }, { genetic_code: '2', fourdtv_taxa: 'Homo_sapiens Mus_musculus' }, 'example-4dtv.tsv'), "extract_4-fold_degenerated_sites.py": example({ input: [supergene], partition: ['demo_part_iqtree.txt'] }, { genetic_code: '2' }, 'example-fourfold.fasta'),
  "extract_snp_sites.py": example({ input: [supergene], partition: ['demo_part_iqtree.txt'] }, { snp_mode: 'snp' }, 'example-snps.fasta'),
  "ts_tv_divergence.py": example({ input: [supergene] }, { saturation_seqtype: 'codon', saturation_distance: 'p' }, 'example-saturation'),
  "get_supergenes.py": example({ inputs: alignedLoci, mapping: ['demo-map.tsv'] }, { missing_taxa: 'pad-gaps' }, 'example-supergene'),
  "filter_sequences.py": example({ input: [supergene] }, { seqtype: 'codon', min_length: '30', max_gap_ratio: '1', max_n_ratio: '1', remove_taxa: ['Xenopus_tropicalis'] }, 'example-filtered.fasta'),
  "rename_taxa.py": example({ input: rawLoci, mapping: ['demo-map.tsv'] }, {}, 'example-renamed'), "trimAlnSeq.py": example({ input: [supergene] }, { seqtype: 'codon', gap_ratio: '0.2', n_ratio: '0.2', x_ratio: '0.2' }, 'example-trimmed.fasta'),
  "fasta2axt.py": example({ input: [supergene] }, { seqtype: 'DNA', axt_taxa: 'Homo_sapiens Mus_musculus' }, 'example.axt'),
  "fasta2nex.py": example({ input: [supergene] }, { seqtype: 'DNA', matrix_format: 'interleaved' }, 'example.nex'), "fasta2tnt.py": example({ input: [supergene] }, { seqtype: 'DNA', tnt_gaps: 'missing' }, 'example.tnt'),
  "nex2fasta.py": example({ input: ['demo.nex'] }, {}, 'example-from-nexus.fasta'), "phy2fasta.py": example({ input: ['demo.phy'] }, {}, 'example-from-phylip.fasta'),
  "axt2fasta.py": example({ input: ['demo.axt'] }, {}, 'example-from-axt.fasta'), "tnt2fasta.py": example({ input: ['demo.tnt'] }, {}, 'example-from-tnt.fasta'),
  "fasta2phy.py": example({ input: [supergene] }, { seqtype: 'DNA' }, 'example.phy'),
};
globalThis.PhyloPrepExamples = { root: './examples/', examples, forScript: script => examples[script], filesForScript: script => Object.values(examples[script]?.files || {}).flat() };
