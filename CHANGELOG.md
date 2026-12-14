# Changelog (fork)

Changes relative to MaximePolicarpo/Gene_mining_miniprot @ 2ec3b67.

## Unreleased — tuned-tiers

### Added
- `mine_gene.sh --miniprot-args STR`: extra miniprot arguments for both passes (recommended `-B 15`).
- `mine_gene.sh --dedup-prefer-intact` / `dedup_loci.py --prefer-intact`: per locus, prefer an intact
  model (no internal stop / frameshift) that is ≥ 90 % as long as the longest model there.
- `scripts/assess_tiers.py`: per-locus `tier` (`synth_ready`, `synth_ready_extended`, `asr_usable`,
  `not_usable`) and its criteria columns appended to `summary.tsv`; writes
  `<prefix>.tiers.{cds,prot}.fa`. In-frame start/stop extension (≤ 10 codons, never through N).
- `scripts/sort_sequences.py`: pools per-genome FASTAs into `sorted/<gene|suspect>/`; called at the end of
  `run_batch.sh`. Two separate folders, with flat files:
  - `tier/` has `synth_ready`, `synth_ready_extended`, pooled `asr_usable`, `not_usable` and `all_tiers`.
  - `functional_call_original/` has `functional_complete`, `functional_partial` and `pseudogene`.

  It also writes `sorted/README.md` (files and overlaps) and `sorted/locus_index.tsv` (every locus with
  the files it is in).

- `build_tree.sh` (+ `scripts/prepare_tree_input.py`, `scripts/make_nexus.py`, `environment_tree.yml`):
  pool candidate sets + reference proteins, muscle → mafft --add --keeplength → trimal → IQ-TREE
  (ModelFinder, UFBoot) → one NEXUS file with alignment and tree.

- `build_tree.sh --outgroup FILE`: outgroup proteins (`OUT_<id>`) aligned with the candidates, IQ-TREE
  `-o`, and `make_nexus.py --outgroup` writes a bifurcating rooted tree (`[&R]`), verifying that all
  support values stay on the same bipartitions.

- `annotate_family.sh` (+ `scripts/genome_taxonomy.py`, `scripts/clootl_family.R`,
  `scripts/annotate_family.py`, `environment_family.yml`): optional, birds only. It adds the clootl (AVES
  tree, eBird/Clements) order and family to the batch tables.
- `scripts/resolve_ambiguity.py` (run by `mine_gene.sh` after `assess_tiers.py`; option `--iupac-manual`):
  recovers otherwise full-length loci held back by heterozygous IUPAC codes. Loci with only synonymous
  sites are resolved by within-CDS codon usage and become `synth_ready`. Loci with an amino-acid-changing
  site go to the new tier `synth_ready_heterozygous`, which `sort_sequences.py` writes and pools into
  `asr_usable`. New summary columns: `tier_assess`, `n_iupac_sites`, `n_iupac_nonsyn`,
  `n_iupac_unresolved` and `iupac_sites`.
- `scripts/extract_regions.py` (run by `mine_gene.sh`; option `--region-flank`, default 5000, 0 = off): saves
  each locus's genomic region (gene span ± flank) from the local genome as `<prefix>.regions.{plus,gene_oriented}.fa`
  plus an assembly-gap table `<prefix>.regions.tsv`. `run_batch.sh` combines them into `OUTDIR/regions/`.

### Changed
- `assess_tiers.py`: `n_X` counts B, Z and J as well as X; Biopython gives these for some ambiguity codes.
- Genome download (`scripts/download_genome.sh`, `mine_gene.sh --download-method`): the default is now the
  NCBI Datasets CLI (`datasets`). The original curl/FTP method is a fallback, used automatically if
  `datasets` is missing or fails, or chosen with `--download-method curl`.
  - Downloads are integrity-checked (`unzip -t` / `gzip -t`).
  - The organism taxid is saved to `genomes_cache/<acc>.taxid.txt`.
  - Species names and FASTA are unchanged: tested on 40 bird assemblies and GCF_000005845.2.
  - `environment.yml` adds `ncbi-datasets-cli` and `unzip`.

### Unchanged
- Default behaviour of every other original option and step.
