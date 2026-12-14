# Gene_mining_miniprot

> **Fork note.** This is a modified fork of
> [MaximePolicarpo/Gene_mining_miniprot](https://github.com/MaximePolicarpo/Gene_mining_miniprot)
> (MIT License, original copyright retained in `LICENSE`). The additions are
> described in [§10 Modifications in this fork](#10-modifications-in-this-fork)
> and `CHANGELOG.md`; everything else is the original pipeline.

A lightweight pipeline for mining a single-copy gene (or a small family of
close paralogues, like a gene and its rare in-group duplicate) out of raw
genome assemblies, built on **miniprot**, **mafft** and **FastTree**.

> **Everything this pipeline outputs is a candidate, not a finished
> annotation.** It tells you where a plausible gene model is and whether it
> places inside your target gene's clade or looks suspect — it does not
> replace looking at the alignment and the tree yourself before trusting a
> sequence, especially anything the pipeline flagged `AMBIGUOUS`,
> `OUTGROUP_SUSPECT`, or `long_branch_suspect=True`. See
> [§9](#9-reading-the-output-candidates-not-final-annotations) before using
> any sequence downstream.

---

## 1. Installation

```bash
git clone <this-repo-url>
cd Gene_mining_miniprot
conda env create -f environment.yml
conda activate gene_miner_env
```

This installs Python 3.10, Biopython, pandas, miniprot, samtools, mafft,
FastTree, seqkit, curl and (fork) the NCBI Datasets CLI with unzip, which
covers everything the pipeline needs.

---

## 2. What you need to provide

Three files describe the gene you want to mine, plus a gene name:

| Flag | What it is |
|---|---|
| `--reference_proteins FILE` | Unaligned FASTA of the target gene's known homologues (e.g. one ortholog per species, across the clade you care about). Used as the **miniprot query database**, and defines the **"ingroup"** leaf set for tree placement. |
| `--reference_alignment FILE` | A protein alignment containing `reference_proteins` **plus** a handful of outgroup sequences (e.g. a related paralogue family) used purely to root the tree. Any sequence in this file that is *not* in `reference_proteins` is automatically treated as outgroup — no header-naming convention required. |
| `--reference_tree FILE` | The FastTree newick tree built from `reference_alignment`. The pipeline doesn't actually place candidates onto this fixed tree (see step 6 below) — it exists so the pipeline can **sanity-check that your three reference files agree with each other** before doing any real work (same leaf set in the alignment and tree, `reference_proteins` fully contained in the alignment). |
| `--gene_name NAME` | A short label used in output file/directory names and as the ingroup clade label in reports. |

See [§8](#8-building-your-own-reference-set-for-a-new-gene) for how the
bundled SI/ADAG example was built — the same recipe generalizes to any gene.

---

## 3. Quick start

### Mine one genome by NCBI accession

```bash
bash mine_gene.sh \
    --reference_proteins example_data/SI_ADAG/SI_ADAG_references.prot \
    --reference_alignment example_data/SI_ADAG/SI_ADAG.templatealignment.outgroup.prot.aln \
    --reference_tree example_data/SI_ADAG/SI_ADAG.templatealignment.outgroup.prot.aln.treefile \
    --gene_name SI_ADAG \
    --ncbi_accession GCA_982554685.1 \
    -o results/ \
    -t 8
```

This downloads the genome straight from NCBI (with the NCBI Datasets CLI by
default, falling back to the FTP site with curl; the organism name is resolved
from the accession alone — no separate species flag needed),
mines it, and writes results to
`results/SI_ADAG/Certhia_brachydactyla.GCA_982554685.1/`.

### Mine a pre-downloaded genome

```bash
bash mine_gene.sh \
    --reference_proteins example_data/SI_ADAG/SI_ADAG_references.prot \
    --reference_alignment example_data/SI_ADAG/SI_ADAG.templatealignment.outgroup.prot.aln \
    --reference_tree example_data/SI_ADAG/SI_ADAG.templatealignment.outgroup.prot.aln.treefile \
    --gene_name SI_ADAG \
    -g /path/to/my_genome.fa -s My_species \
    -o results/ -t 8
```

### Batch mode: mine every accession in a list

```bash
bash run_batch.sh \
    --accession_list assembly_summary.txt \
    --reference_proteins example_data/SI_ADAG/SI_ADAG_references.prot \
    --reference_alignment example_data/SI_ADAG/SI_ADAG.templatealignment.outgroup.prot.aln \
    --reference_tree example_data/SI_ADAG/SI_ADAG.templatealignment.outgroup.prot.aln.treefile \
    --gene_name SI_ADAG \
    -o results/ -t 8
```

`assembly_summary.txt` is any tab-separated file whose first column is a
GCA/GCF accession (exactly the format NCBI's `assembly_summary.txt` or
[`genome_updater`](https://github.com/pirovc/genome_updater) produce — other
columns are ignored, species names are resolved automatically). The batch
runner skips any accession it has already finished, so an interrupted run
can simply be relaunched, and writes a combined
`results/all_species_<gene_name>_summary.tsv` at the end.

---

## 4. Running on a cluster with no internet on compute/login nodes (e.g. GWDG)

Many HPC clusters only allow outbound internet access (needed to download a
genome, or to let `mine_gene.sh` auto-resolve `--ncbi_accession`) from the
**login node**, not from compute nodes reached via `srun`/`sbatch`. On these
clusters you cannot use `--ncbi_accession` directly in a compute job — download
the genome by hand on the login node first, then point `mine_gene.sh` at the
local file with `-g` (which never needs internet).

### Step 1 — on the login node: download the genome

With the NCBI Datasets CLI (in `gene_miner_env`):

```bash
datasets download genome accession GCF_027791375.1 --include genome --filename GCF_027791375.1.zip
unzip -p GCF_027791375.1.zip 'ncbi_dataset/data/GCF_027791375.1/*_genomic.fna' > GCF_027791375.1.fa
mkdir -p results/genomes_cache
mv GCF_027791375.1.fa results/genomes_cache/
```

Or from the FTP site:

```bash
wget https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/027/791/375/GCF_027791375.1_UM_Iind_1.1/GCF_027791375.1_UM_Iind_1.1_genomic.fna.gz
gzip -d GCF_027791375.1_UM_Iind_1.1_genomic.fna.gz
mkdir -p results/genomes_cache
mv GCF_027791375.1_UM_Iind_1.1_genomic.fna results/genomes_cache/
```

(Build the URL from the accession the same way NCBI's own FTP layout does:
`genomes/all/<GCA|GCF>/<first 3 digits>/<next 3>/<next 3>/<accession>_<assembly name>/`.
The assembly name is in the directory listing, or in `*_assembly_report.txt`.)

### Step 2 — request a compute node

Interactively:

```bash
srun \
  --account=<your_slurm_account> \
  --partition=<a_cpu_partition> \
  --nodes=1 \
  --cpus-per-task=8 \
  --mem=50G \
  --pty bash
```

(`--mem=50G` is comfortable headroom for indexing a ~1 GB bird genome with
both miniprot passes running — see §6 step 2's memory note. Scale up for
larger genomes.)

### Step 3 — on the compute node: run the pipeline against the local genome

```bash
conda activate gene_miner_env

bash mine_gene.sh \
    --reference_proteins example_data/SI_ADAG/SI_ADAG_references.prot \
    --reference_alignment example_data/SI_ADAG/SI_ADAG.templatealignment.outgroup.prot.aln \
    --reference_tree example_data/SI_ADAG/SI_ADAG.templatealignment.outgroup.prot.aln.treefile \
    --gene_name SI_ADAG \
    -g results/genomes_cache/GCF_027791375.1_UM_Iind_1.1_genomic.fna -s Indicator_indicator \
    -o results/ -t 8
```

`-s`/`--species` is required here since there's no accession for the
pipeline to resolve the organism name from.

**Alternative: submit as a batch job instead of an interactive `srun`.**
Wrap the same `mine_gene.sh` call (step 3) in a job script and `sbatch` it —
just don't forget to `conda activate gene_miner_env` inside the script
itself, before the `bash mine_gene.sh ...` line, since a batch job doesn't
inherit your interactive shell's environment.

### Step 4 — clean up the genome index afterward

The miniprot index (`genome.mpi`, several GB) is kept after the run so a
second gene can reuse it without rebuilding. Once you're done mining every
gene you need from this genome, delete it to reclaim disk space:

```bash
# when using -g without --ncbi_accession, the index lives per-species:
rm results/SI_ADAG/Indicator_indicator.GCF_027791375.1_UM_Iind_1.1_genomic/genome.mpi

# when using --ncbi_accession, it's shared in the cache instead:
rm results/genomes_cache/<ACCESSION>.mpi
```

---

## 5. Full option reference

```
mine_gene.sh --reference_proteins FILE --reference_alignment FILE \
             --reference_tree FILE --gene_name NAME \
             (--ncbi_accession ACC | -g GENOME.FA -s SPECIES) \
             -o OUTDIR [OPTIONS]

  -s, --species NAME        override the auto-resolved species name
  -t, --threads INT         CPU threads for miniprot/mafft [4]
  --min-identity FLOAT      discard miniprot hits below this identity
                            before clustering into loci [0.25]
  --maxintron INT           max intron size passed to miniprot (-G) [200000]
  --merge-dist INT          merge gene models within this many bp into
                            one locus [5000]
  --complete-frac FLOAT     a locus is "functional_complete" if its protein
                            is >= this fraction of the median reference
                            protein length [0.8]
  --clean-tmp               delete tmp/ (GFF, raw candidates, alignment,
                            tree) after a successful run; the genome index
                            is always kept in genomes_cache/ for reuse
  --skip-permissive-pass    run only the default-settings miniprot pass
  --miniprot-args STR       [fork] extra miniprot arguments for both passes,
                            e.g. "-B 15" (see §10)
  --dedup-prefer-intact     [fork] per locus, prefer an intact model
                            (no internal stop / frameshift) >= 90% as long
                            as the longest model, over the best-scoring one
  --region-flank INT        [fork] save each locus's genomic region (gene
                            span +- INT bp) from the local genome, with an
                            assembly-gap table [5000]; 0 = off
  --iupac-manual FILE       [fork] TSV gene_id, cds_pos, base, evidence:
                            bases for heterozygous IUPAC sites (e.g. from
                            RNA-seq); see scripts/resolve_ambiguity.py
  --download-method M       [fork] datasets (default) or curl: how
                            --ncbi_accession genomes are downloaded; datasets
                            falls back to curl if it is missing or fails
```

---

## 6. Pipeline steps

```
  reference_proteins / reference_alignment / reference_tree
                      │
                      ▼
  0. validate_references.py
     Sanity-check the three reference files are mutually consistent
     (reference_proteins ⊆ reference_alignment leaf set == reference_tree
     leaf set) before spending any compute.
                      │
  NCBI accession ─────┤                    pre-downloaded genome ──────┐
       │              │                                                │
       ▼              │                                                │
  1. download_genome.sh                                                │
     [fork] Default: NCBI Datasets CLI (`datasets summary` for the     │
     organism name and taxid, `datasets download` for the FASTA; zip   │
     integrity tested, 3 tries), falling back to the original method: │
     resolve the FTP directory from the accession, download + gunzip  │
     (gzip -t checked) and parse the organism from the assembly report.│
     Cached under outdir/genomes_cache/ by accession, shared across    │
     every gene you later mine against the same genome.               │
       └──────────────┬─────────────────────────────────────┬─────────┘
                       ▼
  2. miniprot --index
     Build the genome's miniprot index once (also cached in
     genomes_cache/ by accession). Needs roughly 8-10x the genome's
     uncompressed size in RAM (a ~1.1 GB bird genome peaked at ~10 GB RSS
     in testing) -- request memory accordingly on a cluster (see §4).
                       │
                       ▼
  3. miniprot (protein-to-genome spliced alignment), two passes
     Pass 1 (default settings) aligns every sequence in reference_proteins
     against the genome. Because the reference set is usually many closely
     related homologues (one per species), most of them will hit the *same*
     true locus — that redundancy is resolved in step 5, not here. But
     miniprot's default mode reports, for each query, only its single best
     hit genome-wide (chains scoring < 70% of that query's top chain are
     discarded before alignment, and only near-top alignments are output).
     If a genome carries more than one paralogous copy of the gene at
     different divergence levels (e.g. a lineage-specific duplication
     alongside an older, more degraded copy), every query's best hit lands
     on the strongest copy and a real but weaker-scoring copy is never
     reported at all — not filtered downstream, simply never emitted.
     Pass 2 relaxes the chaining ratio and output threshold
     (-p 0.1 --outs 0.1 -N 50) specifically to recover those secondary
     loci; both passes' hits are pooled before step 5, which collapses the
     redundancy between them. Skip pass 2 with --skip-permissive-pass if
     you know your gene is strictly single-copy and want the faster run —
     expect roughly 2-5x longer runtime with it on, and more candidate
     loci to review.
                       │
                       ▼
  4. parse_miniprot_gff.py
     Splice each reported gene model's CDS out of the genome, translate
     it, and record miniprot's own Identity / Frameshift / StopCodon
     tags plus its raw alignment score.
                       │
                       ▼
  5. dedup_loci.py
     Drop hits below --min-identity, merge overlapping/nearby (within
     --merge-dist) gene models into one locus, and keep the single
     best-scoring model per locus — ranked by miniprot's native
     alignment score (not raw identity: a self-hit might be 99%
     identical but truncated, while a slightly-lower-identity hit from
     a close relative can cover the full gene; the native score already
     balances identity against coverage, so it picks the right one).
     Every surviving locus goes on to the next step; nothing is
     filtered out based on gene identity beyond this point.
                       │
                       ▼
  6. mafft --add --keeplength  +  FastTree
     Add every candidate protein to reference_alignment (without
     disturbing its existing columns) and build a fresh tree including
     the candidates. A new tree is built every run rather than placing
     onto the fixed reference_tree, since --add --keeplength only needs
     an alignment, and rebuilding is cheap at this scale (a few hundred
     reference leaves, a handful of candidates).
                       │
                       ▼
  7. classify_candidates_tree.py
     For each candidate, compute its tree (patristic) distance to the
     nearest ingroup references (reference_proteins) and the nearest
     outgroup references (whatever is in reference_alignment but not in
     reference_proteins). Call it "<gene_name>" if it's closer to the
     ingroup, "OUTGROUP_SUSPECT" if closer to the outgroup, or
     "AMBIGUOUS(...)" if the two are too close to call confidently.
     Also flag "long_branch_suspect" if its terminal branch is more than
     5x the median ingroup terminal branch length (a sign of a bad
     alignment, a contaminant, or a badly degraded sequence).
                       │
                       ▼
  8. finalize_report.py
     Merge the locus metadata with the tree call into one per-species
     report, call each locus:
       pseudogene            any internal stop / frameshift / in-frame
                              stop reported by miniprot
       functional_complete   LoF-free and protein length >= complete-frac
                              x median reference_proteins length
       functional_partial    LoF-free but shorter (usually a scaffold-
                              edge or assembly-gap truncation)
     and writes the final <species>.<accession>.<gene_name>.{summary.tsv,
     cds.fa,prot.fa}.
```

Nothing is silently discarded after step 5's identity floor — every
surviving locus is reported with its functional call, clade call, and
suspect flags, so you can review borderline cases yourself rather than have
them disappear.

---

## 7. Output layout

```
OUTDIR/
├── genomes_cache/                       # shared across every gene_name run
│   ├── GCA_xxxxxxxxx.x.fa               # downloaded genome
│   ├── GCA_xxxxxxxxx.x.mpi              # miniprot index (reused across genes)
│   └── GCA_xxxxxxxxx.x.assembly_report.txt
│
├── <GENE_NAME>/
│   └── <Species_name>.<accession>/
│       ├── tmp/                         # raw GFF, candidates, alignment, tree
│       │   └── ...                      # (removed by --clean-tmp)
│       ├── <label>.<gene_name>.summary.tsv
│       ├── <label>.<gene_name>.cds.fa            # confident ingroup calls only
│       ├── <label>.<gene_name>.prot.fa           # confident ingroup calls only
│       ├── <label>.<gene_name>.ambiguous.cds.fa  # AMBIGUOUS/OUTGROUP_SUSPECT calls
│       ├── <label>.<gene_name>.ambiguous.prot.fa # AMBIGUOUS/OUTGROUP_SUSPECT calls
│       ├── <label>.<gene_name>.tiers.cds.fa      # [fork] every locus, header ...|clade|tier
│       └── <label>.<gene_name>.tiers.prot.fa     #        (extended CDS for synth_ready_extended)
│
├── all_species_<gene_name>_summary.tsv  # written by run_batch.sh
└── sorted/                              # [fork] written by run_batch.sh / scripts/sort_sequences.py
    ├── README.md, locus_index.tsv       # what each file holds; every locus -> its files
    ├── <gene_name>/
    │   ├── tier/                        # [fork] synth_ready, synth_ready_extended, asr_usable (pooled),
    │   │                                #        not_usable, all_tiers  (flat .cds.fa/.prot.fa/.summary.tsv)
    │   └── functional_call_original/    # original call: functional_complete, functional_partial, pseudogene
    └── suspect/      {same}             # OUTGROUP_SUSPECT / AMBIGUOUS placements
```

`summary.tsv` columns: `gene_id, mrna_id, species, accession, chrom, start,
end, strand, best_query, identity, n_exons, cds_len_nt, prot_len_aa,
internal_stops, gff_frameshift, gff_stopcodon, functional_call, clade_call,
terminal_branch_length, long_branch_suspect, dist_to_ingroup,
dist_to_outgroup`. It lists every locus found, confident or not — only the
FASTA files are split (see below).

**Why two sets of FASTA files:** `clade_call` is `<gene_name>` for a
confident ingroup placement, or `AMBIGUOUS(...)` / `OUTGROUP_SUSPECT` when
the tree placement step couldn't confirm it (see §9). Those aren't
lower-confidence versions of a real gene — they're sequences the pipeline
explicitly failed to confirm, usually a distant unrelated homologue picked
up by the permissive second miniprot pass (§6 step 3). Mixing them into the
main `cds.fa`/`prot.fa` would make every downstream use of those files (an
alignment, a tree, a BLAST database) need re-filtering first, so they're
routed to `*.ambiguous.cds.fa`/`*.ambiguous.prot.fa` instead. Nothing is
deleted — they're still in `summary.tsv` and in their own FASTA pair — just
kept out of the files you'd use directly.

---

## 8. Building your own reference set for a new gene

This is the recipe used to build the bundled SI/ADAG example — swap in your
own gene, clade and sequence sources.

1. **Collect candidate reference sequences.** Gather CDS sequences for your
   gene across the clade you're mining, plus any close in-group paralogue
   you also want to detect (for SI/ADAG, both genes went through this
   together). RefSeq annotations are the easiest source — one sequence per
   species, into a single multi-FASTA.
2. **Filter out truncated annotations.** Automated annotations for a large,
   multi-exon gene are frequently truncated in draft assemblies. Pick a
   well-annotated reference species for your clade (chicken, for birds) and
   keep only candidates at least 80% of its CDS length.
3. **Translate** the filtered CDS to protein. If you're building two gene
   sets at once (like SI and ADAG), label each header so you can tell them
   apart once merged into one file — this is just for your own bookkeeping,
   the pipeline itself never looks at header prefixes (see §2).
4. **Build a trimmed template alignment, then add everything else.**
   Aligning hundreds of full-length sequences directly tends to produce
   messy, gappy alignments. Instead, align a small representative subset
   first (e.g. with Muscle), trim obviously gappy columns out of that subset
   alignment (e.g. with trimAl), then add every remaining sequence onto that
   fixed, trimmed column set with `mafft --add --keeplength`.
5. **Add an outgroup.** A handful of related-but-clearly-distinct sequences,
   added the same way (`mafft --add --keeplength`) purely to root the tree —
   without one, the tree placement step (§6) has no fixed point to tell
   "nested in your gene's clade" from "nested somewhere else." For SI/ADAG
   this meant the orthologous SI and MGAM (a related paralogue) protein
   sequences from three mammals with good annotations — *Felis catus*, *Mus
   musculus* and *Homo sapiens*. These must **not** be added to
   `reference_proteins` itself — the pipeline tells ingroup from outgroup
   purely by whether a sequence is in `reference_proteins` or not (see §2),
   so putting them in both would make every outgroup sequence register as
   ingroup instead. Three or four distantly-related species is normally
   enough.
6. **Build the tree** from that final alignment with FastTree.

You now have your three pipeline inputs: the pre-outgroup protein FASTA
(→ `--reference_proteins`), the alignment with the outgroup added
(→ `--reference_alignment`), and its tree (→ `--reference_tree`).
`validate_references.py` (step 0 of §6, run automatically by `mine_gene.sh`)
checks the three agree with each other before any real work starts.

---

## 9. Reading the output: candidates, not final annotations

Every sequence in `*.summary.tsv` / `*.cds.fa` / `*.prot.fa` is a **candidate
gene model**, not a confirmed, publication-ready gene. `functional_call`,
`clade_call` and the suspect flags are there to triage *which* candidates
need a closer look and roughly how urgently — they are not a substitute for
actually looking.

**Before trusting a sequence, at minimum:**

1. **Look at where it falls in the tree**, not just the summary table's
   `clade_call` column. The tree itself is the real evidence; the column is
   just our attempt to summarize it into one word. It's written to
   `tmp/placed.aln.treefile` (Newick — open it in
   [FigTree](https://github.com/rambaut/figtree/), `ete3`, iTOL, or any
   tree viewer) alongside `tmp/placed.aln`, the alignment it was built from.
   This is exactly why `--clean-tmp` deletes `tmp/` only after you're done
   inspecting a run — don't use it until you've checked the tree.
2. **`AMBIGUOUS(...)`/`OUTGROUP_SUSPECT` calls are already routed to
   `*.ambiguous.cds.fa`/`*.ambiguous.prot.fa` (see §7)** rather than the main
   FASTA files, most often because the permissive second miniprot pass
   surfaced a distant, unrelated homologue (§6 step 3) — they're kept for
   transparency, not because they're likely to be real. A confident
   ingroup call with `long_branch_suspect=True` stays in the main file but
   still deserves a look: it's a real placement, just an unusually divergent
   one.
3. **Treat `functional_partial` as "probably real but incomplete"**, not
   "broken." It usually means the locus continues past the end of whichever
   reference protein produced the best-scoring alignment there,
   not that the gene itself is truncated in the genome — worth extending
   the search region or checking the raw genomic sequence by hand.

**Manually curating a candidate into a finished gene model** (extending
exon boundaries, resolving an ambiguous splice site, correcting a probable
assembly error, etc.) is a separate step this pipeline doesn't attempt —
if you're unsure how to do this, ask Jinseok, since the manual curation
conventions used for this project aren't written down here (yet).

---

## 10. Modifications in this fork

These were added while mining MLXIPL from 46 + 361 bird assemblies, with
the goal of getting two kinds of usable sequence out of every run:
(1) full-length CDS that can be synthesized, and (2) in-frame sequences
for codon-based analyses (aBSREL/HyPhy, FastML and other ancestral
sequence reconstruction), including partial ones.

### Genome download: NCBI Datasets by default

`--download-method` chooses how `--ncbi_accession` genomes are fetched. The
default is now `datasets`, the NCBI Datasets CLI. `curl` is the original FTP
method.

- **Why the change:** `datasets` takes the accession directly, for GCA and
  GCF, instead of scraping the FTP directory listing. It also gives the
  organism taxid, which the family step uses.
- **Fallback:** if `datasets` is not installed or fails three times, the
  script falls back to curl automatically.
- **Integrity checks:** the zip is tested with `unzip -t`, and curl
  downloads with `gzip -t`. A truncated download stops the run instead of
  being mined.
- **Tested:**
  - Both methods give a byte-identical FASTA for GCF_000005845.2.
  - They resolve the same species name and taxid for 40 bird assemblies,
    including 15 subspecies, so output folder names do not change.
- `genomes_cache/<accession>.taxid.txt` holds the organism taxid.

### New options (opt-in; defaults unchanged)

- `--miniprot-args STR` passes extra arguments to both miniprot passes.
  `-B 15` (a bonus for alignments that reach the query ends) let miniprot
  include the stop codon for proteins with a poorly conserved C-terminus
  (MLXIPL ends in a serine-rich tail).
  - Avoid raising `-F` (the frameshift penalty). It makes miniprot splice
    around real frameshifts with short or non-canonical "introns".
- `--dedup-prefer-intact`: several reference queries usually align to the
  same locus, and some of them carry an artifactual frameshift that others
  do not. Picking the best-scoring model (the default) often kept the broken
  one. With this flag, an intact model wins if it is ≥ 90% as long as the
  longest model at that locus. The length guard stops a short clean fragment
  from hiding a real pseudogene.

### Usability tiers (`scripts/assess_tiers.py`, always run)

Each locus in `summary.tsv` gets a `tier` plus the columns it is based on:
`start_M, end_stop, ext_codons_N, ext_codons_C, n_X, n_ambiguous_nt,
ref_core_missing_N, ref_core_missing_C, max_unexplained_gap, ref_core_cov,
min_intron, noncanonical_splices`. The "reference core" is the set of
placement-alignment columns where ≥ 4 references have a residue.

| tier | criteria |
|---|---|
| `synth_ready` | ATG start and stop codon in the miniprot CDS; no internal stop, frameshift or in-frame stop; no N or ambiguous base anywhere in the CDS; ≤ 5 reference-core residues missing at either end; no internal gap ≥ 20 aa that no reference shares; all introns canonical (GT/GC…AG) and ≥ 60 bp |
| `synth_ready_extended` | As above, except the start ATG and/or stop codon lies just outside the alignment. It was found by extending the CDS in frame along the genome by ≤ 10 codons, never through N. The written CDS includes the extension. |
| `synth_ready_heterozygous` | Set by `scripts/resolve_ambiguity.py` (below): passes every `synth_ready` check except that the CDS has IUPAC two-base codes at heterozygous sites, and at least one of them changes the amino acid. The code is kept there (protein `X`); synonymous sites are resolved. |
| `asr_usable` | No internal stop, frameshift or in-frame stop, and ≥ 50 % of the reference core covered. Partial models, gaps and Ns are allowed. |
| `not_usable` | Everything else |

**Why the extension.** miniprot stops aligning where the query stops
matching. If a species' C-terminus is a few residues shorter or longer than
the references', the alignment ends a few codons before the real stop
codon, and the CDS is written without it.
- The extension reads the genome on, in frame, for at most 10 codons.
- It accepts the result only for models that pass every other
  `synth_ready` check.
- The established, more general tool for this is AGAT
  `agat_sp_add_start_and_stop.pl --extend`.

**Heterozygous sites** (`scripts/resolve_ambiguity.py`, run after
`assess_tiers.py`; needs no genome, so it can be rerun on old results).
Assemblies of diploid individuals often write a heterozygous site as an
IUPAC code (S = C/G, R = A/G, ...). A model that is otherwise full length
then fails `synth_ready`, because a synthesis order can't contain "C or G".
The script recovers these loci; N runs are never recovered.
- **Eligible:** tier `asr_usable`, every other `synth_ready` check passed,
  and only two-base codes in the CDS (no N, B, D, H or V).
- **Synonymous site** (every allele codes the same amino acid): resolved to
  the allele whose codon the same CDS uses most often for that amino acid.
  If all sites are synonymous the locus becomes `synth_ready`; the protein
  is exactly the one the assembly encodes.
- **Non-synonymous site:** left as the IUPAC code, and the locus becomes
  `synth_ready_heterozygous`. Choose the allele before synthesis, for
  example from RNA-seq or from the amino acid most relatives have.
- **`--iupac-manual FILE`** (a TSV with `gene_id`, `cds_pos`, `base` and
  `evidence`) sets the base at listed sites, for example from RNA-seq. A
  locus whose remaining sites are all resolved becomes `synth_ready`.
- **New columns:** `tier_assess` (the tier from `assess_tiers.py`),
  `n_iupac_sites`, `n_iupac_nonsyn`, `n_iupac_unresolved` and `iupac_sites`
  (e.g. `1506:S>C(codon_usage);1708:S(unresolved:L/V)`, positions in the
  CDS).
- **Not covered:** loci that would also need an in-frame ATG or stop
  extension.
- **`n_X`** now counts every ambiguous amino-acid letter. Biopython
  translates some codes to `B` (D/N), `Z` (E/Q) or `J` (I/L) rather than `X`.
- **Tested on 2,003 bird assemblies:** 11 MLXIPL loci were blocked only by
  heterozygous codes. 2 had only synonymous sites and became `synth_ready`;
  9 became `synth_ready_heterozygous`, with 15 amino-acid-changing sites
  between them.

**Genomic regions** (`scripts/extract_regions.py`, run by `mine_gene.sh`
unless `--region-flank 0`). While the genome is still on disk, the region
of every final locus (gene span ± 5 kb by default, clipped at contig ends)
is saved. This lets you inspect assembly gaps and neighbouring sequence
after the genome is deleted, without re-downloading anything.
- `<prefix>.regions.plus.fa`: the region as on the contig.
- `<prefix>.regions.gene_oriented.fa`: reverse-complemented for − strand
  genes, so it reads 5'→3' along the gene.
- `<prefix>.regions.tsv`: coordinates, clipping, and assembly gaps (N runs)
  per locus: the exons hit (numbered 5'→3'), gap bp in exons, gap runs and
  bp in introns, and gap runs in the flanks.
- `run_batch.sh` concatenates these into `OUTDIR/regions/`.
- **Tested:** identical to the same regions fetched from NCBI nuccore, for
  sequence and every gap column.

**Sorted output** (`scripts/sort_sequences.py`, run automatically by
`run_batch.sh`). The tiers and the original `functional_call` are kept in
separate folders, with flat files. `sorted/README.md` explains each file and
`sorted/locus_index.tsv` lists every locus with the files it is in.
- `sorted/<gene_name>/tier/` holds `<gene>.<gene>.{synth_ready,
  synth_ready_extended, synth_ready_heterozygous, asr_usable, not_usable,
  all_tiers}.{cds,prot}.fa` (plus `.summary.tsv`).
  - `synth_ready`, `synth_ready_extended`, `synth_ready_heterozygous` and
    `not_usable` are mutually exclusive.
  - `asr_usable` pools all four usable tiers, with the terminal stop codon
    removed, ready for a codon alignment.
  - `all_tiers` holds every locus.
- `sorted/<gene_name>/functional_call_original/` holds
  `functional_complete`, `functional_partial` and `pseudogene`. This is the
  original pipeline's call, mutually exclusive.
- `sorted/suspect/` has the same layout for loci the tree did not place in
  the target clade.

### Effect (MLXIPL, 46 bird genomes, best locus per genome)

| | original defaults | `--miniprot-args "-B 15" --dedup-prefer-intact` |
|---|---|---|
| synth_ready | 6 | 17 |
| synth_ready (+ extended) | 13* | 21 |
| usable for codon analyses | 17 | 32 |

\* With the extension, but before the N checks were added.

Checks:
- The `synth_ready` CDS for *Apus apus* and *Parus major* are identical to
  their RefSeq CDS.
- Chicken (galGal6) has the RefSeq gene structure, with 4 SNPs.

### Alignment, tree and NEXUS of the mined sequences (`build_tree.sh`)

Optional last step. It uses a separate conda env: `environment_tree.yml`, with muscle, mafft, trimal,
IQ-TREE and Biopython.

```bash
conda env create -f environment_tree.yml && conda activate gene_miner_tree_env
bash build_tree.sh --reference_proteins REF.prot \
    --set SET1=OUTDIR1/sorted/GENE/tier/GENE.GENE.synth_ready.prot.fa \
    --set SET2=OUTDIR2/sorted/GENE/tier/GENE.GENE.synth_ready.prot.fa \
    -o tree_out/ --prefix GENE -t 8
```

What it does:

1. Pools the sets and gives every sequence a tree-safe name of the form `<TAG>_<species>_<locus>`.
   `name_map.tsv` maps each name back to the original header. The same locus found in two sets (same
   protein at the same coordinates) is kept once.
2. Aligns the reference proteins with MUSCLE 5.
3. Adds the candidates onto that alignment frame with `mafft --add --keeplength`. Residues that would
   be insertions relative to the references are dropped.
4. Trims with `trimal -gt 0.7 -cons 60`.
5. Runs `iqtree -m TEST -bb 1000` (ModelFinder model selection plus 1000 ultrafast bootstraps).
6. Writes `<prefix>.prot.aln_with_tree.nex`, one NEXUS file with the trimmed alignment and the tree
   (support values kept), via `scripts/make_nexus.py`.

**Rooting.** Add `--outgroup OUT.faa` to root the tree, for example with a few proteins of a paralogue
of the target gene (we used MLXIP to root MLXIPL).

- The outgroup sequences are aligned like the candidates, and IQ-TREE gets `-o <outgroup tips>`.
- `make_nexus.py --outgroup` then puts a bifurcating root on the branch between the outgroup and
  everything else. It checks that every support value stays on the same bipartition.
- The NEXUS tree is marked `[&R]` (rooted).
- Without `--outgroup` the tree is unrooted.

These settings were tuned on one gene. For a new gene, validate first:
1. Mine a few species that have their own RefSeq protein, leaving that
   protein out of the reference set.
2. Check that the `synth_ready` CDS matches RefSeq from ATG to stop.

### Bird order and family from clootl (`annotate_family.sh`, optional, birds only)

This step adds the bird order and family from the R package
[clootl](https://CRAN.R-project.org/package=clootl) to a `run_batch.sh`
output. clootl is the AVES tree of life and uses the eBird/Clements
taxonomy, so the families match the clootl tree. It needs internet and a
separate env:

```bash
conda env create -f environment_family.yml && conda activate gene_miner_family_env
Rscript -e 'install.packages("clootl", repos="https://cloud.r-project.org")'   # not on conda
bash annotate_family.sh -o OUTDIR --gene_name GENE [--taxonomy-year 2025] [--manual FIX.tsv]
```

1. `scripts/genome_taxonomy.py` gets each genome's NCBI taxid, from
   `genomes_cache/` or `datasets summary genome`. It then looks up the
   species taxid and lineage (`datasets summary taxonomy`) and writes
   `OUTDIR/taxonomy/genome_taxonomy.tsv`.
2. `scripts/clootl_family.R` matches each genome to clootl and writes
   `OUTDIR/taxonomy/genome_family.tsv`. It tries these layers in order, and
   the first hit wins:
   - the NCBI species taxid in clootl's OTT sources;
   - the exact species name;
   - an H&M, BirdLife or IOC synonym;
   - `--manual` (a two-column TSV: NCBI name, then clootl name);
   - the genus, if it occurs in only one clootl family (family only).

   `clootl_match_layer` records which layer matched. A species not in
   clootl, such as an extinct one, gets `none`.
3. `scripts/annotate_family.py` appends five columns to
   `all_species_<GENE>_summary.tsv`, every `sorted/*/*/*.summary.tsv` and
   `sorted/locus_index.tsv`: `clootl_order`, `clootl_family`,
   `clootl_family_common`, `clootl_sci_name` and `clootl_match_layer`.
   Running it again replaces these columns rather than adding them twice.
   Run it again after any rerun of `sort_sequences.py`, which writes the
   sorted tables without them.

`genome_family.tsv` also keeps NCBI's family for comparison. The two often
differ because the taxonomies differ, for example Psittaculidae (clootl)
versus Psittacidae (NCBI).

**Tested on 2,003 bird assemblies:**
- 1,827 matched by taxid, 123 by name, 23 by synonym, 1 by a manual fix and
  28 by genus only.
- One was not matched: the extinct moa *Anomalopteryx didiformis*.
- The run took about 40 s.
