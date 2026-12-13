#!/usr/bin/env bash
# annotate_family.sh - [fork] optional, birds only: add the bird order and family from the R package
# clootl (AVES tree of life, eBird/Clements taxonomy) to a run_batch.sh output directory.
#
# Usage:
#   annotate_family.sh -o OUTDIR --gene_name GENE [--taxonomy-year 2025] [--manual FILE]
#
# Steps:
#   1. scripts/genome_taxonomy.py  NCBI taxonomy per genome (datasets) -> OUTDIR/taxonomy/genome_taxonomy.tsv
#   2. scripts/clootl_family.R     clootl order/family per genome       -> OUTDIR/taxonomy/genome_family.tsv
#   3. scripts/annotate_family.py  add the clootl columns to all_species_<GENE>_summary.tsv,
#                                  sorted/*/*/*.summary.tsv and sorted/locus_index.tsv
#
# --manual FILE: tab-separated NCBI species name <TAB> clootl SCI_NAME, for hand-checked cases.
# Needs internet (step 1) and the env in environment_family.yml plus the clootl R package (see README).
# Run it after run_batch.sh, and again after any rerun of scripts/sort_sequences.py.
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
OUTDIR=""; GENE_NAME=""; YEAR=2025; MANUAL=""

while [[ $# -gt 0 ]]; do
    case "$1" in
        -o|--outdir) OUTDIR="$2"; shift 2 ;;
        --gene_name) GENE_NAME="$2"; shift 2 ;;
        --taxonomy-year) YEAR="$2"; shift 2 ;;
        --manual) MANUAL="$2"; shift 2 ;;
        -h|--help) sed -n '2,18p' "$0"; exit 0 ;;
        *) echo "Unknown option: $1" >&2; exit 1 ;;
    esac
done
if [[ -z "$OUTDIR" || -z "$GENE_NAME" ]]; then
    echo "ERROR: -o/--outdir and --gene_name are required" >&2; exit 1
fi
for tool in datasets Rscript python3; do
    command -v "$tool" >/dev/null 2>&1 || { echo "ERROR: $tool not on PATH (see environment_family.yml)" >&2; exit 1; }
done
Rscript -e 'suppressPackageStartupMessages(library(clootl))' >/dev/null 2>&1 || {
    echo "ERROR: R package clootl is not installed. Run: Rscript -e 'install.packages(\"clootl\", repos=\"https://cloud.r-project.org\")'" >&2
    exit 1; }

echo "[family] 1/3 NCBI taxonomy" >&2
python3 "${SCRIPT_DIR}/scripts/genome_taxonomy.py" "$OUTDIR" "$GENE_NAME"
echo "[family] 2/3 clootl order and family (taxonomy year ${YEAR})" >&2
Rscript "${SCRIPT_DIR}/scripts/clootl_family.R" "${OUTDIR}/taxonomy/genome_taxonomy.tsv" \
    "${OUTDIR}/taxonomy/genome_family.tsv" "$YEAR" "$MANUAL"
echo "[family] 3/3 annotating tables" >&2
python3 "${SCRIPT_DIR}/scripts/annotate_family.py" "$OUTDIR" "$GENE_NAME"
echo "[family] Done. Per-genome table: ${OUTDIR}/taxonomy/genome_family.tsv" >&2
