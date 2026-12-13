#!/usr/bin/env bash
# download_genome.sh - download an NCBI genome (GCA or GCF accession) and resolve its organism
# name, with no dependency on a pre-fetched assembly_summary.txt.
#
# Usage: download_genome.sh <accession> <outdir> [datasets|curl]
#
# Method (3rd argument, default "datasets"):
#   datasets  [fork] NCBI Datasets CLI: `datasets summary genome accession` for the organism
#             name and taxid, `datasets download genome accession --include genome` for the FASTA.
#             The zip is tested (unzip -t) and the download retried up to 3 times. If `datasets`
#             is not on PATH or still fails, the script falls back to curl.
#   curl      the original method: resolve the FTP directory from the NCBI FTP listing, read the
#             assembly report, download *_genomic.fna.gz.
#
# Also writes <outdir>/<accession>.taxid.txt (organism taxid; used by annotate_family.sh).
#
# On success prints two lines to stdout:
#   line 1: resolved species name (spaces -> underscores, parenthetical
#           common name / strain info stripped)
#   line 2: path to the downloaded genome FASTA
set -euo pipefail

ACCESSION="$1"
OUTDIR="$2"
METHOD="${3:-datasets}"

mkdir -p "$OUTDIR"
GENOME_FA="${OUTDIR}/${ACCESSION}.fa"
REPORT="${OUTDIR}/${ACCESSION}.assembly_report.txt"
SUMMARY_JSON="${OUTDIR}/${ACCESSION}.datasets_summary.json"
TAXID_FILE="${OUTDIR}/${ACCESSION}.taxid.txt"

log() { echo "[download_genome] $*" >&2; }

PREFIX="${ACCESSION%%_*}"                      # GCA or GCF
if [[ "$PREFIX" != "GCA" && "$PREFIX" != "GCF" ]]; then
    echo "[download_genome] ERROR: accession must start with GCA_ or GCF_, got: $ACCESSION" >&2
    exit 1
fi

clean_name() { sed -E 's/\s*\([^)]*\)\s*$//; s/ /_/g'; }

############################################
# datasets (default)
############################################
via_datasets() {
    command -v datasets >/dev/null 2>&1 || { log "datasets not on PATH"; return 1; }
    if [[ ! -s "$SUMMARY_JSON" ]]; then
        log "datasets summary genome accession $ACCESSION"
        datasets summary genome accession "$ACCESSION" --as-json-lines > "${SUMMARY_JSON}.tmp" 2>/dev/null \
            || { rm -f "${SUMMARY_JSON}.tmp"; return 1; }
        [[ -s "${SUMMARY_JSON}.tmp" ]] || { rm -f "${SUMMARY_JSON}.tmp"; log "no datasets record for $ACCESSION"; return 1; }
        mv "${SUMMARY_JSON}.tmp" "$SUMMARY_JSON"
    fi
    read -r SPECIES TAXID < <(python3 - "$SUMMARY_JSON" "$ACCESSION" <<'PY'
import json, sys
recs = [json.loads(l) for l in open(sys.argv[1]) if l.strip()]
r = next((x for x in recs if x.get("accession") == sys.argv[2]), recs[0])
o = r.get("organism", {})
print(o.get("organism_name", "").replace(" ", "\x01"), o.get("tax_id", ""))
PY
)
    SPECIES=$(echo "${SPECIES//$'\x01'/ }" | clean_name)
    [[ -n "$SPECIES" ]] || { log "could not read organism name from $SUMMARY_JSON"; return 1; }
    [[ -n "$TAXID" ]] && echo "$TAXID" > "$TAXID_FILE"

    if [[ -s "$GENOME_FA" ]]; then
        log "$GENOME_FA already exists, skipping download"
        return 0
    fi
    local zip="${OUTDIR}/${ACCESSION}.datasets.zip" ok=0
    for attempt in 1 2 3; do
        log "datasets download genome accession $ACCESSION (attempt $attempt)"
        rm -f "$zip"
        if datasets download genome accession "$ACCESSION" --include genome --filename "$zip" \
               --no-progressbar >&2 && unzip -tq "$zip" >/dev/null 2>&1; then
            ok=1; break
        fi
        log "download failed or zip failed its integrity test"
        sleep $((attempt * 10))
    done
    [[ "$ok" -eq 1 ]] || { rm -f "$zip"; return 1; }
    local member
    member=$(unzip -Z1 "$zip" | grep -E "ncbi_dataset/data/${ACCESSION}/.*_genomic\.fna$" | head -1)
    [[ -n "$member" ]] || { log "no genomic FASTA in $zip"; rm -f "$zip"; return 1; }
    unzip -p "$zip" "$member" > "${GENOME_FA}.tmp"
    rm -f "$zip"
    [[ -s "${GENOME_FA}.tmp" ]] || { rm -f "${GENOME_FA}.tmp"; return 1; }
    mv "${GENOME_FA}.tmp" "$GENOME_FA"
    log "Done: $GENOME_FA"
}

############################################
# curl (original method; fallback)
############################################
via_curl() {
    local REST="${ACCESSION#*_}" DIGITS P1 P2 P3 PARENT_URL LISTING ASM_DIR BASE_URL
    DIGITS="${REST%%.*}"
    P1="${DIGITS:0:3}"; P2="${DIGITS:3:3}"; P3="${DIGITS:6:3}"
    PARENT_URL="https://ftp.ncbi.nlm.nih.gov/genomes/all/${PREFIX}/${P1}/${P2}/${P3}/"

    if [[ ! -s "$REPORT" ]]; then
        log "Resolving FTP directory for $ACCESSION from $PARENT_URL"
        LISTING=$(curl -sL --retry 3 --max-time 60 "$PARENT_URL")
        ASM_DIR=$(echo "$LISTING" | grep -oP "href=\"\K${ACCESSION}_[^\"/]+(?=/)" | head -1)
        if [[ -z "$ASM_DIR" ]]; then
            echo "[download_genome] ERROR: could not find a directory for $ACCESSION under $PARENT_URL" >&2
            exit 1
        fi
        BASE_URL="${PARENT_URL}${ASM_DIR}/"
        log "Resolved assembly directory: $BASE_URL"

        curl -sL --retry 3 --max-time 60 "${BASE_URL}${ASM_DIR}_assembly_report.txt" -o "$REPORT"
        echo "$BASE_URL" > "${OUTDIR}/${ACCESSION}.ftp_dir.txt"
    else
        log "Reusing cached assembly report: $REPORT"
        BASE_URL=$(cat "${OUTDIR}/${ACCESSION}.ftp_dir.txt")
        ASM_DIR=$(basename "$BASE_URL")
    fi

    SPECIES=$(grep -m1 "^# Organism name:" "$REPORT" | sed -E 's/^# Organism name:\s*//' | clean_name)
    if [[ -z "$SPECIES" ]]; then
        echo "[download_genome] ERROR: could not parse organism name from $REPORT" >&2
        exit 1
    fi
    TAXID=$(grep -m1 "^# Taxid:" "$REPORT" | sed -E 's/^# Taxid:\s*//; s/\s+$//')
    [[ -n "$TAXID" ]] && echo "$TAXID" > "$TAXID_FILE"

    if [[ -s "$GENOME_FA" ]]; then
        log "$GENOME_FA already exists, skipping download"
    else
        GENOME_URL="${BASE_URL}${ASM_DIR}_genomic.fna.gz"
        GENOME_GZ="${OUTDIR}/${ACCESSION}.fna.gz"
        log "Downloading $GENOME_URL"
        curl -sL --retry 3 --max-time 1800 "$GENOME_URL" -o "$GENOME_GZ"
        if [[ ! -s "$GENOME_GZ" ]] || ! gzip -t "$GENOME_GZ" 2>/dev/null; then
            echo "[download_genome] ERROR: download failed, empty or truncated file for $ACCESSION" >&2
            rm -f "$GENOME_GZ"
            exit 1
        fi
        gunzip -c "$GENOME_GZ" > "$GENOME_FA"
        rm -f "$GENOME_GZ"
        log "Done: $GENOME_FA"
    fi
}

SPECIES=""; TAXID=""
case "$METHOD" in
    datasets)
        if ! via_datasets; then
            log "datasets failed for $ACCESSION; falling back to curl"
            SPECIES=""; TAXID=""
            via_curl
        fi ;;
    curl) via_curl ;;
    *) echo "[download_genome] ERROR: method must be datasets or curl, got: $METHOD" >&2; exit 1 ;;
esac

echo "$SPECIES"
echo "$GENOME_FA"
