#!/usr/bin/env python3
"""
NCBI taxonomy for every genome in a mine_gene.sh / run_batch.sh output directory.

For each genome folder <outdir>/<GENE>/<label>.<accession>/ (with a summary.tsv) it gets the organism
taxid (from <outdir>/genomes_cache/<accession>.taxid.txt if present, else `datasets summary genome
accession`), then the species-level taxid and lineage from `datasets summary taxonomy taxon`.

Writes <outdir>/taxonomy/genome_taxonomy.tsv:
  accession, label, tax_id, rank, species_taxid, species_name, ncbi_genus, ncbi_family, ncbi_order

Needs the NCBI Datasets CLI (`datasets`) and internet access.

Usage: genome_taxonomy.py <outdir> <gene_name>
"""
import glob
import json
import os
import subprocess
import sys
import tempfile


def datasets_jsonl(args, ids):
    with tempfile.NamedTemporaryFile("w", suffix=".txt", delete=False) as fh:
        fh.write("\n".join(ids) + "\n")
        path = fh.name
    try:
        out = subprocess.run(["datasets"] + args + ["--inputfile", path, "--as-json-lines"],
                             check=True, capture_output=True, text=True).stdout
    finally:
        os.unlink(path)
    return [json.loads(l) for l in out.splitlines() if l.strip()]


def main():
    outdir, gene = sys.argv[1], sys.argv[2]
    genomes = []                                   # (accession, label)
    for d in sorted(glob.glob(os.path.join(outdir, gene, "*"))):
        if not glob.glob(os.path.join(d, f"*.{gene}.summary.tsv")):
            continue
        name = os.path.basename(d)
        parts = name.rsplit(".", 2)                # <label>.<GCx_123>.<version>
        acc = ".".join(parts[-2:])
        genomes.append((acc, parts[0]))
    if not genomes:
        sys.exit(f"[genome_taxonomy] ERROR: no genome folders with a summary under {outdir}/{gene}")

    taxid = {}
    for acc, _ in genomes:
        f = os.path.join(outdir, "genomes_cache", f"{acc}.taxid.txt")
        if os.path.exists(f) and open(f).read().strip():
            taxid[acc] = open(f).read().strip()
    need = [a for a, _ in genomes if a not in taxid]
    if need:
        print(f"[genome_taxonomy] datasets summary genome accession: {len(need)} genomes", file=sys.stderr)
        for i in range(0, len(need), 1000):
            for r in datasets_jsonl(["summary", "genome", "accession"], need[i:i + 1000]):
                taxid[r["accession"]] = str(r.get("organism", {}).get("tax_id", ""))
    ids = sorted({t for t in taxid.values() if t}, key=int)
    print(f"[genome_taxonomy] datasets summary taxonomy taxon: {len(ids)} taxids", file=sys.stderr)
    tax = {}
    for i in range(0, len(ids), 1000):
        for r in datasets_jsonl(["summary", "taxonomy", "taxon"], ids[i:i + 1000]):
            t = r["taxonomy"]
            c = t.get("classification", {})
            g = lambda k, f: str(c.get(k, {}).get(f, ""))
            tax[str(t["tax_id"])] = [t.get("rank", ""), g("species", "id"), g("species", "name"),
                                     g("genus", "name"), g("family", "name"), g("order", "name")]

    os.makedirs(os.path.join(outdir, "taxonomy"), exist_ok=True)
    out = os.path.join(outdir, "taxonomy", "genome_taxonomy.tsv")
    missing = 0
    with open(out, "w") as fh:
        fh.write("accession\tlabel\ttax_id\trank\tspecies_taxid\tspecies_name\tncbi_genus\tncbi_family\tncbi_order\n")
        for acc, label in genomes:
            t = taxid.get(acc, "")
            row = tax.get(t, [""] * 6)
            missing += (row[2] == "")
            fh.write("\t".join([acc, label, t] + row) + "\n")
    print(f"[genome_taxonomy] {len(genomes)} genomes -> {out} ({missing} without NCBI species)", file=sys.stderr)


if __name__ == "__main__":
    main()
