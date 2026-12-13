#!/usr/bin/env python3
"""
Append the clootl family columns (from <outdir>/taxonomy/genome_family.tsv, written by clootl_family.R)
to the batch tables, joined on the `accession` column:

  <outdir>/all_species_<GENE>_summary.tsv
  <outdir>/sorted/*/*/*.summary.tsv
  <outdir>/sorted/locus_index.tsv          (joined via the accession inside gene_id)

Added columns: clootl_order, clootl_family, clootl_family_common, clootl_sci_name, clootl_match_layer.
Idempotent: earlier copies of these columns are replaced, not duplicated. Run it again after
sort_sequences.py, which rewrites the sorted tables without them.

Usage: annotate_family.py <outdir> <gene_name>
"""
import csv
import glob
import os
import sys

COLS = ["clootl_order", "clootl_family", "clootl_family_common", "clootl_sci_name", "clootl_match_layer"]


def rewrite(path, fam):
    with open(path, newline="") as fh:
        rd = csv.reader(fh, delimiter="\t")
        try:
            header = next(rd)
        except StopIteration:
            return 0, 0
        rows = list(rd)
    keep = [i for i, c in enumerate(header) if c not in COLS]
    if "accession" in header:
        key = lambda r: r[header.index("accession")]
    else:                                              # locus_index.tsv: accession is the 2nd gene_id field
        key = lambda r: r[header.index("gene_id")].split("|")[1]
    unmatched = 0
    tmp = path + ".tmp"
    with open(tmp, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow([header[i] for i in keep] + COLS)
        for r in rows:
            f = fam.get(key(r))
            unmatched += f is None
            w.writerow([r[i] for i in keep] + ([f[c] for c in COLS] if f else [""] * len(COLS)))
    os.replace(tmp, path)
    return len(rows), unmatched


def main():
    outdir, gene = sys.argv[1], sys.argv[2]
    fam = {r["accession"]: r for r in csv.DictReader(
        open(os.path.join(outdir, "taxonomy", "genome_family.tsv")), delimiter="\t")}
    files = [os.path.join(outdir, f"all_species_{gene}_summary.tsv")]
    files += sorted(glob.glob(os.path.join(outdir, "sorted", "*", "*", "*.summary.tsv")))
    files += [os.path.join(outdir, "sorted", "locus_index.tsv")]
    bad = 0
    for f in files:
        if not os.path.exists(f):
            continue
        n, u = rewrite(f, fam)
        bad += u
        print(f"[annotate_family] {os.path.relpath(f, outdir)}: {n} rows, {u} without a genome match",
              file=sys.stderr)
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
