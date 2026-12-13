#!/usr/bin/env python3
"""
Collect per-genome mine_gene.sh output sequences into one file per category, keeping the
fork's usability tiers and the original pipeline's functional call in separate folders:

    <outdir>/<group>/tier/                       [fork] usability tiers (scripts/assess_tiers.py)
        <GENE>.<group>.synth_ready.*             tier synth_ready (CDS as predicted, ATG..stop)
        <GENE>.<group>.synth_ready_extended.*    tier synth_ready_extended (CDS incl. the in-frame extension)
        <GENE>.<group>.synth_ready_heterozygous.*  tier synth_ready_heterozygous (full length, IUPAC code
                                                 kept at amino-acid-changing heterozygous sites)
        <GENE>.<group>.asr_usable.*              POOLED: synth_ready + synth_ready_extended +
                                                 synth_ready_heterozygous + asr_usable;
                                                 terminal stop codon removed (for HyPhy/FastML)
        <GENE>.<group>.not_usable.*              tier not_usable
        <GENE>.<group>.all_tiers.*               every locus, regardless of tier
    <outdir>/<group>/functional_call_original/   original pipeline (finalize_report.py functional_call)
        <GENE>.<group>.functional_complete.*
        <GENE>.<group>.functional_partial.*
        <GENE>.<group>.pseudogene.*
    <outdir>/locus_index.tsv                     every locus -> the files it is in
    <outdir>/README.md                           what each file holds and which files overlap

<group> is <GENE> (clade_call == GENE) or "suspect" (OUTGROUP_SUSPECT / AMBIGUOUS(...) / NOT_IN_TREE).
Each category has .cds.fa, .prot.fa and .summary.tsv (the matching rows of the per-genome summary.tsv).
tier/ is written only if the per-genome outputs have *.tiers.{cds,prot}.fa.

Usage:
    sort_sequences.py <results_dir> <gene_name> [--calls functional_complete functional_partial pseudogene]
                      [--outdir DIR]
"""
import argparse
import glob
import os
import sys

from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

TIERS = ["synth_ready", "synth_ready_extended", "synth_ready_heterozygous", "asr_usable", "not_usable",
         "all_tiers"]
# which per-locus tiers go into each tier file
TIER_MEMBERS = {"synth_ready": {"synth_ready"},
                "synth_ready_extended": {"synth_ready_extended"},
                "synth_ready_heterozygous": {"synth_ready_heterozygous"},
                "asr_usable": {"asr_usable", "synth_ready", "synth_ready_extended", "synth_ready_heterozygous"},
                "not_usable": {"not_usable"},
                "all_tiers": None}  # None = every locus


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("results_dir")
    ap.add_argument("gene_name")
    ap.add_argument("--calls", nargs="+", default=["functional_complete", "functional_partial", "pseudogene"])
    ap.add_argument("--outdir", default=None, help="default: <results_dir>/sorted")
    args = ap.parse_args()

    gene = args.gene_name
    outdir = args.outdir or os.path.join(args.results_dir, "sorted")
    gene_dir = os.path.join(args.results_dir, gene)

    def group_of(clade_call):
        return gene if clade_call == gene else "suspect"

    # summary rows, keyed by gene_id (= FASTA header minus the |clade|call suffix)
    header_cols, rows = None, {}
    for f in sorted(glob.glob(os.path.join(gene_dir, "*", f"*.{gene}.summary.tsv"))):
        with open(f) as fh:
            first = fh.readline().rstrip("\n")
            if not first:
                continue
            header_cols = first.split("\t")
            for line in fh:
                vals = line.rstrip("\n").split("\t")
                rows[vals[0]] = vals

    buckets = {}  # (sub, category, group) -> {"cds": [...], "prot": [...], "rows": [...]}

    def add(sub, cat, group, kind, rec, gene_id):
        b = buckets.setdefault((sub, cat, group), {"cds": [], "prot": [], "rows": []})
        b[kind].append(rec)
        if kind == "cds":
            b["rows"].append(rows[gene_id])

    # original pipeline: functional_call (main + ambiguous FASTA pairs)
    for kind in ("cds", "prot"):
        for f in sorted(glob.glob(os.path.join(gene_dir, "*", f"*.{gene}*.{kind}.fa"))):
            if f.endswith(f".tiers.{kind}.fa"):
                continue
            for rec in SeqIO.parse(f, "fasta"):
                parts = rec.id.split("|")
                gene_id, clade_call, call = "|".join(parts[:-2]), parts[-2], parts[-1]
                if call in args.calls:
                    add("functional_call_original", call, group_of(clade_call), kind, rec, gene_id)

    # fork: usability tiers
    have_tiers = False
    for kind in ("cds", "prot"):
        for f in sorted(glob.glob(os.path.join(gene_dir, "*", f"*.{gene}.tiers.{kind}.fa"))):
            have_tiers = True
            for rec in SeqIO.parse(f, "fasta"):
                parts = rec.id.split("|")
                gene_id, clade_call, tier = "|".join(parts[:-2]), parts[-2], parts[-1]
                for cat, members in TIER_MEMBERS.items():
                    if members is not None and tier not in members:
                        continue
                    r = rec
                    if cat == "asr_usable":
                        seq = str(rec.seq)
                        if kind == "cds" and seq[-3:].upper() in ("TAA", "TAG", "TGA"):
                            seq = seq[:-3]
                        if kind == "prot":
                            seq = seq.rstrip("*")
                        r = SeqRecord(Seq(seq), id=rec.id, description="")
                    add("tier", cat, group_of(clade_call), kind, r, gene_id)

    layout = [("functional_call_original", list(args.calls))]
    if have_tiers:
        layout.insert(0, ("tier", TIERS))
    counts, member = {}, {}
    for group in (gene, "suspect"):
        for sub, cats in layout:
            d = os.path.join(outdir, group, sub)
            os.makedirs(d, exist_ok=True)
            for cat in cats:
                b = buckets.get((sub, cat, group), {"cds": [], "prot": [], "rows": []})
                prefix = os.path.join(d, f"{gene}.{group}.{cat}")
                for kind in ("cds", "prot"):
                    SeqIO.write(b[kind], f"{prefix}.{kind}.fa", "fasta-2line")
                with open(f"{prefix}.summary.tsv", "w") as out:
                    out.write("\t".join(header_cols) + "\n")
                    for r in b["rows"]:
                        out.write("\t".join(r) + "\n")
                counts[(group, sub, cat)] = len(b["cds"])
                for rec in b["cds"]:
                    member.setdefault("|".join(rec.id.split("|")[:-2]), []).append(
                        f"{group}/{sub}/{gene}.{group}.{cat}.cds.fa")
                print(f"[sort] {group}/{sub}/{cat}: {len(b['cds'])} cds, {len(b['prot'])} prot", file=sys.stderr)

    # locus index: every locus in the summaries -> the files it is in
    col = {c: i for i, c in enumerate(header_cols)}
    with open(os.path.join(outdir, "locus_index.tsv"), "w") as out:
        out.write("gene_id\tclade_call\ttier\tfunctional_call\tgroup\ttier_files\tfunctional_call_file\n")
        for gid, vals in rows.items():
            m = member.get(gid, [])
            g = lambda c: vals[col[c]] if c in col else ""
            out.write("\t".join([gid, g("clade_call"), g("tier"), g("functional_call"), group_of(g("clade_call")),
                                 ";".join(x for x in m if "/tier/" in x),
                                 ";".join(x for x in m if "/functional_call_original/" in x)]) + "\n")

    write_readme(outdir, gene, counts, have_tiers, args.calls)


def write_readme(outdir, gene, counts, have_tiers, calls):
    def n(group, sub, cat):
        return counts.get((group, sub, cat), 0)

    lines = [f"# sorted/: {gene} loci pooled across all genomes", "",
             "Written by `scripts/sort_sequences.py`. Loci are split by tree call: "
             f"`{gene}/` holds loci the tree placed in {gene}, and `suspect/` holds `OUTGROUP_SUSPECT`, "
             "`AMBIGUOUS(...)` and `NOT_IN_TREE` loci. Within each, two **independent** classifications are "
             "kept in separate folders:", "",
             "- `tier/` holds the fork's usability tiers (`scripts/assess_tiers.py`). Use these for synthesis "
             "or ASR.",
             "- `functional_call_original/` holds the original pipeline's `functional_call` "
             "(`scripts/finalize_report.py`). It is a call on the miniprot gene model alone, made before any "
             "tier check.", "",
             "Each category has `.cds.fa`, `.prot.fa` and `.summary.tsv`, the last holding the matching rows "
             "of the per-genome `summary.tsv`. To find a locus, look up its `gene_id` in `locus_index.tsv`.",
             "", "## Files and counts", "",
             f"| File | `{gene}` | `suspect` |", "|---|---|---|"]
    for sub, cats in ([("tier", TIERS)] if have_tiers else []) + [("functional_call_original", calls)]:
        for cat in cats:
            lines.append(f"| `{sub}/{gene}.<group>.{cat}.*` | {n(gene, sub, cat):,} | {n('suspect', sub, cat):,} |")
    lines += ["", "## Which files overlap", ""]
    if have_tiers:
        lines += ["**`tier/`:**", "",
                  "- `synth_ready`, `synth_ready_extended`, `synth_ready_heterozygous` and `not_usable` are "
                  "**mutually exclusive**.",
                  "- `asr_usable` is **pooled**. It holds all of `synth_ready`, `synth_ready_extended` and "
                  "`synth_ready_heterozygous`, "
                  "plus the partial models that pass the ASR checks: no internal stop or frameshift, and ≥ 50% "
                  "of the reference core covered. Its CDS have the terminal stop codon removed, for codon "
                  "alignment.",
                  "- `asr_usable` and `not_usable` do not overlap. Together they hold every locus, which is the "
                  "content of `all_tiers`.", "",
                  "Each locus is therefore in `all_tiers` plus one or two other tier files:", "",
                  "| Locus tier | Files it is in |", "|---|---|",
                  "| `synth_ready` | `synth_ready`, `asr_usable`, `all_tiers` |",
                  "| `synth_ready_extended` | `synth_ready_extended`, `asr_usable`, `all_tiers` |",
                  "| `synth_ready_heterozygous` | `synth_ready_heterozygous`, `asr_usable`, `all_tiers` |",
                  "| `asr_usable` (partial) | `asr_usable`, `all_tiers` |",
                  "| `not_usable` | `not_usable`, `all_tiers` |", ""]
    lines += ["**`functional_call_original/`:** the files are mutually exclusive, one per `functional_call`.", "",
              "**Between the two folders:** they classify the same loci in two ways. `functional_complete` is "
              "not the same as `synth_ready`: it does not require an ATG, a stop codon or N-free sequence.", "",
              "## Sequence versions", "",
              "- **Stop codon:** `synth_ready*`, `not_usable` and `all_tiers` CDS keep their stop codon (if "
              "any). `asr_usable` CDS do not.",
              "- **Extension:** in `tier/`, `synth_ready_extended` CDS include the in-frame extension. "
              "`functional_call_original/` has miniprot's unextended model.",
              "- **Heterozygous sites** (`scripts/resolve_ambiguity.py`): in `tier/`, IUPAC two-base codes at "
              "synonymous sites are resolved to the codon the same CDS uses most (or a `--iupac-manual` base); "
              "codes at amino-acid-changing sites stay in `synth_ready_heterozygous` (protein `X`). Every "
              "change is listed in the summary column `iupac_sites`. `functional_call_original/` keeps the "
              "assembly's codes.",
              "- **Proteins:** each is the translation of its CDS up to the first stop codon, so a broken model "
              "has a short protein.", "",
              "## locus_index.tsv", "",
              "| Column | Meaning |", "|---|---|",
              "| `gene_id` | Locus ID, as in `summary.tsv` and the FASTA headers |",
              "| `clade_call`, `tier`, `functional_call` | As in `summary.tsv` |",
              f"| `group` | `{gene}` or `suspect` |",
              "| `tier_files` | The `tier/` CDS files holding the locus, separated by `;` |",
              "| `functional_call_file` | The `functional_call_original/` CDS file holding the locus |", ""]
    with open(os.path.join(outdir, "README.md"), "w") as fh:
        fh.write("\n".join(lines))


if __name__ == "__main__":
    main()
