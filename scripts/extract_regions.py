#!/usr/bin/env python3
"""
[fork] Save the genomic region (gene span +- --flank bp) of every final locus while the genome is still
on disk, and measure assembly gaps (N runs) in each locus's exons, introns and flanks.

Inputs : <prefix>.summary.tsv (gene_id = <label>|<acc>|<contig>:<start>-<end>(<strand>), 1-based,
         final tier from assess_tiers.py / resolve_ambiguity.py), the genome FASTA, and the miniprot GFF
         (CDS rows with Parent=<mrna_id>; tmp/raw.gff).
Outputs: <prefix>.regions.plus.fa           region as on the contig (+ strand)
         <prefix>.regions.gene_oriented.fa  reverse-complemented for - strand genes (reads 5'->3')
         <prefix>.regions.tsv               one row per locus (columns below)
FASTA header: <label>|<acc>|<contig>:<region_start>-<region_end>|gene=<start>-<end>(<strand>)|<clade>|<tier>|<plus|gene_oriented>

regions.tsv columns: gene_id, mrna_id, clade_call, tier, contig, contig_len, gene_start, gene_end, strand,
region_start, region_end, region_len, clipped_at_contig_start, clipped_at_contig_end, n_exons_gff,
n_gap_runs_in_gene_span, exons_with_gap (numbered 5'->3' in gene order), gap_bp_in_exons,
n_gap_runs_in_introns, gap_bp_in_introns, n_gap_runs_in_flanks.

Usage: extract_regions.py <prefix> <genome.fa> <raw.gff> [--flank 5000]
"""
import argparse
import csv
import os
import re

from Bio import SeqIO

COMP = str.maketrans("ACGTRYKMBVDHNacgtrykmbvdhn", "TGCAYRMKVBHDNtgcayrmkvbhdn")
GID = re.compile(r"(.+)\|(.+)\|(.+):(\d+)-(\d+)\(([+-])\)$")
COLS = ["gene_id", "mrna_id", "clade_call", "tier", "contig", "contig_len", "gene_start", "gene_end", "strand",
        "region_start", "region_end", "region_len", "clipped_at_contig_start", "clipped_at_contig_end",
        "n_exons_gff", "n_gap_runs_in_gene_span", "exons_with_gap", "gap_bp_in_exons", "n_gap_runs_in_introns",
        "gap_bp_in_introns", "n_gap_runs_in_flanks"]


def overlap(a, b, x, y):
    return max(0, min(b, y) - max(a, x) + 1)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("prefix")
    ap.add_argument("genome")
    ap.add_argument("gff")
    ap.add_argument("--flank", type=int, default=5000)
    a = ap.parse_args()

    summ = f"{a.prefix}.summary.tsv"
    if not os.path.exists(summ) or os.path.getsize(summ) == 0:
        return
    rows = list(csv.DictReader(open(summ), delimiter="\t"))
    if not rows:
        return
    cds = {}
    if os.path.exists(a.gff):
        for line in open(a.gff):
            f = line.rstrip("\n").split("\t")
            if len(f) == 9 and f[2] == "CDS":
                m = re.search(r"Parent=([^;]+)", f[8])
                if m:
                    cds.setdefault(m.group(1), []).append((int(f[3]), int(f[4])))
    genome = SeqIO.index(a.genome, "fasta")

    plus, ori, tab = [], [], []
    for r in rows:
        m = GID.match(r["gene_id"])
        label, acc, contig = m.group(1), m.group(2), m.group(3)
        gs, ge, strand = int(m.group(4)), int(m.group(5)), m.group(6)
        rec = genome[contig]
        clen = len(rec)
        rs, re_ = max(1, gs - a.flank), min(clen, ge + a.flank)
        seq = str(rec.seq[rs - 1:re_]).upper()
        oseq = seq.translate(COMP)[::-1] if strand == "-" else seq
        ex = sorted(cds.get(r["mrna_id"], []))
        order = ex if strand == "+" else ex[::-1]
        nruns = [(mm.start() + rs, mm.end() + rs - 1) for mm in re.finditer("N+", seq)]
        ex_hit, ex_nbp, intr_runs, intr_nbp, flank_runs, span_runs = [], 0, 0, 0, 0, 0
        for x0, y0 in nruns:
            if overlap(x0, y0, gs, ge):
                span_runs += 1
            hit = [k + 1 for k, (x, y) in enumerate(order) if overlap(x0, y0, x, y)]
            if hit:
                ex_hit += hit
                ex_nbp += sum(overlap(x0, y0, x, y) for x, y in ex)
            elif overlap(x0, y0, gs, ge):
                intr_runs += 1
                intr_nbp += overlap(x0, y0, gs, ge)
            else:
                flank_runs += 1
        hdr = f"{label}|{acc}|{contig}:{rs}-{re_}|gene={gs}-{ge}({strand})|{r['clade_call']}|{r['tier']}"
        plus.append(f">{hdr}|plus\n{seq}\n")
        ori.append(f">{hdr}|gene_oriented\n{oseq}\n")
        tab.append([r["gene_id"], r["mrna_id"], r["clade_call"], r["tier"], contig, clen, gs, ge, strand,
                    rs, re_, len(seq), "yes" if rs == 1 and gs - a.flank < 1 else "",
                    "yes" if ge + a.flank > clen else "", len(ex), span_runs,
                    ",".join(str(k) for k in sorted(set(ex_hit))), ex_nbp, intr_runs, intr_nbp, flank_runs])
    genome.close()

    for suffix, data in (("plus.fa", plus), ("gene_oriented.fa", ori)):
        with open(f"{a.prefix}.regions.{suffix}", "w") as fh:
            fh.write("".join(data))
    with open(f"{a.prefix}.regions.tsv", "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(COLS)
        w.writerows(tab)


if __name__ == "__main__":
    main()
