#!/usr/bin/env python3
"""
[fork] Recover full-length loci that assess_tiers.py put in asr_usable only because the assembly has
IUPAC ambiguity codes (heterozygous sites such as S = C/G) in the CDS.

Eligible: tier asr_usable from assess_tiers.py, and every synth_ready criterion met except ambiguity
(intact, ATG start, terminal stop, reference termini covered, no unexplained gap, canonical introns,
length a multiple of 3), and the CDS contains only two-base codes (R Y S W K M): no N and no
three-base code (B D H V). N runs are missing sequence and are never recovered.

Per ambiguous codon of an eligible locus:
  1. --manual FILE (gene_id, cds_pos, base, evidence; e.g. from RNA-seq): use that base.
  2. synonymous (every allele codes the same amino acid): take the allele whose codon is used most
     often for that amino acid elsewhere in the same CDS (ties: alphabetical).
  3. non-synonymous: leave the IUPAC code in place.
New tier: synth_ready if every site was resolved; synth_ready_heterozygous if a non-synonymous site
remains (its CDS keeps the code there, the protein shows X). Other loci are not changed.

Columns added to <prefix>.summary.tsv:
  tier_assess         tier given by assess_tiers.py (used as the starting point on reruns)
  n_iupac_sites       ambiguous bases in the CDS of an eligible locus
  n_iupac_nonsyn      of those, in codons whose alleles code different amino acids
  n_iupac_unresolved  left as IUPAC codes (non-synonymous, no manual base)
  iupac_sites         per site: <cds_pos>:<code>><base>(<source>) or <cds_pos>:<code>(unresolved:<aa/aa>)
It also recounts n_X as all ambiguous amino-acid letters (X, B, Z, J) and rewrites the locus's records
in <prefix>.tiers.{cds,prot}.fa. Needs no genome. Idempotent.

Usage: resolve_ambiguity.py <prefix> [--manual FILE] [--end-tol 5] [--gap-len 20] [--min-intron 60]
"""
import argparse
import csv
import itertools
import os
import re
from collections import Counter

from Bio.Data.IUPACData import ambiguous_dna_values
from Bio.Seq import Seq

TWO_BASE = set("RYSWKM")
AMB_AA = set("XBZJ")
NEW_COLS = ["tier_assess", "n_iupac_sites", "n_iupac_nonsyn", "n_iupac_unresolved", "iupac_sites"]
SITE_RE = re.compile(r"(\d+):([A-Z])")


def translate(s):
    return str(Seq(s[: len(s) // 3 * 3]).translate())


def read_fa(path):
    recs, name = [], None
    for line in open(path):
        line = line.rstrip("\n")
        if line.startswith(">"):
            recs.append([line[1:], []])
        elif recs:
            recs[-1][1].append(line)
    return [(h, "".join(s)) for h, s in recs]


def eligible(s, seq, a):
    t = lambda c: s.get(c, "")
    intact = t("internal_stops") == "0" and t("gff_frameshift") == "0" and t("gff_stopcodon") == "0"
    introns_ok = int(s["n_exons"]) <= 1 or int(s["min_intron"]) >= a.min_intron
    amb = {c for c in seq.upper() if c not in "ACGT"}
    return (intact and t("start_M") == "True" and t("end_stop") == "True"
            and int(s["ref_core_missing_N"]) <= a.end_tol and int(s["ref_core_missing_C"]) <= a.end_tol
            and int(s["max_unexplained_gap"]) < a.gap_len and t("noncanonical_splices") == "0"
            and introns_ok and len(seq) % 3 == 0 and amb and amb <= TWO_BASE)


def resolve(seq, manual):
    """Return (new_seq, n_sites, n_nonsyn, n_unresolved, sites_string)."""
    seq = list(seq.upper())
    usage = Counter(c for c in (''.join(seq[i:i + 3]) for i in range(0, len(seq) - 2, 3))
                    if set(c) <= set("ACGT"))
    sites, n_sites, n_nonsyn, n_unres = [], 0, 0, 0
    for i in range(0, len(seq) - 2, 3):
        cod = seq[i:i + 3]
        pos = [i + k for k in range(3) if cod[k] not in "ACGT"]
        if not pos:
            continue
        n_sites += len(pos)
        orig = {p: seq[p] for p in pos}
        src = {}
        for p in pos:
            if p + 1 in manual:
                seq[p] = manual[p + 1][0]
                src[p] = "manual:" + manual[p + 1][1]
        cod = seq[i:i + 3]
        alleles = ["".join(x) for x in itertools.product(*[ambiguous_dna_values[b] for b in cod])]
        aas = sorted({str(Seq(x).translate()) for x in alleles})
        orig_alleles = ["".join(x) for x in itertools.product(*[ambiguous_dna_values[orig.get(i + k, seq[i + k])]
                                                                for k in range(3)])]
        if len({str(Seq(x).translate()) for x in orig_alleles}) > 1:
            n_nonsyn += len(pos)
        if len(alleles) > 1 and len(aas) == 1:
            best = sorted(alleles, key=lambda x: (-usage[x], x))[0]
            for k in range(3):
                if seq[i + k] not in "ACGT":
                    src[i + k] = "codon_usage"
                seq[i + k] = best[k]
        for p in pos:
            if seq[p] in "ACGT":
                sites.append(f"{p + 1}:{orig[p]}>{seq[p]}({src[p]})")
            else:
                n_unres += 1
                sites.append(f"{p + 1}:{orig[p]}(unresolved:{'/'.join(aas)})")
    return "".join(seq), n_sites, n_nonsyn, n_unres, ";".join(sites)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("prefix")
    ap.add_argument("--manual")
    ap.add_argument("--end-tol", type=int, default=5)
    ap.add_argument("--gap-len", type=int, default=20)
    ap.add_argument("--min-intron", type=int, default=60)
    a = ap.parse_args()

    manual = {}
    if a.manual:
        for r in csv.DictReader(open(a.manual), delimiter="\t"):
            if not (r.get("base") or "").strip():       # template rows without a base are ignored
                continue
            manual.setdefault(r["gene_id"], {})[int(r["cds_pos"])] = (r["base"].upper(), r.get("evidence", "") or "manual")

    summ = f"{a.prefix}.summary.tsv"
    with open(summ) as fh:
        rd = csv.DictReader(fh, delimiter="\t")
        header, rows = rd.fieldnames, list(rd)
    if not header or "tier" not in header or not os.path.exists(f"{a.prefix}.tiers.cds.fa"):
        return                                          # no loci, or assess_tiers.py not run
    cds = {h.rsplit("|", 2)[0]: [h, s] for h, s in read_fa(f"{a.prefix}.tiers.cds.fa")}
    prot = {h.rsplit("|", 2)[0]: [h, s] for h, s in read_fa(f"{a.prefix}.tiers.prot.fa")}

    for s in rows:
        g = s["gene_id"]
        if s.get("tier_assess"):                        # rerun: restore the assess_tiers state
            s["tier"] = s["tier_assess"]
            if g in cds and s.get("iupac_sites"):
                q = list(cds[g][1])
                for p, code in SITE_RE.findall(s["iupac_sites"]):
                    q[int(p) - 1] = code
                cds[g][1] = "".join(q)
        s["tier_assess"] = s["tier"]
        s.update({"n_iupac_sites": 0, "n_iupac_nonsyn": 0, "n_iupac_unresolved": 0, "iupac_sites": ""})
        if g in cds:
            seq = cds[g][1]
            if s["tier"] == "asr_usable" and eligible(s, seq, a):
                new, n, nn, nu, sites = resolve(seq, manual.get(g, {}))
                s.update({"n_iupac_sites": n, "n_iupac_nonsyn": nn, "n_iupac_unresolved": nu, "iupac_sites": sites,
                          "tier": "synth_ready" if nu == 0 else "synth_ready_heterozygous"})
                seq = new
            hdr = f"{g}|{s['clade_call']}|{s['tier']}"
            if hdr != cds[g][0] or seq != cds[g][1]:
                cds[g] = [hdr, seq]
                prot[g] = [hdr, translate(seq)]
            s["n_X"] = sum(c in AMB_AA for c in prot[g][1])

    for path, d in ((f"{a.prefix}.tiers.cds.fa", cds), (f"{a.prefix}.tiers.prot.fa", prot)):
        with open(path + ".tmp", "w") as out:
            for h, q in d.values():
                out.write(f">{h}\n{q}\n")
        os.replace(path + ".tmp", path)
    cols = [c for c in header if c not in NEW_COLS]
    cols = cols[: cols.index("tier")] + ["tier_assess"] + cols[cols.index("tier"):] + NEW_COLS[1:]
    with open(summ + ".tmp", "w") as out:
        out.write("\t".join(cols) + "\n")
        for s in rows:
            out.write("\t".join(str(s.get(c, "")) for c in cols) + "\n")
    os.replace(summ + ".tmp", summ)


if __name__ == "__main__":
    main()
