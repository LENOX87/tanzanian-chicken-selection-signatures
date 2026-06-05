#!/usr/bin/env python3
"""
Candidate variant frequency pattern scoring
============================================
Scores every biallelic SNP within candidate gene signal intervals by how
closely its allele frequency distribution matches two sweep models:

  Universal (LIPE-type):  score = TZ_mean - Chinese_freq
    High when an allele is common across all four Tanzanian zones and
    rare in the Chinese reference — signature of a pan-Tanzanian sweep.

  Hot-zone (ZFHX4-type): score = Hot_mean - Highland_freq
    High when an allele is elevated in the three hot zones relative to
    the cool Southern Highlands — signature of climate-driven selection.

Where:
  TZ_mean  = mean freq across Central + Eastern + Coastal + Highland
  Hot_mean = mean freq across Central + Eastern + Coastal

Input:
    results/vep/frequencies/<gene>_<zone>.frq   (vcftools --freq output)
    Genes: LIPE, ZFHX4, AGMO, SUGCT, ADCY1

Output:
    results/vep/pattern/<gene>_universal_top30.tsv
    results/vep/pattern/<gene>_hotonly_top30.tsv

Usage:
    python pattern_scoring.py

Dependencies: Python standard library only
Author: Lenox Pius
"""

import os
import sys

# ── Config ───────────────────────────────────────────────────────────────────

FREQ_DIR = "results/vep/frequencies"
OUT_DIR  = "results/vep/pattern"
os.makedirs(OUT_DIR, exist_ok=True)

ZONES     = ["Central", "Eastern", "Coastal", "Highland", "Chinese"]
TZ_ZONES  = ["Central", "Eastern", "Coastal", "Highland"]
HOT_ZONES = ["Central", "Eastern", "Coastal"]

GENES   = ["LIPE", "ZFHX4", "AGMO", "SUGCT", "ADCY1"]
TOP_N   = 30

# ── Frequency file parser ─────────────────────────────────────────────────────

def parse_frq(path):
    """Return dict {(chrom, pos): {allele: freq}} from a vcftools .frq file."""
    d = {}
    if not os.path.exists(path):
        print(f"  WARNING: {path} not found", file=sys.stderr)
        return d
    with open(path) as fh:
        next(fh)   # skip header
        for line in fh:
            cols = line.rstrip("\n").split("\t")
            if len(cols) < 5:
                continue
            chrom, pos = cols[0], int(cols[1])
            afs = {}
            for col in cols[4:]:
                if ":" in col:
                    a, f = col.split(":")
                    try:
                        afs[a] = float(f)
                    except ValueError:
                        pass
            d[(chrom, pos)] = afs
    return d

# ── Score variants for one gene ───────────────────────────────────────────────

def score_gene(gene):
    zone_data = {z: parse_frq(f"{FREQ_DIR}/{gene}_{z}.frq") for z in ZONES}

    n = {z: len(zone_data[z]) for z in ZONES}
    print(f"  {gene}: variants per zone = {n}")

    all_pos = set()
    for z in ZONES:
        all_pos.update(zone_data[z].keys())

    rows = []
    for (chrom, pos) in sorted(all_pos):
        if not all(((chrom, pos) in zone_data[z]) for z in ZONES):
            continue
        alleles = set()
        for z in ZONES:
            alleles.update(zone_data[z][(chrom, pos)].keys())
        if len(alleles) != 2:
            continue

        for allele in sorted(alleles):
            freqs    = {z: zone_data[z][(chrom, pos)].get(allele, 0.0) for z in ZONES}
            tz_mean  = sum(freqs[z] for z in TZ_ZONES)  / len(TZ_ZONES)
            hot_mean = sum(freqs[z] for z in HOT_ZONES) / len(HOT_ZONES)
            rows.append({
                "chrom":          chrom,
                "pos":            pos,
                "allele":         allele,
                "Central":        freqs["Central"],
                "Eastern":        freqs["Eastern"],
                "Coastal":        freqs["Coastal"],
                "Highland":       freqs["Highland"],
                "Chinese":        freqs["Chinese"],
                "TZ_mean":        tz_mean,
                "Hot_mean":       hot_mean,
                "universal_score": tz_mean  - freqs["Chinese"],
                "hotonly_score":   hot_mean - freqs["Highland"],
            })
    return rows

# ── Write top-ranked variants ─────────────────────────────────────────────────

HEADER = (
    "Gene\tChrom\tPos\tAllele\tCentral\tEastern\tCoastal\t"
    "Highland\tChinese\tTZ_mean\tHot_mean\tUniversal_score\tHotOnly_score\n"
)

def write_top(rows, sort_key, outfile, gene):
    ranked = sorted(rows, key=lambda r: r[sort_key], reverse=True)
    with open(outfile, "w") as fh:
        fh.write(HEADER)
        for r in ranked[:TOP_N]:
            fh.write(
                f"{gene}\t{r['chrom']}\t{r['pos']}\t{r['allele']}\t"
                f"{r['Central']:.3f}\t{r['Eastern']:.3f}\t{r['Coastal']:.3f}\t"
                f"{r['Highland']:.3f}\t{r['Chinese']:.3f}\t"
                f"{r['TZ_mean']:.3f}\t{r['Hot_mean']:.3f}\t"
                f"{r['universal_score']:+.3f}\t{r['hotonly_score']:+.3f}\n"
            )

# ── Run for each gene ─────────────────────────────────────────────────────────

for gene in GENES:
    print(f"\n{gene}")
    rows = score_gene(gene)
    if not rows:
        print(f"  No data — skipping")
        continue

    write_top(rows, "universal_score",
              f"{OUT_DIR}/{gene}_universal_top{TOP_N}.tsv", gene)
    write_top(rows, "hotonly_score",
              f"{OUT_DIR}/{gene}_hotonly_top{TOP_N}.tsv", gene)
    print(f"  {len(rows)} allele-position pairs scored")

print("\nDone.")
