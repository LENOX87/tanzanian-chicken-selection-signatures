#!/usr/bin/env python3
"""
XP-EHH normalised output processing
=====================================
Reads normalised XP-EHH scores (.xpehh.out.norm), extracts candidate SNPs
(top/bottom 1% normxpehh), assigns selection direction from the sign of the
score, and collapses adjacent candidates into regions.

Input:
    results/xpehh/<comparison>_chr*.xpehh.out.norm

Output:
    results/xpehh_results/<comparison>_xpehh_regions.tsv

Usage:
    python process_xpehh.py

Dependencies: pandas, glob
Author: Lenox Pius
"""

import os
import glob
import pandas as pd

# ── Config ───────────────────────────────────────────────────────────────────

XP_DIR  = "results/xpehh"
OUT_DIR = "results/xpehh_results"
os.makedirs(OUT_DIR, exist_ok=True)

COMPARISONS = [
    "Central_vs_Eastern",  "Central_vs_Coastal",  "Central_vs_Highland",
    "Coastal_vs_Eastern",  "Coastal_vs_Highland",  "Eastern_vs_Highland",
    "Coastal_vs_Chinese",  "Eastern_vs_Chinese",
    "Highland_vs_Chinese", "Central_vs_Chinese",
]

GAP     = 20_000   # merge candidate SNPs within this distance (bp)
TOP_PCT = 0.01     # top/bottom fraction for candidate threshold

# ── Process ───────────────────────────────────────────────────────────────────

print(f"{'Comparison':<30} {'SNPs':>10} {'Thr+':>8} {'Thr-':>8} {'Cands':>8} {'Regions':>8}")
print("-" * 78)

for comp in COMPARISONS:
    files = glob.glob(f"{XP_DIR}/{comp}_chr*.xpehh.out.norm")
    if not files:
        continue

    df = pd.concat([pd.read_csv(f, sep="\t", index_col=0) for f in files])
    df["CHROM"] = df.index.map(lambda x: x.rsplit("_", 1)[0])
    df["POS"]   = df["pos"]
    df = df.sort_values(["CHROM", "POS"]).dropna(subset=["normxpehh"]).reset_index(drop=True)

    thr_hi = df["normxpehh"].quantile(1 - TOP_PCT)
    thr_lo = df["normxpehh"].quantile(TOP_PCT)
    cands  = df[(df["normxpehh"] >= thr_hi) | (df["normxpehh"] <= thr_lo)].copy()

    pop1, pop2 = comp.split("_vs_")
    cands["direction"] = cands["normxpehh"].apply(
        lambda x: f"{pop1} selected" if x > 0 else f"{pop2} selected"
    )

    # Collapse adjacent candidates into regions
    regions = []
    cur = None
    for _, row in cands.iterrows():
        if cur is None:
            cur = {"CHROM": row["CHROM"], "START": row["POS"], "END": row["POS"],
                   "best_score": row["normxpehh"], "direction": row["direction"], "n_snps": 1}
        elif row["CHROM"] == cur["CHROM"] and row["POS"] - cur["END"] <= GAP:
            cur["END"] = row["POS"]
            if abs(row["normxpehh"]) > abs(cur["best_score"]):
                cur["best_score"] = row["normxpehh"]
                cur["direction"]  = row["direction"]
            cur["n_snps"] += 1
        else:
            regions.append(cur)
            cur = {"CHROM": row["CHROM"], "START": row["POS"], "END": row["POS"],
                   "best_score": row["normxpehh"], "direction": row["direction"], "n_snps": 1}
    if cur:
        regions.append(cur)

    reg_df = pd.DataFrame(regions)
    reg_df["SIZE_kb"]    = ((reg_df["END"] - reg_df["START"]) / 1000).round(1)
    reg_df["Comparison"] = comp
    reg_df.to_csv(f"{OUT_DIR}/{comp}_xpehh_regions.tsv", sep="\t", index=False)

    print(f"{comp:<30} {len(df):>10,} {thr_hi:>8.3f} {thr_lo:>8.3f} "
          f"{len(cands):>8,} {len(reg_df):>8,}")

print("\nDone.")
