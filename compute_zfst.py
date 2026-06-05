#!/usr/bin/env python3
"""
ZFst computation and candidate extraction
=========================================
Reads raw VCFtools FST output (.windowed.weir.fst), combines chromosomes,
Z-standardises genome-wide per comparison, and extracts the top 1% as
candidate windows.

ZFst = (WEIGHTED_FST - mean) / SD   (genome-wide, per comparison)

Input:
    results/fst/<comparison>_chr*.windowed.weir.fst

Output:
    results/fst_results/<comparison>_all.tsv        — all windows + ZFst
    results/fst_results/<comparison>_candidates.tsv — top 1% ZFst windows

Usage:
    python compute_zfst.py

Dependencies: pandas, numpy
Author: Lenox Pius
"""

import os
import glob
import numpy as np
import pandas as pd

# ── Config ───────────────────────────────────────────────────────────────────

FST_DIR = "results/fst"
OUT_DIR = "results/fst_results"
os.makedirs(OUT_DIR, exist_ok=True)

COMPARISONS = [
    "Central_vs_Eastern",  "Central_vs_Coastal",  "Central_vs_Highland",
    "Coastal_vs_Eastern",  "Coastal_vs_Highland",  "Eastern_vs_Highland",
    "Coastal_vs_Chinese",  "Eastern_vs_Chinese",
    "Highland_vs_Chinese", "Central_vs_Chinese",
]

CHROM_ORDER = [f"chr{i}" for i in range(1, 29)]
TOP_PCT     = 0.01   # top 1% for candidate windows

# ── Process each comparison ──────────────────────────────────────────────────

print(f"{'Comparison':<30} {'Windows':>9} {'Threshold':>10} {'Candidates':>11}")
print("-" * 65)

for comp in COMPARISONS:
    files = sorted(glob.glob(f"{FST_DIR}/{comp}_chr*.windowed.weir.fst"))
    if not files:
        print(f"{comp:<30}  no input files found")
        continue

    chunks = []
    for f in files:
        df = pd.read_csv(f, sep="\t")
        chrom = os.path.basename(f).replace(f"{comp}_", "").replace(".windowed.weir.fst", "")
        df["CHROM"] = chrom
        chunks.append(df)

    df = pd.concat(chunks, ignore_index=True)
    df["CHROM"] = pd.Categorical(df["CHROM"], categories=CHROM_ORDER, ordered=True)
    df = df.sort_values(["CHROM", "BIN_START"]).reset_index(drop=True)

    # Remove windows with negative FST (artefact of small sample sizes)
    df = df[df["WEIGHTED_FST"] >= 0].copy()

    # Z-standardise genome-wide
    mu = df["WEIGHTED_FST"].mean()
    sd = df["WEIGHTED_FST"].std()
    df["ZFst"] = (df["WEIGHTED_FST"] - mu) / sd

    df.to_csv(f"{OUT_DIR}/{comp}_all.tsv", sep="\t", index=False)

    # Top 1% candidates
    threshold  = df["ZFst"].quantile(1 - TOP_PCT)
    candidates = df[df["ZFst"] >= threshold]
    candidates.to_csv(f"{OUT_DIR}/{comp}_candidates.tsv", sep="\t", index=False)

    print(f"{comp:<30} {len(df):>9,} {threshold:>10.3f} {len(candidates):>11,}")

print("\nDone.")
