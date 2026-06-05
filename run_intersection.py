#!/usr/bin/env python3
"""
FST x XP-EHH x pi three-statistic intersection
================================================
Identifies directional sweep candidates that exceed the top 1% threshold
in FST (ZFst), XP-EHH (normxpehh), and pi ratio (Z_log_ratio) simultaneously.
Adjacent passing windows are collapsed into regions and annotated with
overlapping/nearest gene names using BEDTools.

Input:
    results/fst_results/<comparison>_candidates.tsv
    results/xpehh_results/<comparison>_xpehh_regions.tsv
    results/pi_ratio/<comparison>_pi_ratio.tsv
    data/genes.gff   (GRCg6a gene annotation, named features only)

Output:
    results/intersection/<comparison>_intersection_annotated.tsv

Usage:
    python run_intersection.py

Dependencies: pandas, subprocess (BEDTools 2.30)
Author: Lenox Pius
"""

import os
import re
import subprocess
import pandas as pd

# ── Config ───────────────────────────────────────────────────────────────────

FST_DIR = "results/fst_results"
XP_DIR  = "results/xpehh_results"
PI_DIR  = "results/pi_ratio"
OUT_DIR = "results/intersection"
GFF     = "data/genes.gff"
os.makedirs(OUT_DIR, exist_ok=True)

COMPARISONS = [
    "Central_vs_Eastern",  "Central_vs_Coastal",  "Central_vs_Highland",
    "Coastal_vs_Eastern",  "Coastal_vs_Highland",  "Eastern_vs_Highland",
    "Coastal_vs_Chinese",  "Eastern_vs_Chinese",
    "Highland_vs_Chinese", "Central_vs_Chinese",
]

CHROM_ORDER = [f"chr{i}" for i in range(1, 29)]
PI_TOP_PCT  = 0.01   # top/bottom threshold for pi ratio candidates

# Gene name prefixes to exclude (non-informative or predicted)
EXCLUDE_PREFIXES = ("LOC", "XR_", "XM_", "MIR")

# ── Helpers ───────────────────────────────────────────────────────────────────

def parse_name(attrs):
    m = re.search(r"Name=([^;]+)", str(attrs))
    return m.group(1) if m else None

def is_named(name):
    if not name:
        return False
    return not any(name.startswith(p) for p in EXCLUDE_PREFIXES)

def annotate(df):
    """Add overlapping gene names and nearest gene using BEDTools."""
    tmp = "/tmp/_intersect_in.bed"
    with open(tmp, "w") as fh:
        for _, row in df.iterrows():
            reg = f"{row['CHROM']}:{int(row['START'])}-{int(row['END'])}"
            fh.write(f"{row['CHROM']}\t{int(row['START'])-1}\t{int(row['END'])}\t{reg}\n")

    overlaps = {}
    nearest  = {}

    r = subprocess.run(f"bedtools intersect -a {tmp} -b {GFF} -wa -wb",
                       shell=True, capture_output=True, text=True)
    for line in r.stdout.strip().split("\n"):
        parts = line.split("\t")
        if len(parts) < 9:
            continue
        reg  = parts[3]
        name = parse_name(parts[-1])
        if is_named(name):
            overlaps.setdefault(reg, set()).add(name)

    r = subprocess.run(f"bedtools closest -a {tmp} -b {GFF} -d",
                       shell=True, capture_output=True, text=True)
    for line in r.stdout.strip().split("\n"):
        parts = line.split("\t")
        if len(parts) < 9:
            continue
        reg  = parts[3]
        dist = int(parts[-1])
        name = parse_name(parts[-2])
        if is_named(name):
            if reg not in nearest or dist < nearest[reg][1]:
                nearest[reg] = (name, dist)

    df["region"] = df.apply(
        lambda r: f"{r['CHROM']}:{int(r['START'])}-{int(r['END'])}", axis=1
    )
    df["Overlapping_Genes"] = df["region"].map(
        lambda r: ", ".join(sorted(overlaps.get(r, [])))
    )
    df["Nearest_Gene"] = df["region"].map(
        lambda r: nearest[r][0] if r in nearest else "unknown"
    )
    df["Distance_bp"] = df["region"].map(
        lambda r: nearest[r][1] if r in nearest else 0
    )
    return df.drop(columns=["region"])

def collapse(windows):
    """Merge overlapping/adjacent candidate windows into contiguous regions."""
    windows["CHROM"] = pd.Categorical(windows["CHROM"],
                                      categories=CHROM_ORDER, ordered=True)
    windows = windows.sort_values(["CHROM", "BIN_START"]).reset_index(drop=True)
    regions = []
    for _, row in windows.iterrows():
        if (not regions
                or row["CHROM"] != regions[-1]["CHROM"]
                or row["BIN_START"] > regions[-1]["END"]):
            regions.append({
                "CHROM":      row["CHROM"],
                "START":      row["BIN_START"],
                "END":        row["BIN_END"],
                "N_windows":  1,
                "Max_ZFst":   row["ZFst"],
                "normxpehh":  row.get("normxpehh", 0),
                "direction":  row.get("direction", ""),
            })
        else:
            regions[-1]["END"] = max(regions[-1]["END"], row["BIN_END"])
            regions[-1]["N_windows"] += 1
            if row["ZFst"] > regions[-1]["Max_ZFst"]:
                regions[-1]["Max_ZFst"] = row["ZFst"]
            if abs(row.get("normxpehh", 0)) > abs(regions[-1]["normxpehh"]):
                regions[-1]["normxpehh"] = row.get("normxpehh", 0)

    result = pd.DataFrame(regions)
    result["SIZE_kb"] = ((result["END"] - result["START"]) / 1000).round(1)
    return result

# ── Intersection ──────────────────────────────────────────────────────────────

print(f"{'Comparison':<30} {'FST+XP':>8} {'All 3':>8} {'Regions':>8}")
print("-" * 58)

for comp in COMPARISONS:
    fst_f = f"{FST_DIR}/{comp}_candidates.tsv"
    xp_f  = f"{XP_DIR}/{comp}_xpehh_regions.tsv"
    pi_f  = f"{PI_DIR}/{comp}_pi_ratio.tsv"

    if not (os.path.exists(fst_f) and os.path.exists(xp_f)):
        continue

    fst = pd.read_csv(fst_f, sep="\t")
    xp  = pd.read_csv(xp_f,  sep="\t")
    pi  = pd.read_csv(pi_f,  sep="\t").dropna(subset=["Z_log_ratio"]) \
          if os.path.exists(pi_f) else None

    if pi is not None:
        thr_lo = pi["Z_log_ratio"].quantile(PI_TOP_PCT)
        thr_hi = pi["Z_log_ratio"].quantile(1 - PI_TOP_PCT)
        pi_cands = pi[(pi["Z_log_ratio"] <= thr_lo) | (pi["Z_log_ratio"] >= thr_hi)]

    # FST ∩ XP-EHH
    fst_xp = []
    for _, frow in fst.iterrows():
        ov = xp[
            (xp["CHROM"] == frow["CHROM"])
            & (xp["START"] <= frow["BIN_END"])
            & (xp["END"]   >= frow["BIN_START"])
        ]
        if not ov.empty:
            best = ov.loc[ov["best_score"].abs().idxmax()]
            r    = frow.to_dict()
            r["normxpehh"] = best["best_score"]
            r["direction"] = best["direction"]
            fst_xp.append(r)

    if not fst_xp:
        continue
    fst_xp_df = pd.DataFrame(fst_xp)

    # Add pi filter
    if pi is not None:
        fst_xp_pi = []
        for _, frow in fst_xp_df.iterrows():
            ov = pi_cands[
                (pi_cands["CHROM"]     == frow["CHROM"])
                & (pi_cands["BIN_START"] <= frow["BIN_END"])
                & (pi_cands["BIN_END"]   >= frow["BIN_START"])
            ]
            if not ov.empty:
                r = frow.to_dict()
                r["Z_log_ratio"] = ov.iloc[0]["Z_log_ratio"]
                fst_xp_pi.append(r)
        final = pd.DataFrame(fst_xp_pi) if fst_xp_pi else fst_xp_df
    else:
        final = fst_xp_df

    regions = collapse(final)
    regions = annotate(regions)
    regions["Comparison"] = comp
    regions.to_csv(f"{OUT_DIR}/{comp}_intersection_annotated.tsv",
                   sep="\t", index=False)

    print(f"{comp:<30} {len(fst_xp_df):>8,} {len(final):>8,} {len(regions):>8,}")

print("\nDone.")
