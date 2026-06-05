#!/usr/bin/env python3
"""
Cross-study overlap permutation test
======================================
Tests whether candidate selection windows identified in this study overlap
with prior selection peaks from independent chicken studies (Rachman et al.
2024; Gheyas et al. 2021; Tan et al. 2024) more often than expected by chance.

Method: BEDTools shuffle x1000 null distribution; empirical p-value.

Input:
    results/intersection/*_intersection_annotated.tsv
    results/hp/Hot_regions_9pop_ZHp_strict.tsv
    results/hp/Southern_highland_3pop_ZHp_strict.tsv
    results/roh_islands/ROH_Islands.csv
    data/prior_peaks.bed       — published selection peaks (3 studies)
    data/chrom_sizes.txt       — chromosome sizes for shuffle

Output:
    results/permutation/permutation_results.txt
    results/permutation/observed_overlaps.txt
    results/permutation/null_distribution.npy

Note: No random seed is set, so results will vary slightly between runs.
      The values reported in the manuscript (p=0.139, null mean=6.68) were
      obtained from a single run without a fixed seed.

Usage:
    python run_permutation.py

Dependencies: pandas, numpy, subprocess (BEDTools 2.30)
Author: Lenox Pius
"""

import os
import re
import subprocess
import numpy as np
import pandas as pd

# ── Config ───────────────────────────────────────────────────────────────────

HP_DIR    = "results/hp"
INT_DIR   = "results/intersection"
ROH_FILE  = "results/roh_islands/ROH_Islands.csv"
PRIOR_BED = "data/prior_peaks.bed"
CHROM_SZ  = "data/chrom_sizes.txt"
OUT_DIR   = "results/permutation"
os.makedirs(OUT_DIR, exist_ok=True)

CAND_BED    = os.path.join(OUT_DIR, "candidates.bed")
PRIOR_MERGE = os.path.join(OUT_DIR, "prior_peaks_merged.bed")
N_PERM      = 1000

# ── Build candidate window BED ────────────────────────────────────────────────

print("Building candidate window BED...")
rows = []

# Hp sweep candidates (hot pool and Highland)
for fname, label in [
    ("Hot_regions_9pop_ZHp_strict.tsv",       "Hp_Hot"),
    ("Southern_highland_3pop_ZHp_strict.tsv",  "Hp_Highland"),
]:
    df = pd.read_csv(os.path.join(HP_DIR, fname), sep="\t")
    for _, r in df.iterrows():
        rows.append((str(r["CHROM"]), int(r["BIN_START"]), int(r["BIN_END"]), label))

# ROH islands (exclude very short noise islands < 1 kb)
roh = pd.read_csv(ROH_FILE)
for _, r in roh.iterrows():
    if float(r["Length_KB"]) > 1.0:
        rows.append(("chr" + str(r["Chromosome"]),
                     int(r["Start"]), int(r["End"]), "ROH_island"))

# FST x XP-EHH x pi candidates (Tanzanian zonal comparisons only)
for f in sorted(os.listdir(INT_DIR)):
    if not f.endswith("_intersection_annotated.tsv"):
        continue
    if "Chinese" in f:
        continue   # exploratory comparisons excluded
    df = pd.read_csv(os.path.join(INT_DIR, f), sep="\t")
    for _, r in df.iterrows():
        rows.append((str(r["CHROM"]), int(r["START"]), int(r["END"]), "FST_XP_Pi"))

bed = pd.DataFrame(rows, columns=["chrom", "start", "end", "source"])
bed = bed[bed["chrom"].str.match(r"^chr\d+$")].copy()
bed["chrnum"] = bed["chrom"].str.replace("chr", "").astype(int)
bed = (bed[bed["chrnum"] <= 28]
       .drop(columns=["chrnum"])
       .sort_values(["chrom", "start"])
       .drop_duplicates(subset=["chrom", "start", "end"]))
bed.to_csv(CAND_BED, sep="\t", index=False, header=False)
print(f"  {len(bed)} candidate windows")
print(bed["source"].value_counts().to_string())

# ── Merge prior peaks ─────────────────────────────────────────────────────────

subprocess.run(
    f"bedtools sort -i {PRIOR_BED} | bedtools merge -i stdin > {PRIOR_MERGE}",
    shell=True, check=True,
)
n_prior = sum(1 for _ in open(PRIOR_MERGE))
print(f"\nPrior peaks (merged): {n_prior}")

# ── Observed overlap ──────────────────────────────────────────────────────────

obs_run = subprocess.run(
    f"bedtools intersect -a {CAND_BED} -b {PRIOR_MERGE} -wa -wb",
    shell=True, capture_output=True, text=True,
)
obs_lines = [l for l in obs_run.stdout.strip().split("\n") if l]
obs_count = len({"\t".join(l.split("\t")[:3]) for l in obs_lines})

overlap_out = os.path.join(OUT_DIR, "observed_overlaps.txt")
with open(overlap_out, "w") as fh:
    fh.write("our_chrom\tour_start\tour_end\tour_source\tprior_chrom\tprior_start\tprior_end\n")
    for line in obs_lines:
        fh.write(line + "\n")

print(f"Observed overlapping windows: {obs_count} of {len(bed)}")

# ── Permutation test ──────────────────────────────────────────────────────────

print(f"\nRunning {N_PERM} permutations...")
null_counts = []
for i in range(N_PERM):
    r = subprocess.run(
        f"bedtools shuffle -i {CAND_BED} -g {CHROM_SZ} -noOverlapping 2>/dev/null "
        f"| bedtools intersect -a stdin -b {PRIOR_MERGE} -wa "
        f"| cut -f1-3 | sort -u | wc -l",
        shell=True, capture_output=True, text=True,
    )
    try:
        null_counts.append(int(r.stdout.strip()))
    except ValueError:
        null_counts.append(0)
    if (i + 1) % 100 == 0:
        print(f"  {i+1}/{N_PERM}  running null mean = {np.mean(null_counts):.2f}")

null_counts = np.array(null_counts)
p_val = (null_counts >= obs_count).sum() / N_PERM

# ── Results ───────────────────────────────────────────────────────────────────

result_lines = [
    "PERMUTATION TEST RESULTS",
    f"Candidate windows:          {len(bed)}",
    f"Prior peaks (merged):       {n_prior}",
    f"Observed overlapping windows: {obs_count}",
    f"Null mean +/- SD:           {null_counts.mean():.2f} +/- {null_counts.std():.2f}",
    f"Null range:                 {null_counts.min()} to {null_counts.max()}",
    f"Empirical p-value ({N_PERM} shuffles): {p_val:.4f}",
]
for line in result_lines:
    print(line)

with open(os.path.join(OUT_DIR, "permutation_results.txt"), "w") as fh:
    fh.write("\n".join(result_lines) + "\n")

np.save(os.path.join(OUT_DIR, "null_distribution.npy"), null_counts)
print("\nDone.")
