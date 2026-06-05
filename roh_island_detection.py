#!/usr/bin/env python3
"""
ROH island detection
=====================
Identifies population-level runs-of-homozygosity (ROH) islands — genomic
regions where individual ROH segments cluster across multiple populations,
suggesting shared selective sweeps or demographic events.

Method:
  1. Load per-individual ROH segments from PLINK (.hom files).
  2. Calculate per-SNP ROH incidence for each population.
  3. Flag SNPs in the top 0.5% of incidence per population.
  4. Retain SNPs with incidence > 30% in at least one population.
  5. Merge adjacent qualifying SNPs within 500 kb into island regions.
  6. Report islands shared by at least two populations.

Note: PLINK parameters (--homozyg-kb 300, --homozyg-snp 50) apply to
individual ROH segments. Merged population-level islands may be shorter
than 300 kb, which is expected behaviour.

Input:
    data/plink/ALL.bim              — SNP positions
    data/roh/<pop>_roh.hom          — PLINK ROH segments per population
    samples/<pop>_samples.txt       — sample lists (to get n per population)

Output:
    results/roh_islands/ROH_Islands.csv        — all islands (n >= 2 pops)
    results/roh_islands/ROH_Island_SNPs.csv    — per-SNP incidence table

Usage:
    # Run PLINK first (see README for command)
    python roh_island_detection.py

Dependencies: pandas, numpy
Author: Lenox Pius
"""

import os
import numpy as np
import pandas as pd

# ── Config ───────────────────────────────────────────────────────────────────

BIM_FILE = "data/plink/ALL.bim"
ROH_DIR  = "data/roh"
SAMP_DIR = "samples"
OUT_DIR  = "results/roh_islands"
os.makedirs(OUT_DIR, exist_ok=True)

# Population codes
POPULATIONS = [
    "BR", "KP", "MS", "SD", "GR", "KG",
    "LD", "MM", "MR", "MK", "MT", "NJ",
    "HT", "LK", "MZ", "XJ", "YD",
]

TOP_PCT        = 0.005   # top 0.5% SNPs by ROH incidence per population
COMMON_THRESH  = 0.30    # minimum incidence in at least one population
GAP_KB         = 500     # merge SNPs within this distance into one island
MIN_POPS       = 2       # minimum populations sharing an island

# ── Load SNP positions ────────────────────────────────────────────────────────

print("Loading SNP positions...")
bim = pd.read_csv(
    BIM_FILE, sep="\t", header=None,
    names=["CHR", "SNP", "CM", "POS", "A1", "A2"],
    dtype={"CHR": str, "POS": int},
)
bim = bim[["CHR", "SNP", "POS"]].copy()
print(f"  {len(bim):,} SNPs across {bim['CHR'].nunique()} chromosomes")

bim_by_chr = {
    chrom: grp[["POS", "SNP"]].values
    for chrom, grp in bim.groupby("CHR")
}

# ── Per-population ROH incidence ──────────────────────────────────────────────

all_incidence = {}

for pop in POPULATIONS:
    hom_file  = os.path.join(ROH_DIR,  f"{pop}_roh.hom")
    samp_file = os.path.join(SAMP_DIR, f"{pop}_samples.txt")

    if not os.path.exists(hom_file):
        print(f"  [{pop}] ROH file not found — skipping")
        continue

    with open(samp_file) as fh:
        n_ind = sum(1 for line in fh if line.strip())

    print(f"  Processing {pop} (n={n_ind})...")
    hom = pd.read_csv(hom_file, sep=r"\s+",
                      dtype={"CHR": str, "POS1": int, "POS2": int})
    hom["CHR"] = hom["CHR"].astype(str)

    snp_counts = {}
    for chrom, chrom_snps in bim_by_chr.items():
        snp_pos  = chrom_snps[:, 0].astype(int)
        chr_roh  = hom[hom["CHR"] == chrom]
        if chr_roh.empty:
            continue
        counts = np.zeros(len(snp_pos), dtype=np.int32)
        for _, row in chr_roh.iterrows():
            lo = np.searchsorted(snp_pos, int(row["POS1"]), side="left")
            hi = np.searchsorted(snp_pos, int(row["POS2"]), side="right")
            if lo < hi:
                counts[lo:hi] += 1
        for idx in np.where(counts > 0)[0]:
            snp_name = chrom_snps[idx, 1]
            snp_counts[snp_name] = snp_counts.get(snp_name, 0) + counts[idx]

    incidence = pd.Series(snp_counts, dtype=float) / n_ind
    all_incidence[pop] = incidence
    print(f"    {len(incidence):,} SNPs in ROH | max incidence = {incidence.max():.3f}")

# ── Build incidence matrix ────────────────────────────────────────────────────

print("\nBuilding incidence matrix...")
inc_df = pd.DataFrame(all_incidence).fillna(0.0)
inc_df = bim.set_index("SNP").join(inc_df, how="right").reset_index()
inc_df.rename(columns={"index": "SNP"}, inplace=True)
pop_cols = [p for p in POPULATIONS if p in inc_df.columns]

# ── Identify island SNPs ──────────────────────────────────────────────────────

print(f"Flagging top {TOP_PCT*100:.1f}% SNPs per population...")
for pop in pop_cols:
    thr = inc_df[pop].quantile(1 - TOP_PCT)
    n   = (inc_df[pop] >= thr).sum()
    print(f"  {pop}: threshold = {thr:.3f} | {n:,} island SNPs")

print(f"\nFiltering SNPs with incidence > {COMMON_THRESH*100:.0f}% in any population...")
common_mask = (inc_df[pop_cols] >= COMMON_THRESH).any(axis=1)
common_snps = inc_df[common_mask].copy()
print(f"  {len(common_snps):,} SNPs pass")

common_snps["Enriched_populations"] = common_snps[pop_cols].apply(
    lambda row: ", ".join(p for p in pop_cols if row[p] >= COMMON_THRESH), axis=1
)
common_snps["N_pops"] = (common_snps[pop_cols] >= COMMON_THRESH).sum(axis=1)

snp_out = os.path.join(OUT_DIR, "ROH_Island_SNPs.csv")
common_snps[["CHR", "SNP", "POS", "N_pops", "Enriched_populations"] + pop_cols].to_csv(
    snp_out, index=False
)

# ── Merge into islands ────────────────────────────────────────────────────────

print(f"\nMerging adjacent SNPs into islands (gap < {GAP_KB} kb)...")
islands   = []
island_id = 0

for chrom in sorted(common_snps["CHR"].unique(),
                    key=lambda x: int(x) if x.isdigit() else x):
    chr_snps = common_snps[common_snps["CHR"] == chrom].sort_values("POS")
    if chr_snps.empty:
        continue

    cur_start = cur_end = None
    cur_snps  = []

    for _, row in chr_snps.iterrows():
        pos = row["POS"]
        if cur_start is None:
            cur_start, cur_end, cur_snps = pos, pos, [row]
        elif pos - cur_end <= GAP_KB * 1000:
            cur_end = pos
            cur_snps.append(row)
        else:
            island_id += 1
            grp = pd.DataFrame(cur_snps)
            enriched = {p for p in pop_cols if (grp[p] >= COMMON_THRESH).any()}
            islands.append({
                "ROH_island":          f"ROH island {island_id}",
                "Chromosome":          chrom,
                "Start":               cur_start,
                "End":                 cur_end,
                "Length_KB":           round((cur_end - cur_start) / 1000, 1),
                "N_SNPs":              len(cur_snps),
                "N_pops":              len(enriched),
                "Enriched_populations": ", ".join(sorted(enriched)),
            })
            cur_start, cur_end, cur_snps = pos, pos, [row]

    if cur_snps:
        island_id += 1
        grp = pd.DataFrame(cur_snps)
        enriched = {p for p in pop_cols if (grp[p] >= COMMON_THRESH).any()}
        islands.append({
            "ROH_island":          f"ROH island {island_id}",
            "Chromosome":          chrom,
            "Start":               cur_start,
            "End":                 cur_end,
            "Length_KB":           round((cur_end - cur_start) / 1000, 1),
            "N_SNPs":              len(cur_snps),
            "N_pops":              len(enriched),
            "Enriched_populations": ", ".join(sorted(enriched)),
        })

islands_df = pd.DataFrame(islands)
islands_df = islands_df[islands_df["N_pops"] >= MIN_POPS].reset_index(drop=True)
islands_df["ROH_island"] = [f"ROH island {i+1}" for i in range(len(islands_df))]

out = os.path.join(OUT_DIR, "ROH_Islands.csv")
islands_df.to_csv(out, index=False)

print(f"\nROH island detection complete")
print(f"  Islands (N_pops >= {MIN_POPS}): {len(islands_df)}")
print(f"  SNP incidence table: {snp_out}")
print(f"  Island table:        {out}")
