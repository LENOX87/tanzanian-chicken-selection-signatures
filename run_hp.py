#!/usr/bin/env python3
"""
Pooled heterozygosity (Hp) sweep analysis
==========================================
Computes Hp in sliding windows across the genome for each population pool,
Z-standardises genome-wide, and writes candidate windows (ZHp <= threshold).

Formula: Hp = 2 * sum_maj * sum_min / (sum_maj + sum_min)^2
         (Rubin et al. 2010, Nature)

Input:
    VCF file (bgzipped, tabix-indexed)
    Sample list files (one sample ID per line, one per group)

Output:
    <group>_Hp_20kb_10kb.tsv   — all windows with Hp and ZHp
    <group>_ZHp_strict.tsv     — windows passing ZHp threshold

Usage:
    conda activate popgen
    python run_hp.py

Dependencies:
    scikit-allel 1.3.13, pandas, numpy, BCFtools 1.21

Author: Lenox Pius
"""

import os
import time
import subprocess
import tempfile
import numpy as np
import pandas as pd
import allel

# ── Configuration ────────────────────────────────────────────────────────────

VCF    = "data/SNP_chr.vcf.gz"       # bgzipped, tabix-indexed VCF
OUTDIR = "results/hp"
os.makedirs(OUTDIR, exist_ok=True)

WINDOW   = 20_000   # window size (bp)
STEP     = 10_000   # step size (bp)
MIN_SNPS = 10       # skip windows with fewer SNPs than this
CHROMS   = [f"chr{i}" for i in range(1, 29)]
THRESH   = -4.0     # ZHp threshold for candidate windows

# Sample lists — one file per population pool
GROUPS = {
    "Hot_regions_9pop":       "samples/Hot_regions_samples.txt",
    "Southern_highland_3pop": "samples/Southern_highland_samples.txt",
    "Central_plateau":        "samples/Central_plateau_samples.txt",
    "Eastern_plateau":        "samples/Eastern_plateau_samples.txt",
    "Coastal_lowland":        "samples/Coastal_lowland_samples.txt",
    "Chinese_breeds_5pop":    "samples/Chinese_breeds_samples.txt",
}

# ── Core function ─────────────────────────────────────────────────────────────

def compute_hp(vcf, samples_file, prefix):
    out_all = os.path.join(OUTDIR, f"{prefix}_Hp_20kb_10kb.tsv")
    if os.path.exists(out_all):
        print(f"  [{prefix}] already done — skipping")
        return

    samples = open(samples_file).read().splitlines()
    print(f"\n{prefix}  (n={len(samples)})")

    rows = []
    t0   = time.time()

    for chrom in CHROMS:
        # Extract this chromosome for the pool into a temporary VCF
        tmp = tempfile.mktemp(suffix=".vcf.gz")
        cmd = (
            f"bcftools view -S {samples_file} -r {chrom} "
            f"-O z -o {tmp} {vcf} && bcftools index {tmp}"
        )
        subprocess.run(cmd, shell=True, check=True,
                       stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)

        try:
            callset = allel.read_vcf(tmp, fields=["POS", "calldata/GT"])
        except Exception as e:
            print(f"  {chrom}: {e}")
            for f in [tmp, tmp + ".csi"]:
                if os.path.exists(f):
                    os.remove(f)
            continue

        for f in [tmp, tmp + ".csi"]:
            if os.path.exists(f):
                os.remove(f)

        if callset is None:
            continue

        pos = callset["variants/POS"]
        ac  = allel.GenotypeArray(callset["calldata/GT"]).count_alleles()
        end = int(pos.max())

        n_win = 0
        start = 1
        while start <= end:
            mask  = (pos >= start) & (pos < start + WINDOW)
            n_snp = int(mask.sum())
            if n_snp >= MIN_SNPS:
                w_ac    = ac[mask]
                sum_maj = float(w_ac[:, 0].sum())
                sum_min = float(w_ac[:, 1].sum())
                total   = sum_maj + sum_min
                hp      = (2 * sum_maj * sum_min) / (total ** 2) if total > 0 else 0.0
                rows.append({
                    "CHROM":     chrom,
                    "BIN_START": start,
                    "BIN_END":   start + WINDOW,
                    "N_SNPs":    n_snp,
                    "Hp":        hp,
                })
                n_win += 1
            start += STEP

        print(f"  {chrom}: {len(pos):>8,} SNPs  {n_win:>5} windows "
              f"[{(time.time()-t0)/60:.1f} min]")

    df = pd.DataFrame(rows)
    df["ZHp"] = (df["Hp"] - df["Hp"].mean()) / df["Hp"].std()

    df.to_csv(out_all, sep="\t", index=False)

    sig = df[df["ZHp"] <= THRESH]
    sig.to_csv(os.path.join(OUTDIR, f"{prefix}_ZHp_strict.tsv"), sep="\t", index=False)

    pct = len(sig) / len(df) * 100
    print(f"  → {len(df):,} windows | {len(sig)} candidates "
          f"(ZHp ≤ {THRESH}, {pct:.3f}%) | "
          f"{(time.time()-t0)/60:.1f} min total")


# ── Run ───────────────────────────────────────────────────────────────────────

if __name__ == "__main__":
    t_start = time.time()
    for prefix, sfile in GROUPS.items():
        compute_hp(VCF, sfile, prefix)
    print(f"\nDone. Total: {(time.time()-t_start)/60:.1f} min")
