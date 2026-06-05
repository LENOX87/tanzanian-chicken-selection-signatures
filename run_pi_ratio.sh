#!/usr/bin/env bash
# Nucleotide diversity (pi) ratio analysis
# ==========================================
# Computes per-population pi in sliding windows, then for each pairwise
# comparison calculates log2(pi_pop1 / pi_pop2), Z-standardises genome-wide,
# and extracts the top/bottom 1% as candidates.
#
# Input:  bgzipped VCF; per-population sample lists
# Output: results/pi_ratio/<comparison>_pi_ratio.tsv
#
# Tool:   VCFtools 0.1.17
# Usage:  bash run_pi_ratio.sh
# Author: Lenox Pius

set -euo pipefail

# ── Config ──────────────────────────────────────────────────────────────────
VCF="data/SNP_chr.vcf.gz"
OUTDIR="results/pi_ratio"
LOGDIR="logs/pi"
mkdir -p "$OUTDIR" "$LOGDIR"

WIN=20000
STEP=10000

declare -A POPS=(
    [Central]="samples/Central_plateau_samples.txt"
    [Eastern]="samples/Eastern_plateau_samples.txt"
    [Coastal]="samples/Coastal_lowland_samples.txt"
    [Highland]="samples/Southern_highland_samples.txt"
    [Chinese]="samples/Chinese_breeds_samples.txt"
)

CHROMS=($(seq -f "chr%.0f" 1 28))

# ── Per-population pi ─────────────────────────────────────────────────────────
echo "Computing pi per population..."
for POP in Central Eastern Coastal Highland Chinese; do
    for CHR in "${CHROMS[@]}"; do
        OUT="${OUTDIR}/pi_${POP}_${CHR}"
        [[ -f "${OUT}.windowed.pi" ]] && continue
        vcftools --gzvcf "$VCF" \
            --keep "${POPS[$POP]}" \
            --chr "$CHR" \
            --window-pi "$WIN" \
            --window-pi-step "$STEP" \
            --out "$OUT" \
            >"${LOGDIR}/pi_${POP}_${CHR}.log" 2>&1
    done &
done
wait
echo "  pi computed: $(ls ${OUTDIR}/pi_*.windowed.pi 2>/dev/null | wc -l)/140 files"

# ── Log2 pi ratio and Z-standardisation ──────────────────────────────────────
echo "Computing pi ratios..."
python3 - << 'PYEOF'
import os, math, glob
import pandas as pd

OUTDIR  = "results/pi_ratio"
CHROMS  = [f"chr{i}" for i in range(1, 29)]

COMPARISONS = [
    ("Central","Eastern"),  ("Central","Coastal"),  ("Central","Highland"),
    ("Coastal","Eastern"),  ("Coastal","Highland"),  ("Eastern","Highland"),
    ("Coastal","Chinese"),  ("Eastern","Chinese"),
    ("Highland","Chinese"), ("Central","Chinese"),
]

for p1, p2 in COMPARISONS:
    tag = f"{p1}_vs_{p2}"
    frames = []
    for chrom in CHROMS:
        f1 = f"{OUTDIR}/pi_{p1}_{chrom}.windowed.pi"
        f2 = f"{OUTDIR}/pi_{p2}_{chrom}.windowed.pi"
        if not (os.path.exists(f1) and os.path.exists(f2)):
            continue
        try:
            d1 = pd.read_csv(f1, sep="\t"); d1["CHROM"] = chrom
            d2 = pd.read_csv(f2, sep="\t"); d2["CHROM"] = chrom
            m  = d1.merge(d2, on=["CHROM", "BIN_START", "BIN_END"],
                          suffixes=(f"_{p1}", f"_{p2}"))
            pi1 = m[f"PI_{p1}"]
            pi2 = m[f"PI_{p2}"]
            m["pi_ratio"]    = pi1 / (pi2 + 1e-10)
            m["log_pi_ratio"] = [math.log2(x) if x > 0 else 0.0
                                 for x in m["pi_ratio"]]
            frames.append(m[["CHROM", "BIN_START", "BIN_END",
                              f"PI_{p1}", f"PI_{p2}",
                              "pi_ratio", "log_pi_ratio"]])
        except Exception:
            pass

    if not frames:
        continue

    df = pd.concat(frames, ignore_index=True)
    df["Z_log_ratio"] = (
        (df["log_pi_ratio"] - df["log_pi_ratio"].mean())
        / df["log_pi_ratio"].std()
    )
    out = f"{OUTDIR}/{tag}_pi_ratio.tsv"
    df.to_csv(out, sep="\t", index=False)

    thr_lo = df["Z_log_ratio"].quantile(0.01)
    thr_hi = df["Z_log_ratio"].quantile(0.99)
    n_lo   = (df["Z_log_ratio"] <= thr_lo).sum()
    n_hi   = (df["Z_log_ratio"] >= thr_hi).sum()
    print(f"  {tag}: {len(df):,} windows | "
          f"bot1%={thr_lo:.3f} ({n_lo}) | top1%={thr_hi:.3f} ({n_hi})")
PYEOF

echo "Done — $(date)"
