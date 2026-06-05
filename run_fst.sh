#!/usr/bin/env bash
# FST scan — all pairwise comparisons
# =====================================
# Computes Weir & Cockerham weighted FST in sliding windows for ten
# pairwise population comparisons (six Tanzanian zonal + four exploratory
# comparisons involving the Chinese reference panel).
#
# Input:  bgzipped VCF; per-population sample lists
# Output: fst/<comparison>_<chr>.windowed.weir.fst  (one file per chr)
#
# Tool:   VCFtools 0.1.17
# Usage:  bash run_fst.sh
# Author: Lenox Pius

set -euo pipefail

# ── Config ──────────────────────────────────────────────────────────────────
VCF="data/SNP_chr.vcf.gz"
OUTDIR="results/fst"
LOGDIR="logs/fst"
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

# Six Tanzanian zonal comparisons (main analysis) +
# four exploratory comparisons against the Chinese reference panel
COMPARISONS=(
    Central:Eastern  Central:Coastal  Central:Highland
    Coastal:Eastern  Coastal:Highland Eastern:Highland
    Coastal:Chinese  Eastern:Chinese  Highland:Chinese Central:Chinese
)

CHROMS=($(seq -f "chr%.0f" 1 28))

# ── FST per comparison per chromosome ────────────────────────────────────────
run_comparison() {
    local POP1="$1" POP2="$2"
    local TAG="${POP1}_vs_${POP2}"

    for CHR in "${CHROMS[@]}"; do
        local OUT="${OUTDIR}/${TAG}_${CHR}"
        if [[ -f "${OUT}.windowed.weir.fst" ]]; then
            continue
        fi
        vcftools --gzvcf "$VCF" \
            --chr "$CHR" \
            --weir-fst-pop "${POPS[$POP1]}" \
            --weir-fst-pop "${POPS[$POP2]}" \
            --fst-window-size "$WIN" \
            --fst-window-step "$STEP" \
            --out "$OUT" \
            >"${LOGDIR}/fst_${TAG}_${CHR}.log" 2>&1
    done
}

echo "FST scan — $(date)"
echo "Window: ${WIN} bp / Step: ${STEP} bp"
echo "Comparisons: ${#COMPARISONS[@]}"
echo "---"

for COMP in "${COMPARISONS[@]}"; do
    POP1="${COMP%%:*}"
    POP2="${COMP##*:}"
    echo "  ${POP1} vs ${POP2}"
    run_comparison "$POP1" "$POP2" &
done
wait

echo "---"
echo "Done — $(date)"
echo "Files: $(ls ${OUTDIR}/*.windowed.weir.fst 2>/dev/null | wc -l) / $((${#COMPARISONS[@]} * ${#CHROMS[@]}))"
