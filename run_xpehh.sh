#!/usr/bin/env bash
# XP-EHH computation
# ====================
# Phases haplotypes with BEAGLE then computes cross-population extended
# haplotype homozygosity (XP-EHH) for each pairwise comparison using selscan.
# Scores are normalised across chromosomes with the selscan norm utility.
#
# Input:  bgzipped VCF; per-population sample lists
# Output: results/xpehh/<comparison>_<chr>.xpehh.out.norm
#
# Tools:  BEAGLE 5.4, selscan 1.2.0, BCFtools 1.21
# Usage:  bash run_xpehh.sh
# Author: Lenox Pius

set -euo pipefail

# ── Config ──────────────────────────────────────────────────────────────────
VCF="data/SNP_chr.vcf.gz"
BEAGLE="tools/beagle.jar"      # path to beagle.jar
PHASED_DIR="results/phased"
XP_DIR="results/xpehh"
LOGDIR="logs/xpehh"
mkdir -p "$PHASED_DIR" "$XP_DIR" "$LOGDIR"

THREADS=16

declare -A POPS=(
    [Central]="samples/Central_plateau_samples.txt"
    [Eastern]="samples/Eastern_plateau_samples.txt"
    [Coastal]="samples/Coastal_lowland_samples.txt"
    [Highland]="samples/Southern_highland_samples.txt"
    [Chinese]="samples/Chinese_breeds_samples.txt"
)

COMPARISONS=(
    Central:Eastern  Central:Coastal  Central:Highland
    Coastal:Eastern  Coastal:Highland Eastern:Highland
    Coastal:Chinese  Eastern:Chinese  Highland:Chinese Central:Chinese
)

CHROMS=($(seq -f "chr%.0f" 1 28))

# All samples combined for joint phasing
cat samples/*_samples.txt | sort -u > samples/all_samples.txt

# ── Phase each chromosome jointly across all populations ─────────────────────
for CHR in "${CHROMS[@]}"; do
    BGZF="${PHASED_DIR}/all_${CHR}.vcf.gz"
    echo "=== ${CHR} === $(date)"

    if [[ ! -f "$BGZF" ]]; then
        RAW="${PHASED_DIR}/all_${CHR}_raw.vcf.gz"
        bcftools view -S samples/all_samples.txt -r "$CHR" "$VCF" \
            -O z -o "$RAW" 2>/dev/null
        bcftools index "$RAW" 2>/dev/null

        java -Xmx64g -jar "$BEAGLE" \
            gt="$RAW" \
            out="${PHASED_DIR}/all_${CHR}_phased" \
            nthreads="$THREADS" \
            window=40 \
            overlap=4 \
            >"${LOGDIR}/beagle_${CHR}.log" 2>&1

        if ! grep -q "Beagle version" "${LOGDIR}/beagle_${CHR}.log" &&
           ! grep -q "finished" "${LOGDIR}/beagle_${CHR}.log"; then
            echo "  BEAGLE failed on ${CHR} — check ${LOGDIR}/beagle_${CHR}.log"
            continue
        fi

        zcat "${PHASED_DIR}/all_${CHR}_phased.vcf.gz" | bgzip > "$BGZF"
        bcftools index "$BGZF"
        rm -f "$RAW" "${RAW}.csi" "${PHASED_DIR}/all_${CHR}_phased.vcf.gz"
    fi

    # XP-EHH for each comparison using the phased chromosome
    for COMP in "${COMPARISONS[@]}"; do
        POP1="${COMP%%:*}"
        POP2="${COMP##*:}"
        TAG="${POP1}_vs_${POP2}"
        OUT="${XP_DIR}/${TAG}_${CHR}"

        [[ -f "${OUT}.xpehh.out" ]] && continue

        P1_VCF="${XP_DIR}/${TAG}_${CHR}_p1.vcf.gz"
        P2_VCF="${XP_DIR}/${TAG}_${CHR}_p2.vcf.gz"

        bcftools view -S "${POPS[$POP1]}" "$BGZF" -O z -o "$P1_VCF" 2>/dev/null
        bcftools view -S "${POPS[$POP2]}" "$BGZF" -O z -o "$P2_VCF" 2>/dev/null
        bcftools index "$P1_VCF" 2>/dev/null
        bcftools index "$P2_VCF" 2>/dev/null

        # Build genetic map (position in Morgans = physical / 1e6)
        zcat "$P1_VCF" | grep -v "^#" | \
            awk '{print $1, $1"_"$2, $2/1000000, $2}' \
            > "${XP_DIR}/${TAG}_${CHR}_map.txt"

        selscan --xpehh \
            --vcf "$P1_VCF" \
            --vcf-ref "$P2_VCF" \
            --map "${XP_DIR}/${TAG}_${CHR}_map.txt" \
            --out "$OUT" \
            --threads 4 \
            >"${LOGDIR}/xpehh_${TAG}_${CHR}.log" 2>&1 &
    done
    wait

    # Clean up per-comparison VCFs to save space
    rm -f "${XP_DIR}"/*_${CHR}_p*.vcf.gz* "${XP_DIR}"/*_${CHR}_map.txt
done

# ── Normalise across chromosomes per comparison ───────────────────────────────
echo ""
echo "Normalising..."
for COMP in "${COMPARISONS[@]}"; do
    POP1="${COMP%%:*}"
    POP2="${COMP##*:}"
    TAG="${POP1}_vs_${POP2}"
    FILES=$(ls "${XP_DIR}/${TAG}_chr"*.xpehh.out 2>/dev/null | tr '\n' ' ')
    if [[ -n "$FILES" ]]; then
        norm --xpehh --crit-val 2.6 --files $FILES \
            >"${LOGDIR}/norm_${TAG}.log" 2>&1
        echo "  ${TAG}: $(ls ${XP_DIR}/${TAG}_chr*.xpehh.out.norm 2>/dev/null | wc -l) norm files"
    fi
done

echo ""
echo "Done — $(date)"
