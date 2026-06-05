# \#Selection signature analysis — Tanzanian indigenous chickens

Custom analysis code for a whole-genome study of selection signatures in Tanzanian indigenous chickens across four agro-ecological zones, with a

cross-continental comparison to Chinese indigenous breeds.



The pipeline detects candidate regions under positive selection using four complementary frameworks — pooled heterozygosity (Hp), a three-statistic

directional scan (FST × XP-EHH × π ratio), runs-of-homozygosity (ROH) islands, and a cross-study overlap permutation test — followed by candidate-variant

annotation and frequency-pattern scoring.



> \*\*Status:\*\* **manuscript under review.** Citation and DOI will be updated on acceptance.



Input data

|Dataset|NCBI BioProject|Description|
|-|-|-|
|Tanzanian indigenous chickens|[PRJNA1465188](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA1465188)|197 individuals, 12 populations, 4 agro-ecological zones|
|Chinese reference breeds|[PRJNA1178335](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA1178335)|40 individuals, 5 breeds|

Starting point for all scripts: the joint-genotyped, filtered VCF
(`SNP\\\\\\\_chr.vcf.gz`, 18,605,821 SNPs, GRCg6a reference).

\---

## Repository structure

```
data/
  SNP\\\\\\\_chr.vcf.gz          # input VCF (download from BioProject above)
  SNP\\\\\\\_chr.vcf.gz.tbi      # tabix index
  plink/ALL.bim            # PLINK BIM file for ROH analysis
  roh/<pop>\\\\\\\_roh.hom        # PLINK ROH output per population
  prior\\\\\\\_peaks.bed          # published selection peaks (see script header)
  chrom\\\\\\\_sizes.txt          # chromosome sizes (chr1-chr28)
  genes.gff                # GRCg6a gene annotation (named features)

samples/
  <zone>\\\\\\\_samples.txt       # one sample ID per line, one file per zone/group

results/                   # created by scripts
scripts/                   # this directory
```

\---

## Scripts and run order

|Step|Script|Description|
|-|-|-|
|1|`run\\\\\\\_hp.py`|Pooled heterozygosity (Hp) sweep scan|
|2|`run\\\\\\\_fst.sh`|FST genome-wide scan (VCFtools)|
|3|`compute\\\\\\\_zfst.py`|Z-standardise FST; extract top 1% candidates|
|4|`run\\\\\\\_xpehh.sh`|BEAGLE phasing + selscan XP-EHH|
|5|`process\\\\\\\_xpehh.py`|Normalise XP-EHH; extract directional candidates|
|6|`run\\\\\\\_pi\\\\\\\_ratio.sh`|Nucleotide diversity ratio (log2 pi, Z-scored)|
|7|`run\\\\\\\_intersection.py`|Three-statistic intersection + BEDTools annotation|
|8|`roh\\\\\\\_island\\\\\\\_detection.py`|Population-level ROH island detection|
|9|`run\\\\\\\_permutation.py`|Cross-study overlap permutation test|
|10|`pattern\\\\\\\_scoring.py`|Allele frequency pattern scoring for candidates|

PLINK ROH detection must be run before step 8. See the command below.

\---

## PLINK ROH command

Run once per population before `roh\\\\\\\_island\\\\\\\_detection.py`:

```bash
plink --bfile data/plink/ALL \\\\\\\\
      --keep samples/<pop>\\\\\\\_samples.txt \\\\\\\\
      --homozyg \\\\\\\\
      --homozyg-kb 300 \\\\\\\\
      --homozyg-snp 50 \\\\\\\\
      --homozyg-density 50 \\\\\\\\
      --homozyg-gap 1000 \\\\\\\\
      --homozyg-window-snp 50 \\\\\\\\
      --homozyg-window-het 3 \\\\\\\\
      --homozyg-window-missing 5 \\\\\\\\
      --out data/roh/<pop>\\\\\\\_roh
```

\---

## Dependencies

See `environment.yml` for the full conda environment, or install manually:

|Tool|Version|
|-|-|
|Python|3.14.4|
|scikit-allel|1.3.13|
|pandas|≥ 1.5|
|numpy|≥ 1.23|
|R|4.5.3|
|VCFtools|0.1.17|
|BCFtools|1.21|
|PLINK|1.9|
|selscan|1.2.0|
|BEAGLE|5.4|
|BEDTools|2.30|
|VEP|105|

\---

## Licence

MIT — see `LICENSE`.

