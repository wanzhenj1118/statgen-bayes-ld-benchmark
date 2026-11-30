#!/usr/bin/env bash
# ==============================================================================
# Phase 3: Real 1000 Genomes (chr22, EUR vs EAS) + PLINK2 / GCTA / GCTB Pipeline
# ==============================================================================
# Purpose:
#   Extend the synthetic block-LD benchmark to real human LD blocks from public
#   1000 Genomes Phase 3 chr22 data (European EUR vs East Asian EAS panels).
#
# Prerequisites (install locally or load via UQ Bunya HPC modules):
#   - plink2   (https://www.cog-genomics.org/plink/2.0/)
#   - gcta64   (https://yanglab.westlake.edu.cn/software/gcta/)
#   - gctb     (https://gctbhub.cloud.edu.au/software/gctb/)
#   - R + SBayesRC (`remotes::install_github("zhilizheng/SBayesRC")`)
#
# Inputs expected under data/1000g/:
#   - ALL.chr22.phase3.vcf.gz   (1000 Genomes Phase 3 chr22 VCF)
#   - eur_samples.txt           (FID IID list of EUR individuals)
#   - eas_samples.txt           (FID IID list of EAS individuals)
# ==============================================================================

set -euo pipefail

DATA_DIR="data/1000g"
OUT_DIR="results/1000g_chr22"
mkdir -p "${OUT_DIR}"

echo "[Step 1] QC-filter biallelic common SNPs on chr22 and split EUR / EAS panels..."
plink2 \
  --vcf "${DATA_DIR}/ALL.chr22.phase3.vcf.gz" \
  --snps-only just-acgt \
  --max-alleles 2 \
  --maf 0.01 \
  --hwe 1e-6 \
  --geno 0.02 \
  --make-bed \
  --out "${OUT_DIR}/chr22_qc"

plink2 --bfile "${OUT_DIR}/chr22_qc" --keep "${DATA_DIR}/eur_samples.txt" --make-bed --out "${OUT_DIR}/chr22_eur"
plink2 --bfile "${OUT_DIR}/chr22_qc" --keep "${DATA_DIR}/eas_samples.txt" --make-bed --out "${OUT_DIR}/chr22_eas"

echo "[Step 2] Simulate quantitative trait (h2 = 0.40, 50 causal SNPs) on EAS via GCTA..."
shuf -n 50 "${OUT_DIR}/chr22_eas.bim" | awk '{print $2, 1.0}' > "${OUT_DIR}/causal_snps.txt"

gcta64 \
  --bfile "${OUT_DIR}/chr22_eas" \
  --simu-qt \
  --simu-causal-loci "${OUT_DIR}/causal_snps.txt" \
  --simu-hsq 0.40 \
  --simu-rep 1 \
  --out "${OUT_DIR}/eas_simu"

echo "[Step 3] Run marginal GWAS on EAS simulated phenotype via PLINK2..."
plink2 \
  --bfile "${OUT_DIR}/chr22_eas" \
  --pheno "${OUT_DIR}/eas_simu.phen" \
  --glm allow-no-covars \
  --out "${OUT_DIR}/eas_gwas"

echo "[Step 4] Build matched (EAS) vs mismatched (EUR) sparse/shrunk LD matrices via GCTB..."
gctb --bfile "${OUT_DIR}/chr22_eas" --make-sparse-ldm --chisq 0 --out "${OUT_DIR}/ldm_eas"
gctb --bfile "${OUT_DIR}/chr22_eur" --make-sparse-ldm --chisq 0 --out "${OUT_DIR}/ldm_eur"

echo "[Step 5] Run SBayesR / SBayesRC under matched vs mismatched LD (customize .ma file path)..."
echo "  Matched:    gctb --sbayes R --ldm ${OUT_DIR}/ldm_eas.ldm.sparse --gwas-summary ${OUT_DIR}/eas_gwas.ma --out ${OUT_DIR}/sbayesr_matched"
echo "  Mismatched: gctb --sbayes R --ldm ${OUT_DIR}/ldm_eur.ldm.sparse --gwas-summary ${OUT_DIR}/eas_gwas.ma --out ${OUT_DIR}/sbayesr_mismatched"
echo "Done. Compare test R^2 and convergence logs across matched vs mismatched LD!"
