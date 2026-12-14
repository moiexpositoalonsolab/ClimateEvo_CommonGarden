#!/usr/bin/env bash
# Check of the "Genome pi/SNP diversity" column that Table S3a already had: mean per-site pi over the
# 1,353,386 SNPs of the 515-accession plink set (515g), for each synthetic population.
# Per site: pi = n/(n-1) * 2pq, with n = called chromosomes (two per accession, as vcftools --site-pi counts them).
# Inputs: data-external/515g.bed, 515g.bim, CopyOf515g_original.fam (has a header line), data/pops/*.samples
# Usage: bash scripts/03b_check_515g_pi_per_snp.sh [output_dir]     (default results/check515g)
set -euo pipefail
cd "$(dirname "$0")/.."
OUT=${1:-results/check515g}
mkdir -p "$OUT"
tail -n +2 data-external/CopyOf515g_original.fam > "$OUT/515g_nohdr.fam"
: > "$OUT/pi_per_snp_515g.tsv"
for p in low_polygenic_score high_polygenic_score high_mutation_load low_mutation_load edge; do
  awk '{print $1, $1}' data/pops/$p.samples > "$OUT/$p.keep"
  plink --bed data-external/515g.bed --bim data-external/515g.bim --fam "$OUT/515g_nohdr.fam" \
        --keep "$OUT/$p.keep" --freq counts --allow-no-sex --out "$OUT/$p" > /dev/null
  awk -v p=$p 'NR>1{n=$5+$6; if(n>1){s+=(n/(n-1))*2*($5/n)*($6/n); k++}} END{printf "%s\t%.4f\t%d\n", p, s/k, k}' "$OUT/$p.frq.counts" >> "$OUT/pi_per_snp_515g.tsv"
done
cat "$OUT/pi_per_snp_515g.tsv"
