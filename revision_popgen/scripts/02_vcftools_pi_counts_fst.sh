#!/usr/bin/env bash
# Per-population pi (vcftools --site-pi, as in Laura's pi_diversity_for_each_pop_script.txt / run_pop_stats.sh),
# allele counts per site (vcftools --counts; used for segregating sites and Watterson's theta),
# and pairwise Weir & Cockerham Fst (vcftools --weir-fst-pop).
# Input VCF: subset_248.vcf.gz = 248 accessions taken from the 1001 Genomes biallelic SNP VCF
# (1001gbi.recode.vcf.gz), i.e. all biallelic SNPs, no MAF filter, missing calls kept.
set -euo pipefail
cd "$(dirname "$0")/.."   # the folder that contains scripts/
VCF_IN=data-external/subset_248.vcf.gz
VCF=data/subset_248.GT.vcf.gz
OUT=results/vcftools
mkdir -p "$OUT" data/pops_pairs
POPS=(edge high_mutation_load high_polygenic_score low_mutation_load low_polygenic_score)

# 1) GT-only copy (drops GQ/DP/INFO; same sites, same genotypes) so vcftools parses faster
if [ ! -s "$VCF" ]; then
  bcftools annotate -x INFO,^FORMAT/GT --threads 6 -Oz -o "$VCF" "$VCF_IN"
fi

# 2) all population accessions must be in the VCF
bcftools query -l "$VCF" | sort > data/vcf_samples.txt
for p in "${POPS[@]}"; do
  comm -23 <(sort data/pops/$p.samples) data/vcf_samples.txt > data/pops/$p.missing_in_vcf
  echo "$p: $(wc -l < data/pops/$p.samples) listed, $(wc -l < data/pops/$p.missing_in_vcf) missing in VCF"
done

# 3) pair lists without the accessions the two populations share
for ((i=0;i<${#POPS[@]};i++)); do for ((j=i+1;j<${#POPS[@]};j++)); do
  a=${POPS[$i]}; b=${POPS[$j]}
  comm -23 <(sort data/pops/$a.samples) <(sort data/pops/$b.samples) > data/pops_pairs/${a}__${b}.A.noshared
  comm -13 <(sort data/pops/$a.samples) <(sort data/pops/$b.samples) > data/pops_pairs/${a}__${b}.B.noshared
done; done

# 4) job list, run 8 at a time
JOBS=$OUT/jobs.txt; : > "$JOBS"
for p in "${POPS[@]}"; do
  echo "vcftools --gzvcf $VCF --keep data/pops/$p.samples --site-pi --out $OUT/$p > $OUT/$p.sitepi.stdout 2>&1" >> "$JOBS"
  echo "vcftools --gzvcf $VCF --keep data/pops/$p.samples --counts --out $OUT/$p > $OUT/$p.counts.stdout 2>&1" >> "$JOBS"
done
for ((i=0;i<${#POPS[@]};i++)); do for ((j=i+1;j<${#POPS[@]};j++)); do
  a=${POPS[$i]}; b=${POPS[$j]}
  echo "vcftools --gzvcf $VCF --weir-fst-pop data/pops/$a.samples --weir-fst-pop data/pops/$b.samples --out $OUT/fst_all__${a}__${b} > $OUT/fst_all__${a}__${b}.stdout 2>&1" >> "$JOBS"
  echo "vcftools --gzvcf $VCF --weir-fst-pop data/pops_pairs/${a}__${b}.A.noshared --weir-fst-pop data/pops_pairs/${a}__${b}.B.noshared --out $OUT/fst_noshared__${a}__${b} > $OUT/fst_noshared__${a}__${b}.stdout 2>&1" >> "$JOBS"
done; done
wc -l "$JOBS"
# run 8 at a time (plain loop; macOS xargs -I truncates long commands). Jobs whose stdout log already shows "Run Time" are skipped.
running=0
while IFS= read -r job; do
  so=$(echo "$job" | sed -E 's/.* > ([^ ]+) 2>&1$/\1/')
  if [ -s "$so" ] && grep -q "Run Time" "$so"; then continue; fi
  bash -c "$job" &
  running=$((running+1))
  if [ "$running" -ge 8 ]; then wait; running=0; fi   # batches of 8 (macOS bash 3.2 has no wait -n)
done < "$JOBS"
wait
echo "vcftools jobs finished"
ls -la $OUT | head -60
