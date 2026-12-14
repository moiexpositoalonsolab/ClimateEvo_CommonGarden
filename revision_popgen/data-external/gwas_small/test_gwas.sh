#!/bin/bash

#SBATCH --time=0-01:00
#SBATCH --cpus-per-task=4
#SBATCH --mem-per-cpu=6G
#SBATCH --partition=savio3_htc
#SBATCH --account=ac_moilab
#SBATCH --job-name=field_survival
#SBATCH --output=survival_field_experiment_gwas.slurm.log
#SBATCH --mail-user=lleventhal@berkeley.edu
#SBATCH --mail-type=END,FAIL

# Load required modules if needed
#module load gemma

# update Working directory
cd /global/home/users/lleventhal/moilab/leventhal/gwas

# Linear Model
#gemma -bfile 515g -miss 0 -maf 0 -r2 1 -notsnp -lm 4 -o your_survival_field_experiment_gwas

#comment out this step once it is created the first time
#gemma -bfile 515g -gk -o 515g

# Then run LMM
#gemma -bfile 515g -miss 0 -maf 0 -r2 1 -notsnp -k output/515g.cXX.txt -lmm 4 -o weekly_min_field_experiment_gwas.lmm

#gemma -bfile 248_field -gk 1 -o 248_field

gemma -bfile 248_field \
      -miss 0 \
      -maf 0 \
      -r2 1 \
      -notsnp \
      -k output/248_field.cXX.txt \
      -lmm 4 \
      -n 7 \
      -o gwas_results_col7

