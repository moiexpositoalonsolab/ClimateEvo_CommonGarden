# revision_popgen

Genetic diversity per base pair and FST for the five synthetic populations (Tables S3a and S3b of Leventhal et al., revision 2026). History and decisions: `log.md`.

Laptop folder: `~/climateevo_popgen_revision/`. Drive copy: `ClimateEvo_CommonGarden/revision_popgen/` (MOI-LAB-backup). Scripts find their own folder, so they run from either place once the inputs are in `data-external/`.

## Inputs (`data-external/`)

| File | Source | In the Drive copy |
|---|---|---|
| `Dataset_2_experimental_and_fitness_information.csv` | `ClimateEvo_CommonGarden/data/` | yes |
| `accession_list_by_synthetic_experimental_populations.csv` | `ClimateEvo_CommonGarden/data/` | yes |
| `subset_248.vcf.gz` (3.5 GB) | `field_experiment_ranges/climate.change.evo.exp/gwas/` | no, copy it from there |
| `515g.bed`, `515g.bim` | `climate.change.evo.exp/data-genomes/` | no, copy them from there |
| `CopyOf515g_original.fam`, `1001gbi.fam` | same project folder | yes |

`subset_248.vcf.gz` is the 1001 Genomes biallelic SNP VCF (`1001gbi.recode.vcf.gz`) for 248 accessions, no MAF filter, missing calls kept.

## Software

vcftools 0.1.16, bcftools 1.21, PLINK 1.90p, Python 3.11 with numpy 1.25 and pandas 2.3, curl.

## Run order

| Step | Command | Time | Output |
|---|---|---|---|
| 0 | `python3 scripts/00_make_population_lists.py` | seconds | `data/pops/*.samples` |
| 1 | `python3 scripts/01_sample_callable_sites.py` | about 10 min, needs internet | `data/callable_sample/win_*.tsv` (600 windows of 1 kb, all positions) |
| 2 | `bash scripts/02_vcftools_pi_counts_fst.sh` | about 30 min on 8 cores | `results/vcftools/` (per-site π, allele counts, FST logs) |
| 3 | `python3 scripts/03_summarise.py` | 2 min | `results/diversity_per_population.csv`, `results/diversity_per_population_all_filters.csv`, `results/fst_pairwise.csv` |
| 3b | `bash scripts/03b_check_515g_pi_per_snp.sh` | 1 min | `results/check515g/pi_per_snp_515g.tsv` (the older π per SNP column of Table S3a) |

- Step 1 downloads from the public 1001 Genomes server. The windows are fixed by a seed (20261120), and the downloaded windows are kept in `data/callable_sample/`, so step 1 does not need to be repeated. Windows already present are skipped.
- Step 2 skips jobs that already finished. `results/vcftools/` is not in the Drive copy (3.3 GB); step 2 regenerates it.
- The three result tables in `results/` are the numbers in Tables S3a and S3b.

## Scripts that edit the manuscript Google Doc (not part of the analysis)

`04_fill_table_S3.py`, `05_fst_table_S3b.py`, `07_S3b_symmetric_layout.py`, `08_S3a_reorder_columns.py` wrote the tables into the manuscript; `06_inspect_S3b.py` and `09_dump_docs_text.py` only read. They need Moi's Google credentials (`~/.gcp/token.json`) and were one-off edits of the document as it was on that day. They are kept as a record and should not be run again.

## What was re-run to check reproducibility (2026-11-24)

See the last entry of `log.md`.
