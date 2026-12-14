# ClimateEvo_CommonGarden

Code and data for **"Experimental climate change magnifies genetic vulnerabilities from mutation load and maladaptation"** (Leventhal, Ruffley, Carnegie Field Consortium & Exposito-Alonso).

In this project we planted synthetic populations of *Arabidopsis thaliana* in a fully factorial rainfall experiment at the Carnegie common garden (Stanford, CA) in 2021–2022. We crossed four watering frequencies (monthly, biweekly, weekly, every other day) with three amounts (200, 600 or 1,200 mm added on top of natural rain), and added a natural-rainfall treatment and a 50% rainfall-reduction treatment, for 14 treatments in total. The 245 accessions were grouped into five synthetic populations based on a genomic adaptation score for drought (polygenic score), genomic mutation load (pN/pS), or a southern range-edge origin. We tracked the survival and silique number of 14,231 plants, and then followed how the populations re-sowed themselves and grew into a second year.

This repository has everything needed to reproduce the figures, statistics and supplementary tables in the paper.

---

## Repository structure

```
ClimateEvo_CommonGarden/
├── data/                 Datasets 1–3 (the data collected or assembled for this study)
├── data-external/        Data from other sources (climate, mutation-load measures, previous experiments)
├── data-intermediate/    Files produced by our scripts and re-used by other scripts
├── data-raw/             Weather station records and the watering schedule
├── revision_popgen/      Genetic diversity and FST of the synthetic populations (Tables S3a-b; has its own README)
├── scripts/              One script per main figure, plus supplementary figures and tables
├── figs/                 Figure panels written by the scripts (assembled into final figures in Illustrator)
└── tables/               Statistics and supplementary tables written by the scripts (.csv and .docx)
```

## Data

### `data/`
| File | What it is |
|---|---|
| `Dataset_1_accession_information.csv` | One row per accession (n = 245): ID, name, country, latitude/longitude, adaptation score (`local_adaptation_score`) and the all-variant mutation load used to build the populations (`mutation_load_pn_ps`). |
| `Dataset_2_experimental_and_fitness_information.csv` | One row per plant in year 1 (n = 14,231): accession (`id`), survival (`surv`, 0/1), silique number (`sil`, NA if the plant died), flowering time (`ft`), tray, irrigation zone, position in the tray (`cl`, `rw`), synthetic population (`hyp`), treatment (`trmt`), and treatment frequency and amount. |
| `Dataset_3_years2and3_fitness.csv` | Estimated tray totals of plants and siliques in years 2 and 3 (from the sampling-based census; see Methods 6). Only year 2 is analysed in the paper. |

Notes:
- In the data and code, the "every other day" treatments are labelled `Daily`.
- Synthetic populations in `hyp` are named `high polygenic score`, `low polygenic score`, `high mutation load`, `low mutation load` and `edge`. Accessions can belong to more than one population (Table S2a).

### `data-external/`
| File | What it is |
|---|---|
| `mutation_load_measures/relative_dn_ds_no_introns.csv` | Coding-only pN/pS, the mutation load used in all analyses (`dn_ds`). |
| `mutation_load_measures/*` | Alternative load measures compared in Fig. S11 and Table S9: all-variant, missense-only, site-standardized dN/dS, *A. lyrata*-polarized, SIFT-deleterious N/S (`dn_ds_snpsift.csv`) and loss-of-function genes (`File_S3A_LoF_matrix.csv`). |
| `climate_and_phenotype_dataset.csv` | WorldClim 1.4 monthly precipitation normals (`prec1`–`prec12`) and BioClim variables (older WorldClim units, e.g. temperature × 10) at each accession's site of origin. The November–May precipitation total is used in Fig. 1D, Table S1, Fig. S17B and Table S2b. |
| `2029gcvprec.tsv`, `2029gterraprec.tsv` | TerraClimate monthly precipitation (1958–2017) and its year-to-year coefficient of variation at each site of origin (Fig. 1D, Table S1, Fig. S5A–C, Table S14a–b). |
| `worldclim/` | WorldClim 2.1 rasters (bio1, bio12, bio15) used for the population maps and climate ranges (Fig. S17, Table S2b). |
| `worldclim21_monthly_tavg_prec_at_accessions.csv` | WorldClim 2.1 monthly mean temperature and precipitation (1970–2000) at each site of origin and at the common garden, used for the predicted growing season (Fig. S5D–F, Table S14). Written by `Supplementary_figures.R` from the monthly rasters the first time it runs (see "Files not included"); `id = garden` is the common garden. |
| `ExpositoAlonso2019_madrid_tuebingen_fitness.csv` | Survival of the same accessions in the Madrid and Tübingen rainfall gardens (Exposito-Alonso et al. 2019), used to test whether the adaptation score predicts beyond Madrid survival (Table S7b). |
| `515_ecotype_list.tsv` | The 515 accessions grown in Madrid and Tübingen. |

### `data-intermediate/`
| File | What it is |
|---|---|
| `245g_pca_results.csv` | Genomic principal components (PLINK) of the 245 accessions, used as covariates for population structure. |
| `pca_loadings_with_megan_pc_trait_data_pgs_and_ml.csv` | Phenotypic PCs and trait values from Ruffley et al. 2024 for our accessions (Fig. 3, Figs. S10, S12). |
| `stanford_weathter_data_plus_treatment_additions_and_reduction_2021_2022.csv` | Daily water received by each treatment in year 1 (Fig. 1E, Fig. S5, Table S14a). |
| `figS8_bootstrap_resamples.csv` | Saved bootstrap resamples for Fig. S8 (see "Slow steps" below). |

### `data-raw/`
Stanford weather station records for 2021–22, 2022–23 and 2023–24, and the watering schedule for 2021–22.

---

## Scripts

All scripts are in `scripts/`. At the top of each script, set `mypath` to the location of this folder on your computer.

| Script | What it makes |
|---|---|
| `Figure1.R` | Fig. 1D–G: survival by home-site rainfall variability, cumulative water by treatment, and survival and silique number across treatments, with the GLMMs testing treatment effects (Tables S1, S4). |
| `Figure2.R` | Fig. 2A–F: adaptation score and mutation load vs latitude, survival of the paired synthetic populations, predictability across treatments, the load × adaptation score interaction, and per-treatment effects. Also writes Tables S6, S7a–c and S9a–d, and Fig. S11. |
| `Figure3.R` | Fig. 3A–F: the fast–slow phenotypic axis, its relationship with adaptation score and load, the fitness PCA and selection along the precipitation gradient (Table S10, Figs. S10, S12). |
| `Figure4.R` | Fig. 4A–C: rainfall in each year, population size at planting, year 1 and year 2, and population growth rate log(N2/N1) (Table S15). Also tests the choice of the eight treatments followed into year 2. |
| `Supplementary_figures.R` | All other supplementary figures (Figs. S1, S4–S9, S13–S17) and the remaining supplementary tables (Tables S2, S5, S8, S11–S14, S16). Fig. S5 compares the water each treatment received with rainfall at the sites of origin, and with each site's predicted growing season (rule of Lasky et al. 2012: a month is a growing month when mean temperature ≥ 4 °C and precipitation in mm ≥ 2 × mean temperature), with the percentages in Table S14. |
| `Supplementary_tables.R` | Collects the supplementary table CSVs into one formatted Word document (`tables/Supplementary_tables.docx`) with captions. |
| `table_utils.R` | Helper functions sourced by every script: rounds tables to sensible significant figures and formats P values. |

### Run order
1. `Figure1.R`
2. `Figure2.R`
3. `Figure3.R`
4. `Figure4.R`
5. `Supplementary_figures.R` (it reads some tables written by `Figure2.R` and `Figure3.R`)
6. `Supplementary_tables.R`

It is safest to run `Supplementary_tables.R` in a fresh R session.

### Slow steps
A few analyses take a long time, so each has a switch near the start of its section:
- `run_mcmc` in `Supplementary_figures.R`: the MCMCglmm variance partitioning (Table S5). Off by default; the saved results are used.
- `run_boot` in `Supplementary_figures.R`: the bootstrap for Fig. S8 (about 20–30 min). It runs only if `data-intermediate/figS8_bootstrap_resamples.csv` does not exist; set it to `TRUE` to redo it.
- `run_glmm_fig2` in `Figure2.R`: the plant-level GLMMs with tray and accession random effects (Table S7c), a few minutes.

### Files not included in this repository
Because of their size, a few inputs live on our lab drive rather than here: the full set of 19 WorldClim 2.1 BioClim rasters (used for the climate benchmark in Fig. S8 and the Fig. 2A map backgrounds) and the raw soil-moisture logger files (Fig. S4). The scripts point to these with `drivepath`. The rasters can be downloaded from [WorldClim](https://www.worldclim.org/data/worldclim21.html) (2.5 arc-minute BioClim variables). The WorldClim 2.1 monthly mean temperature and precipitation rasters (2.5 arc-minute `tavg` and `prec`, about 500 MB) are needed only once, to write `data-external/worldclim21_monthly_tavg_prec_at_accessions.csv`, which is included. To redo that step, download both from the same page, unzip them into `data-external/worldclim_monthly/` (ignored by git) and delete the CSV.

---

## Software

Analyses were run in R 4.4.0 with: `dplyr`, `tidyr`, `ggplot2`, `cowplot`, `RColorBrewer`, `ggbeeswarm`, `GGally`, `lme4`, `glmmTMB`, `MuMIn`, `MCMCglmm`, `terra`, `flextable` and `officer`.

The genomic metrics were computed before these analyses (see Methods 2): mutation load with SnpEff, SnpSift/SIFT and bcftools on the 1001 Genomes VCF, and the adaptation score with GEMMA (GWA of survival in the Madrid experiment) and PLINK 2.

---

## Citation

If you use these data or code, please cite the paper: Leventhal, L., Ruffley, M. R., Carnegie Field Consortium & Exposito-Alonso, M. *Experimental climate change magnifies genetic vulnerabilities from mutation load and maladaptation.* [journal, year, DOI]

Questions: Laura Leventhal or Moises Exposito-Alonso (moisesexpositoalonso@gmail.com).
