# This script provides the code to create all figure components and all statistical analyses regarding Figure 3
# (adaptation score and mutation load vs the fast-to-slow phenotypic axis; fitness PCA; selection along the gradient)
mypath <- ("~/Documents/ClimateEvo_CommonGarden/")
source(paste0(mypath, "scripts/table_utils.R"))   # save_table(): writes tables with sensible significant figures

# Packages
library(dplyr)
library(tidyr)
library(ggplot2)
library(cowplot)
library(lme4)      # plant-level robustness GLMMs (end of script)
library(glmmTMB)   # plant-level robustness GLMMs (end of script)

## Notes on the input data
##  - data-intermediate/pca_loadings_with_megan_pc_trait_data_pgs_and_ml.csv has 294 rows for 245 accessions
##    (49 accessions appear twice with identical rows); duplicates are removed with distinct(id).
##  - Fig. 3B-C: Pearson r and P are printed in the panel (no fitted line).
##  - Fig. 3E-F: bounded model fits with 95% CI ribbons: quasibinomial for survival, quasipoisson (log link)
##    for siliques.
##  - Every correlation is also fitted with genomic PCs 1-3 as covariates (population structure).
##  - The fitness PCA (Fig. 3D) uses Dataset_2 (245 accessions).

##### INPUT FILES ####
## data/Dataset_1_accession_information.csv          local_adaptation_score (= polygenicscore_continuous)
## data-external/mutation_load_measures/relative_dn_ds_no_introns.csv   dn_ds = coding-only pN/pS (load;
##     see the mutation-load notes at the top of Figure2.R). The all-variant measure
##     (Dataset_1 mutation_load_pn_ps) is kept as load_allvariants for comparison.
## data/Dataset_2_experimental_and_fitness_information.csv   plant-level survival/siliques (14,231 plants)
## data-intermediate/245g_pca_results.csv             genomic PCs (PLINK) of the 245 accessions
## data-intermediate/pca_loadings_with_megan_pc_trait_data_pgs_and_ml.csv
##     from <drive>/data/. Columns used: pc1_megan_traits, pc2_megan_traits (phenotypic
##     PCs of the curated trait matrix from Ruffley et al. 2024, computed by Megan Ruffley for all 515
##     accessions, file <drive>/data-external/first_3_pc_loadings_megan.csv), and the 15 trait columns
##     (atlas1001 imputed phenotypes). Its own polygenicscore_continuous / dn_ds columns are identical
##     to Dataset_1 and are dropped here.

#### useful ####
trmt_order <- c("-50% CA", "Natural CA",
                "Monthly min", "Monthly med", "Monthly max",
                "Biweekly min", "Biweekly med", "Biweekly max",
                "Weekly min", "Weekly med", "Weekly max",
                "Daily min", "Daily med", "Daily max")
trmt_cols <- setNames(colorRampPalette(c("#9ecae1", "#08306b"))(length(trmt_order)), trmt_order)

normalize. <- function(x) (x - min(x, na.rm = TRUE)) / (max(x, na.rm = TRUE) - min(x, na.rm = TRUE))
# adaptation score scaled to [-1, 1] on each side of the median
normalizeeachside <- function(x) {
  xtmp <- x
  xtmp[x >= median(x)] <- normalize.(x[x >= median(x)])
  xtmp[x < median(x)]  <- -normalize.(abs(x[x < median(x)]))
  xtmp
}
fmt_p <- function(p) ifelse(p < 0.001, formatC(p, format = "e", digits = 1), formatC(signif(p, 2), format = "fg"))
r_label <- function(x, y) {
  ct <- cor.test(x, y, method = "pearson")
  sprintf("r = %.2f, P = %s", ct$estimate, fmt_p(ct$p.value))
}

#### load data ####
acc_info <- read.csv(paste0(mypath, "data/Dataset_1_accession_information.csv")) |>
  left_join(read.csv(paste0(mypath, "data-external/mutation_load_measures/relative_dn_ds_no_introns.csv")) |>
              dplyr::select(id = Ecotype, mutation_load_coding = dn_ds), by = "id")
stopifnot(!anyNA(acc_info$mutation_load_coding))
plants   <- read.csv(paste0(mypath, "data/Dataset_2_experimental_and_fitness_information.csv"))
gpcs <- read.csv(paste0(mypath, "data-intermediate/245g_pca_results.csv")) |>
  dplyr::select(id = IID, gPC1 = PC1, gPC2 = PC2, gPC3 = PC3)

pheno_raw <- read.csv(paste0(mypath, "data-intermediate/pca_loadings_with_megan_pc_trait_data_pgs_and_ml.csv"))
nrow(pheno_raw); length(unique(pheno_raw$id))   # rows vs unique accessions
pheno <- pheno_raw |>
  dplyr::select(-X, -polygenicscore_continuous, -dn_ds) |>
  distinct(id, .keep_all = TRUE)
stopifnot(nrow(pheno) == length(unique(pheno$id)))

df <- acc_info |>
  inner_join(pheno, by = "id") |>
  inner_join(gpcs, by = "id") |>
  mutate(pc1 = pc1_megan_traits, pc2 = pc2_megan_traits,
         pgs = local_adaptation_score,
         pgsnormalized = normalizeeachside(local_adaptation_score),
         load = mutation_load_coding,             # coding-only pN/pS (used)
         load_allvariants = mutation_load_pn_ps)   # all-variant measure, for comparison
nrow(df)   # 245

# bivariate colour for each accession (phenotypic PC1 x PC2)
df$col_hex <- rgb(1 - normalize.(df$pc1), normalize.(df$pc2), normalize.(df$pc1))


#####*********************************************************************######
#### Fig 3A: phenotypic PC1 vs flowering time at 16C ####
fig3A <- ggplot(df, aes(x = FT16, y = pc1)) +
  geom_point(aes(colour = col_hex), size = 1.2, alpha = 0.95, shape = 16) +
  scale_colour_identity() +
  annotate("text", x = -Inf, y = Inf, hjust = -0.05, vjust = 1.5, size = 2.3,
           label = r_label(df$FT16, df$pc1)) +
  labs(x = "Days to flowering at 16 °C (FT16)", y = "Phenotypic PC1 (fast → slow)") +
  theme_cowplot(font_size = 7)
fig3A
ggsave(paste0(mypath, "figs/fig3A_pc1_vs_FT16.pdf"), fig3A, width = 2.2, height = 2.2)

# colour legend for the bivariate palette
grid <- expand.grid(pc1 = seq(0, 1, length.out = 60), pc2 = seq(0, 1, length.out = 60))
grid$col_hex <- rgb(1 - grid$pc1, grid$pc2, grid$pc1)
fig3_legend <- ggplot(grid, aes(pc1, pc2, fill = col_hex)) + geom_tile() + scale_fill_identity() +
  coord_fixed() + labs(x = "PC1", y = "PC2") + theme_cowplot(font_size = 6) +
  theme(axis.text = element_blank(), axis.ticks = element_blank(), axis.line = element_blank())
ggsave(paste0(mypath, "figs/fig3_colour_legend.pdf"), fig3_legend, width = 0.8, height = 0.8)


#####*********************************************************************######
#### Fig 3B-C: phenotypic PC1 vs adaptation score and mutation load ####
## Pearson r and P are printed in each panel (no fitted line).
scatter_pc1 <- function(xvar, xlab) {
  ggplot(df, aes(x = .data[[xvar]], y = pc1)) +
    geom_point(aes(colour = col_hex), size = 1.2, alpha = 0.95, shape = 16) +
    scale_colour_identity() +
    annotate("text", x = -Inf, y = Inf, hjust = -0.05, vjust = 1.5, size = 2.3,
             label = r_label(df[[xvar]], df$pc1)) +
    labs(x = xlab, y = "Phenotypic PC1 (fast → slow)") +
    theme_cowplot(font_size = 7)
}
# x = adaptation score scaled to [-1, 1] on each side of the median, as in Fig. 2A/2D. The printed r is on
# the scaled score; raw-score r and PC-adjusted versions are in tables/fig3ABC_pearson_and_genomicPC_models.csv.
fig3B <- scatter_pc1("pgsnormalized",  "Adaptation score (scaled PGS)")
fig3C <- scatter_pc1("load", "Mutation load (coding pN/pS)")
fig3B; fig3C
ggsave(paste0(mypath, "figs/fig3B_pc1_vs_adaptation_score.pdf"), fig3B, width = 2.2, height = 2.2)
ggsave(paste0(mypath, "figs/fig3C_pc1_vs_mutation_load.pdf"),    fig3C, width = 2.2, height = 2.2)

## Stats for 3B/3C + robustness to population structure (3 genomic PCs as covariates)
## Variables z-scored so the estimate with no covariates equals Pearson r.
pc_robust <- function(yvar, xvar) {
  d <- df |> dplyr::select(y = all_of(yvar), x = all_of(xvar), gPC1, gPC2, gPC3) |> na.omit() |>
    mutate(y = as.numeric(scale(y)), x = as.numeric(scale(x)))
  ct <- cor.test(d$x, d$y, method = "pearson")
  f1 <- lm(y ~ x + gPC1 + gPC2 + gPC3, data = d)
  c1 <- summary(f1)$coefficients["x", ]
  data.frame(response = yvar, predictor = xvar, n = nrow(d),
             pearson_r = unname(ct$estimate), pearson_P = ct$p.value,
             ci_low = ct$conf.int[1], ci_high = ct$conf.int[2],
             std_beta_with_gPCs = c1[["Estimate"]], se_with_gPCs = c1[["Std. Error"]],
             P_with_gPCs = c1[["Pr(>|t|)"]],
             R2_gPCs_only = summary(lm(y ~ gPC1 + gPC2 + gPC3, data = d))$r.squared,
             R2_full = summary(f1)$r.squared)
}
fig3BC_stats <- bind_rows(
  pc_robust("pc1", "pgs"),
  pc_robust("pc1", "pgsnormalized"),   # scaled score (as plotted)
  pc_robust("pc1", "load"),
  pc_robust("pc1", "load_allvariants"),   # all-variant load measure
  pc_robust("pc1", "FT16")             # 3A
)
fig3BC_stats
save_table(fig3BC_stats, "fig3ABC_pearson_and_genomicPC_models")

## Covariation between adaptation score and mutation load: linear models of load on the adaptation score,
## with and without genomic PCs 1-3.
m_load0 <- lm(scale(load) ~ scale(pgs), data = df)
m_load1 <- lm(scale(load) ~ scale(pgs) + gPC1 + gPC2 + gPC3, data = df)
m_loadPC <- lm(scale(load) ~ gPC1 + gPC2 + gPC3, data = df)
summary(m_load0); summary(m_load1)
anova(m_loadPC, m_load1)   # does adaptation score add anything beyond structure?
load_vs_pgs <- data.frame(
  model = c("load ~ score", "load ~ score + gPC1-3", "load ~ gPC1-3"),
  beta_score = c(coef(m_load0)[2], coef(m_load1)[2], NA),
  P_score = c(summary(m_load0)$coefficients[2, 4], summary(m_load1)$coefficients[2, 4], NA),
  R2 = c(summary(m_load0)$r.squared, summary(m_load1)$r.squared, summary(m_loadPC)$r.squared))
load_vs_pgs
save_table(load_vs_pgs, "fig3_load_vs_adaptation_score_models")


#####*********************************************************************######
#### Fig S13-S14 support: individual traits vs adaptation score / load, with and without gPCs ####
## Pearson r and P for each trait, with and without genomic PCs 1-3.
traits <- c("FT16", "Delta_13C", "X106_Secondary_Dormancy", "X94_Seed_Dormancy", "Growth_rate",
            "Root_horizontal_index_avg", "Root_growth_rate_avg", "RGR", "stomata_density",
            # the remaining traits in the file (not plotted in S13/S14)
            "Stomatal_density_in_first_leaf", "StomatalIndex_mild_drought", "StomatalIndex_well_watered",
            "FT_mli", "Flowering_time", "FT10")
trait_stats <- bind_rows(lapply(traits, function(t) bind_rows(pc_robust(t, "pgs"), pc_robust(t, "load")))) |>
  group_by(predictor) |>
  mutate(pearson_P_BH = p.adjust(pearson_P, "BH"), P_with_gPCs_BH = p.adjust(P_with_gPCs, "BH")) |>
  ungroup()
trait_stats
save_table(trait_stats, "figS10_S12_trait_correlations_with_genomicPCs")


#####*********************************************************************######
#### Fig 3D: PCA of survival across the 14 treatments ("fitness PCs") ####
## Accession x treatment matrix of mean survival; centred, not scaled.
surv_wide <- plants |>
  group_by(id, trmt) |>
  summarise(surv = mean(surv), .groups = "drop") |>
  pivot_wider(id_cols = id, names_from = trmt, values_from = surv) |>
  dplyr::select(id, all_of(trmt_order))
stopifnot(!anyNA(surv_wide))
fit_pca <- prcomp(surv_wide[, trmt_order], center = TRUE, scale. = FALSE)
pve <- fit_pca$sdev^2 / sum(fit_pca$sdev^2)
round(pve[1:3], 3)   # proportion of variance explained

fit_scores <- data.frame(id = surv_wide$id, fitPC1 = fit_pca$x[, 1], fitPC2 = fit_pca$x[, 2],
                         mean_surv = rowMeans(surv_wide[, trmt_order]))
# orient PC1 so that higher = higher survival (sign of a PC is arbitrary)
if (cor(fit_scores$fitPC1, fit_scores$mean_surv) < 0) {
  fit_scores$fitPC1 <- -fit_scores$fitPC1
  fit_pca$rotation[, 1] <- -fit_pca$rotation[, 1]
}
fit_loadings <- data.frame(trmt = trmt_order, PC1_loading = fit_pca$rotation[trmt_order, 1],
                           PC2_loading = fit_pca$rotation[trmt_order, 2])
fit_loadings
save_table(fit_loadings, "fig3D_fitness_pca_loadings")

df <- df |> left_join(fit_scores, by = "id")
## Support for fitness PC1 as a major fitness axis: PVE, loadings, correlation with overall mean survival,
## and association with phenotypic PC1.
fitpc_stats <- data.frame(
  PVE_PC1 = pve[1], PVE_PC2 = pve[2],
  r_fitPC1_meansurv = cor(df$fitPC1, df$mean_surv),
  r_fitPC1_phenoPC1 = cor.test(df$fitPC1, df$pc1)$estimate,
  P_fitPC1_phenoPC1 = cor.test(df$fitPC1, df$pc1)$p.value,
  beta_phenoPC1_with_gPCs = coef(lm(scale(fitPC1) ~ scale(pc1) + gPC1 + gPC2 + gPC3, df))[2],
  P_phenoPC1_with_gPCs = summary(lm(scale(fitPC1) ~ scale(pc1) + gPC1 + gPC2 + gPC3, df))$coefficients[2, 4])
fitpc_stats
save_table(fitpc_stats, "fig3D_fitness_pca_summary")

# sensitivity: scaled PCA (each treatment weighted equally)
pve_scaled <- with(prcomp(surv_wide[, trmt_order], center = TRUE, scale. = TRUE), sdev^2 / sum(sdev^2))
round(pve_scaled[1:3], 3)

# Plotted on the scaled fitness PCs (each side of the median scaled to [-1, 1]); statistics above use the raw
# PC scores.
df <- df |> mutate(fitPC1_scaled = normalizeeachside(fitPC1), fitPC2_scaled = normalizeeachside(fitPC2))
fig3D <- ggplot(df, aes(x = fitPC1_scaled, y = fitPC2_scaled)) +
  geom_point(aes(colour = col_hex), size = 1.2, alpha = 0.95, shape = 16) +
  scale_colour_identity() +
  labs(x = sprintf("Fitness PC1, scaled (%.0f%%)", 100 * pve[1]), y = sprintf("Fitness PC2, scaled (%.0f%%)", 100 * pve[2])) +
  theme_cowplot(font_size = 7)
fig3D
ggsave(paste0(mypath, "figs/fig3D_fitness_pca.pdf"), fig3D, width = 2.2, height = 2.2)


#####*********************************************************************######
#### Fig 3E-F: phenotypic PC1 vs survival and siliques across the gradient ####
## Points = accession means per treatment. Lines = bounded model fits with 95% CI:
##   survival: quasibinomial GLM on accession counts cbind(alive, dead)  -> stays within 0-1
##   siliques: quasipoisson GLM on accession silique totals with offset(log(n plants)), dead plants = 0
##             -> fitted mean siliques per plant, stays above 0
## Accession (not plant) is the unit in both, so plants of the same accession are not treated as independent.
## Quasi families absorb overdispersion among accessions (the dispersion is in the table).
plants_pc <- plants |>
  mutate(sil0 = ifelse(is.na(sil), 0, sil)) |>      # sil is NA exactly when the plant died
  inner_join(dplyr::select(df, id, pc1, gPC1, gPC2, gPC3), by = "id")

acc_trmt <- plants_pc |>
  group_by(id, trmt, pc1, gPC1, gPC2, gPC3) |>
  summarise(n = n(), alive = sum(surv), prop_surv = mean(surv),
            sil_total = sum(sil0), mean_sil = mean(sil0), .groups = "drop")

fit_one <- function(s, response) {
  if (response == "surv") {
    f0 <- glm(cbind(alive, n - alive) ~ pc1, family = quasibinomial, data = s)
    f1 <- glm(cbind(alive, n - alive) ~ pc1 + gPC1 + gPC2 + gPC3, family = quasibinomial, data = s)
  } else {
    f0 <- glm(sil_total ~ pc1 + offset(log(n)), family = quasipoisson, data = s)
    f1 <- glm(sil_total ~ pc1 + gPC1 + gPC2 + gPC3 + offset(log(n)), family = quasipoisson, data = s)
  }
  list(f0 = f0, f1 = f1)
}

fig3EF_stats <- bind_rows(lapply(c("surv", "sil"), function(resp) {
  bind_rows(lapply(trmt_order, function(t) {
    s <- filter(acc_trmt, trmt == t)
    m <- fit_one(s, resp)
    c0 <- summary(m$f0)$coefficients["pc1", ]; c1 <- summary(m$f1)$coefficients["pc1", ]
    data.frame(response = ifelse(resp == "surv", "survival (logit)", "siliques (log)"), trmt = t,
               slope = c0[["Estimate"]], se = c0[["Std. Error"]], t = c0[["t value"]], P = c0[["Pr(>|t|)"]],
               dispersion = summary(m$f0)$dispersion,
               slope_gPCs = c1[["Estimate"]], se_gPCs = c1[["Std. Error"]], P_gPCs = c1[["Pr(>|t|)"]])
  }))
})) |>
  group_by(response) |>
  mutate(P_BH = p.adjust(P, "BH"), P_gPCs_BH = p.adjust(P_gPCs, "BH")) |>
  ungroup()
fig3EF_stats
save_table(fig3EF_stats, "fig3EF_selection_on_pc1_by_treatment")

pred_curves <- function(resp) {
  bind_rows(lapply(trmt_order, function(t) {
    s <- filter(acc_trmt, trmt == t)
    f <- fit_one(s, resp)$f0
    nd <- data.frame(pc1 = seq(min(df$pc1), max(df$pc1), length.out = 100), n = 1)  # n = 1 -> per plant
    p <- predict(f, newdata = nd, type = "link", se.fit = TRUE)
    inv <- if (resp == "surv") plogis else exp
    data.frame(trmt = t, pc1 = nd$pc1, fit = inv(p$fit),
               lower = inv(p$fit - 1.96 * p$se.fit), upper = inv(p$fit + 1.96 * p$se.fit))
  })) |> mutate(trmt = factor(trmt, levels = rev(trmt_order)))   # wettest (Daily max) on the left
}

panel_EF <- function(resp) {
  yvar <- ifelse(resp == "surv", "prop_surv", "mean_sil")
  curves <- pred_curves(resp)
  p <- ggplot(mutate(acc_trmt, trmt = factor(trmt, levels = rev(trmt_order))), aes(x = pc1, y = .data[[yvar]])) +
    geom_point(colour = "grey80", size = 0.5, shape = 16) +
    geom_ribbon(data = curves, aes(x = pc1, ymin = lower, ymax = upper, fill = trmt), inherit.aes = FALSE, alpha = 0.35) +
    geom_line(data = curves, aes(x = pc1, y = fit, colour = trmt), inherit.aes = FALSE, linewidth = 0.6) +
    scale_colour_manual(values = trmt_cols, guide = "none") +
    scale_fill_manual(values = trmt_cols, guide = "none") +
    facet_wrap(~ trmt, nrow = 1) +
    labs(x = "Phenotypic PC1 (fast → slow)") +
    theme_cowplot(font_size = 7) +
    theme(strip.background = element_blank(), panel.spacing = unit(0.25, "lines"),
          axis.text.x = element_blank(), axis.ticks.x = element_blank())
  if (resp == "surv") {
    p + scale_y_continuous(limits = c(0, 1)) + labs(y = "Survival")
  } else {
    # log(1 + x) axis; the fit itself is a log-link GLM
    p + scale_y_continuous(trans = "log1p", breaks = c(0, 1, 5, 20, 50, 150)) + labs(y = "Siliques per plant")
  }
}
fig3E <- panel_EF("surv")
fig3F <- panel_EF("sil")
fig3E; fig3F
ggsave(paste0(mypath, "figs/fig3E_survival_by_pc1.pdf"), fig3E, width = 6.25, height = 1)
ggsave(paste0(mypath, "figs/fig3F_siliques_by_pc1.pdf"), fig3F, width = 6.25, height = 1)


#####*********************************************************************######
#### Robustness: plant-level GLMMs with tray (same structure as Fig. 2B) ####
## Plants share trays and accessions, so a plant-level model needs (1|tray) + (1|id).
## Use as a robustness check for 3E-F; slow to run (14 treatments x 2 responses).
run_glmm <- FALSE
if (run_glmm) {
  plants_pc$pc1_z <- as.numeric(scale(plants_pc$pc1))
  glmm_stats <- bind_rows(lapply(trmt_order, function(t) {
    s <- filter(plants_pc, trmt == t)
    g_s <- tryCatch(glmer(surv ~ pc1_z + (1 | tray) + (1 | id), family = binomial, data = s,
                          control = glmerControl(optimizer = "bobyqa")), error = function(e) NULL)
    g_f <- tryCatch(glmmTMB(sil0 ~ pc1_z + (1 | tray) + (1 | id), family = nbinom2, data = s),
                    error = function(e) NULL)
    cs <- if (is.null(g_s)) rep(NA, 3) else summary(g_s)$coefficients["pc1_z", c(1, 2, 4)]
    cf <- if (is.null(g_f)) rep(NA, 3) else summary(g_f)$coefficients$cond["pc1_z", c(1, 2, 4)]
    data.frame(trmt = t,
               surv_beta = cs[1], surv_se = cs[2], surv_P = cs[3],
               sil_beta = cf[1], sil_se = cf[2], sil_P = cf[3])
  })) |>
    mutate(surv_P_BH = p.adjust(surv_P, "BH"), sil_P_BH = p.adjust(sil_P, "BH"))
  glmm_stats
  save_table(glmm_stats, "fig3EF_glmm_plant_level_tray_random")
}


#####*********************************************************************######
#### Assemble (final layout in Illustrator) ####
top <- plot_grid(fig3A, fig3B, fig3C, fig3D, nrow = 1, labels = c("A", "B", "C", "D"), label_size = 8)
fig3 <- plot_grid(top, fig3E, fig3F, ncol = 1, rel_heights = c(1.6, 1, 1), labels = c("", "E", "F"), label_size = 8)
ggsave(paste0(mypath, "figs/Figure3_assembled.pdf"), fig3, width = 7, height = 4.5)
