# This script provides the code to create all figure components and all statistical analyses regarding Figure 2
# (adaptation score and mutation load vs fitness across the precipitation gradient)
mypath <- ("~/Documents/ClimateEvo_CommonGarden/")
source(paste0(mypath, "scripts/table_utils.R"))   # save_table(): writes tables with sensible significant figures
# lab Drive folder (read only; WorldClim raster and map helper)
drivepath <- ("~/Library/CloudStorage/GoogleDrive-lauracleventhal@gmail.com/Shared drives/MOI-LAB-backup/field_experiment_ranges/climate.change.evo.exp/")

# Packages
library(dplyr)
library(tidyr)
library(ggplot2)
library(cowplot)
library(RColorBrewer)
library(lme4)

##### Mutation load measures ####
## Paths are in this project unless marked <drive> (= drivepath above). Values in [brackets] are the
## Pearson r / Spearman rho with the measure used, across the 245 accessions. All measures are compared
## in the supplementary figure at the end of this script.
##
## USED: coding-only pN/pS
##   data-external/mutation_load_measures/relative_dn_ds_no_introns.csv   column dn_ds
##       (from <drive>/data/relative_dn_ds_no_introns.csv; made by <drive>/scripts/get_realtive_dnds.R)
##   pN/pS_i = (N_i / 236,090) / (S_i / 222,526)
##     N_i = accession's protein-altering + splice variants vs Col-0 (SnpEff: missense, stop gained/lost,
##           start lost, frameshift, initiator codon, splice acceptor/donor/region classes)
##     S_i = accession's synonymous + stop-retained variants
##     236,090 / 222,526 = totals of those classes across the 515 accessions
##
## ALL-VARIANT pN/pS (used to assemble the high/low mutation-load populations)   [0.77 / 0.88]
##   data/Dataset_1_accession_information.csv                 column mutation_load_pn_ps
##   data/Dataset_2_experimental_and_fitness_information.csv  column mutation_load_continuous
##   Numerator = all variants with a non-synonymous annotation, including intergenic, intronic and UTR
##   annotations, divided by 1,141,517 (<drive>/data-genomes/515g_nonsyn_variants_by_type.txt).
##
## ALTERNATIVE MEASURES (robustness comparison)
##   data-external/mutation_load_measures/relative_dn_ds.csv  column missence_dn_ds        [0.99 / 0.97]
##       missense-only numerator (denominator 200,748).
##   data-external/mutation_load_measures/standardized_dn_ds_counts.csv  dn_ds             [0.99 / 0.98]
##       counts divided by numbers of synonymous / nonsynonymous sites.
##   data-external/mutation_load_measures/lyrata_relative_dn_ds.csv  relative_dnds_lyrata  [0.78 / 0.71]
##       polarized against A. lyrata (derived alleles only).
##   data-external/mutation_load_measures/dn_ds_snpsift.csv  dn_ds                         [0.59 / 0.44]
##       SIFT-deleterious nonsynonymous / synonymous count ratio (missense variants annotated with SIFT via
##       SnpSift, deleterious only; not scaled by panel totals).
##   data-external/mutation_load_measures/File_S3A_LoF_matrix.csv  (accession x gene 0/1)
##       loss-of-function genes, expressed per 1,000 synonymous variants (syn_count from dn_ds_snpsift.csv)  [0.69 / 0.49]
##   Singleton counts are not used: they scale with evolutionary distance from the reference.
##   <drive>/data/high_mutation_load_accessions.csv, low_mutation_load_accessions.csv
##       accession lists defining the high/low mutation-load populations.

#### useful ####
trmt_order <- c("-50% CA", "Natural CA",
                "Monthly min", "Monthly med", "Monthly max",
                "Biweekly min", "Biweekly med", "Biweekly max",
                "Weekly min", "Weekly med", "Weekly max",
                "Daily min", "Daily med", "Daily max")
trmt_cols <- setNames(colorRampPalette(c("#9ecae1", "#08306b"))(length(trmt_order)), trmt_order)
hyp_cols <- c("high polygenic score" = "#016937", "low polygenic score" = "#B1D78F",
              "low mutation load" = "#D9D9E9", "high mutation load" = "#684D9F")
green_colors_polygenicscore <- c("white", "white", brewer.pal(9, "YlGn")[1], brewer.pal(9, "YlGn")[1],
                                 brewer.pal(6, "YlGn"), brewer.pal(6, "YlGn")[6], brewer.pal(6, "YlGn")[6],
                                 brewer.pal(7, "YlGn")[7], brewer.pal(8, "YlGn")[8],
                                 brewer.pal(9, "YlGn")[9], brewer.pal(9, "YlGn")[9], brewer.pal(9, "YlGn")[9], "black")
purple_colors_load <- c("white", brewer.pal(9, "Purples"), "black")

# adaptation score scaled to [-1, 1] on each side of the median
normalizeeachside <- function(x) {
  normalize. <- function(v) (v - min(v, na.rm = TRUE)) / (max(v, na.rm = TRUE) - min(v, na.rm = TRUE))
  xtmp <- x
  xtmp[x >= median(x)] <- normalize.(x[x >= median(x)])
  xtmp[x < median(x)]  <- -normalize.(abs(x[x < median(x)]))
  xtmp
}

#### Load data ####
d2 <- read.csv(paste0(mypath, "data/Dataset_2_experimental_and_fitness_information.csv")) |>
  mutate(id = as.character(id), tray = as.character(tray),
         trmt = factor(trmt, levels = trmt_order))
ld <- paste0(mypath, "data-external/mutation_load_measures/")
coding_load <- read.csv(paste0(ld, "relative_dn_ds_no_introns.csv")) |>
  transmute(id = as.character(Ecotype), mutation_load_coding = dn_ds)
d1 <- read.csv(paste0(mypath, "data/Dataset_1_accession_information.csv")) |>
  rename(polygenicscore_continuous = local_adaptation_score, mutation_load_allvariants = mutation_load_pn_ps) |>
  mutate(id = as.character(id), pgsnormalized = normalizeeachside(polygenicscore_continuous)) |>
  left_join(coding_load, by = "id") |>
  mutate(mutation_load = mutation_load_coding)   # <- the load used in every panel below
stopifnot(!anyNA(d1$mutation_load), nrow(d1) == 245)
cor(d1$mutation_load, d1$mutation_load_allvariants, method = "spearman")
# genomic PCs 1-3 (PLINK) as the population-structure / kinship control
pcs <- read.csv(paste0(mypath, "data-intermediate/245g_pca_results.csv")) |>
  select(IID, PC1, PC2, PC3) |>
  mutate(id = as.character(IID)) |> select(-IID)
d1 <- left_join(d1, pcs, by = "id")

# accession-level survival per treatment (counts, for binomial models)
acc <- d2 |>
  group_by(trmt, id) |>
  summarise(alive = sum(surv, na.rm = TRUE), n = sum(!is.na(surv)), .groups = "drop") |>
  mutate(prop_surv = alive / n) |>
  left_join(select(d1, id, polygenicscore_continuous, pgsnormalized, mutation_load, PC1, PC2, PC3), by = "id")

# round-number axis for coding load wherever it is an axis (data span ~0.74-0.88)
load_breaks <- c(0.7, 0.8, 0.9)
load_limits <- c(0.7, 0.9)

#### Figure 2A: adaptation score and mutation load vs latitude (+ maps) ####
lat_pgs <- ggplot(d1, aes(x = latitude, y = pgsnormalized)) +
  geom_point(aes(colour = pgsnormalized), shape = 16, size = 1.5) +   # solid circle, no outline
  scale_colour_gradientn(colours = green_colors_polygenicscore, guide = "none") +
  geom_smooth(method = "lm", se = FALSE, colour = "grey50", linewidth = 0.5) +   # line = linear fit (correlation)
  coord_flip() + labs(x = "Latitude", y = "Adaptation score (scaled)") + theme_minimal()
lat_load <- ggplot(d1, aes(x = latitude, y = mutation_load)) +
  geom_point(aes(colour = mutation_load), shape = 16, size = 1.5) +
  scale_colour_gradientn(colours = purple_colors_load, guide = "none") +
  geom_smooth(method = "lm", se = FALSE, colour = "grey50", linewidth = 0.5) +
  scale_y_continuous(breaks = load_breaks, limits = load_limits) +   # round numbers 0.70 / 0.80 / 0.90
  coord_flip() + labs(x = "Latitude", y = "Mutation load (coding pN/pS)") + theme_minimal()
save_plot(paste0(mypath, "figs/fig2A_pgs_latitude.pdf"), lat_pgs, base_height = 4, base_width = 3)
save_plot(paste0(mypath, "figs/fig2A_load_latitude.pdf"), lat_load, base_height = 4, base_width = 3)

# statistics for Fig. 2A (lines are linear fits)
cor.test(d1$latitude, d1$pgsnormalized)       # Pearson r, df, P
cor.test(d1$latitude, d1$mutation_load)
cor.test(d1$pgsnormalized, d1$mutation_load)   # adaptation score vs load
# The panel is drawn without PC correction, because the genomic PCs themselves track latitude.
# The table adds models with genomic PCs 1-3 (population structure) and a quadratic latitude term.
lat_models <- bind_rows(lapply(c("pgsnormalized", "polygenicscore_continuous", "mutation_load"), function(v) {
  d <- d1 |> mutate(y = .data[[v]], lat_c = latitude - mean(latitude))
  ct  <- cor.test(d$latitude, d$y)
  lin <- lm(y ~ lat_c, data = d)
  lin_pc <- lm(y ~ lat_c + PC1 + PC2 + PC3, data = d)
  quad <- lm(y ~ lat_c + I(lat_c^2), data = d)
  quad_pc <- lm(y ~ lat_c + I(lat_c^2) + PC1 + PC2 + PC3, data = d)
  data.frame(variable = v, n = nrow(d),
             pearson_r = unname(ct$estimate), pearson_P = ct$p.value,
             slope_per_degree = coef(lin)[["lat_c"]],
             slope_with_PCs = coef(lin_pc)[["lat_c"]],
             P_slope_with_PCs = summary(lin_pc)$coefficients["lat_c", 4],
             R2_latitude_only = summary(lin)$r.squared,
             R2_PCs_model = summary(lin_pc)$r.squared,          # mostly the PCs, not latitude
             P_quadratic = summary(quad)$coefficients["I(lat_c^2)", 4],
             P_quadratic_with_PCs = summary(quad_pc)$coefficients["I(lat_c^2)", 4])
}))
lat_models
save_table(lat_models, "fig2A_latitude_models")

# Maps (need the raster package and the WorldClim bio_12 raster, which stays in the Drive folder)
make_maps <- FALSE   # set TRUE to redraw the maps
if (make_maps) {
  library(raster)
  library(ggthemes)
  source(paste0(mypath, "archive/R/functions-utilities-map-highquality.R"))   # coolmaptile()
  bio <- raster(paste0(drivepath, "data-external/wc2.1_2.5/wc2.1_2.5m_bio_12.tif")) |>
    crop(extent(c(-15, 90, 25, 65)))
  bio[bio > 2000] <- 2000
  basemap <- coolmaptile(bio, fillcolor = brewer.pal(9, "Blues"))
  map_layer <- function(var, cols) {
    basemap +
      geom_point(data = d1, aes(x = longitude, y = latitude, colour = .data[[var]]), shape = 16, size = 1.5) +
      scale_colour_gradientn(colours = cols)
  }
  ggsave(paste0(mypath, "figs/fig2A_map_pgs.pdf"),  map_layer("pgsnormalized", green_colors_polygenicscore), width = 12, height = 6)
  ggsave(paste0(mypath, "figs/fig2A_map_load.pdf"), map_layer("mutation_load", purple_colors_load), width = 12, height = 6)
}

#### Figure 2B: survival of the paired populations across treatments ####
pairs <- list("adaptation score" = c("high polygenic score", "low polygenic score"),
              "mutation load"    = c("low mutation load", "high mutation load"))
pop4 <- d2 |> filter(hyp %in% unlist(pairs))

# tray-level survival (one value per tray) = the unit of replication
tray_surv <- pop4 |>
  group_by(trmt, hyp, tray) |>
  summarise(tray_surv = mean(surv, na.rm = TRUE), n_plants = n(), .groups = "drop")

## Statistics 0 (main test): tray-level binomial model across treatments
## One test per population pair across all treatments. Unit = tray (alive / total plants per tray),
## model = population + treatment. Quasibinomial: the dispersion term absorbs extra tray-to-tray variation
## (trays vary more than expected from binomial sampling).
## Fit on all 14 treatments and on the 7 driest (-50% CA to Biweekly med); the F test asks whether the
## population difference changes across treatments (population x treatment).
tray_counts <- pop4 |>
  group_by(trmt, hyp, tray) |>
  summarise(alive = sum(surv, na.rm = TRUE), n = sum(!is.na(surv)), .groups = "drop")
dry_trmts <- trmt_order[1:7]

tray_model <- bind_rows(lapply(names(pairs), function(pr) {
  bind_rows(lapply(c("all 14 treatments", "7 driest treatments"), function(subset_name) {
    s <- tray_counts |>
      filter(hyp %in% pairs[[pr]]) |>
      mutate(hyp = factor(hyp, levels = rev(pairs[[pr]])))   # reference = predicted low-fitness population
    if (subset_name == "7 driest treatments") s <- filter(s, trmt %in% dry_trmts)
    s <- droplevels(s)
    m_add <- glm(cbind(alive, n - alive) ~ hyp + trmt, family = quasibinomial, data = s)
    m_int <- glm(cbind(alive, n - alive) ~ hyp * trmt, family = quasibinomial, data = s)
    co <- summary(m_add)$coefficients[2, ]
    it <- anova(m_add, m_int, test = "F")
    data.frame(pair = pr, treatments = subset_name,
               comparison = paste(pairs[[pr]][1], "vs", pairs[[pr]][2]),
               n_trays = nrow(s),
               log_odds = co[["Estimate"]], se = co[["Std. Error"]], t = co[["t value"]], P = co[["Pr(>|t|)"]],
               odds_ratio = exp(co[["Estimate"]]),
               OR_low95 = exp(co[["Estimate"]] - 1.96 * co[["Std. Error"]]),
               OR_high95 = exp(co[["Estimate"]] + 1.96 * co[["Std. Error"]]),
               dispersion = summary(m_add)$dispersion,
               pop_x_trmt_F = it$F[2], pop_x_trmt_P = it$`Pr(>F)`[2])
  }))
}))
tray_model
save_table(tray_model, "fig2B_tray_level_model_across_treatments")

## Statistics 1: Wilcoxon rank-sum tests on TRAY MEANS, per treatment (descriptive / supplementary)
## With 4 vs 4 trays the smallest possible exact two-sided P is 0.029, so these tests have
## little power; Benjamini-Hochberg correction is applied across the 14 treatments within each pair.
wilcox_tray <- bind_rows(lapply(names(pairs), function(pr) {
  bind_rows(lapply(trmt_order, function(t) {
    s <- filter(tray_surv, trmt == t, hyp %in% pairs[[pr]])
    a <- s$tray_surv[s$hyp == pairs[[pr]][1]]; b <- s$tray_surv[s$hyp == pairs[[pr]][2]]
    w <- suppressWarnings(wilcox.test(a, b, exact = TRUE))   # ties -> normal approximation (warning)
    data.frame(pair = pr, trmt = t, n_trays = paste(length(a), "vs", length(b)),
               mean_diff = mean(a) - mean(b), W = unname(w$statistic), P = w$p.value)
  }))
})) |>
  group_by(pair) |> mutate(P_BH = p.adjust(P, method = "BH")) |> ungroup()
wilcox_tray
save_table(wilcox_tray, "fig2B_wilcoxon_tray_means")

## Statistics 1b: Wilcoxon rank-sum tests on TRAY MEANS, grouped by watering FREQUENCY
## Groups: California (-50% CA + Natural CA), Monthly, Biweekly, Weekly, Daily (each pools min/med/max).
## More trays per test (8-12 per population; Monthly 10 because Monthly min had one zone) -> more power than
## per-treatment tests. Both populations have the same mix of amounts within a group, so pooling does not bias
## the comparison, but amount adds noise. BH correction across the 5 groups within each pair.
freq_group <- function(t) ifelse(t %in% c("-50% CA", "Natural CA"), "California (-50% CA + Natural CA)",
                                  sub(" .*", "", as.character(t)))
freq_order <- c("California (-50% CA + Natural CA)", "Monthly", "Biweekly", "Weekly", "Daily")
wilcox_freq <- bind_rows(lapply(names(pairs), function(pr) {
  bind_rows(lapply(freq_order, function(g) {
    s <- tray_surv |> filter(hyp %in% pairs[[pr]]) |> filter(freq_group(trmt) == g)
    a <- s$tray_surv[s$hyp == pairs[[pr]][1]]; b <- s$tray_surv[s$hyp == pairs[[pr]][2]]
    w <- suppressWarnings(wilcox.test(a, b))
    data.frame(pair = pr, comparison = paste(pairs[[pr]][1], "vs", pairs[[pr]][2]), frequency_group = g,
               n_trays = paste(length(a), "vs", length(b)),
               mean_surv_1 = mean(a), mean_surv_2 = mean(b),
               W = unname(w$statistic), P = w$p.value)
  }))
})) |>
  group_by(pair) |> mutate(P_BH = p.adjust(P, method = "BH")) |> ungroup()
wilcox_freq
save_table(wilcox_freq, "fig2B_wilcoxon_tray_means_by_frequency")

## Statistics 2: plant-level binomial GLMM with tray (and accession) as random effects
## (robustness check that uses all plants while accounting for plants sharing a tray)
glmm_tray <- bind_rows(lapply(names(pairs), function(pr) {
  bind_rows(lapply(trmt_order, function(t) {
    s <- filter(pop4, trmt == t, hyp %in% pairs[[pr]]) |>
      mutate(hyp = factor(hyp, levels = rev(pairs[[pr]])))   # reference = the predicted low-fitness population
    fit <- tryCatch(glmer(surv ~ hyp + (1 | tray) + (1 | id), family = binomial, data = s,
                          control = glmerControl(optimizer = "bobyqa")), error = function(e) NULL)
    if (is.null(fit)) return(data.frame(pair = pr, trmt = t, log_odds = NA, se = NA, z = NA, P = NA))
    co <- summary(fit)$coefficients[2, ]
    data.frame(pair = pr, trmt = t, log_odds = co[["Estimate"]], se = co[["Std. Error"]],
               z = co[["z value"]], P = co[["Pr(>|z|)"]])
  }))
})) |>
  group_by(pair) |> mutate(P_BH = p.adjust(P, method = "BH")) |> ungroup()
glmm_tray
save_table(glmm_tray, "fig2B_glmm_plant_level_tray_random")

# Across all treatments at once: does the population difference hold overall / depend on treatment?
for (pr in names(pairs)) {
  s <- filter(pop4, hyp %in% pairs[[pr]]) |> mutate(hyp = factor(hyp, levels = rev(pairs[[pr]])))
  m_add <- glmer(surv ~ hyp + trmt + (1 | tray) + (1 | id), family = binomial, data = s,
                 control = glmerControl(optimizer = "bobyqa"))
  m_int <- glmer(surv ~ hyp * trmt + (1 | tray) + (1 | id), family = binomial, data = s,
                 control = glmerControl(optimizer = "bobyqa"))
  cat("\n====", pr, "====\n"); print(summary(m_add)$coefficients[2, ]); print(anova(m_add, m_int))
}

# Per-treatment asterisks are off by default (4 trays per population per treatment); the panel reports the
# across-treatment tray-level model (Statistics 0). show_asterisks <- TRUE adds them; asterisk_P sets the
# P value used ("P" uncorrected or "P_BH" corrected).
show_asterisks <- FALSE
asterisk_P <- "P_BH"
stars <- wilcox_tray |>
  filter(.data[[asterisk_P]] < 0.05) |>
  mutate(winner = ifelse(mean_diff > 0, sapply(pair, function(p) pairs[[p]][1]),
                         sapply(pair, function(p) pairs[[p]][2])))

# points = mean +/- SE of tray means; lines = binomial GLM, cubic in treatment order (bounded 0-1)
pop_summary <- tray_surv |>
  group_by(trmt, hyp) |>
  summarise(mean = mean(tray_surv), se = sd(tray_surv) / sqrt(n()), .groups = "drop")
fig2B <- ggplot(pop4, aes(x = as.numeric(trmt), y = surv, colour = hyp)) +
  geom_smooth(method = "glm", method.args = list(family = binomial), formula = y ~ poly(x, 3),
              se = FALSE, linewidth = 0.6) +
  geom_pointrange(data = pop_summary, aes(x = as.numeric(trmt), y = mean, ymin = mean - se, ymax = mean + se),
                  position = position_dodge(width = 0.3), size = 0.25, shape = 16) +
  scale_colour_manual(values = replace(hyp_cols, "low mutation load", "#9E9AC8"), name = NULL) +
  scale_x_reverse(breaks = seq_along(trmt_order), labels = trmt_order)+
  labs(x = NULL, y = "Survival") +
  theme_cowplot(font_size = 9) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "bottom")
# overall result (tray-level model, all 14 treatments) printed on the panel
fmt_P <- function(p) ifelse(p < 0.001, sprintf("%.1e", p), sprintf("%.3f", p))
overall_lab <- tray_model |>
  filter(treatments == "all 14 treatments") |>
  mutate(lab = sprintf("%s vs %s: OR = %.1f [%.1f-%.1f], P = %s",
                       sapply(pair, function(p) pairs[[p]][1]), sapply(pair, function(p) pairs[[p]][2]),
                       odds_ratio, OR_low95, OR_high95, fmt_P(P))) |>
  pull(lab) |> paste(collapse = "\n")
fig2B <- fig2B + labs(subtitle = paste0("Tray-level binomial model across treatments\n", overall_lab)) +
  theme(plot.subtitle = element_text(size = 7))
if (show_asterisks && nrow(stars) > 0) {
  fig2B <- fig2B + geom_text(data = left_join(stars, pop_summary, by = c("trmt", "winner" = "hyp")),
                             aes(x = as.numeric(factor(trmt, levels = trmt_order)), y = mean + 0.06,
                                 label = "*", colour = winner), size = 5, show.legend = FALSE)
}
fig2B
save_plot(paste0(mypath, "figs/fig2B_population_survival_by_treatment.pdf"), fig2B, base_width = 3, base_height = 4)

#### Figure 2C: predictability (R2) of survival by treatment ####
## Linear-model version: adjusted R2 of accession-mean survival within each treatment for adaptation score
## alone, mutation load alone, and their interaction (scaled score x rank(-load)). Saved as a table only;
## Fig. 2C uses the binomial version below.
r2_by_trmt <- acc |>
  group_by(trmt) |>
  group_modify(function(s, key) {
    s$noload <- -s$mutation_load
    data.frame(
      R2_pgs = summary(lm(prop_surv ~ polygenicscore_continuous, data = s))$adj.r.squared,
      R2_load = summary(lm(prop_surv ~ mutation_load, data = s))$adj.r.squared,
      R2_interaction = summary(lm(prop_surv ~ pgsnormalized * rank(noload), data = s))$adj.r.squared)
  }) |> ungroup()
save_table(r2_by_trmt, "fig2C_R2_by_treatment")
# does predictability increase with stress? (treatment order 1 = driest)
r2_by_trmt$trmt_rank <- as.numeric(factor(r2_by_trmt$trmt, levels = trmt_order))
cor.test(r2_by_trmt$trmt_rank, r2_by_trmt$R2_interaction, method = "spearman")

## Binomial version (Fig. 2C): per treatment, % of survival deviance explained by adaptation score, load,
## and score x load (quasibinomial GLMs on accession survival counts; predictors z-scored), then Spearman
## correlation with treatment rank (1 = driest).
dev_by_trmt <- acc |>
  group_by(trmt) |>
  group_modify(function(s, k) {
    s <- s |> mutate(pgs_z = as.numeric(scale(polygenicscore_continuous)), load_z = as.numeric(scale(mutation_load)))
    # quasibinomial = binomial fit + overdispersion among accessions (standard; same deviance explained,
    # wider SEs). P = focal term: the predictor alone, or the pgs_z:load_z interaction.
    fit <- function(f, term) {
      m <- glm(f, family = quasibinomial, data = s)
      c(devexp = 1 - m$deviance / m$null.deviance, P = summary(m)$coefficients[term, 4])
    }
    a <- fit(cbind(alive, n - alive) ~ pgs_z, "pgs_z")
    b <- fit(cbind(alive, n - alive) ~ load_z, "load_z")
    i <- fit(cbind(alive, n - alive) ~ pgs_z * load_z, "pgs_z:load_z")
    data.frame(devexp_score = a[["devexp"]], P_score = a[["P"]],
               devexp_load = b[["devexp"]], P_load = b[["P"]],
               devexp_interaction = i[["devexp"]], P_interaction = i[["P"]])
  }) |> ungroup() |>
  mutate(trmt_rank = as.numeric(factor(trmt, levels = trmt_order)),
         P_score_BH = p.adjust(P_score, "BH"), P_load_BH = p.adjust(P_load, "BH"),
         P_interaction_BH = p.adjust(P_interaction, "BH"))
dev_by_trmt
stress_trend <- bind_rows(lapply(c("devexp_score", "devexp_load", "devexp_interaction"), function(v) {
  ct <- cor.test(dev_by_trmt$trmt_rank, dev_by_trmt[[v]], method = "spearman", exact = FALSE)
  data.frame(model = v, spearman_rho = unname(ct$estimate), P = ct$p.value)
}))
stress_trend   # negative rho = more deviance explained in drier treatments
save_table(dev_by_trmt, "fig2C_deviance_explained_by_treatment")
save_table(stress_trend, "fig2C_stress_trend_spearman")

## Fig. 2C plot: % survival deviance explained per treatment (quasibinomial GLMs), wettest -> driest.
## Solid points = focal term significant after BH (score alone, load alone, or the interaction).
## Fig. 2C shows the "Score x load interaction" panel; all three panels form Fig. S7.
c_long <- dev_by_trmt |>
  transmute(trmt,
            `Adaptation score`        = devexp_score,       sig_a = P_score_BH < 0.05,
            `Mutation load`           = devexp_load,        sig_b = P_load_BH < 0.05,
            `Score x load interaction` = devexp_interaction, sig_c = P_interaction_BH < 0.05) |>
  pivot_longer(c(`Adaptation score`, `Mutation load`, `Score x load interaction`), names_to = "model", values_to = "devexp") |>
  mutate(sig = case_when(model == "Adaptation score" ~ sig_a, model == "Mutation load" ~ sig_b, TRUE ~ sig_c),
         model = factor(model, levels = c("Score x load interaction", "Adaptation score", "Mutation load")),
         trmt = factor(trmt, levels = rev(trmt_order)))
fig2C <- ggplot(c_long, aes(x = trmt, y = 100 * devexp)) +
  geom_hline(yintercept = 0, colour = "grey80") +
  geom_line(aes(group = 1), colour = "grey70", linewidth = 0.3) +
  geom_point(aes(colour = trmt, alpha = sig), shape = 16, size = 2) +
  scale_colour_manual(values = trmt_cols, guide = "none") +
  scale_alpha_manual(values = c(`TRUE` = 1, `FALSE` = 0.35), guide = "none") +
  facet_wrap(~ model, ncol = 1, scales = "free_y") +
  labs(x = NULL, y = "Survival deviance explained (%)") +
  theme_cowplot(font_size = 8) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), strip.background = element_blank(),
        strip.text = element_text(hjust = 0))
fig2C
save_plot(paste0(mypath, "figs/fig2C_deviance_explained_by_treatment.pdf"), fig2C, base_width = 4, base_height = 5.5)

## Interaction model by environment: full coefficient output per treatment
## (a) linear model on accession means, scaled score x rank(-load)
## (b) binomial GLM on accession survival counts with standardized predictors, without and with PCs 1-3
interaction_by_trmt <- acc |>
  group_by(trmt) |>
  group_modify(function(s, key) {
    s$noload <- -s$mutation_load
    s$pgs_z  <- as.numeric(scale(s$polygenicscore_continuous))
    s$load_z <- as.numeric(scale(s$mutation_load))
    f_orig <- lm(prop_surv ~ pgsnormalized * rank(noload), data = s)
    f_bin  <- glm(cbind(alive, n - alive) ~ pgs_z * load_z, family = quasibinomial, data = s)
    f_pcs  <- glm(cbind(alive, n - alive) ~ pgs_z * load_z + PC1 + PC2 + PC3, family = quasibinomial, data = s)
    co <- function(f, term, col) { cf <- summary(f)$coefficients; if (term %in% rownames(cf)) cf[term, col] else NA }
    fs <- summary(f_orig)$fstatistic
    data.frame(
      # (a) linear model
      lm_pgs_est = co(f_orig, "pgsnormalized", 1), lm_pgs_P = co(f_orig, "pgsnormalized", 4),
      lm_load_est = co(f_orig, "rank(noload)", 1), lm_load_P = co(f_orig, "rank(noload)", 4),
      lm_int_est = co(f_orig, "pgsnormalized:rank(noload)", 1), lm_int_P = co(f_orig, "pgsnormalized:rank(noload)", 4),
      lm_adj_R2 = summary(f_orig)$adj.r.squared,
      lm_model_P = unname(pf(fs[1], fs[2], fs[3], lower.tail = FALSE)),
      # (b) binomial, no PCs (log-odds per SD)
      bin_pgs_est = co(f_bin, "pgs_z", 1), bin_pgs_P = co(f_bin, "pgs_z", 4),
      bin_load_est = co(f_bin, "load_z", 1), bin_load_P = co(f_bin, "load_z", 4),
      bin_int_est = co(f_bin, "pgs_z:load_z", 1), bin_int_P = co(f_bin, "pgs_z:load_z", 4),
      # (b) binomial with genomic PCs 1-3
      pcs_pgs_est = co(f_pcs, "pgs_z", 1), pcs_pgs_P = co(f_pcs, "pgs_z", 4),
      pcs_load_est = co(f_pcs, "load_z", 1), pcs_load_P = co(f_pcs, "load_z", 4),
      pcs_int_est = co(f_pcs, "pgs_z:load_z", 1), pcs_int_P = co(f_pcs, "pgs_z:load_z", 4),
      n_accessions = nrow(s))
  }) |> ungroup()
interaction_by_trmt
save_table(interaction_by_trmt, "fig2C_interaction_model_by_treatment")

#### Figure 2D: mutation load x adaptation score surface in the 50% reduction ####
m50 <- filter(acc, trmt == "-50% CA")
# binomial GLM with interaction, fitted to accession counts
surf_mod <- glm(cbind(alive, n - alive) ~ mutation_load * pgsnormalized, family = binomial, data = m50)
summary(surf_mod)
# same model with genomic PCs (population-structure control)
summary(glm(cbind(alive, n - alive) ~ mutation_load * pgsnormalized + PC1 + PC2 + PC3,
            family = quasibinomial, data = m50))
# plant-level version with tray and accession random effects: see Table S7c (section after Fig. 2E-F)

## Contour geometry: logit(survival) = a + b1*load + b2*score + b3*load*score, so contours are hyperbolas.
## The adaptation-score effect (b2 + b3*load) reaches zero at load = -b2/b3; very few accessions lie beyond
## that load, so the surface there is an extrapolation and is not drawn in the main panel.
load_crossover <- -coef(surf_mod)[["pgsnormalized"]] / coef(surf_mod)[["mutation_load:pgsnormalized"]]
load_crossover; sum(m50$mutation_load > load_crossover)

# helper: contour plot of a fitted surface, optionally restricted to a load range
contour_panel <- function(mod, score_var, load_range, ylab) {
  grid <- expand.grid(mutation_load = seq(load_range[1], load_range[2], length.out = 100),
                      score = seq(min(m50[[score_var]]), max(m50[[score_var]]), length.out = 100))
  names(grid)[2] <- score_var
  grid$surv_prob <- predict(mod, newdata = grid, type = "response")
  cl <- contourLines(unique(grid$mutation_load), unique(grid[[score_var]]),
                     matrix(grid$surv_prob, nrow = 100), levels = c(0.5, 0.6, 0.7))
  # label every contour line
  labs_df <- bind_rows(lapply(cl, function(l) {
    i <- ceiling(length(l$x) * 0.85)
    setNames(data.frame(l$x[i], l$y[i], paste0(l$level * 100, "%")), c("mutation_load", score_var, "label"))
  }))
  ggplot(m50, aes(x = mutation_load, y = .data[[score_var]])) +
    geom_point(aes(colour = prop_surv), size = 1.5, shape = 16) +
    geom_contour(data = grid, aes(z = surv_prob), breaks = c(0.5, 0.6, 0.7), colour = "grey30", linewidth = 0.5) +
    geom_label(data = labs_df, aes(label = label), size = 2.5, label.size = 0, fill = "white", alpha = 0.8) +
    scale_colour_gradient(low = "grey85", high = "black", name = "Survival\n(accession)") +   # no white end: points have no outline
    # round-number load axis (0.70, 0.80, 0.90); data span ~0.74-0.88
    scale_x_continuous(breaks = load_breaks, limits = load_limits, expand = expansion(mult = 0.01)) +
    labs(x = "Mutation load (coding pN/pS)", y = ylab) +
    theme_minimal()
}
load_95 <- quantile(m50$mutation_load, c(0.025, 0.975))   # where 95% of accessions sit

## Fig. 2D: contours on the scaled score, drawn from the lowest-load accession up to the 97.5th percentile
## of load. Contours turning vertical at high load = the adaptation-score benefit fading towards zero.
load_range_main <- c(min(m50$mutation_load), load_95[[2]])
fig2D_opt1 <- contour_panel(surf_mod, "pgsnormalized", load_range_main, "Adaptation score (scaled)") +
  annotate("rect", xmin = load_95[[2]], xmax = Inf, ymin = -Inf, ymax = Inf, fill = "white", alpha = 0.5)
fig2D_opt1
save_plot(paste0(mypath, "figs/fig2D_opt1_contour_clipped.pdf"), fig2D_opt1, base_width = 5.5, base_height = 5)

## Effect (slope) of the scaled adaptation score on survival at different load percentiles, with 95% CI
## (quasibinomial SEs), and predicted survival at scaled score -0.5 vs +0.5.
surf_mod_q <- glm(cbind(alive, n - alive) ~ mutation_load * pgsnormalized, family = quasibinomial, data = m50)
V <- vcov(surf_mod_q); b <- coef(surf_mod_q)
score_by_load <- bind_rows(lapply(c(0.10, 0.25, 0.50, 0.75, 0.90, 0.95, 0.98), function(q) {
  L <- quantile(m50$mutation_load, q)[[1]]
  g <- c(0, 0, 1, L)                         # d logit / d score at this load
  slope <- sum(g * b); se <- sqrt(drop(t(g) %*% V %*% g))
  p_at <- function(P) plogis(b[[1]] + b[[2]] * L + b[[3]] * P + b[[4]] * L * P)
  data.frame(load_percentile = q, load = L, score_slope = slope,
             lower95 = slope - 1.96 * se, upper95 = slope + 1.96 * se,
             P = 2 * pnorm(-abs(slope / se)),
             surv_score_minus0.5 = p_at(-0.5), surv_score_plus0.5 = p_at(0.5))
}))
score_by_load
-b[["pgsnormalized"]] / b[["mutation_load:pgsnormalized"]]   # load where the score effect is 0
save_table(score_by_load, "fig2D_score_effect_by_load_level")

## Load x scaled adaptation score interaction in the two California treatments (quasibinomial, without and
## with genomic PCs 1-3), deviance explained, and the effect of load at low / median / high scaled score.
d2_interaction <- bind_rows(lapply(c("-50% CA", "Natural CA"), function(t) {
  s <- filter(acc, trmt == t)
  m0 <- glm(cbind(alive, n - alive) ~ mutation_load * pgsnormalized, family = quasibinomial, data = s)
  m1 <- glm(cbind(alive, n - alive) ~ mutation_load * pgsnormalized + PC1 + PC2 + PC3, family = quasibinomial, data = s)
  ms <- glm(cbind(alive, n - alive) ~ pgsnormalized, family = quasibinomial, data = s)
  ml <- glm(cbind(alive, n - alive) ~ mutation_load, family = quasibinomial, data = s)
  de <- function(m) 1 - m$deviance / m$null.deviance
  term <- "mutation_load:pgsnormalized"
  # effect of +1 SD of load (log-odds) at scaled score -0.5 / 0 / +0.5
  sdL <- sd(d1$mutation_load); b <- coef(m0); V <- vcov(m0)
  load_eff <- sapply(c(-0.5, 0, 0.5), function(P) {
    g <- c(0, 1, 0, P); est <- sum(g * b) * sdL; se <- sqrt(drop(t(g) %*% V %*% g)) * sdL
    c(est = est, P = 2 * pnorm(-abs(est / se)))
  })
  data.frame(treatment = t,
             interaction_P = summary(m0)$coefficients[term, 4],
             interaction_P_with_PCs = summary(m1)$coefficients[term, 4],
             dispersion = summary(m0)$dispersion,
             devexp_interaction_model = de(m0), devexp_score_only = de(ms), devexp_load_only = de(ml),
             load_effect_at_score_minus0.5 = load_eff["est", 1], P_minus0.5 = load_eff["P", 1],
             load_effect_at_score_0 = load_eff["est", 2], P_0 = load_eff["P", 2],
             load_effect_at_score_plus0.5 = load_eff["est", 3], P_plus0.5 = load_eff["P", 3],
             crossover_load = -b[["pgsnormalized"]] / b[[term]])
}))
d2_interaction
save_table(d2_interaction, "fig2D_interaction_scaled_score_CA_treatments")

## Predicted survival at three load levels: see Supplementary_figures.R (Fig. S9).

## Alternative 2D: contours with the raw adaptation score (not the median-split [-1, 1] scaling),
## drawn over the full data range.
## Raw score CENTRED on the median accession (0 = median, same zero as the scaled score), units unchanged.
## Centring only re-parameterizes the model: fitted surface and P values are identical to the uncentred fit.
m50$pgs_centered <- m50$polygenicscore_continuous - median(d1$polygenicscore_continuous)
surf_mod_raw <- glm(cbind(alive, n - alive) ~ mutation_load * pgs_centered, family = binomial, data = m50)
summary(surf_mod_raw)
-coef(surf_mod_raw)[["pgs_centered"]] / coef(surf_mod_raw)[["mutation_load:pgs_centered"]]  # load where the score effect is 0
clip_opt3 <- FALSE   # TRUE = draw the surface only over the central 95% of load
fig2D_opt3 <- contour_panel(surf_mod_raw, "pgs_centered",
                            if (clip_opt3) load_95 else range(m50$mutation_load),
                            "Adaptation score (PGS, centred on median)")
fig2D_opt3
save_plot(paste0(mypath, "figs/fig2D_opt3_contour_raw_score.pdf"), fig2D_opt3, base_width = 5.5, base_height = 5)

fig2D <- fig2D_opt1   # main-figure version; fig2D_opt3 = raw-score alternative

#### Figure 2E-F: survival vs adaptation score (E) and mutation load (F), per treatment ####
## Lines = predictions from a quasibinomial GLM on accession survival counts (bounded 0-1), with 95% CI ribbons.
## Statistics table: effect with and without genomic PCs 1-3 (population structure).
glm_by_trmt <- function(var) {
  acc |>
    group_by(trmt) |>
    group_modify(function(s, key) {
      f0 <- glm(as.formula(paste("cbind(alive, n - alive) ~", var)), family = quasibinomial, data = s)
      f1 <- glm(as.formula(paste("cbind(alive, n - alive) ~", var, "+ PC1 + PC2 + PC3")), family = quasibinomial, data = s)
      c0 <- summary(f0)$coefficients[2, ]; c1 <- summary(f1)$coefficients[2, ]
      data.frame(predictor = var,
                 estimate = c0[["Estimate"]], se = c0[["Std. Error"]], t = c0[["t value"]], P = c0[["Pr(>|t|)"]],
                 estimate_PCs = c1[["Estimate"]], se_PCs = c1[["Std. Error"]], t_PCs = c1[["t value"]],
                 P_PCs = c1[["Pr(>|t|)"]], df_PCs = f1$df.residual)
    }) |> ungroup() |>
    mutate(P_BH = p.adjust(P, "BH"), P_PCs_BH = p.adjust(P_PCs, "BH"))
}
fig2EF_stats <- bind_rows(glm_by_trmt("polygenicscore_continuous"), glm_by_trmt("mutation_load"))
fig2EF_stats
save_table(fig2EF_stats, "fig2EF_binomial_glm_by_treatment")

#### Robustness (Table S7c): plant-level GLMMs with tray and accession as random effects ####
## Accessions of the same synthetic population share trays, so accession counts are not fully independent.
## Each accession-level test of Fig. 2D-F is refit on individual plants with (1 | tray) + (1 | id) and genomic
## PCs 1-3: survival ~ predictor + PCs (Fig. 2E-F, every treatment) and survival ~ load x score + PCs (Fig. 2D,
## both California treatments). Predictors and PCs are z-scored across the 245 accessions, so estimates are
## log-odds per SD (Table S7a uses raw units). BH across treatments within each analysis and term.
## Takes a few minutes; set run_glmm_fig2 <- FALSE to skip.
run_glmm_fig2 <- FALSE
if (run_glmm_fig2) {
  zs <- function(x) as.numeric(scale(x))
  acc_z <- d1 |>
    transmute(id, score_z = zs(polygenicscore_continuous), load_z = zs(mutation_load),
              pgsn_z = zs(pgsnormalized), PC1z = zs(PC1), PC2z = zs(PC2), PC3z = zs(PC3))
  plants2 <- d2 |> filter(!is.na(surv)) |> left_join(acc_z, by = "id")
  glmm_rows <- function(s, rhs, terms, analysis, t) {
    f <- tryCatch(glmer(as.formula(paste("surv ~", rhs, "+ PC1z + PC2z + PC3z + (1 | tray) + (1 | id)")),
                        family = binomial, data = s, control = glmerControl(optimizer = "bobyqa")),
                  error = function(e) NULL)
    # glmer occasionally fails to converge (warning, or an implausibly small SE); refit those with glmmTMB
    bad <- is.null(f) || length(f@optinfo$conv$lme4$messages) > 0 ||
      any(summary(f)$coefficients[terms, 2] < 0.01)
    if (!bad) {
      cf <- summary(f)$coefficients; vc <- as.data.frame(VarCorr(f))
      return(data.frame(analysis = analysis, trmt = t, term = terms,
                        estimate = cf[terms, 1], se = cf[terms, 2], z = cf[terms, 3], P = cf[terms, 4],
                        var_tray = vc$vcov[vc$grp == "tray"], var_accession = vc$vcov[vc$grp == "id"],
                        singular = isSingular(f), fit = "glmer", n_plants = nrow(s)))
    }
    g <- tryCatch(glmmTMB::glmmTMB(as.formula(paste("surv ~", rhs, "+ PC1z + PC2z + PC3z + (1 | tray) + (1 | id)")),
                                   family = binomial, data = s), error = function(e) NULL)
    if (is.null(g)) return(data.frame(analysis = analysis, trmt = t, term = terms, fit = "failed"))
    cf <- summary(g)$coefficients$cond; vt <- glmmTMB::VarCorr(g)$cond
    v_tray <- vt$tray[1]; v_id <- vt$id[1]
    data.frame(analysis = analysis, trmt = t, term = terms,
               estimate = cf[terms, 1], se = cf[terms, 2], z = cf[terms, 3], P = cf[terms, 4],
               var_tray = v_tray, var_accession = v_id, singular = min(v_tray, v_id) < 1e-6,
               fit = "glmmTMB (glmer did not converge)", n_plants = nrow(s))
  }
  glmm_fig2 <- bind_rows(
    lapply(trmt_order, function(t) {
      s <- filter(plants2, trmt == t)
      bind_rows(glmm_rows(s, "score_z", "score_z", "Fig. 2E: adaptation score", t),
                glmm_rows(s, "load_z", "load_z", "Fig. 2F: mutation load", t))
    }),
    lapply(c("-50% CA", "Natural CA"), function(t)
      glmm_rows(filter(plants2, trmt == t), "load_z * pgsn_z", c("load_z", "pgsn_z", "load_z:pgsn_z"),
                "Fig. 2D: load x adaptation score", t))) |>
    group_by(analysis, term) |> mutate(P_BH = p.adjust(P, "BH")) |> ungroup() |>
    mutate(term = dplyr::recode(term, score_z = "Adaptation score", load_z = "Mutation load",
                                pgsn_z = "Adaptation score", `load_z:pgsn_z` = "Load x adaptation score"))
  glmm_fig2
  # agreement with the accession-level GLMs (Table S7a): same sign and BH-significant in the same treatments?
  glmm_fig2 |> filter(analysis != "Fig. 2D: load x adaptation score") |>
    group_by(analysis) |> summarise(n_sig_BH = sum(P_BH < 0.05, na.rm = TRUE), n_singular = sum(singular, na.rm = TRUE))
  fig2EF_stats |> group_by(predictor) |> summarise(n_sig_BH = sum(P_BH < 0.05), n_sig_PCs_BH = sum(P_PCs_BH < 0.05))
  save_table(glmm_fig2, "tableS7c_plant_level_glmm_tray_accession")
}

#### Text S3: does the adaptation score predict survival beyond each accession's own survival in Madrid? ####
## All 245 accessions were among the 515 grown in the Madrid rainfall-reduction garden (Exposito-Alonso et al.
## 2019), whose survival was used to estimate the SNP effects in the adaptation score. If the score only encoded
## each genotype's Madrid record, Madrid survival should absorb its effect here.
## Madrid survival = proportion of plants surviving to fruit, low-rainfall treatment, one plant per pot
## (site == "madrid", water == "l", indpop == "i"; data-external/ExpositoAlonso2019_madrid_tuebingen_fitness.csv,
## copied from the lab Drive file Nature2019_fitenss_data.csv).
## Per treatment, quasibinomial GLMs of accession survival counts, predictors z-scored across the 245 accessions:
##   Madrid survival alone | score alone | score + Madrid survival | score + Madrid survival + genomic PCs 1-3
madrid <- read.csv(paste0(mypath, "data-external/ExpositoAlonso2019_madrid_tuebingen_fitness.csv"),
                   fileEncoding = "UTF-8-BOM") |>
  filter(site == "madrid", water == "l", indpop == "i") |>
  transmute(id = as.character(id), madrid_surv = Survival_fruit)
acc_madrid <- acc |> inner_join(madrid, by = "id")
n_distinct(acc_madrid$id)                                       # 245
madrid_acc <- distinct(acc_madrid, id, polygenicscore_continuous, madrid_surv)
cor.test(madrid_acc$polygenicscore_continuous, madrid_acc$madrid_surv)   # score vs Madrid survival (in-sample)
acc_madrid <- acc_madrid |>
  mutate(score_z  = (polygenicscore_continuous - mean(madrid_acc$polygenicscore_continuous)) / sd(madrid_acc$polygenicscore_continuous),
         madrid_z = (madrid_surv - mean(madrid_acc$madrid_surv)) / sd(madrid_acc$madrid_surv))
coef_row <- function(f, term, prefix) {
  cf <- summary(f)$coefficients[term, ]
  setNames(data.frame(cf[["Estimate"]], cf[["Std. Error"]], cf[["Pr(>|t|)"]]),
           paste0(prefix, c("_estimate", "_se", "_P")))
}
madrid_check <- acc_madrid |>
  group_by(trmt) |>
  group_modify(function(s, key) {
    q <- function(rhs) glm(as.formula(paste("cbind(alive, n - alive) ~", rhs)), family = quasibinomial, data = s)
    m_mad  <- q("madrid_z")
    m_sc   <- q("score_z")
    m_both <- q("score_z + madrid_z")
    m_pcs  <- q("score_z + madrid_z + PC1 + PC2 + PC3")
    bind_cols(coef_row(m_mad, "madrid_z", "madrid_alone"),
              coef_row(m_sc, "score_z", "score_alone"),
              coef_row(m_both, "score_z", "score_given_madrid"),
              coef_row(m_both, "madrid_z", "madrid_given_score"),
              coef_row(m_pcs, "score_z", "score_given_madrid_PCs"),
              data.frame(df_PCs = m_pcs$df.residual))
  }) |> ungroup() |>
  mutate(across(ends_with("_P"), ~ p.adjust(.x, "BH"), .names = "{.col}_BH"),
         trmt = factor(trmt, levels = trmt_order)) |>
  arrange(trmt)
madrid_check
madrid_check |> summarise(across(ends_with("_P_BH"), ~ sum(.x < 0.05)))   # treatments significant after BH
save_table(madrid_check, "tableS7b_score_beyond_madrid_survival")

pred_curves <- function(var) {
  acc |>
    group_by(trmt) |>
    group_modify(function(s, key) {
      f <- glm(as.formula(paste("cbind(alive, n - alive) ~", var)), family = quasibinomial, data = s)
      nd <- data.frame(x = seq(min(s[[var]], na.rm = TRUE), max(s[[var]], na.rm = TRUE), length.out = 100))
      names(nd) <- var
      p <- predict(f, newdata = nd, type = "link", se.fit = TRUE)
      data.frame(x = nd[[var]], fit = plogis(p$fit),
                 lower = plogis(p$fit - 1.96 * p$se.fit), upper = plogis(p$fit + 1.96 * p$se.fit))
    }) |> ungroup()
}
# Lines are SOLID in treatments where the slope is significant after BH correction and DASHED (fainter
# ribbon) otherwise. sig_P chooses the test: "P_BH" (without PCs, matching the fitted lines; used in the paper)
# or "P_PCs_BH" (with genomic PCs 1-3). The fitted lines themselves are from the models without PCs.
sig_P <- "P_BH"   # solid lines = significant after BH, models without PCs (with-PC results in Table S7a)
panel_EF <- function(var, xlab) {
  sig <- fig2EF_stats |>
    filter(predictor == var) |>
    transmute(trmt = as.character(trmt), significant = .data[[sig_P]] < 0.05 & !is.na(.data[[sig_P]]))
  print(sig)   # which treatments are drawn solid
  curves <- pred_curves(var) |>
    mutate(trmt = as.character(trmt)) |>
    left_join(sig, by = "trmt") |>
    mutate(trmt = factor(trmt, levels = rev(trmt_order)),
           line_type = ifelse(significant, "P < 0.05 (BH)", "n.s."))
  ggplot(mutate(acc, trmt = factor(trmt, levels = rev(trmt_order))), aes(x = .data[[var]], y = prop_surv)) +
    geom_point(colour = "grey80", size = 0.6, shape = 16) +
    geom_ribbon(data = curves, aes(x = x, ymin = lower, ymax = upper, fill = trmt, alpha = line_type),
                inherit.aes = FALSE) +
    geom_line(data = curves, aes(x = x, y = fit, colour = trmt, linetype = line_type), inherit.aes = FALSE,
              linewidth = 0.6) +
    scale_linetype_manual(values = c("P < 0.05 (BH)" = "solid", "n.s." = "22"), name = NULL) +
    scale_alpha_manual(values = c("P < 0.05 (BH)" = 0.35, "n.s." = 0.12), guide = "none") +
    scale_colour_manual(values = trmt_cols, guide = "none") +
    scale_fill_manual(values = trmt_cols, guide = "none") +
    facet_wrap(~ trmt, nrow = 1) +
    scale_y_continuous(limits = c(0, 1)) +
    labs(x = xlab, y = "Survival") +
    theme_cowplot(font_size = 7) +
    theme(strip.background = element_blank(), panel.spacing = unit(0.25, "lines"),
          axis.text.x = element_blank(), legend.position = "bottom", legend.key.width = unit(0.6, "cm"))
}
fig2E <- panel_EF("polygenicscore_continuous", "Adaptation score")
fig2F <- panel_EF("mutation_load", "Mutation load")
fig2E; fig2F
ggsave(paste0(mypath, "figs/fig2E_survival_by_pgs.pdf"),  fig2E, width = 6.25, height = 1)
ggsave(paste0(mypath, "figs/fig2F_survival_by_load.pdf"), fig2F, width = 6.25, height = 1)


#####*********************************************************************######
#### Load-measure robustness: key Fig. 2 statistics under each load measure ####
## Same models as above, refit with (1) coding-only pN/pS (used), (2) the previous all-variant measure,
## (3) the A. lyrata-polarized measure. Loads z-scored so effects are per SD.
lyr_load <- read.csv(paste0(ld, "lyrata_relative_dn_ds.csv")) |>
  transmute(id = as.character(Ecotype), mutation_load_lyrata = relative_dnds_lyrata)
d1 <- left_join(d1, lyr_load, by = "id")
load_measures <- c(coding = "mutation_load_coding", all_variants = "mutation_load_allvariants",
                   lyrata = "mutation_load_lyrata")
acc_lm <- acc |> dplyr::select(-mutation_load) |>
  left_join(dplyr::select(d1, id, all_of(unname(load_measures))), by = "id")
pop_ids <- d2 |> distinct(id, hyp)

load_compare <- bind_rows(lapply(names(load_measures), function(m) {
  v <- load_measures[[m]]
  zl <- function(x) as.numeric(scale(x))
  dd <- d1 |> mutate(L = zl(.data[[v]]), S = zl(polygenicscore_continuous))
  hl <- pop_ids |> left_join(dplyr::select(dd, id, L), by = "id")
  hi <- hl$L[hl$hyp == "high mutation load"]; lo <- hl$L[hl$hyp == "low mutation load"]
  per_t <- acc_lm |> mutate(L = zl(.data[[v]])) |> group_by(trmt) |>
    group_modify(function(s, k) {
      c0 <- summary(glm(cbind(alive, n - alive) ~ L, family = quasibinomial, data = s))$coefficients["L", ]
      c1 <- summary(glm(cbind(alive, n - alive) ~ L + PC1 + PC2 + PC3, family = quasibinomial, data = s))$coefficients["L", ]
      data.frame(b = c0[1], P = c0[4], b_pc = c1[1], P_pc = c1[4])
    }) |> ungroup() |> mutate(P_BH = p.adjust(P, "BH"), P_pc_BH = p.adjust(P_pc, "BH"))
  m50l <- acc_lm |> filter(trmt == "-50% CA") |> mutate(L = zl(.data[[v]]), S = zl(polygenicscore_continuous))
  i0 <- summary(glm(cbind(alive, n - alive) ~ L * S, family = quasibinomial, data = m50l))$coefficients
  i1 <- summary(glm(cbind(alive, n - alive) ~ L * S + PC1 + PC2 + PC3, family = quasibinomial, data = m50l))$coefficients
  data.frame(measure = m,
             spearman_with_used = cor(d1[[v]], d1$mutation_load, method = "spearman"),
             lat_r = cor.test(dd$latitude, dd$L)$estimate, lat_P = cor.test(dd$latitude, dd$L)$p.value,
             high_vs_low_pop_P = wilcox.test(hi, lo)$p.value,
             pop_expected_side = mean(c(hi > 0, lo < 0)),
             n_trmt_neg_BH = sum(per_t$P_BH < 0.05 & per_t$b < 0),
             n_trmt_neg_PCs_BH = sum(per_t$P_pc_BH < 0.05 & per_t$b_pc < 0),
             n_trmt_pos_PCs_BH = sum(per_t$P_pc_BH < 0.05 & per_t$b_pc > 0),
             m50_load = i0["L", 1], m50_load_P = i0["L", 4],
             m50_interaction = i0["L:S", 1], m50_interaction_P = i0["L:S", 4],
             m50_interaction_PCs = i1["L:S", 1], m50_interaction_PCs_P = i1["L:S", 4])
}))
load_compare
save_table(load_compare, "fig2_load_measure_comparison")


#####*********************************************************************######
#### Supplementary figure: correlations among all mutation load measures ####
library(GGally)
rel   <- read.csv(paste0(ld, "relative_dn_ds.csv")) |>
  transmute(id = as.character(Ecotype), missense = missence_dn_ds)
stdz  <- read.csv(paste0(ld, "standardized_dn_ds_counts.csv")) |>
  transmute(id = as.character(Ecotype), site_std = dn_ds)
snp   <- read.csv(paste0(ld, "dn_ds_snpsift.csv")) |>
  transmute(id = as.character(id), snpsift = dn_ds, syn_count)
lof_mat <- read.csv(paste0(ld, "File_S3A_LoF_matrix.csv"), sep = ";", fileEncoding = "UTF-8-BOM", check.names = FALSE)
names(lof_mat)[1] <- "id"
lof <- data.frame(id = as.character(lof_mat$id), LoF_raw = rowSums(lof_mat[, -1], na.rm = TRUE))

loads_all <- d1 |>
  dplyr::select(id, coding = mutation_load_coding, all_variants = mutation_load_allvariants, lyrata = mutation_load_lyrata) |>
  left_join(rel, by = "id") |> left_join(stdz, by = "id") |> left_join(snp, by = "id") |> left_join(lof, by = "id") |>
  mutate(LoF_per_syn = 1000 * LoF_raw / syn_count)   # raw LoF tracks divergence (rho ~0.79 with syn_count)
colSums(is.na(loads_all))

load_labels <- c(coding = "pN/pS coding (used)", all_variants = "pN/pS all variants (previous)",
                 missense = "Missense pN/pS", site_std = "Site-std. dN/dS", lyrata = "A. lyrata pN/pS",
                 snpsift = "SIFT-deleterious N/S", LoF_per_syn = "LoF genes per 1k syn.")
load_pairs <- combn(names(load_labels), 2, simplify = FALSE) |>
  lapply(function(v) {
    p <- cor.test(loads_all[[v[1]]], loads_all[[v[2]]])
    s <- cor.test(loads_all[[v[1]]], loads_all[[v[2]]], method = "spearman", exact = FALSE)
    data.frame(measure_1 = load_labels[v[1]], measure_2 = load_labels[v[2]],
               pearson_r = unname(p$estimate), pearson_P = p$p.value,
               spearman_rho = unname(s$estimate), spearman_P = s$p.value)
  }) |> bind_rows()
save_table(load_pairs, "tableS9_mutation_load_measure_correlations")

plot_loads <- loads_all[, names(load_labels)]
names(plot_loads) <- load_labels
upper_rho <- function(data, mapping, ...) {
  x <- GGally::eval_data_col(data, mapping$x); y <- GGally::eval_data_col(data, mapping$y)
  rho <- cor(x, y, method = "spearman")
  ggplot() + annotate("text", x = 0.5, y = 0.5, label = sprintf("%.2f", rho),
                      size = 2.6 + 2 * abs(rho), colour = ifelse(rho < 0, "#B2182B", "#2166AC")) +
    xlim(0, 1) + ylim(0, 1) + theme_void()
}
figS11 <- ggpairs(plot_loads,
                     upper = list(continuous = upper_rho),
                     lower = list(continuous = function(data, mapping, ...)
                       ggplot(data, mapping) + geom_point(size = 0.4, alpha = 0.5, colour = "grey30", shape = 16)),
                     diag  = list(continuous = wrap("densityDiag", colour = "grey30", linewidth = 0.3))) +
  theme_cowplot(font_size = 6) +
  theme(strip.background = element_blank(), strip.text = element_text(size = 5.5),
        axis.text = element_text(size = 4), panel.border = element_rect(colour = "grey80", fill = NA))
figS11
ggsave(paste0(mypath, "figs/figS11_mutation_load_measure_correlations.pdf"), figS11, width = 7, height = 7)

#### Supplementary table: 2x2 median split of adaptation score x mutation load, every load measure ####
## Model-free check of the Fig. 2D interaction. Within each treatment, accessions are split at the median
## adaptation score and at the median of each load measure; we report pooled OBSERVED survival in each quadrant
## (alive / planted), the number of accessions per quadrant, and a quasibinomial load slope (per SD of load)
## fitted separately within the low-score half and the high-score half (no interaction term, so no forced crossover).
## Uses loads_all and load_labels from the section above.
acc_split <- acc |>
  dplyr::select(trmt, id, alive, n, polygenicscore_continuous) |>
  left_join(loads_all[, c("id", names(load_labels))], by = "id")

half_slope <- function(h) {
  co <- summary(glm(cbind(alive, n - alive) ~ L, family = quasibinomial, data = h))$coefficients
  c(slope = co["L", "Estimate"], P = co["L", "Pr(>|t|)"])
}
load_split <- bind_rows(lapply(names(load_labels), function(m) {
  bind_rows(lapply(unique(acc_split$trmt), function(t) {
    s <- acc_split |>
      filter(trmt == t, !is.na(.data[[m]])) |>
      mutate(L = as.numeric(scale(.data[[m]])),
             score_group = ifelse(polygenicscore_continuous > median(polygenicscore_continuous), "high_score", "low_score"),
             load_group  = ifelse(L > median(L), "high_load", "low_load"))
    cell <- function(sg, lg) { g <- filter(s, score_group == sg, load_group == lg); c(sum(g$alive) / sum(g$n), nrow(g)) }
    ll <- cell("low_score", "low_load");  lh <- cell("low_score", "high_load")
    hl <- cell("high_score", "low_load"); hh <- cell("high_score", "high_load")
    lo <- half_slope(filter(s, score_group == "low_score")); hi <- half_slope(filter(s, score_group == "high_score"))
    data.frame(measure = load_labels[[m]], trmt = t,
               surv_lowscore_lowload = ll[1], surv_lowscore_highload = lh[1],
               surv_highscore_lowload = hl[1], surv_highscore_highload = hh[1],
               n_lowscore_lowload = ll[2], n_lowscore_highload = lh[2],
               n_highscore_lowload = hl[2], n_highscore_highload = hh[2],
               load_cost_lowscore_pts = 100 * (lh[1] - ll[1]), load_cost_highscore_pts = 100 * (hh[1] - hl[1]),
               load_slope_lowscore = lo[["slope"]], load_slope_lowscore_P = lo[["P"]],
               load_slope_highscore = hi[["slope"]], load_slope_highscore_P = hi[["P"]])
  }))
}))
save_table(load_split, "tableS9_score_by_load_median_split_all_measures")

# per-measure summary across the 14 treatments
load_split_summary <- load_split |>
  group_by(measure) |>
  summarise(trmts_highload_worse_lowscore  = sum(load_cost_lowscore_pts < 0),
            trmts_highload_worse_highscore = sum(load_cost_highscore_pts < 0),
            sig_neg_slope_lowscore  = sum(load_slope_lowscore_P < 0.05 & load_slope_lowscore < 0),
            sig_neg_slope_highscore = sum(load_slope_highscore_P < 0.05 & load_slope_highscore < 0),
            mean_cost_lowscore_pts  = mean(load_cost_lowscore_pts),
            mean_cost_highscore_pts = mean(load_cost_highscore_pts), .groups = "drop")
save_table(load_split_summary, "tableS9_score_by_load_median_split_summary")

#### Supplementary table: score x load interaction under every load measure (Table S9d) ####
## The Fig. 2D model refit with each load measure: per treatment, quasibinomial GLM of accession survival counts
## on load x adaptation score (both z-scored), without and with genomic PCs 1-3. A negative interaction means
## high load erodes the survival advantage of a high adaptation score. BH across the 14 treatments per measure.
## Uses loads_all and load_labels from the sections above.
acc_int <- acc |>
  dplyr::select(trmt, id, alive, n, polygenicscore_continuous, PC1, PC2, PC3) |>
  left_join(loads_all[, c("id", names(load_labels))], by = "id")
int_by_measure <- bind_rows(lapply(names(load_labels), function(m) {
  acc_int |>
    filter(!is.na(.data[[m]])) |>
    group_by(trmt) |>
    group_modify(function(s, k) {
      s <- mutate(s, L = as.numeric(scale(.data[[m]])), S = as.numeric(scale(polygenicscore_continuous)))
      c0 <- summary(glm(cbind(alive, n - alive) ~ L * S, family = quasibinomial, data = s))$coefficients["L:S", ]
      c1 <- summary(glm(cbind(alive, n - alive) ~ L * S + PC1 + PC2 + PC3, family = quasibinomial, data = s))$coefficients["L:S", ]
      data.frame(n_accessions = nrow(s),
                 interaction = c0[["Estimate"]], se = c0[["Std. Error"]], P = c0[["Pr(>|t|)"]],
                 interaction_PCs = c1[["Estimate"]], se_PCs = c1[["Std. Error"]], P_PCs = c1[["Pr(>|t|)"]])
    }) |> ungroup() |>
    mutate(measure = load_labels[[m]], P_BH = p.adjust(P, "BH"), P_PCs_BH = p.adjust(P_PCs, "BH"))
}))
save_table(int_by_measure, "additional_interaction_by_load_measure_all_treatments")
int_summary <- int_by_measure |>
  group_by(measure) |>
  summarise(
    rho_with_coding = NA_real_,
    int_m50 = interaction[trmt == "-50% CA"], P_m50 = P[trmt == "-50% CA"],
    int_m50_PCs = interaction_PCs[trmt == "-50% CA"], P_m50_PCs = P_PCs[trmt == "-50% CA"],
    int_natCA = interaction[trmt == "Natural CA"], P_natCA = P[trmt == "Natural CA"],
    int_natCA_PCs = interaction_PCs[trmt == "Natural CA"], P_natCA_PCs = P_PCs[trmt == "Natural CA"],
    n_trmt_negative_BH = sum(P_BH < 0.05 & interaction < 0),
    n_trmt_negative_PCs_BH = sum(P_PCs_BH < 0.05 & interaction_PCs < 0),
    n_trmt_positive_BH = sum(P_BH < 0.05 & interaction > 0), .groups = "drop")
int_summary$rho_with_coding <- sapply(names(load_labels)[match(int_summary$measure, load_labels)],
                                      function(m) cor(loads_all[[m]], loads_all$coding, method = "spearman", use = "complete.obs"))
int_summary <- int_summary[match(load_labels, int_summary$measure), ]
int_summary
save_table(int_summary, "tableS9d_interaction_by_load_measure")
load_split |> filter(trmt %in% c("-50% CA", "Natural CA")) |>
  dplyr::select(measure, trmt, starts_with("surv_"), starts_with("n_")) |> print()

#### Summary numbers for Fig. 2D (coding load, scaled score; -50% CA and Natural CA) ####
## (1) observed pooled survival: top-quarter score with below- vs above-median load, and bottom-half score
## (2) from the Fig. 2D interaction model: scaled score needed for 70% predicted survival at the 10th/50th/90th load
##     percentile, and the share of accessions above that score.
fig2D_intuitive <- bind_rows(lapply(c("-50% CA", "Natural CA"), function(t) {
  s <- filter(acc, trmt == t)
  top_q <- s$pgsnormalized > quantile(s$pgsnormalized, 0.75)
  low_L <- s$mutation_load < median(s$mutation_load)
  bot_h <- s$pgsnormalized < median(s$pgsnormalized)
  pooled <- function(m) sum(s$alive[m]) / sum(s$n[m])
  fit <- glm(cbind(alive, n - alive) ~ mutation_load * pgsnormalized, family = quasibinomial, data = s)
  p_at <- function(L, P) predict(fit, newdata = data.frame(mutation_load = L, pgsnormalized = P), type = "response")
  thr <- sapply(c(0.10, 0.50, 0.90), function(q) {
    L <- quantile(s$mutation_load, q)
    if (sign(p_at(L, -1) - 0.7) == sign(p_at(L, 1) - 0.7)) return(NA_real_)
    uniroot(function(P) p_at(L, P) - 0.7, c(-1, 1))$root
  })
  data.frame(trmt = t,
             surv_topquarter_score_lowload = pooled(top_q & low_L),  n_topquarter_lowload  = sum(top_q & low_L),
             surv_topquarter_score_highload = pooled(top_q & !low_L), n_topquarter_highload = sum(top_q & !low_L),
             surv_bottomhalf_score = pooled(bot_h), n_bottomhalf = sum(bot_h),
             score_for_70pct_load10 = thr[1], score_for_70pct_load50 = thr[2], score_for_70pct_load90 = thr[3],
             share_above_load10 = mean(s$pgsnormalized > thr[1]), share_above_load50 = mean(s$pgsnormalized > thr[2]),
             share_above_load90 = mean(s$pgsnormalized > thr[3]))
}))
fig2D_intuitive
save_table(fig2D_intuitive, "fig2D_intuitive_survival_numbers")
