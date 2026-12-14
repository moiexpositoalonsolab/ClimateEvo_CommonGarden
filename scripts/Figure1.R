# This script provides the code to create all figure components and all statistical analyses regarding Figure 1
mypath<-("~/Documents/ClimateEvo_CommonGarden/")
source(paste0(mypath, "scripts/table_utils.R"))   # save_table(): writes tables with sensible significant figures
#Packages
library(dplyr)
library(ggplot2)
library(tidyr)
library(cowplot)
library(ggbeeswarm)
library(lme4)
library(MuMIn)
library(glmmTMB)

#useful
trmt_order <- c("-50% CA", "Natural CA",
                "Monthly min", "Monthly med", "Monthly max",
                "Biweekly min", "Biweekly med", "Biweekly max",
                "Weekly min", "Weekly med", "Weekly max",
                "Daily min", "Daily med", "Daily max")

####Figure 1D####
# Survival across treatments for accessions grouped by the rainfall variability of their site of origin
## Inputs:
##   data/Dataset_2_experimental_and_fitness_information.csv  (year-1 survival, one row per plant)
##   data-external/2029gcvprec.tsv            (monthly CV of precipitation across years per accession)
##   data-external/climate_and_phenotype_dataset.csv  (monthly precipitation prec1-prec12, bio1-bio19)

## Outputs:
##   figs/fig1D_reaction_norm.pdf

d2 <- read.csv(paste0(mypath,"data/Dataset_2_experimental_and_fitness_information.csv")) |>
  mutate(id = as.character(id))   # ids as character everywhere so joins match
# genomic PCs 1-3 (population structure covariates)
pcs <- read.csv(paste0(mypath, "data-intermediate/245g_pca_results.csv")) |>
  transmute(id = as.character(IID), PC1, PC2, PC3)
gs_months <- c(11, 12, 1, 2, 3, 4, 5)   # growing season, Nov-May

## The CV file is space-separated but country names can contain spaces: i.e. ("Czech Republic"), which shifts columns for 18 of our 245 accessions when read with read.table(). We read line by line instead: the first field is the accession id and the last 12 fields are cvprec1..cvprec12.

cv_lines <- readLines(paste0(mypath,"data-external/2029gcvprec.tsv"))[-1]
cv_fields <- strsplit(cv_lines, " ")
cv <- data.frame(
  id = as.character(as.integer(vapply(cv_fields, `[`, "", 1))),
  t(vapply(cv_fields, function(f) suppressWarnings(as.numeric(tail(f, 12))), numeric(12)))
)
names(cv) <- c("id", paste0("cvprec", 1:12))
cv <- cv[!duplicated(cv$id), ]
cv$gs_cv <- rowMeans(cv[, paste0("cvprec", gs_months)], na.rm = TRUE)

clim <- read.csv(paste0(mypath,"data-external/climate_and_phenotype_dataset.csv"))[, c("id", paste0("prec", 1:12))]
clim <- clim[!duplicated(clim$id), ]
clim$id <- as.character(clim$id)
clim$gs_precip <- rowSums(clim[, paste0("prec", gs_months)])#creates column of total precipitation for growing season

#accession and survival counts per treatment
acc <- d2 |>
  group_by(id, trmt) |>
  summarise(alive = sum(surv, na.rm = TRUE), n = sum(!is.na(surv)), .groups = "drop") |>
  left_join(pcs, by = "id") |>
  left_join(cv, by = "id") |>
  left_join(clim[, c("id", "gs_precip")], by = "id") |>
  mutate(trmt = factor(trmt, levels = trmt_order))

#group the home cv precips into thirds and then use these thirds for reaction norm of fitness to show the association with home-site rainfall variability
thirds <- cv |>
  filter(id %in% acc$id) |>
  mutate(home_var = cut(gs_cv, quantile(gs_cv, c(0, 1/3, 2/3, 1), na.rm = TRUE),
                        include.lowest = TRUE,
                        labels = c("Least variable third", "Middle third", "Most variable third"))) |>
  select(id, home_var)

rxn_norm_precip_cv <- acc |>
  mutate(surv = alive / n) |>
  inner_join(thirds, by = "id") |>
  group_by(trmt, home_var) |>
  summarise(mean = mean(surv), se = sd(surv) / sqrt(n()), .groups = "drop") |>
  ggplot(aes(x = trmt, y = mean, color = home_var, group = home_var)) +
  geom_line() +
  geom_pointrange(aes(ymin = mean - se, ymax = mean + se), size = 0.2, shape = 16) +
  scale_color_manual(values = c("#9ecae1", "#4292c6", "#08306b"),
                     name = "Home-site rainfall\nvariability") +
  labs(x = NULL, y = "Mean survival (accession means ± SE)") +
  theme_classic(base_size = 9) +
  theme(axis.text.x = element_text(angle = 55, hjust = 1))
ggsave(paste0(mypath,"figs/fig1D_reaction_norm.pdf"), rxn_norm_precip_cv, width = 6, height = 3.4)



####Figure 1E####
# Cumulative precipitation received by each treatment over the 2021-22 season
## Inputs:  data-raw/watering_schedule_record_2021-2022_with_mm.csv
##          data-raw/stanford_weather_station_data_nov2021_through_May2022.csv
## Outputs: data-intermediate/stanford_weathter_data_plus_treatment_additions_and_reduction_2021_2022.csv
##          figs/fig1E_precipitation_accumulation.pdf / .png

water_record <- read.csv(paste0(mypath, "data-raw/watering_schedule_record_2021-2022_with_mm.csv")) |>
  mutate(date = as.Date(date, format = "%m/%d/%y"),
         treatment = recode(treatment, "m50" = "-50% CA"),   # match trmt_order labels
         treatment = factor(treatment, levels = trmt_order))

precip_daily <- read.csv(paste0(mypath, "data-raw/stanford_weather_station_data_nov2021_through_May2022.csv")) |>
  mutate(date = as.Date(date, format = "%m/%d/%y"),
         mm_precip_stanford_weather_station = daily_rain_inches * 25.4)  # inches to mm

# merge watering records with natural rainfall; rainout shelters (-50% CA) get half of natural rain
water_record2 <- merge(water_record, precip_daily, by = "date", all.y = TRUE) |>
  drop_na(zone) |>
  mutate(mm_precip_stanford_weather_station = ifelse(treatment == "-50% CA",
                                                     mm_precip_stanford_weather_station / 2,
                                                     mm_precip_stanford_weather_station))

# daily total = experimental water + natural rain; then cumulative total per treatment
water_record_combined <- water_record2 |>
  select(-zone) |>
  unique() |>
  group_by(treatment, date) |>
  mutate(total_daily_precip = sum(mm_water + mm_precip_stanford_weather_station)) |>
  ungroup() |>
  group_by(treatment) |>
  arrange(date, .by_group = TRUE) |>
  mutate(cumulative_precip = cumsum(total_daily_precip)) |>
  ungroup()

write.csv(water_record_combined,
          paste0(mypath, "data-intermediate/stanford_weathter_data_plus_treatment_additions_and_reduction_2021_2022.csv"))

# plot only days when water was received
water_record_plot <- filter(water_record_combined, total_daily_precip > 0)

fig1E <- ggplot(water_record_plot, aes(x = treatment, y = date)) +
  geom_point(aes(color = cumulative_precip, size = cumulative_precip, alpha = cumulative_precip),
             shape = 19, stroke = 0) +
  scale_color_gradientn(
    colors = c("#f7fbff", "#deebf7", "#c6dbef", "#9ecae1",
               "#6baed6", "#4292c6", "#2171b5", "#084594"),
    values = scales::rescale(c(0, 100, 200, 300, 600, 900, 1200, 1500)),
    limits = c(0, 1500)) +
  scale_size_continuous(range = c(2, 15)) +
  scale_alpha_continuous(range = c(0.2, 1)) +
  theme_cowplot() +
  theme(axis.text.x = element_text(angle = 30, hjust = 1)) +
  coord_flip()
fig1E

save_plot(paste0(mypath, "figs/fig1E_precipitation_accumulation.pdf"), fig1E, base_width = 8, base_height = 6)
save_plot(paste0(mypath, "figs/fig1E_precipitation_accumulation.png"), fig1E, base_width = 8, base_height = 6)


### Figure 1F-G ###
# Survival and silique number of each accession across the 14 treatments, and the GLMMs testing for non-linear fitness responses

## Input:   data/Dataset_2_experimental_and_fitness_information.csv (one row per plant, year 1)
## Outputs: figs/fig1F_swarms_of_survival.pdf, figs/fig1G_swarms_of_silique.pdf
##          tables/fig1FG_glmm_statistics.csv

d2_fit <- read.csv(paste0(mypath, "data/Dataset_2_experimental_and_fitness_information.csv")) |>
  mutate(id = as.character(id),
         trmt = factor(trmt, levels = trmt_order),
         # treatment rank: -50% CA = 13 (driest) ... Daily max = 0
         trmt_x = 14 - as.numeric(trmt),
         zone = factor(zone), tray = factor(tray))   # design: treatments applied per irrigation zone; plants share trays

##accession means per treatment (one point per accession)
acc_means <- d2_fit |>
  group_by(trmt, id) |>
  summarise(prop_surv = mean(surv, na.rm = TRUE),
            mean_sil  = mean(sil[sil != 0.1], na.rm = TRUE),   # siliques: survivors only
            .groups = "drop")

trmt_means <- acc_means |>
  group_by(trmt) |>
  summarise(mean_prop_surv = mean(prop_surv, na.rm = TRUE),
            mean_sil_num   = mean(mean_sil, na.rm = TRUE), .groups = "drop")

##Fig. 1F: survival
surv_swarm <- ggplot(acc_means, aes(y = trmt, x = prop_surv)) +
  geom_quasirandom(width = 0.3, alpha = 0.5, size = 1.4, shape = 16, colour = "grey60") +
  geom_segment(data = trmt_means,
               aes(x = mean_prop_surv, xend = mean_prop_surv,
                   y = as.numeric(trmt) - 0.35, yend = as.numeric(trmt) + 0.35),
               inherit.aes = FALSE, colour = "black", linewidth = 0.6) +   # treatment mean across accessions
  theme_minimal() +
  labs(x = "Proportion survival", y = NULL) +
  theme(legend.position = "none")
surv_swarm

## Fig. 1G: silique number (survivors)
sil_swarm <- ggplot(acc_means, aes(x = trmt, y = mean_sil)) +
  geom_quasirandom(width = 0.3, alpha = 0.5, size = 1.4, shape = 16, colour = "grey60") +
  geom_segment(data = trmt_means,
               aes(x = as.numeric(trmt) - 0.35, xend = as.numeric(trmt) + 0.35,
                   y = mean_sil_num, yend = mean_sil_num),
               inherit.aes = FALSE, colour = "black", linewidth = 0.6) +   # treatment mean across accessions
  coord_flip() +
  theme_minimal() +
  labs(x = NULL, y = "Fruits (siliques)") +
  theme(legend.position = "none")
sil_swarm

save_plot(paste0(mypath, "figs/fig1F_swarms_of_survival.pdf"), surv_swarm, base_width = 2.5, base_height = 4)
save_plot(paste0(mypath, "figs/fig1G_swarms_of_silique.pdf"),  sil_swarm,  base_width = 2.5, base_height = 4)

##Statistics: is the fitness response to the gradient non-linear
## Linear + quadratic orthogonal polynomial of treatment rank; random intercepts for irrigation zone, tray and
## accession, so plants are not treated as independent replicates of the gradient.
## Quadratic tested with a likelihood-ratio test (linear vs linear + quadratic).
ctrl <- glmerControl(optimizer = "bobyqa")

# Survival: binomial GLMM, all plants
surv_lin  <- glmer(surv ~ poly(trmt_x, 1) + (1 | zone) + (1 | tray) + (1 | id), family = binomial, data = d2_fit, control = ctrl)
surv_quad <- glmer(surv ~ poly(trmt_x, 2) + (1 | zone) + (1 | tray) + (1 | id), family = binomial, data = d2_fit, control = ctrl)
summary(surv_quad)                     # z and P for linear and quadratic terms
surv_lrt <- anova(surv_lin, surv_quad) # chi-square, df = 1, P for the quadratic term
surv_lrt
r.squaredGLMM(surv_quad)               # marginal (R2m) and conditional (R2c)

surv_lrt <- anova(surv_lin, surv_quad)
surv_lrt
surv_r2 <- r.squaredGLMM(surv_quad)
surv_r2

# Silique number: Poisson GLMM, survivors only
# (dead plants have sil = NA; one entry of 0.1 is a data-entry error and is excluded)
sil_dat <- d2_fit |> filter(!is.na(sil), sil != 0.1)

# Poisson GLMM fitted only to check dispersion: ratio >> 1 means overdispersed counts
sil_pois <- glmer(sil ~ poly(trmt_x, 2) + (1 | zone) + (1 | tray) + (1 | id), family = poisson, data = sil_dat, control = ctrl)
sil_dispersion <- sum(residuals(sil_pois, type = "pearson")^2) / df.residual(sil_pois)
sil_dispersion   # >> 1, so silique number is modelled with a negative binomial GLMM

# Negative binomial GLMM
sil_nb_lin  <- glmmTMB(sil ~ poly(trmt_x, 1) + (1 | zone) + (1 | tray) + (1 | id), family = nbinom2, data = sil_dat)
sil_nb_quad <- glmmTMB(sil ~ poly(trmt_x, 2) + (1 | zone) + (1 | tray) + (1 | id), family = nbinom2, data = sil_dat)
summary(sil_nb_quad)
sil_lrt <- anova(sil_nb_lin, sil_nb_quad)   # likelihood-ratio test for the quadratic term
sil_lrt
summary(sil_nb_lin)                         # final silique model (linear)
sil_r2 <- r.squaredGLMM(sil_nb_lin)         # trigamma method (Nakagawa et al. 2017)
sil_r2

## Share of variation due to each random effect (accession, tray, zone).
## R2c - R2m = all random effects together; split it in proportion to their variances (link scale).
re_split <- function(r2m, r2c, vars) {
  data.frame(component = names(vars), variance = unname(vars),
             share_of_total = (r2c - r2m) * unname(vars) / sum(vars))
}
v_surv <- sapply(VarCorr(surv_quad), function(v) v[1])
v_sil  <- sapply(VarCorr(sil_nb_lin)$cond, function(v) v[1])
re_shares <- bind_rows(
  cbind(response = "Survival", re_split(surv_r2[1, "R2m"], surv_r2[1, "R2c"], v_surv)),
  cbind(response = "Silique number (survivors)", re_split(sil_r2["trigamma", "R2m"], sil_r2["trigamma", "R2c"], v_sil))) |>
  mutate(component = factor(recode(component, id = "Accession", tray = "Tray", zone = "Irrigation zone"),
                            levels = c("Accession", "Tray", "Irrigation zone")),
         percent_of_variation = 100 * share_of_total) |>
  arrange(factor(response, levels = c("Survival", "Silique number (survivors)")), component) |>
  mutate(component = as.character(component)) |>
  dplyr::select(response, component, variance, percent_of_variation)
re_shares
save_table(re_shares, "fig1FG_random_effect_shares")

## Statistics: does survival differ among the 14 treatments?
## Treatment as a 14-level factor, likelihood-ratio test against an intercept-only model (13 df).
## Treatments were applied by irrigation ZONE (2 zones per treatment; Monthly min only 1) and plants share
## TRAYS, so zone, tray and accession are random effects; otherwise ~1,000 plants per treatment would be
## treated as independent replicates of the treatment (pseudoreplication).
d2_fit <- d2_fit |> mutate(zone = factor(zone), tray = factor(tray))
d2_fit |> group_by(trmt) |> summarise(zones = n_distinct(zone), trays = n_distinct(tray), plants = n())
surv_trmt <- glmer(surv ~ trmt + (1 | zone) + (1 | tray) + (1 | id), family = binomial, data = d2_fit, control = ctrl)
surv_null <- glmer(surv ~ 1    + (1 | zone) + (1 | tray) + (1 | id), family = binomial, data = d2_fit, control = ctrl)
trmt_lrt <- anova(surv_null, surv_trmt)    # Chisq, Df = 13, P
trmt_lrt
VarCorr(surv_trmt)                         # how much variation sits among zones / trays / accessions

## Mean survival in the highest-water ("max") treatments vs the two California treatments,
## overall (all plants) and the range across synthetic populations and across treatments
trmt_groups <- list("max treatments" = c("Monthly max", "Biweekly max", "Weekly max", "Daily max"),
                    "California treatments" = c("-50% CA", "Natural CA"))
surv_summary <- bind_rows(lapply(names(trmt_groups), function(g) {
  s <- filter(d2_fit, trmt %in% trmt_groups[[g]])
  by_pop  <- s |> group_by(hyp)  |> summarise(m = mean(surv), .groups = "drop")
  by_trmt <- s |> group_by(trmt) |> summarise(m = mean(surv), .groups = "drop")
  data.frame(group = g, mean_survival = mean(s$surv),
             min_across_populations = min(by_pop$m), max_across_populations = max(by_pop$m),
             min_across_treatments = min(by_trmt$m), max_across_treatments = max(by_trmt$m))
}))
surv_summary

fig1_trmt_effect <- data.frame(
  test = "LRT: binomial GLMM survival ~ treatment (14 levels) vs intercept only; random: zone, tray, accession",
  chisq = trmt_lrt$Chisq[2], df = trmt_lrt$Df[2], P = trmt_lrt$`Pr(>Chisq)`[2],
  n_plants = nobs(surv_trmt), n_zones = nlevels(d2_fit$zone), n_trays = nlevels(d2_fit$tray),
  n_accessions = nlevels(factor(d2_fit$id)))
fig1_trmt_effect
save_table(fig1_trmt_effect, "fig1G_treatment_effect_on_survival")
save_table(surv_summary, "fig1G_survival_means_max_vs_CA")

## Statistics: does fruit set (siliques of survivors) differ among the 14 treatments?
## Same structure as the survival test: negative binomial GLMM (siliques are overdispersed, see sil_dispersion below), treatment as a
## 14-level factor, zone / tray / accession random effects, likelihood-ratio test vs intercept-only (13 df).
## Survivors only, matching Fig. 1G.
sil_dat_t <- d2_fit |> filter(!is.na(sil), sil != 0.1)
sil_trmt <- glmmTMB(sil ~ trmt + (1 | zone) + (1 | tray) + (1 | id), family = nbinom2, data = sil_dat_t)
sil_null <- glmmTMB(sil ~ 1    + (1 | zone) + (1 | tray) + (1 | id), family = nbinom2, data = sil_dat_t)
sil_trmt_lrt <- anova(sil_null, sil_trmt)   # Chisq, Df = 13, P
sil_trmt_lrt
fig1_sil_trmt_effect <- data.frame(
  test = "LRT: negative binomial GLMM siliques (survivors) ~ treatment (14 levels) vs intercept only; random: zone, tray, accession",
  chisq = sil_trmt_lrt$Chisq[2], df = sil_trmt_lrt$`Chi Df`[2], P = sil_trmt_lrt$`Pr(>Chisq)`[2],
  n_plants = nrow(sil_dat_t), n_accessions = length(unique(sil_dat_t$id)))
fig1_sil_trmt_effect
save_table(fig1_sil_trmt_effect, "fig1G_treatment_effect_on_siliques")
# treatment means (siliques per survivor)
sil_dat_t |> group_by(trmt) |> summarise(mean_siliques = mean(sil), median = median(sil), n = n())


## Summary statistics for the text and supplement
co_surv  <- summary(surv_quad)$coefficients
co_nbq   <- summary(sil_nb_quad)$coefficients$cond
co_nbl   <- summary(sil_nb_lin)$coefficients$cond

fig1FG_stats <- data.frame(
  response       = c("survival", "silique number (survivors)"),
  final_model    = c("binomial GLMM, linear + quadratic; random: zone, tray, accession",
                     "negative binomial GLMM, linear; random: zone, tray, accession"),
  n_plants       = c(nobs(surv_quad), nobs(sil_nb_lin)),
  n_accessions   = c(ngrps(surv_quad)[["id"]], length(unique(sil_dat$id))),
  linear_z       = c(co_surv[2, "z value"],  co_nbl[2, "z value"]),
  linear_P       = c(co_surv[2, "Pr(>|z|)"], co_nbl[2, "Pr(>|z|)"]),
  quadratic_z    = c(co_surv[3, "z value"],  co_nbq[3, "z value"]),
  quadratic_P    = c(co_surv[3, "Pr(>|z|)"], co_nbq[3, "Pr(>|z|)"]),
  LRT_quadratic_chisq = c(surv_lrt$Chisq[2], sil_lrt$Chisq[2]),
  LRT_df         = c(surv_lrt$Df[2], sil_lrt$`Chi Df`[2]),
  LRT_P          = c(surv_lrt$`Pr(>Chisq)`[2], sil_lrt$`Pr(>Chisq)`[2]),
  R2_marginal    = c(surv_r2[1, "R2m"], sil_r2["trigamma", "R2m"]),
  R2_conditional = c(surv_r2[1, "R2c"], sil_r2["trigamma", "R2c"]),
  poisson_dispersion_ratio = c(NA, sil_dispersion)
)
fig1FG_stats
save_table(fig1FG_stats, "fig1FG_glmm_statistics")



