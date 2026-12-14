# This script provides the code to create all figure components and all statistical analyses regarding Figure 4
# (population trajectories over years 1 and 2 of the experiment).
# Year 3 (2023-24) is not analysed: by year 3 tray populations were shaped by demographic effects
# (density, crowding, re-colonisation of cells) that are unrelated to the year-1 treatments.
mypath <- ("~/Documents/ClimateEvo_CommonGarden/")
source(paste0(mypath, "scripts/table_utils.R"))   # save_table(): writes tables with sensible significant figures
# Packages
library(dplyr)
library(tidyr)
library(ggplot2)
library(cowplot)
library(RColorBrewer)

# useful
trmt_order <- c("-50% CA", "Natural CA",
                "Monthly min", "Monthly med", "Monthly max",
                "Biweekly min", "Biweekly med", "Biweekly max",
                "Weekly min", "Weekly med", "Weekly max",
                "Daily min", "Daily med", "Daily max")
# the 8 treatments followed after year 1
trmt_followed <- c("-50% CA", "Natural CA", "Monthly med", "Biweekly med",
                   "Weekly min", "Weekly max", "Daily med", "Daily max")

## Inputs:
##   data/Dataset_2_experimental_and_fitness_information.csv   (year 1, one row per plant; tray, trmt, hyp)
##   data/Dataset_3_years2and3_fitness.csv                      (estimated tray totals, years 2 and 3; only year 2 used)
##   data-raw/stanford_weather_station_data_nov2021_through_May2022.csv
##   data-raw/stanford_weather_data_2022_2023_metric.csv
##   data-raw/watering_schedule_record_2021-2022_with_mm.csv
## Outputs:
##   figs/fig4A_precipitation_per_year.pdf
##   figs/fig4B_population_size_by_treatment_and_risk.pdf   (Fig. 4B)
##   figs/fig4B_population_size_over_years.pdf             (alternative: all trays in one panel)
##   figs/fig4C_population_growth_rate.pdf
##   tables/fig4_tray_growth_rates.csv
##   tables/fig4C_risk_density_adjusted.csv, tables/fig4_statistics_years1_2.csv, tables/fig4D_population_contrasts.csv
##

#### Load data ####
d2 <- read.csv(paste0(mypath, "data/Dataset_2_experimental_and_fitness_information.csv"))
tray_info <- d2 |> distinct(tray, trmt, hyp)

# year 0 = number of plants each tray started with (planted cells with a plant record; 48-60 per tray)
y0 <- d2 |>
  group_by(tray) |>
  summarise(individuals = n(), .groups = "drop") |>
  mutate(year = 0)

# year 1 population size = number of surviving plants per tray
y1 <- d2 |>
  group_by(tray) |>
  summarise(individuals = sum(surv, na.rm = TRUE), fruits = sum(sil, na.rm = TRUE), .groups = "drop") |>
  mutate(year = 1)

# year 2: estimated tray totals (expansion estimator, see Methods); year-3 columns are dropped
y23_raw <- read.csv(paste0(mypath, "data/Dataset_3_years2and3_fitness.csv")) |>
  filter(!is.na(tray))

# 5 trays (203, 274, 323, 497, 505) appear twice in the raw file with different values, and the
# correct values (or tray numbers) cannot be confirmed, so all rows for these trays are excluded
# from the analysis. The raw data file is left unchanged.
dup_trays <- y23_raw$tray[duplicated(y23_raw$tray)]
if (length(dup_trays) > 0) message("Excluding duplicated trays: ", paste(unique(dup_trays), collapse = ", "))
y23 <- y23_raw |>
  filter(!tray %in% dup_trays) |>
  select(tray, starts_with("tray_total_individuals"), starts_with("tray_total_approx_sil_num")) |>
  pivot_longer(-tray, names_to = c(".value", "year"), names_pattern = "(.*)_y(\\d)") |>
  rename(individuals = tray_total_individuals, fruits = tray_total_approx_sil_num) |>
  mutate(year = as.numeric(year)) |>
  filter(year == 2)   # years 1 and 2 only (year 3 excluded, see top of script)

# combine; keep trays from the five genetic-makeup populations (Dataset_2) with counts in years 1 and 2
pop <- bind_rows(y0, y1, y23) |>
  inner_join(tray_info, by = "tray") |>
  filter(trmt %in% trmt_followed) |>
  group_by(tray) |>
  filter(all(c(0, 1, 2) %in% year), !any(is.na(individuals))) |>
  ungroup() |>
  mutate(trmt = factor(trmt, levels = trmt_followed),
         # high-risk = low adaptation score or high mutation load;
         # low-risk = high adaptation score, low mutation load, or southern-edge populations
         # (edge populations are also analysed separately as a sensitivity check below).
         risk = case_when(hyp %in% c("high mutation load", "low polygenic score") ~ "high-risk",
                          hyp %in% c("high polygenic score", "low mutation load", "edge") ~ "low-risk"))

#### Choice of the 8 treatments followed into year 2 (Methods 6) ####
## The year-2 treatments were chosen after year 1 by comparing first-year survival among all pairs of treatments
## and prioritizing the most stressful ones. Original procedure: pairwise proportion tests on plant survival with
## Holm correction (pairwise.prop.test), which treats plants as independent. Robustness check with trays as the
## replicates: Tukey's HSD on tray mean survival. Output: tables/additional_year2_treatment_selection.csv
surv_trmt <- d2 |> group_by(trmt) |>
  summarise(alive = sum(surv, na.rm = TRUE), n = sum(!is.na(surv)), .groups = "drop") |>
  mutate(trmt = factor(trmt, levels = trmt_order)) |> arrange(trmt)
holm <- pairwise.prop.test(surv_trmt$alive, surv_trmt$n, p.adjust.method = "holm")$p.value
dimnames(holm) <- list(as.character(surv_trmt$trmt)[-1], as.character(surv_trmt$trmt)[-nrow(surv_trmt)])
tray_surv1 <- d2 |> group_by(trmt, tray) |> summarise(surv = mean(surv, na.rm = TRUE), .groups = "drop") |>
  mutate(trmt = factor(trmt, levels = trmt_order))
tukey <- TukeyHSD(aov(surv ~ trmt, data = tray_surv1))$trmt
selection_tests <- expand.grid(trmt_1 = trmt_order, trmt_2 = trmt_order, stringsAsFactors = FALSE) |>
  filter(match(trmt_1, trmt_order) < match(trmt_2, trmt_order)) |>
  rowwise() |>
  mutate(surv_1 = surv_trmt$alive[surv_trmt$trmt == trmt_1] / surv_trmt$n[surv_trmt$trmt == trmt_1],
         surv_2 = surv_trmt$alive[surv_trmt$trmt == trmt_2] / surv_trmt$n[surv_trmt$trmt == trmt_2],
         P_holm_plants = holm[trmt_2, trmt_1],
         P_tukey_trays = tukey[paste(trmt_2, trmt_1, sep = "-"), "p adj"],
         both_followed = trmt_1 %in% trmt_followed & trmt_2 %in% trmt_followed) |>
  ungroup()
selection_tests |> filter(both_followed) |> print(n = Inf)   # comparisons among the 8 followed treatments
save_table(selection_tests, "additional_year2_treatment_selection")

#### Figure 4A: precipitation received in each year ####
## Natural rainfall from the Stanford weather station plus sprinkler additions; the 50% reduction
## treatment receives half of natural rainfall.
natural_mm <- c(
  sum(read.csv(paste0(mypath, "data-raw/stanford_weather_station_data_nov2021_through_May2022.csv"))$daily_rain_inches, na.rm = TRUE) * 25.4,
  sum(read.csv(paste0(mypath, "data-raw/stanford_weather_data_2022_2023_metric.csv"))$daily_rain_cm, na.rm = TRUE) * 10
)  # natural rainfall per season (mm)

# year-1 sprinkler additions per treatment from the watering record (mean across zones)
additions_y1 <- read.csv(paste0(mypath, "data-raw/watering_schedule_record_2021-2022_with_mm.csv")) |>
  mutate(treatment = recode(treatment, "m50" = "-50% CA")) |>
  group_by(treatment, zone) |>
  summarise(mm = sum(mm_water, na.rm = TRUE), .groups = "drop") |>
  group_by(trmt = treatment) |>
  summarise(addition_mm = mean(mm), .groups = "drop")
# The same watering schedule was used in every year, so year-1 additions apply to year 2.
# (Minimum treatments received 200 mm.)

precip_year <- expand.grid(trmt = trmt_followed, year = 1:2, stringsAsFactors = FALSE) |>
  left_join(additions_y1, by = "trmt") |>
  mutate(natural = natural_mm[year] * ifelse(trmt == "-50% CA", 0.5, 1),
         addition = ifelse(is.na(addition_mm), 0, addition_mm)) |>
  select(trmt, year, natural, addition) |>
  pivot_longer(c(natural, addition), names_to = "source", values_to = "mm") |>
  mutate(trmt = factor(trmt, levels = trmt_followed),
         fill_group = ifelse(source == "natural", "natural", as.character(trmt)),
         year_label = factor(paste0("Year ", year, "\n", c("2021-22", "2022-23")[year])))

trmt_cols <- setNames(colorRampPalette(c("#9ecae1", "#08306b"))(length(trmt_followed)), trmt_followed)
fig4A <- ggplot(precip_year,
                aes(x = trmt, y = mm, fill = factor(fill_group, levels = c(rev(trmt_followed), "natural")))) +
  geom_col(width = 0.85) +
  facet_wrap(~ year_label, nrow = 1, strip.position = "bottom") +
  geom_hline(yintercept = 394, linetype = "dashed", colour = "grey30") +   # long-term average (NOAA normal)
  # legend shows only the grey "natural rainfall" key; the colored part of each bar is that
  # treatment's sprinkler addition (treatments are named on the x-axis; explained in the caption)
  scale_fill_manual(values = c(trmt_cols, natural = "grey80"),
                    breaks = "natural", labels = "Natural rainfall", name = NULL) +
  labs(x = NULL, y = "Precipitation received (mm)") +
  theme_cowplot(font_size = 9) +
  theme(axis.text.x = element_text(angle = 55, hjust = 1), strip.background = element_blank(),
        strip.placement = "outside", legend.position = "top", legend.justification = "left")
fig4A
save_plot(paste0(mypath, "figs/fig4A_precipitation_per_year.pdf"), fig4A, base_width = 6, base_height = 3.5)

#### Figure 4B (alternative version): population size of each tray, planted -> year 1 -> year 2 ####
# same treatment colours as Fig. 4A and 4C (light = 50% reduction, dark = Daily max);
# drier treatments drawn with thicker lines so the few low-rainfall trays stay visible
fig4B <- ggplot(pop, aes(x = year, y = individuals, group = tray,
                         colour = trmt, linewidth = length(trmt_followed) + 1 - as.numeric(trmt))) +
  geom_line() +
  scale_colour_manual(values = trmt_cols, guide = "none") +
  scale_linewidth_continuous(range = c(0.35, 1.5), guide = "none") +
  scale_y_log10(limits = c(1, 5000)) +
  scale_x_continuous(breaks = 0:2, labels = c("Planted\n(Nov 2021)", "Year 1\nsurvivors", "Year 2")) +
  labs(x = NULL, y = "Individuals per tray (log scale)") +
  theme_minimal()
fig4B
save_plot(paste0(mypath, "figs/fig4B_population_size_over_years.pdf"), fig4B, base_height = 5, base_width = 7)

## Fig. 4B: one panel per treatment (wettest left). Thin lines = individual trays, bold = geometric
## mean of each risk group. Colour = treatment blue (as in 4A/4C). Low-risk = solid lines + squares;
## high-risk = dashed lines + circles (tray lines dashed too). Planted -> year-1 survivors shows selection in year 1;
## year 1 -> year 2 is log(lambda) (Fig. 4C). The single-panel version above (fig4B) is an alternative.
risk_labels <- c("low-risk" = "\u201cLow-risk\u201d genetic makeup", "high-risk" = "\u201cHigh-risk\u201d genetic makeup")
pop_risk_means <- pop |>
  group_by(trmt, risk, year) |>
  summarise(individuals = exp(mean(log(individuals))), .groups = "drop")
fig4B_alt <- ggplot(pop, aes(x = year, y = individuals, colour = trmt, linetype = risk)) +
  geom_line(aes(group = tray), alpha = 0.3, linewidth = 0.3) +            # trays: dashed if high-risk
  geom_line(data = pop_risk_means, aes(group = risk), linewidth = 0.9) +    # group means
  geom_point(data = pop_risk_means, aes(shape = risk), size = 2) +
  facet_wrap(~ factor(trmt, levels = rev(trmt_followed)), nrow = 1) +
  scale_colour_manual(values = trmt_cols, guide = "none") +
  scale_linetype_manual(values = c("low-risk" = "solid", "high-risk" = "22"),
                        breaks = c("low-risk", "high-risk"), labels = risk_labels, name = NULL) +
  scale_shape_manual(values = c("low-risk" = 15, "high-risk" = 16),      # solid square / solid circle, no outline
                     breaks = c("low-risk", "high-risk"), labels = risk_labels, name = NULL) +
  guides(linetype = guide_legend(override.aes = list(colour = "#2c5d8a", alpha = 1, linewidth = 0.9)),
         shape = guide_legend(override.aes = list(colour = "#2c5d8a"))) +
  scale_y_log10(breaks = c(10, 100, 1000), labels = c("10", "100", "1,000")) +
  scale_x_continuous(breaks = 0:2, labels = c("Planted", "Year 1", "Year 2")) +
  labs(x = NULL, y = "Individuals per tray (log scale)") +
  theme_cowplot(font_size = 8) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), strip.background = element_blank(),
        legend.position = "top", legend.justification = "right", legend.key.width = unit(1.2, "lines"))
fig4B_alt
save_plot(paste0(mypath, "figs/fig4B_population_size_by_treatment_and_risk.pdf"), fig4B_alt, base_width = 11, base_height = 3.5)

#### Figure 4C: population growth rate (log lambda) per tray ####
## With two years, log(lambda) for each tray is simply log(N2 / N1): the one-step change from year-1 survivors
## to year-2 plants.
growth <- pop |>
  group_by(tray, trmt, hyp, risk) |>
  summarise(N1 = individuals[year == 1], N2 = individuals[year == 2], .groups = "drop") |>
  mutate(log_lambda = log(N2 / N1))
save_table(growth, "fig4_tray_growth_rates")

# mean and 95% bootstrap CI per treatment x risk group, resampling TRAYS
set.seed(1)
boot_ci <- function(x, reps = 1000) {
  b <- replicate(reps, mean(sample(x, replace = TRUE)))
  c(mean = mean(x), lower = unname(quantile(b, 0.025)), upper = unname(quantile(b, 0.975)))
}
growth_summary <- growth |>
  group_by(trmt, risk) |>
  summarise(as.data.frame(t(boot_ci(log_lambda))), n_trays = n(), .groups = "drop")

# plotted with well-watered treatments on the left and the reduction on the right
growth_plot   <- mutate(growth, trmt_plot = factor(trmt, levels = rev(trmt_followed)))
summary_plot  <- mutate(growth_summary, trmt_plot = factor(trmt, levels = rev(trmt_followed)))
## Small jittered points = trays; large points = group means, coloured by treatment; triangles = low-risk,
## circles = high-risk; thin blue lines join the group means across treatments; vertical lines = 95% CIs
## from resampling trays.
dodge <- position_dodge(width = 0.5)
fig4C <- ggplot(growth_plot, aes(x = trmt_plot, y = log_lambda, shape = risk, group = risk)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey70", linewidth = 0.3) +
  geom_line(data = summary_plot, aes(y = mean), position = dodge,
            colour = "#4292c6", linewidth = 0.4) +
  geom_linerange(data = summary_plot, aes(y = mean, ymin = lower, ymax = upper, colour = trmt),
                 position = dodge, linewidth = 0.35, show.legend = FALSE) +
  # solid shapes, no outlines: triangles (17) = low-risk, circles (16) = high-risk
  geom_point(aes(colour = trmt),
             position = position_jitterdodge(jitter.width = 0.15, dodge.width = 0.5), size = 1.6) +
  geom_point(data = summary_plot, aes(y = mean, colour = trmt), position = dodge, size = 4) +
  scale_shape_manual(values = c("low-risk" = 17, "high-risk" = 16),
                     breaks = c("low-risk", "high-risk"),
                     labels = c("low-risk" = "\u201cLow-risk\u201d genetic makeup",
                                "high-risk" = "\u201cHigh-risk\u201d genetic makeup"),
                     name = NULL) +
  scale_colour_manual(values = trmt_cols, guide = "none") +
  guides(shape = guide_legend(override.aes = list(colour = "grey30", size = 3))) +
  # analysed as log(lambda); axis labelled in lambda (= N2/N1) on a log scale, like Fig. 4B
  scale_y_continuous(breaks = log(c(0.5, 1, 2, 5, 10, 20, 50)), labels = c("0.5", "1", "2", "5", "10", "20", "50")) +
  labs(x = NULL, y = expression("Population growth rate, " * lambda * " = " * N[2] / N[1] * " (log scale)")) +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 40, hjust = 1),
        legend.position = c(0.8, 0.85), panel.grid.minor = element_blank())
fig4C
save_plot(paste0(mypath, "figs/fig4C_population_growth_rate.pdf"), fig4C, base_height = 4, base_width = 8)

#### Statistics (trays are the replicates) ####
risk_dat <- growth |> mutate(risk = factor(risk, levels = c("high-risk", "low-risk")), trmt_chr = as.character(trmt))

# 1. Does growth rate differ between low- and high-risk populations, accounting for treatment?
mod_risk <- lm(log_lambda ~ risk + trmt, data = risk_dat)
summary(mod_risk)
anova(mod_risk)
# and does the risk difference depend on treatment?
mod_risk_int <- lm(log_lambda ~ risk * trmt, data = risk_dat)
anova(mod_risk, mod_risk_int)

# 1b. Density-adjusted comparison.
# Trays that started larger grew more slowly, and low-risk trays started larger
# (more year-1 survivors), so initial size is included as a covariate.
# Because log_lambda = log N2 - log N1, this is equivalent to comparing year-2 size adjusted for
# year-1 size (ANCOVA).
# The log(N1) coefficient is not a measure of the strength of density dependence:
# part of its negative slope is built in because N1 is used to calculate log_lambda.
mod_risk_density <- lm(log_lambda ~ risk + trmt + log(N1), data = risk_dat)
summary(mod_risk_density)
anova(mod_risk_density, lm(log_lambda ~ risk * trmt + log(N1), data = risk_dat))   # risk x treatment

# same model with year-2 population size as the response (identical t and P for risk)
summary(lm(log(N2) ~ risk + trmt + log(N1), data = risk_dat))

# sensitivity: edge populations excluded from the low-risk group
mod_risk_density_noedge <- lm(log_lambda ~ risk + trmt + log(N1), data = filter(risk_dat, hyp != "edge"))
summary(mod_risk_density_noedge)

density_results <- rbind(
  data.frame(model = "risk + trmt (unadjusted)", edge = "low-risk",
             t(summary(mod_risk)$coefficients["risklow-risk", ])),
  data.frame(model = "risk + trmt + log(N1)", edge = "low-risk",
             t(summary(mod_risk_density)$coefficients["risklow-risk", ])),
  data.frame(model = "risk + trmt + log(N1)", edge = "excluded",
             t(summary(mod_risk_density_noedge)$coefficients["risklow-risk", ]))
)
names(density_results) <- c("model", "edge", "estimate", "se", "t", "P")
density_results$df <- c(df.residual(mod_risk), df.residual(mod_risk_density), df.residual(mod_risk_density_noedge))
density_results
save_table(density_results, "fig4C_risk_density_adjusted")

# 2. How did year-1 water treatment affect growth from year 1 to year 2?
mod_trmt_factor <- lm(log_lambda ~ trmt, data = risk_dat)
anova(mod_trmt_factor)                      # treatment as a factor (8 levels)
# year-1 precipitation received (natural + sprinkler; -50% CA = half of natural), per 100 mm
precip_y1 <- precip_year |> filter(year == 1) |> group_by(trmt) |> summarise(precip_y1_mm = sum(mm), .groups = "drop") |>
  mutate(trmt = as.character(trmt))
risk_dat <- risk_dat |> left_join(precip_y1, by = c("trmt_chr" = "trmt"))
mod_precip <- lm(log_lambda ~ I(precip_y1_mm / 100), data = risk_dat)
summary(mod_precip)
tapply(risk_dat$log_lambda, risk_dat$trmt, mean)   # mean growth per treatment

# 3. Is growth rate more variable among high-risk trays?
# (a) driest treatments only, (b) all treatments using residuals from treatment x risk means
dry <- filter(risk_dat, trmt %in% c("-50% CA", "Natural CA"))
tapply(dry$log_lambda, dry$risk, var)
var_dry  <- var.test(log_lambda ~ risk, data = dry)           # F test; ratio = high-risk / low-risk variance
flig_dry <- fligner.test(log_lambda ~ risk, data = dry)        # robust test of equal variances
risk_dat <- risk_dat |> group_by(trmt, risk) |> mutate(resid_cell = log_lambda - mean(log_lambda)) |> ungroup()
var_all  <- var.test(resid_cell ~ risk, data = risk_dat)
flig_all <- fligner.test(resid_cell ~ risk, data = risk_dat)
var_dry; flig_dry; var_all; flig_all

# 4. Summary statistics
welch <- t.test(log_lambda ~ risk, data = risk_dat)            # unadjusted Welch t-test (low vs high risk)
a_trmt   <- anova(mod_trmt_factor)
s_precip <- summary(mod_precip)$coefficients[2, ]
s_risk   <- summary(mod_risk)$coefficients["risklow-risk", ]
s_riskN  <- summary(mod_risk_density)$coefficients["risklow-risk", ]
a_int    <- anova(mod_risk, mod_risk_int)
fig4_stats <- data.frame(
  statistic = c("n trays", "trays declining (N2 < N1)", "trays with < 15 plants in year 2", "median fold change N2/N1",
                "treatment effect F", "treatment effect df_resid", "treatment effect P", "treatment R2",
                "precip slope per 100 mm", "precip slope SE", "precip P", "precip R2",
                "risk (low - high) estimate | trmt", "risk SE", "risk t", "risk P", "risk df",
                "risk estimate | trmt + logN1", "risk SE | logN1", "risk P | logN1",
                "risk x trmt F", "risk x trmt P",
                "Welch t", "Welch df", "Welch P", "mean log_lambda low-risk", "mean log_lambda high-risk",
                "dry var ratio (high/low)", "dry var F-test P", "dry Fligner P",
                "all-trmt resid var ratio (high/low)", "all-trmt var F-test P", "all-trmt Fligner P"),
  value = c(nrow(risk_dat), sum(risk_dat$N2 < risk_dat$N1), sum(risk_dat$N2 < 15), median(risk_dat$N2 / risk_dat$N1),
            a_trmt$`F value`[1], a_trmt$Df[2], a_trmt$`Pr(>F)`[1], summary(mod_trmt_factor)$r.squared,
            s_precip[1], s_precip[2], s_precip[4], summary(mod_precip)$r.squared,
            s_risk[1], s_risk[2], s_risk[3], s_risk[4], df.residual(mod_risk),
            s_riskN[1], s_riskN[2], s_riskN[4],
            a_int$F[2], a_int$`Pr(>F)`[2],
            unname(welch$statistic), unname(welch$parameter), welch$p.value,
            mean(risk_dat$log_lambda[risk_dat$risk == "low-risk"]), mean(risk_dat$log_lambda[risk_dat$risk == "high-risk"]),
            unname(var_dry$estimate), var_dry$p.value, flig_dry$p.value,
            unname(var_all$estimate), var_all$p.value, flig_all$p.value))
## var.test(y ~ risk) gives var(first level)/var(second level) = high-risk / low-risk
stopifnot(levels(risk_dat$risk)[1] == "high-risk")
fig4_stats
save_table(fig4_stats, "fig4_statistics_years1_2")


#### Figure 4D: population growth rate by genetic-makeup population (5 groups) ####
## Same tray-level log(lambda) as Fig. 4C, split into the five synthetic populations.
## Colours: purple/green palette used for these populations elsewhere in the paper; edge in orange.
## Triangles = predicted low-risk (high PGS, low load), circles = high-risk, diamond = edge.
hyp_levels <- c("high polygenic score", "low polygenic score",
                "low mutation load", "high mutation load", "edge")
hyp_cols   <- c("high polygenic score" = "#016937", "low polygenic score" = "#B1D78F",
                "low mutation load" = "#D9D9E9", "high mutation load" = "#684D9F",
                "edge" = "#E08214")
hyp_line_cols <- replace(hyp_cols, "low mutation load", "#9E9AC8")   # darker so the line is visible
hyp_shapes <- c("high polygenic score" = 17, "low polygenic score" = 16,   # solid, no outlines
                "low mutation load" = 17, "high mutation load" = 16, "edge" = 18)

growth_hyp <- growth |>
  mutate(hyp = factor(hyp, levels = hyp_levels),
         trmt_plot = factor(trmt, levels = rev(trmt_followed)))   # well-watered on the left
hyp_means <- growth_hyp |>
  group_by(trmt_plot, hyp) |>
  summarise(mean = mean(log_lambda), .groups = "drop")

dodge5 <- position_dodge(width = 0.7)
fig4D <- ggplot(growth_hyp, aes(x = trmt_plot, y = log_lambda, group = hyp,
                                colour = hyp, shape = hyp)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey70", linewidth = 0.3) +
  geom_line(data = hyp_means, aes(y = mean), position = dodge5, linewidth = 0.4) +
  geom_point(position = position_jitterdodge(jitter.width = 0.05, dodge.width = 0.7),
             size = 1.2, alpha = 0.85) +
  geom_point(data = hyp_means, aes(y = mean), position = dodge5, size = 3) +
  scale_colour_manual(values = hyp_line_cols, name = NULL) +   # darker low-load purple so unoutlined points show
  scale_shape_manual(values = hyp_shapes, name = NULL) +
  # analysed as log(lambda); axis labelled in lambda (= N2/N1) on a log scale, like Fig. 4B
  scale_y_continuous(breaks = log(c(0.5, 1, 2, 5, 10, 20, 50)), labels = c("0.5", "1", "2", "5", "10", "20", "50")) +
  labs(x = NULL, y = expression("Population growth rate, " * lambda * " = " * N[2] / N[1] * " (log scale)")) +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 40, hjust = 1),
        legend.position = c(0.85, 0.82), panel.grid.minor = element_blank())
fig4D
save_plot(paste0(mypath, "figs/fig4D_growth_rate_by_population.pdf"), fig4D, base_height = 4, base_width = 9)

#### Statistics for Fig. 4D (trays are the replicates) ####
mod_hyp       <- lm(log_lambda ~ hyp + trmt, data = growth_hyp)
mod_trmt_only <- lm(log_lambda ~ trmt, data = growth_hyp)
anova(mod_trmt_only, mod_hyp)          # overall: do the five populations differ, accounting for treatment?
mod_hyp_int <- lm(log_lambda ~ hyp * trmt, data = growth_hyp)
anova(mod_hyp, mod_hyp_int)            # do population differences depend on treatment?

# planned comparisons from the additive model (weights on population means)
contrast_test <- function(mod, w) {
  b <- coef(mod); V <- vcov(mod)
  L <- setNames(rep(0, length(b)), names(b))
  for (lev in names(w)) {
    nm <- paste0("hyp", lev)
    if (nm %in% names(b)) L[nm] <- L[nm] + w[[lev]]   # reference level has no coefficient (effect = 0)
  }
  est <- sum(L * b); se <- sqrt(drop(t(L) %*% V %*% L)); tval <- est / se; df <- df.residual(mod)
  data.frame(estimate = est, se = se, t = tval, df = df, P = 2 * pt(-abs(tval), df))
}
fig4D_contrasts <- rbind(
  cbind(comparison = "high PGS - low PGS",
        contrast_test(mod_hyp, c("high polygenic score" = 1, "low polygenic score" = -1))),
  cbind(comparison = "low load - high load",
        contrast_test(mod_hyp, c("low mutation load" = 1, "high mutation load" = -1))),
  cbind(comparison = "edge - mean of other four",
        contrast_test(mod_hyp, c("edge" = 1, "high polygenic score" = -0.25, "low polygenic score" = -0.25,
                                 "low mutation load" = -0.25, "high mutation load" = -0.25)))
)
fig4D_contrasts
save_table(fig4D_contrasts, "fig4D_population_contrasts")
