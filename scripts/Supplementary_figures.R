# This script provides the code for the supplementary figures and supplementary tables.
# Section headings give the figure / table number in the supplement.
mypath <- ("~/Documents/ClimateEvo_CommonGarden/")
source(paste0(mypath, "scripts/table_utils.R"))   # save_table(): writes tables with sensible significant figures
# lab Drive folder (read only; soil-moisture loggers and WorldClim rasters)
drivepath <- ("~/Library/CloudStorage/GoogleDrive-lauracleventhal@gmail.com/Shared drives/MOI-LAB-backup/field_experiment_ranges/climate.change.evo.exp/")

# Packages
library(dplyr)
library(tidyr)
library(ggplot2)
library(cowplot)
library(RColorBrewer)
library(lme4)

## Notes
##  - All analyses use Dataset_2 (14,231 plants, 245 accessions).
##  - Mutation load = coding-only pN/pS (see the notes at the top of Figure2.R).
##  - Population comparisons use the tray as the unit (tray-level quasibinomial / quasipoisson models);
##    per-treatment Wilcoxon tests on tray means are descriptive.
##  - Per-treatment regressions are quasibinomial (survival) / quasipoisson (siliques).
##  - The figure comparing all load measures (Fig. S11) is made at the end of Figure2.R.
##  - Run Figure2.R and Figure3.R first: Figs. S7, S11 and several tables read their output tables.
##  - The genomic-vs-climate benchmark (Fig. S8, Table S8) needs the terra package and the WorldClim rasters
##    on the lab Drive.

#### useful ####
trmt_order <- c("-50% CA", "Natural CA",
                "Monthly min", "Monthly med", "Monthly max",
                "Biweekly min", "Biweekly med", "Biweekly max",
                "Weekly min", "Weekly med", "Weekly max",
                "Daily min", "Daily med", "Daily max")
trmt_cols <- setNames(colorRampPalette(c("#9ecae1", "#08306b"))(length(trmt_order)), trmt_order)
hyp_cols <- c("high polygenic score" = "#016937", "low polygenic score" = "#B1D78F",
              "low mutation load" = "#9E9AC8", "high mutation load" = "#684D9F", "edge" = "#E08214")
pairs <- list("adaptation score" = c("high polygenic score", "low polygenic score"),
              "mutation load"    = c("low mutation load", "high mutation load"))
normalize. <- function(x) (x - min(x, na.rm = TRUE)) / (max(x, na.rm = TRUE) - min(x, na.rm = TRUE))
normalizeeachside <- function(x) {
  xtmp <- x
  xtmp[x >= median(x)] <- normalize.(x[x >= median(x)])
  xtmp[x < median(x)]  <- -normalize.(abs(x[x < median(x)]))
  xtmp
}
fmt_p <- function(p) ifelse(p < 0.001, formatC(p, format = "e", digits = 1), formatC(signif(p, 2), format = "fg"))

#### load data ####
d2 <- read.csv(paste0(mypath, "data/Dataset_2_experimental_and_fitness_information.csv")) |>
  mutate(id = as.character(id), tray = as.character(tray),
         sil0 = ifelse(is.na(sil), 0, sil),                 # sil is NA exactly when the plant died
         trmt = factor(trmt, levels = trmt_order))
coding_load <- read.csv(paste0(mypath, "data-external/mutation_load_measures/relative_dn_ds_no_introns.csv")) |>
  transmute(id = as.character(Ecotype), mutation_load = dn_ds)
lyr_load <- read.csv(paste0(mypath, "data-external/mutation_load_measures/lyrata_relative_dn_ds.csv")) |>
  transmute(id = as.character(Ecotype), mutation_load_lyrata = relative_dnds_lyrata)
pcs <- read.csv(paste0(mypath, "data-intermediate/245g_pca_results.csv")) |>
  transmute(id = as.character(IID), PC1, PC2, PC3)
d1 <- read.csv(paste0(mypath, "data/Dataset_1_accession_information.csv")) |>
  mutate(id = as.character(id)) |>
  rename(polygenicscore_continuous = local_adaptation_score, mutation_load_allvariants = mutation_load_pn_ps) |>
  left_join(coding_load, by = "id") |> left_join(lyr_load, by = "id") |> left_join(pcs, by = "id") |>
  mutate(pgsnormalized = normalizeeachside(polygenicscore_continuous))
stopifnot(nrow(d1) == 245, !anyNA(d1$mutation_load))

# accession x treatment summaries (accession = unit for regressions on genomic scores)
acc <- d2 |>
  group_by(id, trmt) |>
  summarise(n = n(), alive = sum(surv), prop_surv = mean(surv),
            sil_total = sum(sil0), mean_sil = mean(sil0), .groups = "drop") |>
  left_join(d1, by = "id")
# tray summaries (tray = unit for population comparisons)
trays <- d2 |>
  group_by(trmt, hyp, tray) |>
  summarise(n = n(), alive = sum(surv), tray_surv = mean(surv),
            sil_total = sum(sil0), tray_sil = mean(sil0), .groups = "drop")


#####*********************************************************************######
#### Figure S1: weather during the three field seasons ####
## 2021-22 file is imperial (inches, F); 2022-23 and 2023-24 are metric. Season = 15 Nov - 10 Jun.
w1 <- read.csv(paste0(mypath, "data-raw/stanford_weather_station_data_nov2021_through_May2022.csv"),
               fileEncoding = "UTF-8-BOM") |>
  transmute(date = as.Date(date, "%m/%d/%y"), rain_mm = daily_rain_inches * 25.4,
            temp_c = (temp_F - 32) * 5 / 9, humidity = relative_humidity_percentage)
read_metric <- function(f) read.csv(paste0(mypath, "data-raw/", f), fileEncoding = "UTF-8-BOM") |>
  transmute(date = as.Date(date, "%m/%d/%y"), rain_mm = daily_rain_cm * 10,
            temp_c = daily_temp_c, humidity = relative_humidity)
weather <- bind_rows(w1, read_metric("stanford_weather_data_2022_2023_metric.csv"),
                     read_metric("stanford_weather_data-2023_2024_metric.csv")) |>
  mutate(season = case_when(date >= as.Date("2021-11-15") & date <= as.Date("2022-06-10") ~ "2021-2022",
                            date >= as.Date("2022-11-15") & date <= as.Date("2023-06-10") ~ "2022-2023",
                            date >= as.Date("2023-11-15") & date <= as.Date("2024-06-10") ~ "2023-2024")) |>
  filter(!is.na(season)) |>
  distinct(date, .keep_all = TRUE) |>
  group_by(season) |>
  mutate(day = as.numeric(date - min(date))) |>
  ungroup()
weather |> group_by(season) |>
  summarise(total_rain_mm = sum(rain_mm, na.rm = TRUE), mean_temp_c = mean(temp_c, na.rm = TRUE),
            mean_humidity = mean(humidity, na.rm = TRUE))   # season totals
weather_long <- weather |>
  pivot_longer(c(temp_c, rain_mm, humidity), names_to = "variable", values_to = "value") |>
  mutate(variable = recode(variable, temp_c = "Mean daily temperature (°C)",
                           rain_mm = "Daily precipitation (mm)", humidity = "Mean daily relative humidity (%)"))
figS1 <- ggplot(weather_long, aes(x = day, y = value)) +
  geom_col(data = filter(weather_long, grepl("precipitation", variable)), fill = "#2171B5", width = 1) +
  geom_line(data = filter(weather_long, !grepl("precipitation", variable)), colour = "grey30", linewidth = 0.3) +
  facet_grid(variable ~ season, scales = "free_y", switch = "y") +
  labs(x = "Days since 15 November", y = NULL) +
  theme_cowplot(font_size = 8) +
  theme(strip.background = element_blank(), strip.placement = "outside")
figS1
save_plot(paste0(mypath, "figs/figS1_weather_three_seasons.pdf"), figS1, base_width = 7.5, base_height = 5)

## Figures S2-S3 are the site map and photos (no code).


#####*********************************************************************######
#### Figure S5 and Table S14: treatment water vs rainfall and growing season across the native range ####
## A-B: rainfall at the 245 sites of origin vs the water each treatment received in year 1.
##    Home: TerraClimate monthly precipitation, mean 1958-2017 (data-external/2029gterraprec.tsv; rows are in
##    the same order as data-external/2029gcvprec.tsv, which supplies the accession ids).
##    Treatments: daily water record of Fig. 1E (2 Dec 2021 - 30 Apr 2022), summed per month. The 14 treatments
##    collapse to 5 amounts, because frequencies with the same amount received the same monthly totals
##    (biweekly max got 1,311 mm and the other max treatments 1,431 mm; plotted as their mean).
##    A: water per month over the whole year; treatments are drawn only over the months of the experiment.
##    B: December-April totals (the months of the experiment, so home and treatment are compared like for like),
##       with each site's annual total.
## C: rainfall VARIABILITY within the season: CV (%) of the five monthly totals Dec-Apr. Home: TerraClimate,
##    averaged over the 59 seasons 1958/59-2016/17, for all 1001 Genomes accessions with data, the 515 of
##    Exposito-Alonso et al. 2019 and our 245. Treatments: CV of their monthly totals in 2021-22. At the monthly
##    scale CV mostly reflects how much water was added relative to the very wet December 2021, not watering
##    frequency (treatments with the same amount have the same monthly CV).
## D-F: predicted growing season at each site of origin, with the climate-diagram rule of Lasky et al. 2012
##    (Mol Ecol, https://doi.org/10.1111/j.1365-294X.2012.05709.x; after Walter & Lieth 1960): a month is a
##    growing month if mean temperature >= 4 C and precipitation (mm) >= 2 x mean temperature (C); sites with no
##    month >= 4 C use > 0 C instead. Climate: WorldClim 2.1 monthly mean temperature and precipitation
##    (2.5 arc-min, 1970-2000). The rule is a heuristic: it calls most central and northern European winters
##    too cold, although winter annuals overwinter there as rosettes.
## Table S14a: % of sites with less rain than each treatment total. Table S14b: % of accessions with lower
##    within-season CV than each treatment. Table S14c: % of accessions for which each month is a growing month.

## ---- treatments: monthly water, year 1 ----
trmt_daily <- read.csv(paste0(mypath, "data-intermediate/stanford_weathter_data_plus_treatment_additions_and_reduction_2021_2022.csv")) |>
  mutate(month = format(as.Date(date), "%Y-%m"))
trmt_stats <- trmt_daily |>   # also used by Fig. S17 and Table S2b
  group_by(treatment, month) |> summarise(mm = sum(total_daily_precip, na.rm = TRUE), .groups = "drop") |>
  group_by(treatment) |> summarise(total_mm = sum(mm), monthly_cv = 100 * sd(mm) / mean(mm), .groups = "drop")
trmt_stats
s5_levels <- c("50% reduction", "Natural California", "+200 mm (min)", "+600 mm (med)", "+1,200 mm (max)")
s5_level_of <- function(t) case_when(t == "-50% CA" ~ "50% reduction", t == "Natural CA" ~ "Natural California",
                                     grepl("min", t) ~ "+200 mm (min)", grepl("med", t) ~ "+600 mm (med)",
                                     TRUE ~ "+1,200 mm (max)")
s5_cols <- setNames(colorRampPalette(c("#9ecae1", "#08306b"))(length(s5_levels)), s5_levels)   # same gradient as trmt_cols
s5_trmt_month <- trmt_daily |>
  mutate(m = as.integer(substr(month, 6, 7))) |>
  group_by(treatment, m) |> summarise(mm = sum(total_daily_precip, na.rm = TRUE), .groups = "drop") |>
  mutate(level = factor(s5_level_of(treatment), levels = s5_levels)) |>
  group_by(level, m) |> summarise(mm = mean(mm), .groups = "drop")
s5_trmt_total <- s5_trmt_month |> group_by(level) |> summarise(total = sum(mm), .groups = "drop")
s5_trmt_total

## ---- home rainfall at the 245 sites of origin (TerraClimate) ----
terra_ppt <- read.table(paste0(mypath, "data-external/2029gterraprec.tsv"), header = TRUE)
cv_ids <- as.character(as.integer(vapply(strsplit(readLines(paste0(mypath, "data-external/2029gcvprec.tsv"))[-1], " "), `[`, "", 1)))
stopifnot(nrow(terra_ppt) == length(cv_ids))
s5_keep <- which(cv_ids %in% d1$id & !duplicated(cv_ids))
length(s5_keep)   # accessions with TerraClimate data
s5_mo <- c(9:12, 1:8); s5_molab <- month.abb[s5_mo]   # Sep ... Aug, experiment months in the middle
s5_decapr <- c("Dec", "Jan", "Feb", "Mar", "Apr")
s5_home <- sapply(s5_mo, function(m) rowMeans(as.matrix(terra_ppt[s5_keep, paste0("ppt", 1958:2017, "_", m)]), na.rm = TRUE))
colnames(s5_home) <- s5_molab
s5_seasons <- sapply(1958:2016, function(Y)   # Dec-Apr total of each season, for the driest and wettest season
  rowSums(as.matrix(terra_ppt[s5_keep, c(paste0("ppt", Y, "_12"), paste0("ppt", Y + 1, "_", 1:4))])))
s5_home_tot <- data.frame(id = cv_ids[s5_keep], decapr = rowSums(s5_home[, s5_decapr]), annual = rowSums(s5_home),
                          driest = apply(s5_seasons, 1, min, na.rm = TRUE), wettest = apply(s5_seasons, 1, max, na.rm = TRUE))
summary(s5_home_tot$decapr); summary(s5_home_tot$annual)
median(s5_home_tot$decapr / s5_home_tot$annual)   # share of annual rain falling Dec-Apr

## ---- home rainfall VARIABILITY within the season (all accessions with TerraClimate data) ----
overlay_sets <- c("Our 245 accessions", "515 (Exposito-Alonso et al. 2019)")
ids_515 <- as.character(read.csv(paste0(mypath, "data-external/515_ecotype_list.tsv"))[[1]])
set_of <- function(ids) data.frame(id = ids) |>
  mutate(`All accessions (1001 Genomes)` = TRUE,
         `515 (Exposito-Alonso et al. 2019)` = id %in% ids_515,
         `Our 245 accessions` = id %in% d1$id) |>
  pivot_longer(-id, names_to = "set", values_to = "in_set") |> filter(in_set) |> dplyr::select(-in_set)
season_cv <- sapply(1958:2016, function(Y) {
  M <- as.matrix(terra_ppt[, c(paste0("ppt", Y, "_12"), paste0("ppt", Y + 1, "_", 1:4))])
  100 * apply(M, 1, sd) / rowMeans(M)
})
home_cv <- data.frame(id = cv_ids, value = rowMeans(season_cv, na.rm = TRUE)) |>
  filter(!is.na(value), !duplicated(id))
variability <- home_cv |> inner_join(set_of(home_cv$id), by = "id")
line_lab <- function(df, v) df |> mutate(key = round(.data[[v]])) |> group_by(key) |>   # one labelled line per value
  summarise(x = mean(.data[[v]]), label = paste(treatment, collapse = "\n"), .groups = "drop")
lines_B <- line_lab(trmt_stats, "monthly_cv")
pct_below <- function(dat, vals) dat |> group_by(set) |>
  group_modify(function(s, k) data.frame(treatment = trmt_stats$treatment, value = vals,
                                         pct_accessions_below = sapply(vals, function(v) 100 * mean(s$value < v)))) |> ungroup()

## ---- predicted growing season (WorldClim 2.1 monthly climate at each site of origin) ----
## The rasters (about 500 MB) are needed only once: the values at the 245 sites and the garden are saved to
## data-external/worldclim21_monthly_tavg_prec_at_accessions.csv, which later runs read instead.
wc_month_file <- paste0(mypath, "data-external/worldclim21_monthly_tavg_prec_at_accessions.csv")
if (!file.exists(wc_month_file)) {
  wc_dir <- paste0(mypath, "data-external/worldclim_monthly/")
  read_wc <- function(v) {
    f <- list.files(wc_dir, pattern = paste0("wc2.1_2.5m_", v, "_[0-9]+\\.tif$"), full.names = TRUE)
    if (length(f) != 12) stop("Download wc2.1_2.5m_tavg.zip and wc2.1_2.5m_prec.zip (2.5 minutes) from ",
                              "https://www.worldclim.org/data/worldclim21.html and unzip both into ", wc_dir)
    terra::rast(f[order(as.integer(sub(".*_([0-9]+)\\.tif$", "\\1", f)))])
  }
  extract_near <- function(r, xy) {   # coastal points on NA cells take the nearest cell with data within 0.25 degrees
    m <- as.matrix(terra::extract(r, xy))
    for (i in which(!complete.cases(m))) {
      cr <- as.data.frame(terra::crop(r, terra::ext(xy[i, 1] - .25, xy[i, 1] + .25, xy[i, 2] - .25, xy[i, 2] + .25)),
                          xy = TRUE, na.rm = TRUE)
      if (nrow(cr)) { j <- which.min((cr$x - xy[i, 1])^2 + (cr$y - xy[i, 2])^2); m[i, ] <- as.numeric(cr[j, -(1:2)]) }
    }
    m
  }
  wc_pts <- read.csv(paste0(mypath, "data/Dataset_1_accession_information.csv")) |>
    transmute(id = as.character(id), latitude, longitude) |>
    bind_rows(data.frame(id = "garden", latitude = 37.4286, longitude = -122.1791))   # Stanford common garden
  wc_xy <- as.matrix(wc_pts[, c("longitude", "latitude")])
  wc_t <- extract_near(read_wc("tavg"), wc_xy); wc_p <- extract_near(read_wc("prec"), wc_xy)
  colnames(wc_t) <- paste0("tavg", 1:12); colnames(wc_p) <- paste0("prec", 1:12)
  write.csv(cbind(wc_pts, wc_t, wc_p), wc_month_file, row.names = FALSE)
}
wc_month <- read.csv(wc_month_file) |> mutate(id = as.character(id))
s5_acc <- wc_month$id != "garden"
s5_T <- as.matrix(wc_month[, paste0("tavg", 1:12)]); s5_P <- as.matrix(wc_month[, paste0("prec", 1:12)])
s5_warm <- s5_T >= 4
s5_nowarm <- rowSums(s5_warm) == 0
s5_warm[s5_nowarm, ] <- s5_T[s5_nowarm, , drop = FALSE] > 0
s5_grow <- s5_warm & (s5_P >= 2 * s5_T)
s5_cold <- !s5_warm
s5_dry  <- s5_warm & !s5_grow
month.abb[s5_grow[!s5_acc, ]]   # predicted growing months at the garden
s5_gs <- data.frame(id = wc_month$id[s5_acc], latitude = wc_month$latitude[s5_acc],
                    n_grow = rowSums(s5_grow[s5_acc, ]),
                    gs_rain = rowSums((s5_P * s5_grow)[s5_acc, ]),
                    novmay = rowSums(s5_P[s5_acc, c(11, 12, 1:5)]))
summary(s5_gs$n_grow); summary(s5_gs$gs_rain)
cor(s5_gs$gs_rain, s5_gs$novmay, method = "spearman")

## ---- Table S14 ----
tableS14a <- s5_trmt_total |> rowwise() |>
  mutate(pct_sites_DecApr_mean_below = 100 * mean(s5_home_tot$decapr < total),
         pct_sites_driest_DecApr_below = 100 * mean(s5_home_tot$driest < total),
         pct_sites_wettest_DecApr_above = 100 * mean(s5_home_tot$wettest > total),
         pct_sites_annual_below = 100 * mean(s5_home_tot$annual < total),
         pct_sites_growing_season_below = 100 * mean(s5_gs$gs_rain < total)) |>
  ungroup() |> rename(treatment_amount = level, total_water_DecApr_mm = total)
tableS14a
save_table(tableS14a, "tableS14a_treatment_water_vs_home_rainfall")
tableS14b <- pct_below(variability, trmt_stats$monthly_cv) |> rename(treatment_cv = value)
tableS14b
save_table(tableS14b, "tableS14b_treatment_cv_vs_home_cv")
tableS14c <- data.frame(month = factor(month.abb, levels = month.abb),
                        pct_growing = 100 * colMeans(s5_grow[s5_acc, ]),
                        pct_too_cold = 100 * colMeans(s5_cold[s5_acc, ]),
                        pct_too_dry = 100 * colMeans(s5_dry[s5_acc, ]),
                        garden_growing = s5_grow[!s5_acc, ])
tableS14c
save_table(tableS14c, "tableS14c_growing_season_by_month")

## ---- figure ----
s5_th <- theme_cowplot(font_size = 8) + theme(plot.subtitle = element_text(size = 6.5))
# A: water per month
s5_home_long <- data.frame(id = cv_ids[s5_keep], s5_home) |>
  pivot_longer(-id, names_to = "mon", values_to = "mm") |> mutate(pos = match(mon, s5_molab))
s5_home_med <- s5_home_long |> group_by(pos) |> summarise(mm = median(mm), .groups = "drop")
s5_trmt_pos <- s5_trmt_month |> mutate(pos = match(month.abb[m], s5_molab))
figS5_A <- ggplot() +
  annotate("rect", xmin = 3.6, xmax = 8.4, ymin = 0, ymax = Inf, fill = "#FFF7BC", alpha = 0.6) +
  geom_line(data = s5_home_long, aes(pos, mm, group = id), colour = "grey25", alpha = 0.13, linewidth = 0.25) +
  geom_line(data = s5_home_med, aes(pos, mm), colour = "black", linewidth = 0.9) +
  geom_line(data = s5_trmt_pos, aes(pos, mm, colour = level), linewidth = 0.9) +
  geom_point(data = s5_trmt_pos, aes(pos, mm, colour = level), size = 1.2) +
  scale_colour_manual(values = s5_cols, name = "Treatment, 2021-22") +
  scale_x_continuous(breaks = 1:12, labels = s5_molab) +
  scale_y_continuous(trans = "sqrt", breaks = c(0, 10, 50, 100, 200, 300, 400)) +
  labs(x = NULL, y = "Water per month (mm)",
       subtitle = "Grey: each site of origin (TerraClimate, mean 1958-2017); black: median.\nYellow: months of the experiment (2 Dec 2021 - 30 Apr 2022)") +
  s5_th
# B: Dec-Apr totals, ranked
s5_rank <- s5_home_tot |> arrange(decapr) |> mutate(rank = row_number())
figS5_B <- ggplot(s5_rank, aes(y = rank)) +
  geom_segment(aes(x = decapr, xend = annual, yend = rank), colour = "grey80", linewidth = 0.25) +
  geom_point(aes(x = decapr), size = 0.4) +
  geom_point(aes(x = annual), size = 0.4, colour = "grey45", shape = 1) +
  geom_vline(data = s5_trmt_total, aes(xintercept = total, colour = level), linewidth = 0.7) +
  scale_colour_manual(values = s5_cols, guide = "none") +
  scale_x_log10(breaks = c(25, 50, 100, 200, 400, 800, 1600)) +
  labs(x = "Water (mm)", y = "Accessions, ranked by home Dec-Apr rainfall",
       subtitle = "Black: home December-April rainfall; open grey: home annual\nrainfall. Lines: total water per treatment, December-April") +
  s5_th
# C: within-season variability
s5_cv_lines <- trmt_stats |> mutate(level = factor(s5_level_of(treatment), levels = s5_levels)) |>
  group_by(level) |> summarise(x = mean(monthly_cv), .groups = "drop")   # same amount = same monthly CV
s5_cv_lines
s5_fill <- c("All accessions (1001 Genomes)" = "grey80", "515 (Exposito-Alonso et al. 2019)" = "#9ECAE1",
             "Our 245 accessions" = "grey20")
figS5_C <- ggplot(filter(variability, set %in% c("All accessions (1001 Genomes)", overlay_sets)),
                  aes(value, fill = factor(set, levels = names(s5_fill)))) +
  geom_histogram(bins = 40, position = "identity", alpha = 0.75, colour = NA) +
  geom_vline(data = s5_cv_lines, aes(xintercept = x, colour = level), linewidth = 0.7, inherit.aes = FALSE) +
  scale_colour_manual(values = s5_cols, guide = "none") +
  scale_fill_manual(values = s5_fill, name = NULL) +
  scale_x_log10(breaks = c(20, 30, 50, 100, 150)) +
  labs(x = "Rainfall variability: CV of monthly totals, Dec-Apr (%)", y = "Number of accessions",
       subtitle = "Histograms: home sites (TerraClimate 1958-2017).\nLines: each treatment amount, 2021-22") +
  guides(fill = guide_legend(ncol = 1)) +
  s5_th + theme(legend.position = "bottom", legend.text = element_text(size = 6), legend.key.size = unit(7, "pt"))
# D: growing months per accession, by latitude
s5_ord <- order(s5_gs$latitude)
s5_tiles <- data.frame(row = rep(match(seq_len(nrow(s5_gs)), s5_ord), 12), m = rep(1:12, each = nrow(s5_gs)),
                       state = c(ifelse(s5_grow[s5_acc, ], "Growing", ifelse(s5_cold[s5_acc, ], "Too cold", "Too dry"))),
                       mm = c(s5_P[s5_acc, ])) |>
  mutate(pos = match(m, s5_mo))
s5_latbreaks <- sapply(c(30, 40, 50, 60), function(L) which.min(abs(s5_gs$latitude[s5_ord] - L)))
figS5_D <- ggplot(s5_tiles, aes(pos, row)) +
  geom_tile(data = filter(s5_tiles, state == "Too cold"), fill = "grey82") +
  geom_tile(data = filter(s5_tiles, state == "Too dry"), fill = "#F3DFB3") +
  geom_tile(data = filter(s5_tiles, state == "Growing"), aes(fill = mm)) +
  scale_fill_gradientn(colours = c("#deebf7", "#9ecae1", "#4292c6", "#08306b"), trans = "sqrt",
                       name = "Rain in a\ngrowing\nmonth (mm)", breaks = c(10, 50, 100, 200)) +
  annotate("rect", xmin = 3.5, xmax = 8.5, ymin = 0.5, ymax = nrow(s5_gs) + 0.5, fill = NA, colour = "black", linewidth = 0.5) +
  annotate("rect", xmin = 2.5, xmax = 9.5, ymin = 0.5, ymax = nrow(s5_gs) + 0.5, fill = NA, colour = "black",
           linewidth = 0.4, linetype = "22") +
  scale_x_continuous(breaks = 1:12, labels = substr(s5_molab, 1, 1), expand = c(0, 0)) +
  scale_y_continuous(breaks = s5_latbreaks, labels = paste0(c(30, 40, 50, 60), "°N"), expand = c(0, 0)) +
  labs(x = NULL, y = "Accession, by latitude of origin",
       subtitle = "Blue: growing month; grey: too cold (< 4 °C); tan: too dry\n(mm < 2 x °C). Solid box: experiment; dashed: Nov-May") +
  s5_th + theme(legend.title = element_text(size = 6.5), legend.text = element_text(size = 6.5),
                legend.key.width = unit(7, "pt"))
# E: % of accessions growing per month, with the garden's predicted growing months
s5_state_long <- tableS14c |> mutate(pos = match(as.integer(month), s5_mo)) |>
  pivot_longer(c(pct_growing, pct_too_cold, pct_too_dry), names_to = "state", values_to = "pct") |>
  mutate(state = factor(recode(state, pct_growing = "Growing", pct_too_cold = "Too cold", pct_too_dry = "Too dry"),
                        levels = c("Too cold", "Too dry", "Growing")))
figS5_E <- ggplot(s5_state_long, aes(pos, pct, fill = state)) +
  geom_col(width = 0.9) +
  scale_fill_manual(values = c("Too cold" = "grey82", "Too dry" = "#F3DFB3", "Growing" = "#4292c6"), name = NULL) +
  annotate("point", x = match(which(s5_grow[!s5_acc, ]), s5_mo), y = 104, shape = 25, size = 1.4, fill = "black") +
  scale_x_continuous(breaks = 1:12, labels = substr(s5_molab, 1, 1)) +
  scale_y_continuous(breaks = seq(0, 100, 25), limits = c(0, 106), expand = c(0, 0)) +
  labs(x = NULL, y = "Accessions (%)", subtitle = "Triangles: growing months predicted at\nthe common garden (Stanford, CA)") +
  s5_th + theme(legend.position = "bottom", legend.text = element_text(size = 6.5), legend.key.size = unit(7, "pt"))
# F: rain in each accession's own growing season vs the treatments
s5_gs_rank <- s5_gs |> arrange(gs_rain) |> mutate(rank = row_number())
figS5_F <- ggplot(s5_gs_rank, aes(y = rank)) +
  geom_point(aes(x = novmay), shape = 1, colour = "grey55", size = 0.5) +
  geom_point(aes(x = gs_rain), size = 0.5) +
  geom_vline(data = s5_trmt_total, aes(xintercept = total, colour = level), linewidth = 0.7) +
  scale_colour_manual(values = s5_cols, guide = "none") +
  scale_x_log10(breaks = c(50, 100, 200, 400, 800, 1600)) +
  labs(x = "Rain (mm)", y = "Accessions, ranked",
       subtitle = "Black: rain in the predicted growing season (WorldClim\n1970-2000); grey circles: Nov-May. Lines: treatment totals") +
  s5_th
figS5_top <- plot_grid(figS5_A + theme(legend.position = "none"), figS5_B, figS5_C, get_legend(figS5_A),
                       nrow = 1, rel_widths = c(1.35, 1, 1, 0.42), labels = c("A", "B", "C", ""), label_size = 9, align = "h", axis = "tb")
figS5_bottom <- plot_grid(figS5_D, figS5_E, figS5_F, nrow = 1, rel_widths = c(1.3, 0.95, 1.1),
                          labels = c("D", "E", "F"), label_size = 9, align = "h", axis = "tb")
figS5 <- plot_grid(figS5_top, figS5_bottom, ncol = 1, rel_heights = c(1, 1.05))
figS5
save_plot(paste0(mypath, "figs/figS5_native_range_precipitation_vs_treatments.pdf"), figS5, base_width = 12, base_height = 8.5)
save_plot(paste0(mypath, "figs/figS5_native_range_precipitation_vs_treatments.png"), figS5, base_width = 12, base_height = 8.5,
          dpi = 300, bg = "white")   # for pasting into the manuscript


#####*********************************************************************######
#### Figure S4: soil moisture (2021-22 loggers) ####
## Raw logger file stays on the Drive (147 MB). Zone -> treatment is taken from Dataset_2.
make_soil <- FALSE   # set TRUE to redraw (slow: reads the full logger file)
if (make_soil) {
  zone_trmt <- d2 |> distinct(zone, trmt)
  logger_pos <- read.csv(paste0(drivepath, "data-raw/data loggers/plant care sensors /Data logger position 2021-2022 - Sheet1.csv")) |>
    dplyr::select(logger_id, zone) |> left_join(zone_trmt, by = "zone")
  soil <- read.csv(paste0(drivepath, "data-raw/all_data_loggers.csv")) |>
    mutate(date = as.Date(date),
           logger_id = as.numeric(sub("\\(.*", "", logger_id)),
           soil_moisture = suppressWarnings(as.numeric(soil_moisture))) |>
    filter(date >= as.Date("2022-03-01"), date <= as.Date("2022-06-01"), !is.na(soil_moisture)) |>   # sensors reliable from March
    group_by(date, logger_id) |> summarise(sm = mean(soil_moisture), .groups = "drop") |>
    left_join(logger_pos, by = "logger_id") |>
    filter(!is.na(trmt)) |>
    group_by(date, trmt) |> summarise(sm = mean(sm), .groups = "drop")
  figS4A <- ggplot(filter(soil, trmt %in% c("-50% CA", "Natural CA")), aes(date, sm, colour = trmt)) +
    geom_line(alpha = 0.4) + geom_smooth(se = FALSE, method = "loess", span = 0.3) +
    scale_colour_manual(values = c("-50% CA" = "#CB181D", "Natural CA" = "#6A51A3"), name = NULL) +
    labs(x = NULL, y = "Soil moisture (%)") + theme_cowplot(font_size = 8)
  figS4B <- ggplot(soil, aes(date, sm, colour = trmt)) +
    geom_smooth(se = FALSE, method = "loess", span = 0.3, linewidth = 0.6) +
    scale_colour_manual(values = trmt_cols, name = NULL) +
    labs(x = NULL, y = "Soil moisture (%)") + theme_cowplot(font_size = 8)
  figS4 <- plot_grid(figS4A, figS4B, ncol = 1, labels = c("A", "B"), label_size = 9)
  save_plot(paste0(mypath, "figs/figS4_soil_moisture.pdf"), figS4, base_width = 7, base_height = 6)
}


#####*********************************************************************######
#### Fig. S11 (single-panel version): coding pN/pS with Col-0 vs A. lyrata as reference ####
## The full comparison of all load measures is made at the end of Figure2.R
## (figs/figS11_mutation_load_measure_correlations.pdf).
ct_lyr <- cor.test(d1$mutation_load, d1$mutation_load_lyrata)
ct_lyr
figS11_alt <- ggplot(d1, aes(mutation_load, mutation_load_lyrata)) +
  geom_point(size = 1, alpha = 0.7, shape = 16) +
  annotate("text", x = -Inf, y = Inf, hjust = -0.05, vjust = 1.5, size = 2.6,
           label = sprintf("r = %.2f [%.2f-%.2f], P = %s", ct_lyr$estimate, ct_lyr$conf.int[1],
                           ct_lyr$conf.int[2], fmt_p(ct_lyr$p.value))) +
  labs(x = "pN/pS, coding (A. thaliana Col-0 reference)", y = "pN/pS (A. lyrata reference)") +
  theme_cowplot(font_size = 8)
figS11_alt
save_plot(paste0(mypath, "figs/figS11_alt_pnps_thaliana_vs_lyrata.pdf"), figS11_alt, base_width = 3.5, base_height = 3.3)


#####*********************************************************************######
#### Additional analysis (not in the supplement): inferred optimum treatment vs home precipitation ####
## Optimum = survival-weighted mean treatment rank (1 = -50% CA ... 14 = Daily max).
## bio18 = precipitation of the warmest quarter; bio16 = precipitation of the wettest quarter (both computed).
## `clim` defined here is also used by the BioClim table at the end of the script.
clim <- read.csv(paste0(mypath, "data-external/climate_and_phenotype_dataset.csv")) |>
  dplyr::select(id, bio1, bio12, bio15, bio16, bio18, paste0("prec", 1:12)) |>
  mutate(id = as.character(id)) |>
  distinct(id, .keep_all = TRUE)
optimum <- acc |>
  group_by(id) |>
  summarise(optimum_trmt = weighted.mean(as.numeric(trmt), prop_surv), .groups = "drop") |>
  filter(!is.na(optimum_trmt)) |>
  left_join(clim, by = "id") |> left_join(pcs, by = "id")
optimum_stats <- bind_rows(lapply(c("bio18", "bio16"), function(b) {
  ct <- cor.test(optimum$optimum_trmt, log10(optimum[[b]]))
  f1 <- lm(scale(optimum_trmt) ~ scale(log10(optimum[[b]])) + PC1 + PC2 + PC3, data = optimum)
  data.frame(climate = b, pearson_r = ct$estimate, P = ct$p.value, R2 = ct$estimate^2,
             beta_with_PCs = coef(f1)[2], P_with_PCs = summary(f1)$coefficients[2, 4])
}))
optimum_stats
save_table(optimum_stats, "additional_local_adaptation_optimum")
fig_add_optimum <- ggplot(optimum, aes(optimum_trmt, bio18)) +
  geom_point(size = 1, alpha = 0.7, shape = 16) +
  geom_smooth(method = "lm", formula = y ~ x, colour = "grey50", fill = "grey85") +
  scale_y_log10() +
  scale_x_continuous(breaks = c(1, 7, 14), labels = c("-50% CA\n(driest)", "Biweekly med", "Daily max\n(wettest)")) +
  annotate("text", x = Inf, y = Inf, hjust = 1.05, vjust = 1.5, size = 2.6,
           label = sprintf("r = %.2f, P = %s", optimum_stats$pearson_r[1], fmt_p(optimum_stats$P[1]))) +
  labs(x = "Inferred optimum rainfall treatment (survival-weighted)",
       y = "Precipitation of warmest quarter at origin (bio18, mm)") +
  theme_cowplot(font_size = 8)
fig_add_optimum
save_plot(paste0(mypath, "figs/additional_local_adaptation_optimum.pdf"), fig_add_optimum, base_width = 4, base_height = 3.5)


#### Table S1 (with Fig. 1D): home-site rainfall variability (CV) and total rainfall vs survival by treatment ####
gs_months <- c(11, 12, 1, 2, 3, 4, 5)   # growing season, Nov-May
## The CV file is space-separated but country names can contain spaces: i.e. ("Czech Republic"), which shifts
## columns for 18 of our 245 accessions when read with read.table(). Read line by line instead: the first field
## is the accession id and the last 12 fields are cvprec1..cvprec12.
cv_lines <- readLines(paste0(mypath, "data-external/2029gcvprec.tsv"))[-1]
cv_fields <- strsplit(cv_lines, " ")
cv <- data.frame(
  id = as.character(as.integer(vapply(cv_fields, `[`, "", 1))),
  t(vapply(cv_fields, function(f) suppressWarnings(as.numeric(tail(f, 12))), numeric(12)))
)
names(cv) <- c("id", paste0("cvprec", 1:12))
cv <- cv[!duplicated(cv$id), ]
cv$gs_cv <- rowMeans(cv[, paste0("cvprec", gs_months)], na.rm = TRUE)
clim$gs_precip <- rowSums(clim[, paste0("prec", gs_months)])   # total precipitation for growing season

acc_cv <- acc |>
  dplyr::select(id, trmt, alive, n, PC1, PC2, PC3) |>
  left_join(cv, by = "id") |>
  left_join(clim[, c("id", "gs_precip")], by = "id") |>
  mutate(log_gs_precip = log(gs_precip))

# quasi-binomial GLM on accession counts per treatment; predictor standardized (log-odds per SD of home climate)
slope_per_trmt <- function(dat, var) {
  dat |>
    filter(!is.na(.data[[var]])) |>
    group_by(trmt) |>
    group_modify(function(s, key) {
      s$x <- as.numeric(scale(s[[var]]))
      m <- glm(cbind(alive, n - alive) ~ x + PC1 + PC2 + PC3, family = quasibinomial, data = s)
      co <- summary(m)$coefficients["x", ]
      data.frame(beta = co[["Estimate"]], se = co[["Std. Error"]],
                 t = co[["t value"]], df = m$df.residual, P = co[["Pr(>|t|)"]])
    }) |>
    ungroup() |>
    mutate(predictor = var,
           P_BH = p.adjust(P, "BH"),                  # Benjamini-Hochberg across the 14 treatments
           P_bonferroni = pmin(P * n(), 1))           # Bonferroni, for comparison
}
slopes <- bind_rows(slope_per_trmt(acc_cv, "gs_cv"), slope_per_trmt(acc_cv, "log_gs_precip"))
save_table(slopes, "fig1D_slopes_by_treatment")
## Table S1: home-site rainfall variability (gs_cv) and total rainfall (log gs_precip) vs survival, per treatment
## (quasibinomial on accession counts, predictor standardized, genomic PCs 1-3 as covariates, BH across treatments)
tableS1 <- slopes |>
  mutate(predictor = recode(predictor, gs_cv = "Home-site rainfall variability (mean monthly CV, Nov-May)",
                            log_gs_precip = "Home-site total rainfall (Nov-May, log mm)")) |>
  dplyr::select(predictor, treatment = trmt, estimate_log_odds_per_SD = beta, se, t, df, P, P_BH)
tableS1
save_table(tableS1, "tableS1_home_climate_vs_survival_by_treatment")

monthly_cv_precip_effect_on_survival <- slopes |>
  mutate(predictor = recode(predictor,
                            gs_cv = "Home-site rainfall variability (mean monthly CV, Nov-May)",
                            log_gs_precip = "Home-site total rainfall (Nov-May, log mm)"),
         sig = P_BH < 0.05) |>
  ggplot(aes(x = trmt, y = beta, color = trmt)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey60") +
  geom_linerange(aes(ymin = beta - 1.96 * se, ymax = beta + 1.96 * se)) +
  geom_point(aes(alpha = sig), shape = 16, size = 2.5) +   # significant = solid, n.s. = faded (no outlines)
  scale_alpha_manual(values = c(`TRUE` = 1, `FALSE` = 0.3), guide = "none") +
  scale_color_manual(values = trmt_cols, guide = "none") +
  facet_wrap(~ predictor) +
  labs(x = NULL, y = "Effect on survival\n(log-odds per SD of home climate)") +
  theme_classic(base_size = 9) +
  theme(axis.text.x = element_text(angle = 55, hjust = 1))
ggsave(paste0(mypath, "figs/additional_home_precip_cv_effect_on_survival.pdf"), monthly_cv_precip_effect_on_survival,
       width = 8, height = 3.4)


#####*********************************************************************######
#### Figure S13: population-level silique number across treatments ####
## Points = tray means (siliques per plant, dead plants = 0) +/- SE; tray = unit.
## Stats: tray-level quasipoisson across treatments, siliques ~ population + treatment + offset(log plants),
## the silique analogue of the Fig. 2B main test.
tray_sil_model <- bind_rows(lapply(names(pairs), function(pr) {
  s <- trays |> filter(hyp %in% pairs[[pr]]) |>
    mutate(hyp = factor(hyp, levels = rev(pairs[[pr]]))) |> droplevels()
  m_add <- glm(sil_total ~ hyp + trmt + offset(log(n)), family = quasipoisson, data = s)
  m_int <- glm(sil_total ~ hyp * trmt + offset(log(n)), family = quasipoisson, data = s)
  co <- summary(m_add)$coefficients[2, ]
  it <- anova(m_add, m_int, test = "F")
  data.frame(pair = pr, comparison = paste(pairs[[pr]][1], "vs", pairs[[pr]][2]), n_trays = nrow(s),
             log_ratio = co[["Estimate"]], se = co[["Std. Error"]], P = co[["Pr(>|t|)"]],
             silique_ratio = exp(co[["Estimate"]]),
             ratio_low95 = exp(co[["Estimate"]] - 1.96 * co[["Std. Error"]]),
             ratio_high95 = exp(co[["Estimate"]] + 1.96 * co[["Std. Error"]]),
             dispersion = summary(m_add)$dispersion, pop_x_trmt_P = it$`Pr(>F)`[2])
}))
tray_sil_model
save_table(tray_sil_model, "figS13_tray_level_silique_model")

sil_summary <- trays |>
  filter(hyp %in% unlist(pairs)) |>
  group_by(trmt, hyp) |>
  summarise(mean = mean(tray_sil), se = sd(tray_sil) / sqrt(n()), .groups = "drop")
figS13 <- ggplot(sil_summary, aes(x = as.numeric(trmt), y = mean, colour = hyp)) +
  geom_line(linewidth = 0.4) +
  geom_pointrange(aes(ymin = mean - se, ymax = mean + se), position = position_dodge(width = 0.3), size = 0.25, shape = 16) +
  scale_colour_manual(values = hyp_cols, name = NULL) +
  scale_x_reverse(breaks = seq_along(trmt_order), labels = trmt_order) +   # same orientation as Fig. 2B
  labs(x = NULL, y = "Siliques per plant (tray mean)",
       subtitle = paste(sprintf("%s: ratio = %.1f [%.1f-%.1f], P = %s", tray_sil_model$comparison,
                                tray_sil_model$silique_ratio, tray_sil_model$ratio_low95,
                                tray_sil_model$ratio_high95, fmt_p(tray_sil_model$P)), collapse = "\n")) +
  theme_cowplot(font_size = 9) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "bottom",
        plot.subtitle = element_text(size = 7))
figS13
save_plot(paste0(mypath, "figs/figS13_population_siliques_by_treatment.pdf"), figS13, base_width = 8, base_height = 4)

## Table S16: is there a fecundity trade-off (antagonistic pleiotropy)? Do low-adaptation-score (or high-load)
## populations produce more siliques under frequent watering? Same frequency grouping as Fig. 2B Statistics 1b.
## (1) Wilcoxon on tray means (siliques per plant, dead = 0); (2) tray-level quasipoisson within each frequency
##     group: silique total ~ population + treatment (amount) + offset(log plants) -> silique ratio
##     (first-named population / second; ratio < 1 would indicate a trade-off). BH across the 5 groups per pair.
freq_group_s <- function(t) ifelse(t %in% c("-50% CA", "Natural CA"), "California (-50% CA + Natural CA)",
                                    sub(" .*", "", as.character(t)))
freq_order_s <- c("California (-50% CA + Natural CA)", "Monthly", "Biweekly", "Weekly", "Daily")
sil_tradeoff <- bind_rows(lapply(names(pairs), function(pr) {
  bind_rows(lapply(freq_order_s, function(g) {
    s <- trays |> filter(hyp %in% pairs[[pr]], freq_group_s(trmt) == g) |>
      mutate(hyp = factor(hyp, levels = rev(pairs[[pr]])), trmt = droplevels(factor(trmt)))
    a <- s$tray_sil[s$hyp == pairs[[pr]][1]]; b <- s$tray_sil[s$hyp == pairs[[pr]][2]]
    w <- suppressWarnings(wilcox.test(a, b))
    f <- if (nlevels(s$trmt) > 1) sil_total ~ hyp + trmt + offset(log(n)) else sil_total ~ hyp + offset(log(n))
    co <- summary(glm(f, family = quasipoisson, data = s))$coefficients[2, ]
    data.frame(pair = pr, comparison = paste(pairs[[pr]][1], "vs", pairs[[pr]][2]), frequency_group = g,
               n_trays = paste(length(a), "vs", length(b)),
               mean_sil_1 = mean(a), mean_sil_2 = mean(b),
               wilcox_W = unname(w$statistic), wilcox_P = w$p.value,
               silique_ratio = exp(co[["Estimate"]]), ratio_P = co[["Pr(>|t|)"]])
  }))
})) |>
  group_by(pair) |>
  mutate(wilcox_P_BH = p.adjust(wilcox_P, "BH"), ratio_P_BH = p.adjust(ratio_P, "BH")) |>
  ungroup()
sil_tradeoff
save_table(sil_tradeoff, "tableS16_silique_tradeoff_by_frequency")


#####*********************************************************************######
#### Figure S6: edge populations vs high / low adaptation score ####
## Boxplots of tray survival per treatment; stats = tray-level quasibinomial across treatments
## (edge vs high adaptation score, edge vs low adaptation score), plus per-treatment tray Wilcoxon (descriptive).
edge_sets <- trays |> filter(hyp %in% c("edge", "high polygenic score", "low polygenic score"))
edge_model <- bind_rows(lapply(c("high polygenic score", "low polygenic score"), function(other) {
  s <- edge_sets |> filter(hyp %in% c("edge", other)) |>
    mutate(hyp = factor(hyp, levels = c(other, "edge"))) |> droplevels()
  co <- summary(glm(cbind(alive, n - alive) ~ hyp + trmt, family = quasibinomial, data = s))$coefficients[2, ]
  data.frame(comparison = paste("edge vs", other), log_odds = co[["Estimate"]], se = co[["Std. Error"]],
             odds_ratio = exp(co[["Estimate"]]), P = co[["Pr(>|t|)"]])
}))
edge_model
edge_wilcox <- edge_sets |>
  group_by(trmt) |>
  group_modify(function(s, k) {
    w <- function(a, b) suppressWarnings(wilcox.test(s$tray_surv[s$hyp == a], s$tray_surv[s$hyp == b])$p.value)
    data.frame(P_edge_vs_high = w("edge", "high polygenic score"), P_edge_vs_low = w("edge", "low polygenic score"))
  }) |> ungroup() |>
  mutate(P_edge_vs_high_BH = p.adjust(P_edge_vs_high, "BH"), P_edge_vs_low_BH = p.adjust(P_edge_vs_low, "BH"))
save_table(edge_model, "figS6_edge_tray_level_model")
save_table(edge_wilcox, "figS6_edge_wilcoxon_tray_means")
# survival in -50% CA, tray means with 95% CI
edge_sets |> filter(trmt == "-50% CA") |> group_by(hyp) |>
  summarise(mean = mean(tray_surv), lo = mean - qt(0.975, n() - 1) * sd(tray_surv) / sqrt(n()),
            hi = mean + qt(0.975, n() - 1) * sd(tray_surv) / sqrt(n()), n_trays = n())
figS6 <- ggplot(mutate(edge_sets, trmt = factor(trmt, levels = rev(trmt_order))),
                aes(x = hyp, y = tray_surv, fill = hyp)) +
  geom_boxplot(outlier.shape = NA, linewidth = 0.3) +
  geom_point(size = 0.6, shape = 16, position = position_jitter(width = 0.1, height = 0)) +
  facet_wrap(~ trmt, nrow = 3) +                          # wettest top left, drier left to right and down
  scale_fill_manual(values = hyp_cols, name = NULL) +
  labs(x = NULL, y = "Tray survival",
       subtitle = paste(sprintf("%s: OR = %.2f, P = %s", edge_model$comparison, edge_model$odds_ratio,
                                fmt_p(edge_model$P)), collapse = "\n")) +
  theme_cowplot(font_size = 8) +
  theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(), legend.position = "bottom",
        strip.background = element_blank(), plot.subtitle = element_text(size = 7))
figS6
save_plot(paste0(mypath, "figs/figS6_edge_vs_adaptation_populations.pdf"), figS6, base_width = 7, base_height = 6)


#####*********************************************************************######
#### Figure S7: predictability of survival from the genomic measures across treatments (binomial scale) ####
## Reads tables written by Figure2.R (section 2C, binomial version): % of survival deviance explained per treatment
## by the adaptation score (A), mutation load (B) and score x load (C). Quasibinomial GLMs on accession
## survival counts, predictors z-scored.
## Filled points = the predictor's slope is significant in that treatment (BH across treatments; for C, the
## interaction term). Panel labels give the Spearman trend with treatment dryness (fig2C_stress_trend_spearman.csv).
dev_tab <- read.csv(paste0(mypath, "tables/fig2C_deviance_explained_by_treatment.csv"))
trend   <- read.csv(paste0(mypath, "tables/fig2C_stress_trend_spearman.csv"))
ef_tab  <- read.csv(paste0(mypath, "tables/fig2EF_binomial_glm_by_treatment.csv"))          # slopes for A, B
int_tab <- read.csv(paste0(mypath, "tables/fig2C_interaction_model_by_treatment.csv")) |>   # interaction for C
  mutate(P_BH = p.adjust(bin_int_P, "BH"))
sig_tab <- bind_rows(
  ef_tab |> filter(predictor == "polygenicscore_continuous") |> transmute(trmt, model = "devexp_score", sig = P_BH < 0.05),
  ef_tab |> filter(predictor == "mutation_load") |> transmute(trmt, model = "devexp_load", sig = P_BH < 0.05),
  int_tab |> transmute(trmt, model = "devexp_interaction", sig = P_BH < 0.05))
panel_names <- c(devexp_score = "A  Adaptation score", devexp_load = "B  Mutation load",
                 devexp_interaction = "C  Adaptation score x mutation load")
trend_lab <- trend |>
  mutate(panel = factor(panel_names[model], levels = panel_names),
         label = sprintf("Spearman rho = %.2f, P = %s", spearman_rho, fmt_p(P)))
s7_dat <- dev_tab |>
  pivot_longer(c(devexp_score, devexp_load, devexp_interaction), names_to = "model", values_to = "devexp") |>
  left_join(sig_tab, by = c("trmt", "model")) |>
  mutate(panel = factor(panel_names[model], levels = panel_names),
         trmt = factor(trmt, levels = rev(trmt_order)))          # wettest left -> driest right
plot_s7 <- function(dat, lab) {
  ggplot(dat, aes(x = trmt, y = 100 * devexp)) +
    geom_hline(yintercept = 0, colour = "grey80") +
    geom_line(aes(group = 1), colour = "grey70", linewidth = 0.3) +
    geom_point(aes(colour = trmt, alpha = sig), shape = 16, size = 2) +
    scale_colour_manual(values = trmt_cols, guide = "none") +
    scale_alpha_manual(values = c(`TRUE` = 1, `FALSE` = 0.35), guide = "none") +
    geom_text(data = lab, aes(x = -Inf, y = Inf, label = label), inherit.aes = FALSE,
              hjust = -0.05, vjust = 1.3, size = 2.2) +
    facet_wrap(~ panel, ncol = 1, scales = "free_y") +
    labs(x = NULL, y = "Survival deviance explained (%)") +
    theme_cowplot(font_size = 8) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1), strip.background = element_blank(),
          strip.text = element_text(hjust = 0))
}
figS7 <- plot_s7(s7_dat, trend_lab)
figS7
save_plot(paste0(mypath, "figs/figS7_deviance_explained_by_treatment.pdf"), figS7, base_width = 5, base_height = 6)
# score-only version (panel A alone)
figS7_score <- plot_s7(filter(s7_dat, model == "devexp_score"), filter(trend_lab, model == "devexp_score"))
save_plot(paste0(mypath, "figs/figS7_score_only.pdf"), figS7_score, base_width = 5, base_height = 2.4)


#####*********************************************************************######
#### Figure S9: Fig. 2D as predicted survival at three load levels (-50% CA) ####
## Same binomial model as Fig. 2D (survival ~ coding load x scaled adaptation score, accession counts).
## Lines = predicted survival vs adaptation score at low / median / high load (10th, 50th, 90th percentile),
## 95% CI ribbons; points = accessions, light -> dark purple by load (solid, no outlines).
m50s <- filter(acc, trmt == "-50% CA")
surf_mod_s <- glm(cbind(alive, n - alive) ~ mutation_load * pgsnormalized, family = binomial, data = m50s)
load_levels_s <- quantile(m50s$mutation_load, c(0.1, 0.5, 0.9))
load_level_names_s <- c("Low load (10th pct)", "Median load", "High load (90th pct)")
nd_s <- expand.grid(pgsnormalized = seq(min(m50s$pgsnormalized), max(m50s$pgsnormalized), length.out = 100),
                    mutation_load = unname(load_levels_s))
pr_s <- predict(surf_mod_s, newdata = nd_s, type = "link", se.fit = TRUE)
nd_s <- nd_s |>
  mutate(fit = plogis(pr_s$fit), lower = plogis(pr_s$fit - 1.96 * pr_s$se.fit), upper = plogis(pr_s$fit + 1.96 * pr_s$se.fit),
         load_level = factor(load_level_names_s[match(mutation_load, unname(load_levels_s))], levels = load_level_names_s))
figS9 <- ggplot() +
  geom_point(data = m50s, aes(x = pgsnormalized, y = prop_surv), shape = 16, size = 1.4, alpha = 0.8,
             colour = colorRampPalette(c("#DADAEB", "#3F007D"))(100)[cut(m50s$mutation_load, 100, labels = FALSE)]) +
  geom_ribbon(data = nd_s, aes(x = pgsnormalized, ymin = lower, ymax = upper, group = load_level), fill = "grey70", alpha = 0.3) +
  geom_line(data = nd_s, aes(x = pgsnormalized, y = fit, colour = load_level), linewidth = 0.9) +
  scale_colour_manual(values = setNames(c("#BCBDDC", "#807DBA", "#3F007D"), load_level_names_s), name = NULL) +
  scale_y_continuous(limits = c(0, 1)) +
  labs(x = "Adaptation score (scaled)", y = "Survival in -50% CA") +
  theme_cowplot(font_size = 9) + theme(legend.position = "right")
figS9
save_plot(paste0(mypath, "figs/figS9_survival_score_by_load_levels.pdf"), figS9, base_width = 6, base_height = 4)


#####*********************************************************************######
#### Figure S14: additive vs interaction models of survival and siliques in -50% CA ####
## Shows what the score x load interaction adds. Rows: survival (quasibinomial on accession counts) and siliques
## per planted individual (quasipoisson on accession silique totals + offset(log plants); dead plants = 0).
## Columns: additive model (score + load: straight, parallel contours = the score effect is the same at every
## load) vs the model with the interaction (score x load: contours bend = the benefit of a high adaptation score
## fades as load increases). Coding load and scaled adaptation score, as in Fig. 2D; surfaces drawn from the
## lowest load to the 97.5th load percentile. Cited with the interaction results (after Fig. S9).
m50 <- filter(acc, trmt == "-50% CA")
sil_int <- glm(sil_total ~ mutation_load * pgsnormalized + offset(log(n)), family = quasipoisson, data = m50)
sil_int_pcs <- glm(sil_total ~ mutation_load * pgsnormalized + PC1 + PC2 + PC3 + offset(log(n)),
                   family = quasipoisson, data = m50)
summary(sil_int); summary(sil_int_pcs)
save_table(rbind(cbind(model = "no PCs", term = rownames(coef(summary(sil_int))), as.data.frame(coef(summary(sil_int)))),
                 cbind(model = "with gPCs 1-3", term = rownames(coef(summary(sil_int_pcs))), as.data.frame(coef(summary(sil_int_pcs))))),
           "figS14_silique_interaction_m50")

s14_models <- list(
  surv_add = glm(cbind(alive, n - alive) ~ mutation_load + pgsnormalized, family = quasibinomial, data = m50),
  surv_int = glm(cbind(alive, n - alive) ~ mutation_load * pgsnormalized, family = quasibinomial, data = m50),
  sil_add  = glm(sil_total ~ mutation_load + pgsnormalized + offset(log(n)), family = quasipoisson, data = m50),
  sil_int  = sil_int)
# deviance explained by each model and F test for the interaction (reported in the caption)
s14_stats <- data.frame(
  response = c("survival", "siliques per plant"),
  devexp_additive = c(1 - s14_models$surv_add$deviance / s14_models$surv_add$null.deviance,
                      1 - s14_models$sil_add$deviance / s14_models$sil_add$null.deviance),
  devexp_interaction = c(1 - s14_models$surv_int$deviance / s14_models$surv_int$null.deviance,
                         1 - s14_models$sil_int$deviance / s14_models$sil_int$null.deviance),
  interaction_F = c(anova(s14_models$surv_add, s14_models$surv_int, test = "F")$F[2],
                    anova(s14_models$sil_add, s14_models$sil_int, test = "F")$F[2]),
  interaction_P = c(anova(s14_models$surv_add, s14_models$surv_int, test = "F")$`Pr(>F)`[2],
                    anova(s14_models$sil_add, s14_models$sil_int, test = "F")$`Pr(>F)`[2]))
s14_stats
save_table(s14_stats, "figS14_additive_vs_interaction_models")

s14_load_range <- c(min(m50$mutation_load), quantile(m50$mutation_load, 0.975)[[1]])
s14_panel <- function(mod, response, levels, title) {
  grid <- expand.grid(mutation_load = seq(s14_load_range[1], s14_load_range[2], length.out = 100),
                      pgsnormalized = seq(min(m50$pgsnormalized), max(m50$pgsnormalized), length.out = 100), n = 1)
  grid$z <- predict(mod, newdata = grid, type = "response")
  cl <- contourLines(unique(grid$mutation_load), unique(grid$pgsnormalized), matrix(grid$z, nrow = 100), levels = levels)
  labs_df <- bind_rows(lapply(cl, function(l) {
    i <- ceiling(length(l$x) * 0.85)
    data.frame(mutation_load = l$x[i], pgsnormalized = l$y[i],
               label = if (response == "prop_surv") paste0(l$level * 100, "%") else as.character(l$level))
  }))
  p <- ggplot(m50, aes(x = mutation_load, y = pgsnormalized)) +
    geom_point(aes(colour = .data[[response]]), size = 1.2, shape = 16) +
    geom_contour(data = grid, aes(z = z), breaks = levels, colour = "grey30", linewidth = 0.5)
  if (nrow(labs_df) > 0)
    p <- p + geom_label(data = labs_df, aes(label = label), size = 2.2, label.size = 0, fill = "white", alpha = 0.8)
  p +
    scale_colour_gradient(low = "grey85", high = "black", guide = "none") +
    scale_x_continuous(breaks = c(0.7, 0.8, 0.9), limits = c(0.7, 0.9), expand = expansion(mult = 0.01)) +
    labs(x = "Mutation load (coding pN/pS)", y = "Adaptation score (scaled)", title = title) +
    theme_minimal(base_size = 8) +
    theme(plot.title = element_text(size = 8, face = "bold"))
}
# silique contour levels: quartiles of the fitted values across accessions, rounded
sil_levels <- unique(signif(quantile(predict(sil_int, newdata = mutate(m50, n = 1), type = "response"),
                                     c(0.25, 0.5, 0.75)), 1))
figS14 <- plot_grid(
  s14_panel(s14_models$surv_add, "prop_surv", c(0.5, 0.6, 0.7), "Survival: score + load"),
  s14_panel(s14_models$surv_int, "prop_surv", c(0.5, 0.6, 0.7), "Survival: score x load"),
  s14_panel(s14_models$sil_add, "mean_sil", sil_levels, "Siliques per plant: score + load"),
  s14_panel(s14_models$sil_int, "mean_sil", sil_levels, "Siliques per plant: score x load"),
  ncol = 2, labels = c("A", "B", "C", "D"), label_size = 9)
figS14
save_plot(paste0(mypath, "figs/figS14_additive_vs_interaction_m50.pdf"), figS14, base_width = 7, base_height = 6.5)

## Not in the supplement: siliques at three load levels (silique analogue of Fig. S9)
load_levels <- quantile(m50$mutation_load, c(0.1, 0.5, 0.9))
load_level_names <- c("Low load (10th pct)", "Median load", "High load (90th pct)")
nd <- expand.grid(pgsnormalized = seq(min(m50$pgsnormalized), max(m50$pgsnormalized), length.out = 100),
                  mutation_load = unname(load_levels), n = 1)
pr <- predict(sil_int, newdata = nd, type = "link", se.fit = TRUE)
nd <- nd |> mutate(fit = exp(pr$fit), lower = exp(pr$fit - 1.96 * pr$se.fit), upper = exp(pr$fit + 1.96 * pr$se.fit),
                   load_level = factor(load_level_names[match(mutation_load, unname(load_levels))], levels = load_level_names))
fig_add_sil_levels <- ggplot() +
  geom_point(data = m50, aes(x = pgsnormalized, y = mean_sil), shape = 16, size = 1.4, alpha = 0.8,
             colour = colorRampPalette(c("#DADAEB", "#3F007D"))(100)[cut(m50$mutation_load, 100, labels = FALSE)]) +
  geom_ribbon(data = nd, aes(x = pgsnormalized, ymin = lower, ymax = upper, group = load_level), fill = "grey70", alpha = 0.3) +
  geom_line(data = nd, aes(x = pgsnormalized, y = fit, colour = load_level), linewidth = 0.9) +
  scale_colour_manual(values = setNames(c("#BCBDDC", "#807DBA", "#3F007D"), load_level_names), name = NULL) +
  scale_y_continuous(trans = "log1p", breaks = c(0, 1, 5, 20, 50, 150)) +
  labs(x = "Adaptation score (scaled)", y = "Siliques per plant in -50% CA") +
  theme_cowplot(font_size = 9)
fig_add_sil_levels
save_plot(paste0(mypath, "figs/additional_silique_score_by_load_levels_m50.pdf"), fig_add_sil_levels, base_width = 6, base_height = 4)


#####*********************************************************************######
#### Figure S15: siliques (and survival) vs adaptation score / mutation load per treatment ####
## Survival: quasibinomial on accession counts. Siliques: quasipoisson on accession totals + offset(log plants).
## Lines solid where the slope is significant after BH correction (no PCs), dashed otherwise.
per_trmt <- function(var, response) {
  acc |>
    group_by(trmt) |>
    group_modify(function(s, k) {
      f0 <- if (response == "survival") glm(as.formula(paste("cbind(alive, n - alive) ~", var)), quasibinomial, data = s) else
        glm(as.formula(paste("sil_total ~", var, "+ offset(log(n))")), quasipoisson, data = s)
      f1 <- update(f0, . ~ . + PC1 + PC2 + PC3)
      c0 <- summary(f0)$coefficients[2, ]; c1 <- summary(f1)$coefficients[2, ]
      data.frame(response = response, predictor = var,
                 estimate = c0[[1]], se = c0[[2]], t = c0[[3]], P = c0[[4]],
                 pseudo_R2 = 1 - f0$deviance / f0$null.deviance,   # deviance explained
                 estimate_PCs = c1[[1]], se_PCs = c1[[2]], P_PCs = c1[[4]])
    }) |> ungroup() |>
    mutate(P_BH = p.adjust(P, "BH"), P_PCs_BH = p.adjust(P_PCs, "BH"))
}
figS15_tables <- bind_rows(per_trmt("polygenicscore_continuous", "survival"), per_trmt("mutation_load", "survival"),
                        per_trmt("polygenicscore_continuous", "siliques"), per_trmt("mutation_load", "siliques"))
figS15_tables
save_table(filter(figS15_tables, predictor == "polygenicscore_continuous"), "figS15_adaptation_score_by_treatment")
save_table(filter(figS15_tables, predictor == "mutation_load"), "figS15_mutation_load_by_treatment")

sil_curves <- function(var) {
  sig <- figS15_tables |> filter(response == "siliques", predictor == var) |>
    transmute(trmt = as.character(trmt), line_type = ifelse(P_BH < 0.05, "P < 0.05 (BH)", "n.s."))
  acc |> group_by(trmt) |>
    group_modify(function(s, k) {
      f <- glm(as.formula(paste("sil_total ~", var, "+ offset(log(n))")), quasipoisson, data = s)
      nd <- data.frame(x = seq(min(s[[var]]), max(s[[var]]), length.out = 100), n = 1); names(nd)[1] <- var
      p <- predict(f, newdata = nd, type = "link", se.fit = TRUE)
      data.frame(x = nd[[var]], fit = exp(p$fit), lower = exp(p$fit - 1.96 * p$se.fit), upper = exp(p$fit + 1.96 * p$se.fit))
    }) |> ungroup() |>
    mutate(trmt = as.character(trmt)) |> left_join(sig, by = "trmt") |>
    mutate(trmt = factor(trmt, levels = rev(trmt_order)))
}
panel_sil <- function(var, xlab) {
  curves <- sil_curves(var)
  ggplot(mutate(acc, trmt = factor(trmt, levels = rev(trmt_order))), aes(x = .data[[var]], y = mean_sil)) +
    geom_point(colour = "grey80", size = 0.5, shape = 16) +
    geom_ribbon(data = curves, aes(x = x, ymin = lower, ymax = upper, fill = trmt, alpha = line_type), inherit.aes = FALSE) +
    geom_line(data = curves, aes(x = x, y = fit, colour = trmt, linetype = line_type), inherit.aes = FALSE, linewidth = 0.6) +
    scale_linetype_manual(values = c("P < 0.05 (BH)" = "solid", "n.s." = "22"), name = NULL) +
    scale_alpha_manual(values = c("P < 0.05 (BH)" = 0.35, "n.s." = 0.12), guide = "none") +
    scale_colour_manual(values = trmt_cols, guide = "none") + scale_fill_manual(values = trmt_cols, guide = "none") +
    scale_y_continuous(trans = "log1p", breaks = c(0, 5, 50)) +
    facet_wrap(~ trmt, nrow = 1) +
    labs(x = xlab, y = "Siliques per plant") +
    theme_cowplot(font_size = 7) +
    theme(strip.background = element_blank(), panel.spacing = unit(0.25, "lines"), axis.text.x = element_blank(),
          legend.position = "bottom")
}
figS15 <- plot_grid(panel_sil("polygenicscore_continuous", "Adaptation score"),
                    panel_sil("mutation_load", "Mutation load (coding pN/pS)"),
                    ncol = 1, labels = c("A", "B"), label_size = 8)
figS15
save_plot(paste0(mypath, "figs/figS15_siliques_by_pgs_and_load.pdf"), figS15, base_width = 7, base_height = 3)


#####*********************************************************************######
#### Figure S16: silique-number PCA across treatments, coloured by phenotypic PCs ####
pheno <- read.csv(paste0(mypath, "data-intermediate/pca_loadings_with_megan_pc_trait_data_pgs_and_ml.csv")) |>
  mutate(id = as.character(id)) |>
  distinct(id, .keep_all = TRUE)            # file has 49 accessions duplicated (see Figure3.R)
sil_wide <- acc |> dplyr::select(id, trmt, mean_sil) |>
  pivot_wider(names_from = trmt, values_from = mean_sil) |>
  dplyr::select(id, all_of(trmt_order))
stopifnot(!anyNA(sil_wide))
sil_pca <- prcomp(sil_wide[, trmt_order], center = TRUE, scale. = FALSE)   # same choice as the survival PCA (Fig. 3D)
sil_pve <- sil_pca$sdev^2 / sum(sil_pca$sdev^2)
round(sil_pve[1:3], 3)
s16_dat <- data.frame(id = sil_wide$id, silPC1 = sil_pca$x[, 1], silPC2 = sil_pca$x[, 2],
                  mean_sil = rowMeans(sil_wide[, trmt_order])) |>
  left_join(dplyr::select(pheno, id, pc1 = pc1_megan_traits, pc2 = pc2_megan_traits), by = "id")
if (cor(s16_dat$silPC1, s16_dat$mean_sil) < 0) s16_dat$silPC1 <- -s16_dat$silPC1   # orient: higher = more siliques
s16_dat$col_hex <- rgb(1 - normalize.(s16_dat$pc1), normalize.(s16_dat$pc2), normalize.(s16_dat$pc1))
cor.test(s16_dat$silPC1, s16_dat$pc1)   # silique PC1 vs phenotypic PC1
# scaled like Fig. 3D (each side of the median to [-1, 1]); stats use the raw PC scores
s16_dat <- s16_dat |> mutate(silPC1_scaled = normalizeeachside(silPC1), silPC2_scaled = normalizeeachside(silPC2))
figS16 <- ggplot(s16_dat, aes(silPC1_scaled, silPC2_scaled)) +
  geom_point(aes(colour = col_hex), size = 1.2, shape = 16) + scale_colour_identity() +
  labs(x = sprintf("Silique PC1, scaled (%.0f%%)", 100 * sil_pve[1]), y = sprintf("Silique PC2, scaled (%.0f%%)", 100 * sil_pve[2])) +
  theme_cowplot(font_size = 8)
figS16
save_plot(paste0(mypath, "figs/figS16_silique_pca.pdf"), figS16, base_width = 3.3, base_height = 3.3)


#####*********************************************************************######
#### Figures S10 and S12: nine fast-slow traits vs adaptation score (S10) and coding mutation load (S12) ####
## Each panel prints Pearson r and P, plus P with genomic PCs 1-3 (full table from Figure3.R:
## tables/figS10_S12_trait_correlations_with_genomicPCs.csv). Points coloured by phenotypic PC1/PC2 as in Fig. 3.
traits9 <- c(FT16 = "Flowering time 16°C", Delta_13C = "δ13C", X106_Secondary_Dormancy = "Secondary dormancy",
             X94_Seed_Dormancy = "Seed dormancy", Growth_rate = "Growth rate",
             Root_horizontal_index_avg = "Root horizontal index", Root_growth_rate_avg = "Root growth rate",
             RGR = "Relative growth rate", stomata_density = "Stomata density")
tr <- d1 |> inner_join(dplyr::select(pheno, id, pc1_megan_traits, pc2_megan_traits, all_of(names(traits9))), by = "id")
tr$col_hex <- rgb(1 - normalize.(tr$pc1_megan_traits), normalize.(tr$pc2_megan_traits), normalize.(tr$pc1_megan_traits))
trait_panel <- function(trait, xvar) {
  ct <- cor.test(tr[[xvar]], tr[[trait]])
  p_pc <- summary(lm(scale(tr[[trait]]) ~ scale(tr[[xvar]]) + PC1 + PC2 + PC3, data = tr))$coefficients[2, 4]
  ggplot(tr, aes(x = .data[[xvar]], y = .data[[trait]])) +
    geom_point(aes(colour = col_hex), size = 0.8, alpha = 0.9, shape = 16) + scale_colour_identity() +
    annotate("text", x = -Inf, y = Inf, hjust = -0.05, vjust = 1.3, size = 2,
             label = sprintf("r = %.2f, P = %s\nwith gPCs: P = %s", ct$estimate, fmt_p(ct$p.value), fmt_p(p_pc))) +
    labs(x = NULL, y = traits9[[trait]]) +
    theme_cowplot(font_size = 6)
}
figS10 <- plot_grid(plotlist = lapply(names(traits9), trait_panel, xvar = "pgsnormalized"),   # scaled score, as in Fig. 3B
                    ncol = 3, labels = LETTERS[1:9], label_size = 7)
figS10 <- plot_grid(figS10, ggdraw() + draw_label("Adaptation score (scaled PGS)", size = 7), ncol = 1, rel_heights = c(1, 0.03))
figS12 <- plot_grid(plotlist = lapply(names(traits9), trait_panel, xvar = "mutation_load"),
                    ncol = 3, labels = LETTERS[1:9], label_size = 7)
figS12 <- plot_grid(figS12, ggdraw() + draw_label("Mutation load (coding pN/pS)", size = 7), ncol = 1, rel_heights = c(1, 0.03))
save_plot(paste0(mypath, "figs/figS10_traits_vs_adaptation_score.pdf"), figS10, base_width = 6.85, base_height = 7)
save_plot(paste0(mypath, "figs/figS12_traits_vs_mutation_load.pdf"), figS12, base_width = 6.85, base_height = 7)


#####*********************************************************************######
#### Figure S8 + Table S8: benchmarking the adaptation score against climate and geography ####
## Question: does the genomic adaptation score predict fitness better than (or beyond) simple climate /
## geographic descriptors of where accessions come from?
## CLIMATE SOURCE: WorldClim 2.1 BioClim rasters (19 variables, 2.5 arc-min) on the Drive,
##   <drivepath>/data-external/wc2.1_2.5/wc2.1_2.5m_bio_<1-19>.tif
## extracted at each accession's coordinates (Dataset_1 latitude/longitude) AND at the common garden, so
## accession and garden values come from the same source and units (needed for climatic distance).
## (data-external/climate_and_phenotype_dataset.csv also has bio1-bio19, but in older WorldClim units,
## e.g. temperature x 10; set use_rasters <- FALSE to use it instead.)
## Predictors compared within each treatment (accession survival counts, binomial GLM):
##   adaptation score | latitude | climatic distance to the garden | best single BioClim variable
##   (chosen inside each training fold) | climate PCs 1-3 (of all 19) |
##   genomic PCs 1-3 | adaptation score + climate PCs
## Performance = deviance explained in HELD-OUT accessions (10-fold cross-validation x 5 repeats).
## Plus: (i) does the score add beyond climate PCs (nested F test, quasibinomial), (ii) does the part of the
## score independent of all 19 BioClim variables still predict survival, (iii) in-sample R2
## of linear models on accession means.
library(terra)
use_rasters <- TRUE
garden_lonlat <- c(-122.179, 37.428)   # common-garden coordinates (lon, lat; Methods 1)
bio_names <- paste0("bio", 1:19)
if (use_rasters) {
  wc <- rast(path.expand(paste0(drivepath, "data-external/wc2.1_2.5/wc2.1_2.5m_bio_", 1:19, ".tif")))
  names(wc) <- bio_names
  acc_bio19 <- data.frame(id = d1$id, terra::extract(wc, as.matrix(d1[, c("longitude", "latitude")])))
  garden_bio19 <- terra::extract(wc, matrix(garden_lonlat, nrow = 1))
} else {
  acc_bio19 <- read.csv(paste0(mypath, "data-external/climate_and_phenotype_dataset.csv")) |>
    mutate(id = as.character(id)) |> distinct(id, .keep_all = TRUE) |> dplyr::select(id, all_of(bio_names))
  garden_bio19 <- NULL
}
colSums(is.na(acc_bio19))   # accessions on a coast can fall in an NA cell
bench <- d1 |> dplyr::select(id, latitude, polygenicscore_continuous, PC1, PC2, PC3) |>
  inner_join(acc_bio19, by = "id") |> na.omit()
nrow(bench)
bio_mean <- colMeans(bench[, bio_names]); bio_sd <- apply(bench[, bio_names], 2, sd)
bio_z <- scale(bench[, bio_names])
clim_pca <- prcomp(bio_z)
bench[, c("cPC1", "cPC2", "cPC3")] <- clim_pca$x[, 1:3]
round(summary(clim_pca)$importance[2, 1:3], 2)
if (!is.null(garden_bio19)) {   # Euclidean distance in standardized BioClim space, origin -> garden
  g <- (unlist(garden_bio19[1, bio_names]) - bio_mean) / bio_sd
  bench$clim_dist <- sqrt(rowSums(sweep(bio_z, 2, g)^2))
}
## how much of the adaptation score is "climate"? (R2 of score on all 19 BioClim variables)
summary(lm(polygenicscore_continuous ~ ., data = bench[, c("polygenicscore_continuous", bio_names)]))$r.squared
## climate-independent part of the score
bench$pgs_clim_resid <- resid(lm(polygenicscore_continuous ~ ., data = bench[, c("polygenicscore_continuous", bio_names)]))

bench_acc <- acc |> dplyr::select(id, trmt, n, alive, prop_surv) |> inner_join(bench, by = "id")
pred_sets <- list("Adaptation score" = "polygenicscore_continuous",
                  "Latitude" = "latitude",
                  "Climatic distance to garden" = if (!is.null(garden_bio19)) "clim_dist" else NULL,
                  "Best single BioClim" = "BEST",
                  "Climate PCs 1-3" = c("cPC1", "cPC2", "cPC3"),
                  "Genomic PCs 1-3" = c("PC1", "PC2", "PC3"),
                  "Adaptation score + climate PCs" = c("polygenicscore_continuous", "cPC1", "cPC2", "cPC3"))
pred_sets <- pred_sets[!sapply(pred_sets, is.null)]
binom_dev <- function(y, n, mu) { mu <- pmin(pmax(mu, 1e-9), 1 - 1e-9); -2 * sum(dbinom(y, n, mu, log = TRUE)) }
cv_dev_explained <- function(s, vars, K = 10, reps = 5, seed = 1) {
  set.seed(seed); d_mod <- 0; d_null <- 0
  for (r in seq_len(reps)) {
    fold <- sample(rep(1:K, length.out = nrow(s)))
    for (k in 1:K) {
      tr <- s[fold != k, ]; te <- s[fold == k, ]
      v <- vars
      if (identical(vars, "BEST")) {   # pick the best BioClim variable using the training fold only
        devs <- sapply(bio_names, function(b) deviance(glm(as.formula(paste("cbind(alive, n - alive) ~", b)), binomial, data = tr)))
        v <- names(which.min(devs))
      }
      f <- glm(as.formula(paste("cbind(alive, n - alive) ~", paste(v, collapse = " + "))), binomial, data = tr)
      d_mod  <- d_mod + binom_dev(te$alive, te$n, predict(f, newdata = te, type = "response"))
      d_null <- d_null + binom_dev(te$alive, te$n, rep(sum(tr$alive) / sum(tr$n), nrow(te)))
    }
  }
  1 - d_mod / d_null
}
bench_cv <- bench_acc |>
  group_by(trmt) |>
  group_modify(function(s, k) {
    data.frame(predictor = names(pred_sets),
               cv_deviance_explained = sapply(pred_sets, function(v) cv_dev_explained(s, v)))
  }) |> ungroup()
## Uncertainty of the CV estimates: 95% CIs from bootstrap resamples of accessions. Each resample is scored by
## 10-fold CV (one repeat); folds are assigned by accession, so a resampled accession is never in both the
## training and the test fold. The mean across treatments gets its CI from the same resamples.
## Runtime: n_boot x 14 treatments x ~250 GLMs; ~[20-30] min with 200 resamples on several cores.
n_boot <- 200
cv_fold_dev <- function(s, vars, fold, K = 10) {   # summed held-out and null deviance for one fold assignment
  d_mod <- 0; d_null <- 0
  for (k in 1:K) {
    tr <- s[fold != k, ]; te <- s[fold == k, ]
    v <- vars
    if (identical(vars, "BEST")) {
      devs <- sapply(bio_names, function(b) deviance(glm(as.formula(paste("cbind(alive, n - alive) ~", b)), binomial, data = tr)))
      v <- names(which.min(devs))
    }
    f <- glm(as.formula(paste("cbind(alive, n - alive) ~", paste(v, collapse = " + "))), binomial, data = tr)
    d_mod  <- d_mod + binom_dev(te$alive, te$n, predict(f, newdata = te, type = "response"))
    d_null <- d_null + binom_dev(te$alive, te$n, rep(sum(tr$alive) / sum(tr$n), nrow(te)))
  }
  1 - d_mod / d_null
}
boot_one_trmt <- function(s, B = n_boot, K = 10, seed = 2) {
  set.seed(seed)
  bind_rows(lapply(seq_len(B), function(b) {
    sb <- s[sample(nrow(s), replace = TRUE), ]
    u <- unique(sb$id); fold <- sample(rep(1:K, length.out = length(u)))[match(sb$id, u)]
    data.frame(boot = b, predictor = names(pred_sets),
               cv_deviance_explained = sapply(pred_sets, function(v) cv_fold_dev(sb, v, fold, K)))
  }))
}
bench_split <- split(bench_acc, bench_acc$trmt)
## The bootstrap is slow, so its resamples are saved and re-read on later runs. Set run_boot <- TRUE to redo it
## (needed after any change to the predictors or data); by default it runs only if no saved file exists.
boot_file <- paste0(mypath, "data-intermediate/figS8_bootstrap_resamples.csv")
run_boot <- !file.exists(boot_file)
if (run_boot) {
  bench_boot <- bind_rows(parallel::mclapply(names(bench_split), function(tt)
    mutate(boot_one_trmt(bench_split[[tt]]), trmt = tt),
    mc.cores = max(1, parallel::detectCores() - 1)))
  write.csv(bench_boot, boot_file, row.names = FALSE)
} else {
  bench_boot <- read.csv(boot_file, check.names = FALSE)
}
bench_ci <- bench_boot |>
  group_by(trmt, predictor) |>
  summarise(ci_low = quantile(cv_deviance_explained, 0.025), ci_high = quantile(cv_deviance_explained, 0.975),
            .groups = "drop")
bench_cv <- left_join(bench_cv, bench_ci, by = c("trmt", "predictor"))
bench_mean <- bench_cv |> group_by(predictor) |> summarise(mean_cv = mean(cv_deviance_explained), .groups = "drop") |>
  left_join(bench_boot |> group_by(predictor, boot) |> summarise(m = mean(cv_deviance_explained), .groups = "drop") |>
              group_by(predictor) |> summarise(ci_low = quantile(m, 0.025), ci_high = quantile(m, 0.975)),
            by = "predictor")
bench_mean

## Paired comparison with the adaptation score as baseline: within each bootstrap resample (same accessions,
## same folds), each predictor's deviance explained minus the adaptation score's. Because all predictors share the resamples, this
## is the formal test of "does the score predict better than X" (overlapping CIs of the separate estimates are not).
## share_predictor_better = fraction of resamples in which the predictor beat the score; P_boot = two-sided bootstrap P.
bench_diff_boot <- bench_boot |>
  group_by(trmt, boot) |>
  mutate(diff_vs_score = cv_deviance_explained - cv_deviance_explained[predictor == "Adaptation score"]) |>
  ungroup() |>
  filter(predictor != "Adaptation score")
diff_summ <- function(d) tibble::tibble(diff_low = quantile(d, 0.025), diff_high = quantile(d, 0.975),
                                        share_predictor_better = mean(d > 0),
                                        # bootstrap P cannot be smaller than 1 / number of resamples
                                        P_boot = { p <- min(1, 2 * min(mean(d > 0), mean(d <= 0)))
                                                   if (p == 0) sprintf("< %.3g", 1 / length(d)) else as.character(signif(p, 2)) })
bench_diff <- bind_rows(
  bench_diff_boot |> group_by(trmt, predictor) |> summarise(diff_summ(diff_vs_score), .groups = "drop"),
  bench_diff_boot |> group_by(predictor, boot) |> summarise(d = mean(diff_vs_score), .groups = "drop") |>
    group_by(predictor) |> summarise(diff_summ(d), .groups = "drop") |> mutate(trmt = "Mean across treatments"))
point_diff <- bind_rows(
  bench_cv |> mutate(trmt = as.character(trmt)) |> group_by(trmt) |>
    mutate(diff = cv_deviance_explained - cv_deviance_explained[predictor == "Adaptation score"]) |> ungroup(),
  bench_mean |> mutate(trmt = "Mean across treatments", diff = mean_cv - mean_cv[predictor == "Adaptation score"])) |>
  dplyr::select(trmt, predictor, diff)
bench_diff <- bench_diff |> mutate(trmt = as.character(trmt)) |>
  left_join(point_diff, by = c("trmt", "predictor")) |>
  dplyr::select(trmt, predictor, diff, diff_low, diff_high, share_predictor_better, P_boot)
bench_diff |> filter(trmt == "Mean across treatments")
save_table(bench_diff, "tableS8d_predictor_minus_score_paired_bootstrap")

## Model comparison on the full data (per treatment): adaptation score alone vs climate PCs alone vs both.
## Survival is overdispersed, so models are compared by QAIC (binomial deviance / c-hat + 2K, with c-hat = Pearson
## chi-square / df of the full model, and K counting c-hat) and nested models by quasi-likelihood F tests:
## score + climate vs climate (does the score add to climate?) and score + climate vs score (does climate add to
## the score?). Score alone vs climate alone are not nested, so only their QAIC is compared.
bench_models <- bench_acc |>
  group_by(trmt) |>
  group_modify(function(s, k) {
    fb <- function(rhs) glm(as.formula(paste("cbind(alive, n - alive) ~", rhs)), binomial, data = s)
    m_s <- fb("polygenicscore_continuous"); m_c <- fb("cPC1 + cPC2 + cPC3")
    m_sc <- fb("polygenicscore_continuous + cPC1 + cPC2 + cPC3")
    chat <- sum(residuals(m_sc, type = "pearson")^2) / df.residual(m_sc)
    qaic <- function(m) deviance(m) / chat + 2 * (length(coef(m)) + 1)
    q <- c(score = qaic(m_s), climate = qaic(m_c), score_climate = qaic(m_sc))
    ftest <- function(small, big) {
      df1 <- df.residual(small) - df.residual(big); df2 <- df.residual(big)
      Fv <- ((deviance(small) - deviance(big)) / df1) / chat
      c(F = Fv, df1 = df1, df2 = df2, P = pf(Fv, df1, df2, lower.tail = FALSE))
    }
    a <- ftest(m_c, m_sc); b <- ftest(m_s, m_sc)
    data.frame(c_hat = chat,
               QAIC_score = q[["score"]], QAIC_climatePCs = q[["climate"]], QAIC_score_climatePCs = q[["score_climate"]],
               dQAIC_score = q[["score"]] - min(q), dQAIC_climatePCs = q[["climate"]] - min(q),
               dQAIC_score_climatePCs = q[["score_climate"]] - min(q),
               best_model = c("Score", "Climate PCs", "Score + climate PCs")[which.min(q)],
               F_score_beyond_climate = a[["F"]], df1_score = a[["df1"]], df2 = a[["df2"]], P_score_beyond_climate = a[["P"]],
               F_climate_beyond_score = b[["F"]], df1_climate = b[["df1"]], P_climate_beyond_score = b[["P"]])
  }) |> ungroup() |>
  mutate(P_score_beyond_climate_BH = p.adjust(P_score_beyond_climate, "BH"),
         P_climate_beyond_score_BH = p.adjust(P_climate_beyond_score, "BH"),
         trmt = factor(trmt, levels = trmt_order)) |>
  arrange(trmt)
bench_models
table(bench_models$best_model)
bench_models |> summarise(score_adds = sum(P_score_beyond_climate_BH < 0.05),
                          climate_adds = sum(P_climate_beyond_score_BH < 0.05))
save_table(bench_models, "tableS8b_score_vs_climate_model_comparison")

bench_tests <- bench_acc |>
  group_by(trmt) |>
  group_modify(function(s, k) {
    m_c  <- glm(cbind(alive, n - alive) ~ cPC1 + cPC2 + cPC3, quasibinomial, data = s)
    m_cs <- glm(cbind(alive, n - alive) ~ cPC1 + cPC2 + cPC3 + polygenicscore_continuous, quasibinomial, data = s)
    m_r  <- glm(cbind(alive, n - alive) ~ pgs_clim_resid, quasibinomial, data = s)
    r2 <- function(v) summary(lm(as.formula(paste("prop_surv ~", v)), data = s))$r.squared
    data.frame(P_score_beyond_climatePCs = anova(m_c, m_cs, test = "F")$`Pr(>F)`[2],
               P_climate_independent_score = summary(m_r)$coefficients[2, 4],
               R2_lm_score = r2("polygenicscore_continuous"), R2_lm_latitude = r2("latitude"),
               R2_lm_best_bioclim_insample = max(sapply(bio_names, r2)))   # in-sample; best of 19
  }) |> ungroup() |>
  mutate(P_score_beyond_climatePCs_BH = p.adjust(P_score_beyond_climatePCs, "BH"),
         P_climate_independent_score_BH = p.adjust(P_climate_independent_score, "BH"))
bench_cv |> group_by(predictor) |> summarise(mean_cv_dev_explained = mean(cv_deviance_explained))
bench_tests
save_table(left_join(pivot_wider(dplyr::select(bench_cv, trmt, predictor, cv_deviance_explained),
                                 names_from = predictor, values_from = cv_deviance_explained),
                     bench_tests, by = "trmt"),
           "tableS8_genomic_vs_climate_benchmark")
save_table(bind_rows(mutate(bench_cv, trmt = as.character(trmt)),
                     mutate(rename(bench_mean, cv_deviance_explained = mean_cv), trmt = "Mean across treatments")) |>
             dplyr::select(trmt, predictor, cv_deviance_explained, ci_low, ci_high),
           "tableS8c_benchmark_bootstrap_CIs")

bench_cols <- c("Adaptation score" = "#016937", "Latitude" = "grey60", "Climatic distance to garden" = "#B15928",
                "Best single BioClim" = "#6BAED6", "Climate PCs 1-3" = "#08519C", "Genomic PCs 1-3" = "#9E9AC8",
                "Adaptation score + climate PCs" = "black")
## Fig. S8 layout. A: the original view (each predictor across the precipitation gradient, lines connect
## treatments). B: mean across treatments with 95% bootstrap CIs. C: paired difference, each predictor minus the
## adaptation score (score = 0 baseline; negative = score predicts better; bars excluding 0 = significant difference).
## Two alternatives are also saved: A with CIs (figS8_alt_lines_with_CIs) and the dot-plot version (figS8_alt_dotplot).
bench_plot <- bench_cv |>
  mutate(trmt = factor(trmt, levels = trmt_order), predictor = factor(predictor, levels = names(bench_cols)))
figS8A <- ggplot(bench_plot, aes(x = trmt, y = 100 * cv_deviance_explained, colour = predictor, group = predictor)) +
  geom_hline(yintercept = 0, colour = "grey80") +
  geom_line(linewidth = 0.4) +
  geom_point(shape = 16, size = 1.6) +
  scale_colour_manual(values = bench_cols, name = NULL) +
  labs(x = NULL, y = "Survival deviance explained in\nheld-out accessions (%, 10-fold CV)") +
  theme_cowplot(font_size = 8) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "right")
figS8B <- bench_mean |>
  mutate(predictor = factor(predictor, levels = rev(names(bench_cols)))) |>
  ggplot(aes(x = predictor, y = 100 * mean_cv, colour = predictor)) +
  geom_hline(yintercept = 0, colour = "grey80") +
  geom_linerange(aes(ymin = 100 * ci_low, ymax = 100 * ci_high), linewidth = 0.5) +
  geom_point(shape = 16, size = 2) +
  scale_colour_manual(values = bench_cols, guide = "none") +
  coord_flip() +
  labs(x = NULL, y = "Mean across treatments (%, 95% CI)") +
  theme_cowplot(font_size = 8)
figS8C <- bench_diff |>
  filter(trmt == "Mean across treatments") |>
  mutate(predictor = factor(predictor, levels = rev(names(bench_cols)))) |>
  ggplot(aes(x = predictor, y = 100 * diff, colour = predictor)) +
  geom_hline(yintercept = 0, colour = "grey50", linetype = "dashed") +
  geom_linerange(aes(ymin = 100 * diff_low, ymax = 100 * diff_high), linewidth = 0.5) +
  geom_point(shape = 16, size = 2) +
  scale_colour_manual(values = bench_cols, guide = "none") +
  coord_flip() +
  labs(x = NULL, y = "Predictor minus adaptation score\n(% points, mean across treatments, 95% CI)") +
  theme_cowplot(font_size = 8)
figS8 <- plot_grid(figS8A, plot_grid(figS8B, figS8C, ncol = 2, labels = c("B", "C"), label_size = 10),
                   ncol = 1, rel_heights = c(1.1, 1), labels = c("A", ""), label_size = 10)
figS8
save_plot(paste0(mypath, "figs/figS8_genomic_vs_climate_benchmark.pdf"), figS8, base_width = 7.5, base_height = 6.5)

# alternative 1: the original view with 95% bootstrap CIs (dodged so bars do not overlap)
figS8_alt_lines <- ggplot(bench_plot, aes(x = trmt, y = 100 * cv_deviance_explained, colour = predictor, group = predictor)) +
  geom_hline(yintercept = 0, colour = "grey80") +
  geom_line(linewidth = 0.3, position = position_dodge(width = 0.6), alpha = 0.6) +
  geom_linerange(aes(ymin = 100 * ci_low, ymax = 100 * ci_high), linewidth = 0.3, position = position_dodge(width = 0.6)) +
  geom_point(shape = 16, size = 1.3, position = position_dodge(width = 0.6)) +
  scale_colour_manual(values = bench_cols, name = NULL) +
  labs(x = NULL, y = "Survival deviance explained in\nheld-out accessions (%, 10-fold CV; bars = 95% CI)") +
  theme_cowplot(font_size = 8) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "right")
save_plot(paste0(mypath, "figs/figS8_alt_lines_with_CIs.pdf"), figS8_alt_lines, base_width = 7.5, base_height = 3.8)

# alternative 2: dot plot by treatment with CIs, plus the mean panel
dodge <- position_dodge(width = 0.75)
figS8_alt_dots <- bench_plot |>
  mutate(trmt = factor(trmt, levels = rev(trmt_order)), predictor = factor(predictor, levels = rev(names(bench_cols)))) |>
  ggplot(aes(x = trmt, y = 100 * cv_deviance_explained, colour = predictor)) +
  geom_hline(yintercept = 0, colour = "grey80") +
  geom_linerange(aes(ymin = 100 * ci_low, ymax = 100 * ci_high), position = dodge, linewidth = 0.35) +
  geom_point(shape = 16, size = 1.2, position = dodge) +
  scale_colour_manual(values = bench_cols, breaks = names(bench_cols), name = NULL) +
  coord_flip() +
  labs(x = NULL, y = "Survival deviance explained in held-out accessions\n(%, 10-fold CV; bars = 95% bootstrap CI)") +
  theme_cowplot(font_size = 8) + theme(legend.position = "bottom")
save_plot(paste0(mypath, "figs/figS8_alt_dotplot.pdf"),
          plot_grid(figS8_alt_dots, figS8B, ncol = 2, rel_widths = c(1.4, 1), labels = c("A", "B"), label_size = 10),
          base_width = 7.5, base_height = 7)


#####*********************************************************************######
#### Figure S17 + Table S3b: where the synthetic populations come from and the climate they span ####
## A: one map per synthetic population (members coloured, all other accessions in grey) on annual
##    precipitation (WorldClim 2.1 bio12, the same background as Fig. 2A), plus a map of how many
##    populations each accession belongs to.
## B: climate space. Growing-season (Nov-May) precipitation (WorldClim normals, as in Fig. S5) against
##    year-to-year variability of growing-season rainfall (mean CV of monthly Nov-May precipitation across
##    years, TerraClimate, as in Fig. 1D and Table S1). Grey = all 1001 Genomes accessions with climate data;
##    dashed lines = total water each treatment received during the experiment.
## Table S3b: geographic and climatic range of each population (WorldClim 2.1 rasters extracted at each
##    accession's coordinates, so the garden can be described with the same source).
## Inputs: data-external/worldclim/wc2.1_2.5m_bio_{1,12,15}.tif (copied from the lab Drive),
##         data-external/climate_and_phenotype_dataset.csv, data-external/2029gcvprec.tsv
library(terra)
wc_dir <- paste0(mypath, "data-external/worldclim/")
map_ext <- c(-27, 90, 12, 66)                       # Eurasia, North Africa and Cape Verde (Cvi-0); 3 US accessions fall outside
garden_lonlat <- c(-122.179, 37.428)
pop_order <- c("edge", "high polygenic score", "low polygenic score", "low mutation load", "high mutation load")
pop_lab <- c("edge" = "Edge", "high polygenic score" = "High adaptation score",
             "low polygenic score" = "Low adaptation score", "low mutation load" = "Low mutation load",
             "high mutation load" = "High mutation load")

# population membership (an accession can belong to more than one population)
membership <- d2 |> distinct(id, hyp)
n_pops <- membership |> count(id, name = "n_pops")
table(n_pops$n_pops)
geo <- d1 |> dplyr::select(id, latitude, longitude) |> left_join(n_pops, by = "id")
off_map <- geo |> filter(longitude < map_ext[1] | longitude > map_ext[2] | latitude < map_ext[3] | latitude > map_ext[4])
off_map |> left_join(membership, by = "id")          # accessions outside the map window (3 from the US)

# background: annual precipitation, coarsened 4x for plotting, capped at 2000 mm as in Fig. 2A
bio12_df <- rast(paste0(wc_dir, "wc2.1_2.5m_bio_12.tif")) |>
  crop(ext(map_ext)) |> aggregate(fact = 4, fun = "mean", na.rm = TRUE) |>
  as.data.frame(xy = TRUE) |> setNames(c("x", "y", "bio12")) |>
  mutate(bio12 = pmin(bio12, 2000))

## A: maps
panel_levels <- c(unname(pop_lab), "All accessions")
pts <- bind_rows(
  lapply(pop_order, function(p) geo |>
           mutate(panel = pop_lab[[p]],
                  group = ifelse(id %in% membership$id[membership$hyp == p], pop_lab[[p]], "Other accessions"))),
  geo |> mutate(panel = "All accessions", group = paste0("In ", n_pops, " population", ifelse(n_pops > 1, "s", "")))
) |>
  mutate(panel = factor(panel, levels = panel_levels),
         other = group == "Other accessions") |>
  arrange(panel, desc(other))                         # members drawn on top
npop_cols <- c("In 1 population" = "grey45", "In 2 populations" = "#E7298A", "In 3 populations" = "black")
pt_cols <- c(setNames(hyp_cols[pop_order], pop_lab[pop_order]), npop_cols, "Other accessions" = "grey75")
panel_n <- pts |> filter(!other) |> count(panel)
panel_titles <- setNames(paste0(panel_n$panel, " (n = ", panel_n$n, ")"), panel_n$panel)
cvi_id <- d1$id[d1$name == "Cvi-0"]                 # the only accession from the Cape Verde islands
cvi_lab <- filter(pts, id == cvi_id, !other)          # labelled in the panels where it is a member
figS17A <- ggplot() +
  geom_raster(data = bio12_df, aes(x = x, y = y, fill = bio12)) +
  scale_fill_gradientn(colours = brewer.pal(9, "Blues"), name = "Annual precipitation (mm)",
                       limits = c(0, 2000), breaks = c(0, 500, 1000, 1500, 2000)) +
  geom_point(data = pts, aes(x = longitude, y = latitude, colour = group, size = other), shape = 16) +
  scale_size_manual(values = c(`FALSE` = 1.4, `TRUE` = 0.6), guide = "none") +
  scale_colour_manual(values = pt_cols, breaks = c(names(npop_cols)), name = NULL) +
  geom_text(data = cvi_lab, aes(x = longitude, y = latitude, label = "Cvi-0 (Cape Verde)"),
            hjust = 0, nudge_x = 1.5, size = 2.4) +
  facet_wrap(~panel, ncol = 2, labeller = as_labeller(panel_titles)) +
  coord_quickmap(xlim = map_ext[1:2], ylim = map_ext[3:4], expand = FALSE) +
  labs(x = NULL, y = NULL) +
  theme_minimal(base_size = 9) +
  theme(panel.grid = element_blank(), axis.text = element_blank(),
        strip.text = element_text(face = "bold", hjust = 0),
        legend.position = "bottom", legend.key.width = unit(1.2, "cm"))

## B: climate space
clim_gs <- read.csv(paste0(mypath, "data-external/climate_and_phenotype_dataset.csv")) |>
  dplyr::select(id, paste0("prec", 1:12)) |>
  mutate(id = as.character(id)) |> distinct(id, .keep_all = TRUE)
clim_gs$gs_precip <- rowSums(clim_gs[, paste0("prec", c(11, 12, 1:5))])
cv_lines <- readLines(paste0(mypath, "data-external/2029gcvprec.tsv"))[-1]   # read line by line (country names contain spaces)
cv_fields <- strsplit(cv_lines, " ")
cv_gs <- data.frame(id = as.character(as.integer(vapply(cv_fields, `[`, "", 1))),
                    t(vapply(cv_fields, function(f) suppressWarnings(as.numeric(tail(f, 12))), numeric(12))))
names(cv_gs) <- c("id", paste0("cvprec", 1:12))
cv_gs <- cv_gs[!duplicated(cv_gs$id), ]
cv_gs$gs_cv <- rowMeans(cv_gs[, paste0("cvprec", c(11, 12, 1:5))], na.rm = TRUE)
clim_space <- inner_join(dplyr::select(clim_gs, id, gs_precip), dplyr::select(cv_gs, id, gs_cv), by = "id") |>
  filter(!is.na(gs_precip), !is.na(gs_cv))
ours <- membership |> inner_join(clim_space, by = "id") |>
  mutate(population = factor(pop_lab[hyp], levels = unname(pop_lab)))
# treatment totals (from the Fig. S5 section); treatments with the same total share one line
trmt_lines <- trmt_stats |> mutate(key = round(total_mm)) |> group_by(key) |>
  summarise(x = mean(total_mm), n = n(),
            label = ifelse(n() == 1, treatment[1], sub(".* ", "", treatment[1])), .groups = "drop") |>
  mutate(label = ifelse(label == "Biweekly max", "", label))   # 1,311 mm, too close to the 1,431 mm "max" line to label
figS17B <- ggplot() +
  geom_point(data = clim_space, aes(gs_precip, gs_cv), colour = "grey85", size = 0.6, shape = 16) +
  geom_vline(data = trmt_lines, aes(xintercept = x), linetype = "dashed", colour = "#08306b", linewidth = 0.3) +
  geom_text(data = trmt_lines, aes(x = x, y = Inf, label = label), angle = 90, hjust = 1.05, vjust = -0.4,
            size = 2.5, colour = "#08306b") +
  geom_point(data = ours, aes(gs_precip, gs_cv, colour = population), size = 1.2, alpha = 0.8, shape = 16) +
  geom_text(data = filter(ours, id == cvi_id), aes(gs_precip, gs_cv, label = "Cvi-0"),
            hjust = 0, nudge_x = 0.04, size = 2.4) +
  scale_colour_manual(values = setNames(hyp_cols[pop_order], pop_lab[pop_order]), name = NULL) +
  scale_x_log10(breaks = c(50, 100, 200, 400, 800, 1600)) +
  scale_y_log10(breaks = c(40, 60, 80, 100, 150, 200)) +
  labs(x = "Growing-season (Nov-May) precipitation, mm (log scale)",
       y = "Year-to-year CV of growing-season\nmonthly precipitation (%, log scale)") +
  theme_classic(base_size = 9) + theme(legend.position = "right")

figS17 <- plot_grid(figS17A, figS17B, ncol = 1, rel_heights = c(3, 1.25), labels = c("A", "B"), label_size = 11)
ggsave(paste0(mypath, "figs/figS17_population_maps_and_climate_space.pdf"), figS17, width = 7.5, height = 10.5)

## Table S3b: geographic and climatic range of each population
wc3 <- rast(paste0(wc_dir, "wc2.1_2.5m_bio_", c(1, 12, 15), ".tif")); names(wc3) <- c("bio1", "bio12", "bio15")
acc_wc <- data.frame(id = d1$id, terra::extract(wc3, as.matrix(d1[, c("longitude", "latitude")])))
garden_wc <- terra::extract(wc3, matrix(garden_lonlat, nrow = 1))
acc_clim <- d1 |>
  dplyr::select(id, country, latitude, longitude, polygenicscore_continuous, mutation_load) |>
  left_join(acc_wc, by = "id") |>
  left_join(dplyr::select(clim_space, id, gs_precip, gs_cv), by = "id") |>
  left_join(n_pops, by = "id")
colSums(is.na(acc_clim))                              # coastal accessions can fall in an NA raster cell
mr <- function(x, d = 0) {                            # "median (min-max)"
  x <- x[!is.na(x)]
  sprintf(paste0("%.", d, "f (%.", d, "f-%.", d, "f)"), median(x), min(x), max(x))
}
summ <- function(s, label) data.frame(
  population = label,
  n_accessions = nrow(s),
  n_shared_with_other_populations = sum(s$n_pops > 1),
  n_countries = n_distinct(s$country),
  latitude = mr(s$latitude, 1), longitude = mr(s$longitude, 1),
  annual_precipitation_mm = mr(s$bio12),
  growing_season_precipitation_mm = mr(s$gs_precip),
  growing_season_cv_pct = mr(s$gs_cv),
  precipitation_seasonality_bio15 = mr(s$bio15),
  mean_annual_temperature_C = mr(s$bio1, 1),
  adaptation_score_mean = mean(s$polygenicscore_continuous),
  mutation_load_mean = mean(s$mutation_load))
tableS3b <- bind_rows(
  lapply(pop_order, function(p) summ(filter(acc_clim, id %in% membership$id[membership$hyp == p]), pop_lab[[p]])),
  summ(acc_clim, "All 245 accessions"),
  data.frame(population = "Common garden (Stanford, CA)",
             latitude = sprintf("%.1f", garden_lonlat[2]), longitude = sprintf("%.1f", garden_lonlat[1]),
             annual_precipitation_mm = sprintf("%.0f", garden_wc$bio12),
             growing_season_precipitation_mm = sprintf("%.0f-%.0f (treatments, Dec-Apr)",
                                                       min(trmt_stats$total_mm), max(trmt_stats$total_mm)),
             precipitation_seasonality_bio15 = sprintf("%.0f", garden_wc$bio15),
             mean_annual_temperature_C = sprintf("%.1f", garden_wc$bio1)))
tableS3b
save_table(tableS3b, "tableS3b_population_geography_and_climate")


#####*********************************************************************######
#####*********************************************************************######
#### SUPPLEMENTARY TABLES ####

## Table S3a (pi diversity), S12 (accession overlap) and S13 (census validation) are not generated here;
## Table S3b (geography and climate of each population) is written with Fig. S17 above.

#### Table S2: accessions in each synthetic population ####
## One row per accession; accessions belonging to more than one population list all of them.
pop_names <- c("high polygenic score" = "High adaptation score", "low polygenic score" = "Low adaptation score",
               "low mutation load" = "Low mutation load", "high mutation load" = "High mutation load", "edge" = "Edge")
acc_pops_long <- d2 |>                                # one row per accession x population (for Table S12)
  distinct(id = as.character(id), hyp) |>
  mutate(hyp = factor(pop_names[hyp], levels = unname(pop_names))) |>
  arrange(hyp)
acc_pops <- d2 |>
  distinct(id = as.character(id), hyp) |>
  mutate(hyp = factor(pop_names[hyp], levels = unname(pop_names))) |>
  arrange(hyp) |>
  group_by(id) |>
  summarise(first_pop = min(as.integer(hyp)), populations = paste(hyp, collapse = "; "), .groups = "drop")
tableS2 <- d1 |>
  inner_join(acc_pops, by = "id") |>
  arrange(first_pop, populations, latitude) |>
  transmute(populations, accession_id = id, name, country,
            latitude = sprintf("%.2f", latitude), longitude = sprintf("%.2f", longitude),   # 2 decimals (kept as text)
            adaptation_score = polygenicscore_continuous, mutation_load_coding_pN_pS = mutation_load)
table(acc_pops$populations)   # accessions per population combination
save_table(tableS2, "tableS2_accessions_by_population")

#### Table S12: overlap between synthetic populations ####
## Number of accessions shared by each pair of populations (diagonal = population size), plus the number found
## only in that population. Accessions in more than one population were planted in each of them (Methods 2).
pop_sets <- split(as.character(acc_pops_long$id), acc_pops_long$hyp)
tableS12 <- data.frame(population = names(pop_sets),
                       t(sapply(pop_sets, function(a) sapply(pop_sets, function(b) length(intersect(a, b))))),
                       only_this_population = sapply(names(pop_sets), function(p)
                         sum(!pop_sets[[p]] %in% unlist(pop_sets[names(pop_sets) != p]))),
                       check.names = FALSE, row.names = NULL)
tableS12
save_table(tableS12, "tableS12_population_overlap")

#### Table S4: flowering time, siliques and survival by treatment ####
## Means across plants with SE across tray means (tray = unit of replication); medians with interquartile
## range (first-third quartile) across plants. Siliques per planted individual (dead plants = 0); flowering
## time for plants that flowered.
med_iqr <- function(x) {
  x <- x[!is.na(x)]; q <- quantile(x, c(0.25, 0.5, 0.75))
  sprintf("%s (%s-%s)", signif(q[2], 3), signif(q[1], 3), signif(q[3], 3))
}
se <- function(x) { x <- x[!is.na(x)]; sd(x) / sqrt(length(x)) }
tray_means <- d2 |>
  group_by(trmt, tray) |>
  summarise(surv = mean(surv), sil = mean(sil0), ft = mean(ft, na.rm = TRUE), .groups = "drop")
tableS4 <- d2 |>
  group_by(trmt) |>
  summarise(n_plants = n(), n_trays = n_distinct(tray),
            survival_pct = 100 * mean(surv),
            siliques_mean = mean(sil0), siliques_median_IQR = med_iqr(sil0),
            flowering_time_mean = mean(ft, na.rm = TRUE), flowering_time_median_IQR = med_iqr(ft),
            .groups = "drop") |>
  left_join(tray_means |> group_by(trmt) |>
              summarise(survival_pct_SE = 100 * se(surv), siliques_SE = se(sil), flowering_time_SE = se(ft)),
            by = "trmt") |>
  dplyr::select(trmt, n_plants, n_trays, survival_pct, survival_pct_SE,
                siliques_mean, siliques_SE, siliques_median_IQR,
                flowering_time_mean, flowering_time_SE, flowering_time_median_IQR)
tableS4
save_table(tableS4, "tableS4_summary_by_treatment")

#### Table S5: variance partitioning (MCMCglmm), frequency x abundance + design effects ####
## Fitted to Dataset_2; all variance components are reported, including tray, zone and position.
run_mcmc <- FALSE   # slow (~minutes-hours); set TRUE to refit
if (run_mcmc) {
  library(MCMCglmm)
  mc <- d2 |> filter(!is.na(frequency_discrete)) |>
    mutate(across(c(frequency_discrete, abundance_discrete, rw, cl, tray, zone), as.factor),
           obs = factor(seq_len(n()))) |> as.data.frame()
  prior_s <- list(R = list(V = 1, fix = 1), G = setNames(rep(list(list(V = 1, nu = 0.002)), 7), paste0("G", 1:7)))
  m_surv <- MCMCglmm(surv ~ 1, random = ~ frequency_discrete + abundance_discrete + frequency_discrete:abundance_discrete +
                       rw + cl + tray + zone, family = "categorical", data = mc, prior = prior_s,
                     nitt = 13000, burnin = 3000, thin = 10, verbose = FALSE)
  # silique model: Poisson needs whole counts, so the single non-integer entry (sil = 0.1, a data-entry error,
  # also excluded in Figure1.R) is dropped; residual variance fixed at 1 with an observation-level random effect
  mc_sil <- filter(mc, sil0 == round(sil0)) |> droplevels()
  prior_f <- list(R = list(V = 1, fix = 1), G = setNames(rep(list(list(V = 1, nu = 0.002)), 8), paste0("G", 1:8)))
  m_sil <- MCMCglmm(sil0 ~ 1, random = ~ frequency_discrete + abundance_discrete + frequency_discrete:abundance_discrete +
                      rw + cl + tray + zone + obs, family = "poisson", data = mc_sil, prior = prior_f,
                    nitt = 13000, burnin = 3000, thin = 10, verbose = FALSE)
  pve_table <- function(m, fitness, extra_resid = 0) {
    v <- m$VCV; tot <- rowSums(v) + extra_resid
    pve <- v / tot
    data.frame(fitness = fitness, component = colnames(v), variance = colMeans(v),
               PVE_mean = colMeans(pve), PVE_low95 = coda::HPDinterval(coda::as.mcmc(pve))[, 1],
               PVE_high95 = coda::HPDinterval(coda::as.mcmc(pve))[, 2])
  }
  tableS5 <- bind_rows(pve_table(m_surv, "survival", extra_resid = pi^2 / 3),   # logit residual on latent scale
                       pve_table(m_sil, "silique number"))
  save_table(tableS5, "tableS5_variance_partitioning_mcmcglmm")
}

#### Table S6 (per-treatment part): population comparisons ####
## Main: tray-level models across treatments (Figure2.R -> fig2B_tray_level_model_across_treatments.csv;
## siliques -> figS13_tray_level_silique_model.csv). Per-treatment (descriptive): tray-mean Wilcoxon and
## tray-level quasibinomial / quasipoisson per treatment, for survival and siliques.
tableS6 <- bind_rows(lapply(names(pairs), function(pr) {
  bind_rows(lapply(trmt_order, function(t) {
    s <- trays |> filter(trmt == t, hyp %in% pairs[[pr]]) |> mutate(hyp = factor(hyp, levels = rev(pairs[[pr]])))
    a <- s$hyp == pairs[[pr]][1]
    ws <- suppressWarnings(wilcox.test(s$tray_surv[a], s$tray_surv[!a]))
    wf <- suppressWarnings(wilcox.test(s$tray_sil[a], s$tray_sil[!a]))
    gs <- summary(glm(cbind(alive, n - alive) ~ hyp, quasibinomial, data = s))$coefficients[2, ]
    gf <- summary(glm(sil_total ~ hyp + offset(log(n)), quasipoisson, data = s))$coefficients[2, ]
    data.frame(pair = pr, trmt = t, n_trays = paste(sum(a), "vs", sum(!a)),
               surv_1 = mean(s$tray_surv[a]), surv_2 = mean(s$tray_surv[!a]),
               surv_wilcox_W = unname(ws$statistic), surv_wilcox_P = ws$p.value,
               surv_log_odds = gs[[1]], surv_glm_P = gs[[4]],
               sil_1 = mean(s$tray_sil[a]), sil_2 = mean(s$tray_sil[!a]),
               sil_wilcox_W = unname(wf$statistic), sil_wilcox_P = wf$p.value,
               sil_log_ratio = gf[[1]], sil_glm_P = gf[[4]])
  }))
})) |>
  group_by(pair) |>
  mutate(across(c(surv_wilcox_P, surv_glm_P, sil_wilcox_P, sil_glm_P), ~ p.adjust(.x, "BH"), .names = "{.col}_BH")) |>
  ungroup()
tableS6
save_table(tableS6, "tableS6_population_comparisons_per_treatment")

#### Table S7 is written by Figure2.R (fig2EF_binomial_glm_by_treatment.csv); per-treatment silique models are
#### written above with Fig. S15 (figS15_adaptation_score_by_treatment..., figS15_mutation_load_by_treatment...) ####

#### Table S11: annotation classes in the coding pN/pS ####
## Matches the classes summed in <drive>/scripts/get_realtive_dnds.R (all_nsyn_count) and the synonymous count.
tableS11 <- data.frame(
  class = c(rep("Nonsynonymous (numerator; 236,090 variant sites)", 15),
            rep("Synonymous (denominator; 222,526 variant sites)", 2)),
  SnpEff_annotation = c("missense_variant", "missense_variant&splice_region_variant", "stop_gained",
                        "stop_gained&splice_region_variant", "stop_lost", "stop_lost&splice_region_variant",
                        "start_lost", "start_lost&splice_region_variant", "frameshift_variant",
                        "splice_acceptor_variant&intron_variant", "splice_donor_variant&intron_variant",
                        "splice_region_variant", "splice_region_variant&intron_variant",
                        "splice_region_variant&synonymous_variant", "splice_region_variant&non_coding_transcript_exon_variant",
                        "synonymous_variant", "stop_retained_variant"))
save_table(tableS11, "tableS11_pnps_annotation_classes")

#### Additional table (not in the supplement): home climate (BioClim) vs fitness by treatment ####
## Survival: quasibinomial on accession counts; siliques: quasipoisson on totals + offset(log n).
## Predictors standardized (effect per SD). R2 = proportion of deviance explained.
bio_vars <- c(bio1 = "Mean annual temperature", bio12 = "Annual precipitation",
              bio15 = "Precipitation seasonality", bio16 = "Precipitation of wettest quarter")
acc_bio <- acc |> left_join(dplyr::select(clim, id, all_of(names(bio_vars))), by = "id")
table_add_bioclim <- bind_rows(lapply(names(bio_vars), function(b) {
  acc_bio |> filter(!is.na(.data[[b]])) |> group_by(trmt) |>
    group_modify(function(s, k) {
      s$x <- as.numeric(scale(s[[b]]))
      fs <- glm(cbind(alive, n - alive) ~ x, quasibinomial, data = s)
      ff <- glm(sil_total ~ x + offset(log(n)), quasipoisson, data = s)
      bind_rows(
        data.frame(response = "survival", estimate = coef(fs)[["x"]], P = summary(fs)$coefficients["x", 4],
                   R2 = 1 - fs$deviance / fs$null.deviance),
        data.frame(response = "siliques", estimate = coef(ff)[["x"]], P = summary(ff)$coefficients["x", 4],
                   R2 = 1 - ff$deviance / ff$null.deviance))
    }) |> ungroup() |> mutate(predictor = b, predictor_name = bio_vars[[b]])
})) |>
  group_by(predictor, response) |> mutate(P_BH = p.adjust(P, "BH")) |> ungroup()
table_add_bioclim
save_table(table_add_bioclim, "additional_bioclim_by_treatment")
