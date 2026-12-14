# Helpers for saving tables with sensible significant figures.
# Sourced at the top of Figure1-4.R and Supplementary_figures.R.
#
# save_table(df, "name") writes tables/name.csv with:
#   - P values (columns named P, P_*, *_P, *_P_*, or "Pr(>|t|)") rounded to 2 significant figures
#   - other non-integer numbers rounded to 3 significant figures
#   - integers (counts, n, df) and text left unchanged
# Supplementary_tables.R then turns these CSVs into a formatted Word document.

is_p_column <- function(nm) {
  grepl("(^|_)P($|_)", nm) | grepl("^Pr\\(", nm) | grepl("p\\.value", nm, ignore.case = TRUE)
}

round_table <- function(df, digits = 3, p_digits = 2) {
  df <- as.data.frame(df, check.names = FALSE)
  for (j in seq_along(df)) {
    x <- df[[j]]
    if (!is.numeric(x)) next
    if (all(is.na(x) | x == round(x))) next              # integers: counts, n, df
    df[[j]] <- if (is_p_column(names(df)[j])) signif(x, p_digits) else signif(x, digits)
  }
  df
}

save_table <- function(df, name, digits = 3, p_digits = 2) {
  out <- round_table(df, digits, p_digits)
  write.csv(out, paste0(mypath, "tables/", name, ".csv"), row.names = FALSE)
  invisible(out)
}

# P values as text for Word: 0.36, 0.018, 0.0042, 1.6 x 10^-5 (Unicode superscripts)
format_p <- function(p, digits = 2) {
  sup <- c("0" = "⁰", "1" = "¹", "2" = "²", "3" = "³", "4" = "⁴", "5" = "⁵",
           "6" = "⁶", "7" = "⁷", "8" = "⁸", "9" = "⁹", "-" = "⁻")
  to_sup <- function(s) paste(sup[strsplit(s, "")[[1]]], collapse = "")
  vapply(p, function(v) {
    if (is.na(v)) return("")
    if (v <= 0) return("< 2.2 \u00d7 10\u207b\u00b9\u2076")
    if (v >= 0.001) return(format(signif(v, digits), scientific = FALSE, drop0trailing = TRUE))
    e <- floor(log10(v)); m <- signif(v / 10^e, digits)
    if (m >= 10) { m <- m / 10; e <- e + 1 }
    paste0(format(m, nsmall = digits - 1), " × 10", to_sup(as.character(e)))
  }, character(1))
}

# other numbers as text for Word: 3 significant figures, no scientific notation for ordinary values
format_num <- function(x, digits = 3) {
  vapply(x, function(v) {
    if (is.na(v)) return("")
    if (v == round(v) && abs(v) < 1e6) return(format(v, big.mark = ",", scientific = FALSE))
    if (abs(v) < 1e-3 || abs(v) >= 1e6) return(formatC(v, format = "e", digits = digits - 1))
    format(signif(v, digits), scientific = FALSE, drop0trailing = TRUE, big.mark = ",")
  }, character(1))
}
