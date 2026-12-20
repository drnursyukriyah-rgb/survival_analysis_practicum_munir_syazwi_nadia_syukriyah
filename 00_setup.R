# =============================================================================
# 00_setup.R — packages, options, paths, labels and formatting helpers
# DrPH Survival Analysis Group Assignment (resected Stage III colon cancer)
# Sourced first by R/analysis.R and by every report in reports/.
# =============================================================================

suppressPackageStartupMessages({
  library(tidyverse)
  library(here)
  library(survival)
  library(survminer)
  library(gtsummary)
  library(gt)
  library(broom)
  library(timeROC)
  library(patchwork)
})

# ---- Text encoding ----------------------------------------------------------
# Without a UTF-8 locale (e.g. R started from a bare shell) knitr writes
# characters such as en dashes as "<U+2013>". Switch to UTF-8 if needed.
if (!isTRUE(l10n_info()[["UTF-8"]])) {
  for (loc in c("en_US.UTF-8", "en_GB.UTF-8", "C.UTF-8", "English_United States.utf8")) {
    if (nzchar(suppressWarnings(Sys.setlocale("LC_CTYPE", loc)))) break
  }
}

# ---- Reproducibility --------------------------------------------------------
SEED <- 20261220
set.seed(SEED)
options(
  dplyr.summarise.inform = FALSE,
  scipen = 999,
  width = 100
)

# ---- Paths (all relative to the project root via here::here()) --------------
paths <- list(
  data_csv   = here("data", "colon_synthetic.csv"),
  dictionary = here("data", "data_dictionary.md"),
  output     = here("output"),
  figures    = here("output", "figures"),
  results    = here("output", "results")
)
dir.create(paths$figures, recursive = TRUE, showWarnings = FALSE)
dir.create(paths$results, recursive = TRUE, showWarnings = FALSE)

# ---- Study constants --------------------------------------------------------
DAYS_PER_YEAR  <- 365.25
AGE_CENTRE     <- 60     # age10 = (age - 60) / 10
SPLIT_YEARS    <- 2      # time split for node4 and obstruct
SURV_TIMES     <- c(1, 2, 5)  # landmark years for survival probabilities / AUC
ALPHA          <- 0.05

# ---- Variable labels (used by gtsummary via `label =`) ----------------------
var_labels <- list(
  rx          = "Treatment arm",
  sex         = "Sex",
  age         = "Age (years)",
  age10       = "Age (per 10 years, centred at 60)",
  obstruct    = "Colon obstructed by tumour",
  adhere      = "Tumour adherent to nearby organs",
  nodes       = "Number of positive lymph nodes",
  node4       = "More than 4 positive lymph nodes",
  differ      = "Tumour differentiation",
  extent      = "Extent of local spread",
  surg        = "Time from surgery to registration",
  time        = "Follow-up time (days)",
  years       = "Follow-up time (years)",
  vital       = "Vital status at last follow-up",
  node4_early = "> 4 positive nodes, 0-2 years",
  node4_late  = "> 4 positive nodes, > 2 years",
  obst_early  = "Obstruction, 0-2 years",
  obst_late   = "Obstruction, > 2 years"
)

# ---- Colours and plotting theme ---------------------------------------------
# Colour-blind-safe palette (Okabe-Ito) for the three treatment arms.
pal_rx <- c("Obs" = "#7F7F7F", "Lev" = "#E69F00", "Lev+5FU" = "#0072B2")
pal_2  <- c("#0072B2", "#D55E00")
pal_3  <- c("#009E73", "#E69F00", "#CC79A7")

theme_set(
  theme_minimal(base_size = 11) +
    theme(
      panel.grid.minor = element_blank(),
      plot.title.position = "plot",
      legend.position = "bottom"
    )
)

save_fig <- function(plot, name, width = 7, height = 5, dpi = 300) {
  file <- file.path(paths$figures, paste0(name, ".png"))
  ggplot2::ggsave(file, plot = plot, width = width, height = height, dpi = dpi, bg = "white")
  invisible(file)
}

# ---- Number formatting helpers ----------------------------------------------
fmt_num <- function(x, digits = 2) formatC(x, format = "f", digits = digits)

fmt_p <- function(p) gtsummary::style_pvalue(p, digits = 3)

fmt_hr <- function(est, lo, hi, digits = 2) {
  sprintf("%s (%s-%s)", fmt_num(est, digits), fmt_num(lo, digits), fmt_num(hi, digits))
}

# Median survival with 95% CI; "Not reached" when S(t) stays above 0.5,
# "NE" for a CI limit that cannot be estimated.
fmt_median <- function(med, lo, hi, digits = 2) {
  f <- function(v) ifelse(is.na(v), "NE", fmt_num(v, digits))
  ifelse(is.na(med), "Not reached", sprintf("%s (%s-%s)", f(med), f(lo), f(hi)))
}

fmt_pct <- function(x, digits = 1) paste0(fmt_num(100 * x, digits), "%")
