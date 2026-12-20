# =============================================================================
# analysis.R — Run the full analysis pipeline and save results for the reports
#
# Usage (from the project root):   Rscript R/analysis.R
#
# Steps: 00 setup -> 01 prepare -> 02 explore -> 03 models -> 04 diagnostics
#        -> 05 sensitivity -> output/results/results.rds (+ figures/*.png)
# Every Quarto report in reports/ loads results.rds, so all reports show the
# same numbers. Re-run this script whenever the data or code change.
# =============================================================================

t0 <- Sys.time()
here::i_am("R/analysis.R")

source(here::here("R", "00_setup.R"))
for (step in c("01_prepare.R", "02_explore.R", "03_models.R", "04_diagnostics.R", "05_sensitivity.R")) {
  message("Running ", step, " ...")
  source(here::here("R", step))
}

results <- list(
  data        = list(colon = colon, colon_cc = colon_cc, colon_split = colon_split, colon_nodes = colon_nodes),
  data_checks = data_checks,
  explore     = explore,
  models      = models,
  dx          = dx,
  sens        = sens,
  meta        = list(
    created      = Sys.time(),
    seed         = SEED,
    r_version    = R.version.string,
    session_info = sessionInfo(),
    packages     = vapply(c("survival", "survminer", "gtsummary", "broom", "timeROC", "tidyverse"),
                          function(p) as.character(packageVersion(p)), character(1))
  )
)

out_file <- file.path(paths$results, "results.rds")
saveRDS(results, out_file)

message(sprintf("Saved %s (%.1f MB) in %.0f seconds.", out_file,
                file.size(out_file) / 1e6, as.numeric(difftime(Sys.time(), t0, units = "secs"))))
