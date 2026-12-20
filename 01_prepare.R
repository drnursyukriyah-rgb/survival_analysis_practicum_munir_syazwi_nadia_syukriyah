# =============================================================================
# 01_prepare.R — Read, check, derive and factor the data
# Requires R/00_setup.R to have been sourced.
#
# Creates:
#   colon_raw    raw CSV as read (never modified on disk)
#   colon        all patients, derived + factored variables (descriptives, KM)
#   colon_cc     complete cases on `differ` (all multivariable models)
#   colon_split  colon_cc split at 2 years (counting-process format, Model 3/3a)
#   colon_nodes  complete cases on `differ` and `nodes` (sensitivity analysis)
#   data_checks  list of data-quality results (printed by print_data_checks())
# =============================================================================

# ---- 1. Read ----------------------------------------------------------------
colon_raw <- readr::read_csv(
  paths$data_csv,
  col_types = readr::cols(
    id = "i", study = "i", rx = "c", sex = "i", age = "d", obstruct = "i",
    perfor = "i", adhere = "i", nodes = "d", status = "i", differ = "i",
    extent = "i", surg = "i", node4 = "i", time = "d", etype = "i"
  )
)

# ---- 2. Structural checks (stop on anything that would break the analysis) --
check_that <- function(ok, msg) if (!isTRUE(ok)) stop("Data check failed: ", msg, call. = FALSE)

is_01 <- function(x) all(x %in% c(0L, 1L))

check_that(all(colon_raw$etype == 2), "not all rows are death records (etype == 2)")
check_that(!anyDuplicated(colon_raw$id), "duplicate patient ids")
check_that(all(colon_raw$rx %in% c("Obs", "Lev", "Lev+5FU")), "unexpected rx values")
check_that(all(colon_raw$time > 0), "non-positive follow-up time")
check_that(all(!is.na(colon_raw$time) & !is.na(colon_raw$status)), "missing time or status")
check_that(all(vapply(colon_raw[c("sex", "obstruct", "adhere", "node4", "surg", "status")], is_01, logical(1))),
           "binary variable outside {0, 1}")
check_that(all(colon_raw$differ %in% c(1L, 2L, 3L, NA)), "differ outside {1, 2, 3, NA}")
check_that(all(colon_raw$extent %in% 1:4), "extent outside {1, 2, 3, 4}")

# ---- 3. Filter, drop unused variables, derive -------------------------------
colon <- colon_raw |>
  filter(etype == 2) |>
  select(-study, -perfor, -etype) |>
  mutate(
    years        = time / DAYS_PER_YEAR,
    age10        = (age - AGE_CENTRE) / 10,
    node4_num    = node4,      # numeric 0/1 copies for the time-split indicators
    obstruct_num = obstruct,
    rx       = factor(rx, levels = c("Obs", "Lev", "Lev+5FU")),
    sex      = factor(sex,      levels = 0:1, labels = c("Female", "Male")),
    obstruct = factor(obstruct, levels = 0:1, labels = c("No", "Yes")),
    adhere   = factor(adhere,   levels = 0:1, labels = c("No", "Yes")),
    node4    = factor(node4,    levels = 0:1, labels = c("0-4 nodes", "> 4 nodes")),
    differ   = factor(differ,   levels = 1:3, labels = c("Well", "Moderate", "Poor")),
    extent   = factor(
      case_when(extent %in% 1:2 ~ "1-2", extent == 3 ~ "3", extent == 4 ~ "4"),
      levels = c("1-2", "3", "4"),
      labels = c("Submucosa/muscle (1-2)", "Serosa (3)", "Contiguous structures (4)")
    ),
    surg     = factor(surg,     levels = 0:1, labels = c("Short", "Long")),
    vital    = factor(status,   levels = 0:1, labels = c("Censored (alive)", "Died"))
  ) |>
  relocate(id, rx, years, status, vital)

# ---- 4. Data-quality results ------------------------------------------------
# node4 should equal (nodes > 4) whenever nodes is recorded.
node4_discrepant <- colon |>
  filter(!is.na(nodes), node4_num != as.integer(nodes > 4)) |>
  select(id, rx, nodes, node4)

iqr_outliers <- function(x) {
  q <- quantile(x, c(0.25, 0.75), na.rm = TRUE)
  w <- 1.5 * diff(q)
  which(x < q[1] - w | x > q[2] + w)
}

data_checks <- list(
  n_raw            = nrow(colon_raw),
  n_death_records  = sum(colon_raw$etype == 2),
  n_events         = sum(colon$status == 1),
  n_censored       = sum(colon$status == 0),
  missing          = colon_raw |>
    summarise(across(everything(), ~ sum(is.na(.x)))) |>
    pivot_longer(everything(), names_to = "variable", values_to = "n_missing") |>
    mutate(pct_missing = 100 * n_missing / nrow(colon_raw)),
  missing_both     = sum(is.na(colon$nodes) & is.na(colon$differ)),
  ranges           = colon |>
    summarise(across(c(age, time, years, nodes),
                     list(min = ~ min(.x, na.rm = TRUE), max = ~ max(.x, na.rm = TRUE)))),
  age_implausible  = colon |> filter(age < 18 | age > 90) |> select(id, age),
  nodes_zero       = colon |> filter(nodes == 0) |> select(id, nodes, node4),
  outliers         = list(
    age   = colon[iqr_outliers(colon$age),   c("id", "age")],
    years = colon[iqr_outliers(colon$years), c("id", "years", "status")],
    nodes = colon[iqr_outliers(colon$nodes), c("id", "nodes")]
  ),
  node4_discrepant = node4_discrepant,
  extent_original  = table(colon_raw$extent, useNA = "ifany")
)

# ---- 5. Analysis sets -------------------------------------------------------
colon_cc <- colon |> filter(!is.na(differ))

colon_split <- survSplit(
  Surv(years, status) ~ ., data = colon_cc,
  cut = SPLIT_YEARS, start = "tstart", episode = "epoch"
) |>
  as_tibble() |>
  mutate(
    node4_early = as.integer(node4_num == 1 & epoch == 1),
    node4_late  = as.integer(node4_num == 1 & epoch == 2),
    obst_early  = as.integer(obstruct_num == 1 & epoch == 1),
    obst_late   = as.integer(obstruct_num == 1 & epoch == 2)
  )

colon_nodes <- colon_cc |> filter(!is.na(nodes))

check_that(sum(colon_split$status) == sum(colon_cc$status),
           "event count changed after survSplit")
check_that(nrow(colon_split) == nrow(colon_cc) + sum(colon_cc$years > SPLIT_YEARS),
           "unexpected number of rows after survSplit")

data_checks$analysis_sets <- tibble(
  set      = c("colon", "colon_cc", "colon_split", "colon_nodes"),
  purpose  = c("Descriptives, KM, log-rank, univariable",
               "Models 1, 2, 3a (complete cases on differ)",
               "Models 3a and 3 (split at 2 years; rows = person-periods)",
               "Sensitivity analysis with nodes"),
  rows     = c(nrow(colon), nrow(colon_cc), nrow(colon_split), nrow(colon_nodes)),
  patients = c(n_distinct(colon$id), n_distinct(colon_cc$id),
               n_distinct(colon_split$id), n_distinct(colon_nodes$id)),
  events   = c(sum(colon$status), sum(colon_cc$status),
               sum(colon_split$status), sum(colon_nodes$status))
)

# ---- 6. Printout for the Phase 1 checkpoint ---------------------------------
print_data_checks <- function(dc = data_checks) {
  cat("== Rows ==\n")
  cat(sprintf("Raw rows: %d | death records (etype == 2): %d | events: %d | censored: %d\n",
              dc$n_raw, dc$n_death_records, dc$n_events, dc$n_censored))
  cat("\n== Missing values (variables with any) ==\n")
  print(dc$missing |> filter(n_missing > 0))
  cat(sprintf("Missing both nodes and differ: %d\n", dc$missing_both))
  cat("\n== Ranges ==\n"); print(dc$ranges, width = 120)
  cat(sprintf("\nAge < 18 or > 90: %d | nodes == 0 (implausible in Stage III): %d\n",
              nrow(dc$age_implausible), nrow(dc$nodes_zero)))
  cat(sprintf("IQR outliers - age: %d | years: %d | nodes: %d\n",
              nrow(dc$outliers$age), nrow(dc$outliers$years), nrow(dc$outliers$nodes)))
  cat(sprintf("\n== node4 vs nodes > 4 discrepancies: %d ==\n", nrow(dc$node4_discrepant)))
  print(dc$node4_discrepant, n = Inf)
  cat("\n== Original extent coding ==\n"); print(dc$extent_original)
  cat("\n== Analysis sets ==\n"); print(dc$analysis_sets, width = 120)
  invisible(dc)
}
