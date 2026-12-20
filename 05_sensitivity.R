# =============================================================================
# 05_sensitivity.R — Sensitivity analyses for the treatment effect:
#   S1  continuous `nodes` in place of `node4` (linear and log2 forms)
#   S2  handling of missing `differ` (drop differ; "Unknown" category/stratum)
# (The planned exclusion of node4/nodes discrepancies is not needed: there are none.)
# Requires 00_setup.R, 01_prepare.R and 03_models.R (objects `models`, `tidy_hr`, `lrt`).
#
# Creates the list `sens` and PNGs in output/figures/.
# =============================================================================

sens <- list()

# ---- S1. nodes instead of node4 (complete cases on differ and nodes) --------
colon_nodes <- colon_nodes |> mutate(log2_nodes = log2(nodes))

# Functional form of nodes: martingale residuals from Model 1 without node4
m1_nonode <- coxph(Surv(years, status) ~ rx + age10 + sex + obstruct + adhere + differ + extent + surg,
                   data = colon_nodes)
sens$fig_nodes_form <- tibble(nodes = colon_nodes$nodes, res = residuals(m1_nonode, type = "martingale")) |>
  ggplot(aes(nodes, res)) +
  geom_jitter(width = 0.15, alpha = 0.3, size = 0.8, colour = "#0072B2") +
  geom_smooth(method = "loess", formula = y ~ x, colour = "black") +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey40") +
  labs(title = "Functional form of positive node count",
       subtitle = "Martingale residuals of Model 1 without nodal status",
       x = "Number of positive lymph nodes", y = "Martingale residual")
save_fig(sens$fig_nodes_form, "nodes_functional_form", width = 7, height = 4.5)

f_base <- "rx + age10 + sex + obstruct + adhere + differ + extent + surg"
sens$m1_node4_nodes <- coxph(as.formula(paste("Surv(years, status) ~", f_base, "+ node4")), data = colon_nodes)
sens$m1_nodes_lin   <- coxph(as.formula(paste("Surv(years, status) ~", f_base, "+ nodes")), data = colon_nodes)
sens$m1_nodes_log   <- coxph(as.formula(paste("Surv(years, status) ~", f_base, "+ log2_nodes")), data = colon_nodes)
sens$m1_nodes_ns    <- coxph(as.formula(paste("Surv(years, status) ~", f_base, "+ splines::ns(nodes, df = 3)")),
                             data = colon_nodes)

sens$nodes_form <- tibble(
  model = c("node4 (binary, > 4)", "nodes (linear, per node)", "log2(nodes) (per doubling)", "ns(nodes, 3 df)"),
  AIC = c(AIC(sens$m1_node4_nodes), AIC(sens$m1_nodes_lin), AIC(sens$m1_nodes_log), AIC(sens$m1_nodes_ns))
) |>
  mutate(delta_AIC = AIC - min(AIC))
sens$nodes_nonlinear_test <- lrt(sens$m1_nodes_lin, sens$m1_nodes_ns) |>
  mutate(test = "Linear vs natural spline (3 df) for nodes", p_txt = fmt_p(p))

# Model 3 analogue with log2(nodes) (the time split is kept for obstruction)
split_nodes <- colon_split |>
  filter(!is.na(nodes)) |>
  mutate(log2_nodes = log2(nodes))
sens$m3_nodes_log <- coxph(
  Surv(tstart, years, status) ~ rx + age10 + sex + adhere + extent + surg + log2_nodes +
    obst_early + obst_late + strata(differ),
  data = split_nodes
)
sens$m3_nodes_lin <- update(sens$m3_nodes_log, . ~ . - log2_nodes + nodes)

# ---- S2. Missing differ -----------------------------------------------------
colon_u <- colon |>
  mutate(differ_u = forcats::fct_na_value_to_level(differ, level = "Unknown"))

sens$m1_no_differ <- coxph(Surv(years, status) ~ rx + age10 + sex + obstruct + adhere + node4 + extent + surg,
                           data = colon)
sens$m1_differ_u  <- coxph(Surv(years, status) ~ rx + age10 + sex + obstruct + adhere + node4 + differ_u +
                             extent + surg, data = colon_u)

split_u <- survSplit(Surv(years, status) ~ ., data = colon_u, cut = SPLIT_YEARS,
                     start = "tstart", episode = "epoch") |>
  mutate(node4_early = as.integer(node4_num == 1 & epoch == 1),
         node4_late  = as.integer(node4_num == 1 & epoch == 2),
         obst_early  = as.integer(obstruct_num == 1 & epoch == 1),
         obst_late   = as.integer(obstruct_num == 1 & epoch == 2))
sens$m3_differ_u <- coxph(
  Surv(tstart, years, status) ~ rx + age10 + sex + adhere + extent + surg +
    node4_early + node4_late + obst_early + obst_late + strata(differ_u),
  data = split_u
)

# ---- Summary: treatment effect across all analyses --------------------------
rx_row <- function(fit, analysis, group, n) {
  tidy_hr(fit) |>
    filter(term %in% c("rxLev", "rxLev+5FU")) |>
    transmute(group, analysis, n = n, events = fit$nevent,
              arm = sub("^rx", "", term), hr = estimate, lo = conf.low, hi = conf.high, hr_txt, p_txt)
}

sens$rx_summary <- bind_rows(
  rx_row(models$m1,           "Model 1 (main analysis)",                     "Main",      nrow(colon_cc)),
  rx_row(models$m3,           "Model 3 (final, main analysis)",              "Main",      nrow(colon_cc)),
  rx_row(sens$m1_node4_nodes, "Model 1, node4, nodes-complete sample",       "S1: nodes", nrow(colon_nodes)),
  rx_row(sens$m1_nodes_lin,   "Model 1, nodes (linear)",                     "S1: nodes", nrow(colon_nodes)),
  rx_row(sens$m1_nodes_log,   "Model 1, log2(nodes)",                        "S1: nodes", nrow(colon_nodes)),
  rx_row(sens$m3_nodes_log,   "Model 3, log2(nodes)",                        "S1: nodes", nrow(colon_nodes)),
  rx_row(sens$m1_no_differ,   "Model 1 without differ (all 900)",            "S2: differ", nrow(colon)),
  rx_row(sens$m1_differ_u,    "Model 1, differ + 'Unknown' (all 900)",       "S2: differ", nrow(colon)),
  rx_row(sens$m3_differ_u,    "Model 3, strata incl. 'Unknown' (all 900)",   "S2: differ", nrow(colon))
) |>
  mutate(analysis = factor(analysis, levels = rev(unique(analysis))))

sens$nodes_hr <- bind_rows(
  tidy_hr(sens$m1_nodes_lin) |> filter(term == "nodes") |> mutate(model = "Model 1, per additional node"),
  tidy_hr(sens$m1_nodes_log) |> filter(term == "log2_nodes") |> mutate(model = "Model 1, per doubling of nodes"),
  tidy_hr(sens$m3_nodes_log) |> filter(term == "log2_nodes") |> mutate(model = "Model 3, per doubling of nodes")
) |>
  select(model, hr_txt, p_txt)

sens$fig_forest <- ggplot(sens$rx_summary, aes(hr, analysis, colour = arm)) +
  geom_vline(xintercept = 1, linetype = "dashed", colour = "grey50") +
  geom_pointrange(aes(xmin = lo, xmax = hi), position = position_dodge(width = 0.5), size = 0.3) +
  scale_colour_manual(values = pal_rx[c("Lev", "Lev+5FU")], name = "vs Obs") +
  scale_x_log10(breaks = c(0.5, 0.6, 0.7, 0.8, 1, 1.25, 1.5)) +
  facet_grid(group ~ ., scales = "free_y", space = "free_y") +
  labs(title = "Adjusted hazard ratio for treatment across main and sensitivity analyses",
       x = "Adjusted hazard ratio vs observation (log scale, 95% CI)", y = NULL) +
  theme(strip.text.y = element_text(angle = 0))
save_fig(sens$fig_forest, "sensitivity_forest", width = 9, height = 5.5)

# ---- Console summary --------------------------------------------------------
print_sens <- function(s = sens) {
  show <- function(x) print(x, n = Inf, width = 140)
  cat("== Functional form of nodes (AIC, nodes-complete sample) ==\n"); show(s$nodes_form)
  show(s$nodes_nonlinear_test)
  cat("\n== HR for nodes ==\n"); show(s$nodes_hr)
  cat("\n== Treatment aHR across analyses ==\n")
  show(s$rx_summary |> select(group, analysis, n, events, arm, hr_txt, p_txt))
  invisible(s)
}
