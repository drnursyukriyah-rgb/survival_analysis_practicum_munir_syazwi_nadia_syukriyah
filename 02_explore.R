# =============================================================================
# 02_explore.R — Data quality tables, descriptive statistics, follow-up,
#                Kaplan-Meier estimates, log-rank tests and exploratory figures
# Requires R/00_setup.R and R/01_prepare.R to have been sourced.
#
# Creates the list `explore` (tables, estimates, fits) and PNGs in output/figures/.
# =============================================================================

explore <- list()

# ---- 1. Data quality --------------------------------------------------------
explore$missing <- data_checks$missing |>
  filter(n_missing > 0) |>
  mutate(variable = recode(variable, nodes = "nodes (number of positive nodes)",
                           differ = "differ (tumour differentiation)"))

explore$node4_check <- colon |>
  filter(!is.na(nodes)) |>
  count(node4, nodes_gt4 = if_else(nodes > 4, "nodes > 4", "nodes 0-4")) |>
  pivot_wider(names_from = nodes_gt4, values_from = n, values_fill = 0)

# ---- 2. Descriptive tables (gtsummary) --------------------------------------
desc_vars <- c("age", "time", "years", "nodes", "sex", "obstruct", "adhere",
               "node4", "differ", "extent", "surg")

desc_table <- function(data, by, include) {
  data |>
    select(all_of(c(by, include))) |>
    tbl_summary(
      by = all_of(by),
      type = all_continuous() ~ "continuous2",
      statistic = list(
        all_continuous() ~ c("{mean} ({sd})", "{median} ({p25}, {p75})"),
        all_categorical() ~ "{n} ({p}%)"
      ),
      digits = list(all_continuous() ~ 1, time ~ 0),
      label = var_labels[intersect(include, names(var_labels))],
      missing = "ifany",
      missing_text = "Missing"
    ) |>
    add_overall(last = FALSE) |>
    add_p(
      test = list(all_continuous() ~ "kruskal.test", all_categorical() ~ "chisq.test"),
      pvalue_fun = ~ style_pvalue(.x, digits = 3)
    ) |>
    modify_header(label ~ "**Characteristic**") |>
    bold_labels()
}

explore$tbl_by_rx     <- desc_table(colon, "rx",    c(desc_vars, "vital"))
explore$tbl_by_status <- desc_table(colon, "vital", c(desc_vars, "rx"))

# ---- 3. Kaplan-Meier fits ---------------------------------------------------
km_fit <- function(rhs, data = colon, reverse = FALSE) {
  lhs <- if (reverse) "Surv(years, 1 - status)" else "Surv(years, status)"
  survminer::surv_fit(as.formula(paste(lhs, "~", rhs)), data = data)
}

explore$fit <- list(
  overall  = km_fit("1"),
  rx       = km_fit("rx"),
  node4    = km_fit("node4"),
  obstruct = km_fit("obstruct"),
  differ   = km_fit("differ", data = colon_cc),
  fu_all   = km_fit("1",  reverse = TRUE),
  fu_rx    = km_fit("rx", reverse = TRUE)
)

# Median (95% CI) from a survfit object, one row per stratum
km_medians <- function(fit, group_label = "Overall") {
  tab <- summary(fit)$table
  if (is.null(dim(tab))) tab <- matrix(tab, nrow = 1, dimnames = list(group_label, names(tab)))
  tibble(
    group  = sub("^[^=]+=", "", rownames(tab)),
    n      = tab[, "n.start"],
    events = tab[, "events"],
    median = tab[, "median"],
    lcl    = tab[, "0.95LCL"],
    ucl    = tab[, "0.95UCL"]
  )
}

# ---- 4. Median follow-up (reverse KM) and median survival -------------------
fu <- bind_rows(km_medians(explore$fit$fu_all), km_medians(explore$fit$fu_rx)) |>
  transmute(group, fu_median = median, fu_lcl = lcl, fu_ucl = ucl)

ms <- bind_rows(km_medians(explore$fit$overall), km_medians(explore$fit$rx))

explore$median_tbl <- ms |>
  left_join(fu, by = "group") |>
  mutate(
    deaths_pct       = sprintf("%d (%s)", as.integer(events), fmt_pct(events / n)),
    median_surv_txt  = fmt_median(median, lcl, ucl),
    median_fu_txt    = fmt_median(fu_median, fu_lcl, fu_ucl)
  )

# ---- 5. Survival probabilities at 1, 2 and 5 years --------------------------
surv_at <- function(fit, group_label = "Overall") {
  s <- summary(fit, times = SURV_TIMES, extend = TRUE)
  tibble(
    group  = if (is.null(s$strata)) group_label else sub("^[^=]+=", "", as.character(s$strata)),
    year   = s$time,
    n_risk = s$n.risk,
    surv   = s$surv,
    lower  = s$lower,
    upper  = s$upper
  )
}

explore$surv_prob <- bind_rows(surv_at(explore$fit$overall), surv_at(explore$fit$rx)) |>
  mutate(txt = sprintf("%s (%s-%s)", fmt_pct(surv), fmt_pct(lower), fmt_pct(upper)))

explore$surv_prob_wide <- explore$surv_prob |>
  select(group, year, txt) |>
  pivot_wider(names_from = year, values_from = txt, names_prefix = "Year ")

# ---- 6. Log-rank tests ------------------------------------------------------
logrank <- function(var, data = colon) {
  sd <- survdiff(as.formula(paste("Surv(years, status) ~", var)), data = data)
  df <- length(sd$n) - 1
  tibble(variable = var, n = sum(sd$n), chisq = sd$chisq, df = df,
         p = pchisq(sd$chisq, df, lower.tail = FALSE))
}

explore$logrank <- bind_rows(
  logrank("rx"), logrank("node4"), logrank("obstruct"), logrank("differ", data = colon_cc)
) |>
  mutate(label = unlist(var_labels[variable]))

# Pairwise log-rank comparisons between treatment arms (Holm-adjusted)
explore$logrank_pairwise_rx <- survminer::pairwise_survdiff(
  Surv(years, status) ~ rx, data = colon, p.adjust.method = "holm"
)

# ---- 7. Figures: distributions ----------------------------------------------
fig_hist_age <- ggplot(colon, aes(age)) +
  geom_histogram(aes(y = after_stat(density)), binwidth = 5, boundary = 0,
                 fill = "#0072B2", colour = "white", alpha = 0.8) +
  geom_density(linewidth = 0.8) +
  labs(title = "Age at registration", x = "Age (years)", y = "Density")

fig_hist_years <- ggplot(colon, aes(years, fill = vital)) +
  geom_histogram(binwidth = 0.5, boundary = 0, colour = "white", alpha = 0.85) +
  scale_fill_manual(values = pal_2, name = NULL) +
  labs(title = "Follow-up time by vital status", x = "Years since registration", y = "Patients")

fig_dens_years <- ggplot(colon, aes(years, colour = vital)) +
  geom_density(linewidth = 0.8) +
  scale_colour_manual(values = pal_2, guide = "none") +
  labs(title = "Follow-up time density", x = "Years since registration", y = "Density")

explore$fig_distributions <- (fig_hist_age | fig_hist_years | fig_dens_years) +
  plot_layout(guides = "collect") & theme(legend.position = "bottom")
save_fig(explore$fig_distributions, "explore_distributions", width = 13, height = 4.5)

box <- function(y, x, ylab, fill_pal) {
  ggplot(colon, aes(.data[[x]], .data[[y]], fill = .data[[x]])) +
    geom_boxplot(outlier.alpha = 0.6, width = 0.6, alpha = 0.85) +
    scale_fill_manual(values = unname(fill_pal), guide = "none") +
    labs(x = NULL, y = ylab)
}

explore$fig_boxplots <-
  (box("age", "rx", "Age (years)", pal_rx) + labs(title = "Age by treatment arm") |
     box("years", "rx", "Follow-up (years)", pal_rx) + labs(title = "Follow-up by treatment arm")) /
  (box("age", "vital", "Age (years)", pal_2) + labs(title = "Age by vital status") |
     box("years", "vital", "Follow-up (years)", pal_2) + labs(title = "Follow-up by vital status"))
save_fig(explore$fig_boxplots, "explore_boxplots", width = 9, height = 7)

# ---- 8. Figures: Kaplan-Meier curves with risk tables -----------------------
km_plot <- function(fit, data, var, title, legend_title, palette) {
  p <- ggsurvplot(
    fit, data = data,
    conf.int = TRUE, conf.int.alpha = 0.12,
    pval = TRUE, pval.method = TRUE, pval.size = 3.5,
    censor.shape = "|", censor.size = 2.5,
    risk.table = TRUE, risk.table.y.text = TRUE, risk.table.y.text.col = TRUE,
    risk.table.fontsize = 3.2, tables.height = 0.25,
    break.time.by = 1, xlim = c(0, 9),
    xlab = "Years since registration", ylab = "Overall survival probability",
    legend.title = legend_title,
    legend.labs = levels(data[[var]]),
    palette = unname(palette),
    title = title,
    ggtheme = theme_minimal(base_size = 11)
  )
  combined <- p$plot / (p$table + labs(x = NULL, y = NULL) +
                         theme(plot.title = element_text(size = 10), legend.position = "none")) +
    plot_layout(heights = c(3, 1))
  list(ggsurv = p, combined = combined)
}

km_specs <- list(
  overall  = list(data = colon,    title = "Overall survival",                   legend = "All patients",  pal = "#0072B2"),
  rx       = list(data = colon,    title = "Overall survival by treatment arm",  legend = "Treatment",     pal = pal_rx),
  node4    = list(data = colon,    title = "Overall survival by nodal status",   legend = "Positive nodes", pal = pal_2),
  obstruct = list(data = colon,    title = "Overall survival by obstruction",    legend = "Obstruction",   pal = pal_2),
  differ   = list(data = colon_cc, title = "Overall survival by differentiation (complete cases)",
                  legend = "Differentiation", pal = pal_3)
)

explore$km_plots <- imap(km_specs, function(s, nm) {
  fit <- explore$fit[[nm]]
  if (nm == "overall") {
    p <- ggsurvplot(fit, data = s$data, conf.int = TRUE, risk.table = TRUE,
                    legend.labs = "All patients", risk.table.y.text = TRUE,
                    risk.table.fontsize = 3.2, tables.height = 0.25,
                    censor.shape = "|", censor.size = 2.5, break.time.by = 1, xlim = c(0, 9),
                    xlab = "Years since registration", ylab = "Overall survival probability",
                    palette = s$pal, legend = "none", title = s$title,
                    surv.median.line = "hv", ggtheme = theme_minimal(base_size = 11))
    out <- list(ggsurv = p, combined = p$plot / (p$table + labs(x = NULL, y = NULL) +
                                                   theme(legend.position = "none")) +
                  plot_layout(heights = c(3, 1)))
  } else {
    out <- km_plot(fit, s$data, nm, s$title, s$legend, s$pal)
  }
  save_fig(out$combined, paste0("km_", nm), width = 8, height = 6.5)
  out
})

# ---- 9. Figures: log-minus-log plots (PH check, reused in diagnostics) ------
lml_plot <- function(var, data, legend, palette) {
  fit <- km_fit(var, data = data)
  ggsurvplot(fit, data = data, fun = "cloglog", palette = unname(palette),
             legend.title = legend, legend.labs = levels(data[[var]]),
             censor = FALSE, xlab = "Years since registration (log scale)",
             ylab = "log(-log S(t))", ggtheme = theme_minimal(base_size = 11))$plot +
    geom_vline(xintercept = SPLIT_YEARS, linetype = "dashed", colour = "grey40") +
    labs(title = legend)
}

explore$fig_lml <- lml_plot("node4", colon, "Positive nodes", pal_2) +
  lml_plot("obstruct", colon, "Obstruction", pal_2) +
  lml_plot("differ", colon_cc, "Differentiation", pal_3) +
  plot_layout(ncol = 3) +
  plot_annotation(caption = "Dashed line: 2-year split point. Parallel curves support proportional hazards.")
save_fig(explore$fig_lml, "lml_before", width = 12, height = 4.5)

# ---- 10. Console summary for the Phase 2 checkpoint -------------------------
print_explore <- function(e = explore) {
  cat("== Median survival and median follow-up (years) ==\n")
  print(e$median_tbl |> select(group, n, deaths_pct, median_surv_txt, median_fu_txt), width = 120)
  cat("\n== Survival probability (95% CI) ==\n")
  print(e$surv_prob_wide, width = 120)
  cat("\n== Log-rank tests ==\n")
  print(e$logrank |> mutate(chisq = round(chisq, 2), p = fmt_p(p)), width = 120)
  cat("\n== Pairwise log-rank, treatment arms (Holm) ==\n")
  print(e$logrank_pairwise_rx)
  invisible(e)
}
