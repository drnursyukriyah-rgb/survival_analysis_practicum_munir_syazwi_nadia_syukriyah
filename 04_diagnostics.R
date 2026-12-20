# =============================================================================
# 04_diagnostics.R — Model diagnostics for Model 1 (before) and Model 3 (after):
#   proportional hazards (Schoenfeld, log-minus-log), functional form of age,
#   influence (dfbetas) and outliers (deviance residuals), discrimination
#   (Harrell's C, time-dependent AUC) and calibration.
# Requires 00_setup.R, 01_prepare.R and 03_models.R (object `models`).
#
# Creates the list `dx` and PNGs in output/figures/.
# =============================================================================

dx <- list()
m1 <- models$m1
m3 <- models$m3

# ---- 1. Schoenfeld residual plots -------------------------------------------
# Panels are drawn per coefficient (terms = FALSE) so every treatment arm and
# factor level gets its own plot; the subtitle reports the per-term global test.
zph_plot <- function(z, fit, title, ncol = 4) {
  zc <- cox.zph(fit, terms = FALSE)
  p <- ggcoxzph(zc, resid = TRUE, se = TRUE, point.size = 0.5, point.alpha = 0.3,
                ggtheme = theme_minimal(base_size = 9))
  wrap_plots(unclass(p)[seq_len(nrow(zc$table) - 1)], ncol = ncol) +
    plot_annotation(title = title,
                    subtitle = sprintf("Global Schoenfeld test: chi-square = %.2f, df = %d, p = %s",
                                       z$table["GLOBAL", "chisq"], as.integer(z$table["GLOBAL", "df"]),
                                       fmt_p(z$table["GLOBAL", "p"])))
}

dx$fig_zph_m1 <- zph_plot(models$zph_m1, m1, "Model 1: scaled Schoenfeld residuals (before)")
dx$fig_zph_m3 <- zph_plot(models$zph_m3, m3, "Model 3: scaled Schoenfeld residuals (after)")
save_fig(dx$fig_zph_m1, "zph_model1", width = 12, height = 8)
save_fig(dx$fig_zph_m3, "zph_model3", width = 12, height = 8)

# Before/after PH table: per-term p-values side by side
dx$zph_compare <- full_join(
  models$zph_m1_tbl |> select(term, chisq_m1 = chisq, df_m1 = df, p_m1 = p),
  models$zph_m3_tbl |> select(term, chisq_m3 = chisq, df_m3 = df, p_m3 = p),
  by = "term"
) |>
  mutate(term = factor(term, levels = c("rx", "age10", "sex", "obstruct", "obst_early", "obst_late",
                                        "adhere", "node4", "node4_early", "node4_late", "differ",
                                        "extent", "surg", "GLOBAL"))) |>
  arrange(term) |>
  mutate(term = as.character(term),
         note = case_when(term == "differ" ~ "Stratified in Model 3 (no PH assumption needed)",
                          term %in% c("node4", "obstruct") ~ "Replaced by 0-2 y / > 2 y terms in Model 3",
                          TRUE ~ ""))

# ---- 2. Log-minus-log plots after the remedy --------------------------------
# Within each period (0-2 years; > 2 years conditional on surviving to 2 years)
# the curves should be roughly parallel if the period-specific HR is constant.
lml_period <- function(var, legend) {
  map(1:2, function(k) {
    d <- filter(colon_split, epoch == k)
    fit <- survfit(as.formula(paste("Surv(tstart, years, status) ~", var)), data = d)
    s <- broom::tidy(fit) |>
      filter(estimate > 0, estimate < 1) |>
      mutate(group = factor(sub("^[^=]+=", "", strata), levels = levels(colon[[var]])),
             lml = log(-log(estimate)))
    ggplot(s, aes(time, lml, colour = group)) +
      geom_step(linewidth = 0.7) +
      scale_x_log10() +
      scale_colour_manual(values = pal_2, name = legend) +
      labs(title = paste0(legend, ": ", if (k == 1) "0-2 years" else "> 2 years (given alive at 2 y)"),
           x = "Years since registration (log scale)", y = "log(-log S(t))")
  })
}

dx$fig_lml_after <- wrap_plots(c(lml_period("node4", "Positive nodes"),
                                   lml_period("obstruct", "Obstruction")), ncol = 2) +
  plot_layout(guides = "collect") & theme(legend.position = "bottom")
save_fig(dx$fig_lml_after, "lml_after", width = 10, height = 8)

# Differentiation after stratification: separate baseline hazards per stratum
dx$fig_basehaz_differ <- basehaz(m3, centered = FALSE) |>
  mutate(strata = factor(sub("^differ=", "", strata), levels = levels(colon$differ))) |>
  ggplot(aes(time, hazard, colour = strata)) +
  geom_step(linewidth = 0.8) +
  scale_colour_manual(values = pal_3, name = "Differentiation stratum") +
  labs(title = "Model 3: stratum-specific baseline cumulative hazards",
       x = "Years since registration", y = "Baseline cumulative hazard")
save_fig(dx$fig_basehaz_differ, "basehaz_differ", width = 7, height = 4.5)

# ---- 3. Functional form of age ----------------------------------------------
dx$fig_age_null <- ggcoxfunctional(
  fit = coxph(Surv(years, status) ~ age10, data = colon_cc), data = colon_cc,
  point.alpha = 0.3, point.size = 0.8, point.col = "#0072B2", ylim = c(-2.6, 1.05),
  title = "Martingale residuals of the null model vs age10",
  ggtheme = theme_minimal(base_size = 11)
)

m1_noage <- update(m1, . ~ . - age10)
dx$fig_age_adj <- tibble(age10 = colon_cc$age10, res = residuals(m1_noage, type = "martingale")) |>
  ggplot(aes(age10, res)) +
  geom_point(alpha = 0.3, size = 0.8, colour = "#0072B2") +
  geom_smooth(method = "loess", formula = y ~ x, span = 0.75, colour = "black", se = TRUE) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey40") +
  labs(title = "Martingale residuals of Model 1 without age vs age10",
       x = "age10 = (age - 60) / 10", y = "Martingale residual")

dx$fig_age <- (wrap_elements(full = ggpubr::ggpar(dx$fig_age_null[[1]], title = "Null model")) |
                   dx$fig_age_adj + labs(title = "Adjusted (Model 1 without age)"))
save_fig(dx$fig_age, "age_functional_form", width = 11, height = 4.5)

# Formal test: natural cubic spline (3 df) vs linear age10 in Model 1
m1_ns <- update(m1, . ~ . - age10 + splines::ns(age10, df = 3))
dx$age_linearity_test <- models$m1 |>
  (\(m) anova(m, m1_ns))() |>
  (\(a) tibble(test = "Linear vs natural spline (3 df) for age10",
               chisq = a$Chisq[2], df = a$Df[2], p = a$`Pr(>|Chi|)`[2]))() |>
  mutate(p_txt = fmt_p(p))

# ---- 4. Influence (dfbetas) and outliers (deviance residuals) ---------------
cutoff_dfbetas <- function(n) 2 / sqrt(n)

dfbetas_long <- function(fit, ids, collapse = NULL) {
  r <- if (is.null(collapse)) residuals(fit, type = "dfbetas")
       else residuals(fit, type = "dfbetas", collapse = collapse)
  colnames(r) <- names(coef(fit))
  as_tibble(r) |>
    mutate(id = ids) |>
    pivot_longer(-id, names_to = "term", values_to = "dfbetas")
}

dx$dfb_m1 <- dfbetas_long(m1, colon_cc$id)
dx$dfb_m3 <- dfbetas_long(m3, sort(unique(colon_split$id)), collapse = colon_split$id)

n_cc <- nrow(colon_cc)
dx$dfb_summary <- bind_rows(
  dx$dfb_m1 |> mutate(model = "Model 1"),
  dx$dfb_m3 |> mutate(model = "Model 3")
) |>
  group_by(model, term) |>
  summarise(max_abs = max(abs(dfbetas)),
            n_over = sum(abs(dfbetas) > cutoff_dfbetas(n_cc)),
            .groups = "drop")

dfb_plot <- function(d, title) {
  ggplot(d, aes(id, dfbetas)) +
    geom_point(size = 0.4, alpha = 0.5) +
    geom_hline(yintercept = c(-1, 1) * cutoff_dfbetas(n_cc), linetype = "dashed", colour = "#D55E00") +
    facet_wrap(~ term, ncol = 4) +
    labs(title = title, subtitle = sprintf("Dashed lines: |dfbetas| = 2/sqrt(n) = %.3f", cutoff_dfbetas(n_cc)),
         x = "Patient id", y = "dfbetas") +
    theme(strip.text = element_text(size = 8))
}
dx$fig_dfb_m1 <- dfb_plot(dx$dfb_m1, "Model 1: influence of each patient on each coefficient")
dx$fig_dfb_m3 <- dfb_plot(dx$dfb_m3, "Model 3: influence of each patient on each coefficient")
save_fig(dx$fig_dfb_m1, "dfbetas_model1", width = 11, height = 7)
save_fig(dx$fig_dfb_m3, "dfbetas_model3", width = 11, height = 7)

# Deviance residuals (Model 3 collapsed to one value per patient)
deviance_from_martingale <- function(mart, status) {
  sign(mart) * sqrt(-2 * (mart + ifelse(status == 1, log(status - mart), 0)))
}
m3_mart <- residuals(m3, type = "martingale", collapse = colon_split$id)
m3_status <- colon_split |> group_by(id) |> summarise(status = max(status)) |> pull(status)

dx$dev <- bind_rows(
  tibble(model = "Model 1", id = colon_cc$id, lp = predict(m1, type = "lp"),
         deviance = residuals(m1, type = "deviance")),
  tibble(model = "Model 3", id = sort(unique(colon_split$id)),
         lp = predict(m3, newdata = colon_cc |> mutate(node4_early = node4_num, node4_late = 0L,
                                                       obst_early = obstruct_num, obst_late = 0L),
                      type = "lp"),
         deviance = deviance_from_martingale(m3_mart, m3_status))
)
dx$dev_summary <- dx$dev |>
  group_by(model) |>
  summarise(n_abs_gt_2.5 = sum(abs(deviance) > 2.5), min = min(deviance), max = max(deviance))

dx$fig_deviance <- ggplot(dx$dev, aes(lp, deviance)) +
  geom_point(size = 0.6, alpha = 0.4) +
  geom_hline(yintercept = 0, colour = "grey40") +
  geom_hline(yintercept = c(-2.5, 2.5), linetype = "dashed", colour = "grey40") +
  geom_smooth(method = "loess", formula = y ~ x, se = FALSE, colour = "#0072B2") +
  facet_wrap(~ model, scales = "free_x") +
  labs(title = "Deviance residuals vs linear predictor",
       subtitle = "Model 3 linear predictor shown for the 0-2 year period; dashed lines at +/- 2.5",
       x = "Linear predictor", y = "Deviance residual")
save_fig(dx$fig_deviance, "deviance_residuals", width = 10, height = 4.5)

# Does removing the most influential patients change the treatment effect?
top_ids <- dx$dfb_m3 |>
  filter(term %in% c("rxLev", "rxLev+5FU")) |>
  group_by(id) |> summarise(max_abs = max(abs(dfbetas))) |>
  slice_max(max_abs, n = 10) |> pull(id)
m3_drop <- update(m3, data = filter(colon_split, !id %in% top_ids))
dx$influence_refit <- bind_rows(
  models$tidy$m3 |> mutate(fit = "Model 3, all patients"),
  tidy_hr(m3_drop) |> mutate(fit = "Model 3, 10 most influential (rx) removed")
) |>
  filter(term %in% c("rxLev", "rxLev+5FU")) |>
  select(fit, term, hr_txt, p_txt)
dx$influential_ids <- top_ids

# ---- 5. Discrimination: Harrell's C and time-dependent AUC ------------------
dx$cindex <- models$comparison |> select(model, c_index, c_se)

# Model 1: marker = linear predictor (same ranking at every horizon)
lp_m1 <- predict(m1, type = "lp")

# Model 3: marker = predicted risk at horizon t, from the stratum-specific
# baseline hazard and the period-specific (early/late) coefficients.
bh <- basehaz(m3, centered = FALSE) |> mutate(strata = sub("^differ=", "", strata))
H0 <- function(t, s) {
  d <- bh[bh$strata == s & bh$time <= t, ]
  if (nrow(d) == 0) 0 else max(d$hazard)
}
nd_early <- colon_cc |> mutate(node4_early = node4_num, node4_late = 0L,
                               obst_early = obstruct_num, obst_late = 0L)
nd_late  <- colon_cc |> mutate(node4_early = 0L, node4_late = node4_num,
                               obst_early = 0L, obst_late = obstruct_num)
lp3_early <- predict(m3, newdata = nd_early, type = "lp", reference = "zero")
lp3_late  <- predict(m3, newdata = nd_late,  type = "lp", reference = "zero")
strata_cc <- as.character(colon_cc$differ)

risk_m3 <- function(t) {
  map_dbl(seq_len(nrow(colon_cc)), function(i) {
    s <- strata_cc[i]
    H <- H0(min(t, SPLIT_YEARS), s) * exp(lp3_early[i]) +
      if (t > SPLIT_YEARS) (H0(t, s) - H0(SPLIT_YEARS, s)) * exp(lp3_late[i]) else 0
    1 - exp(-H)
  })
}
risk_m3_t <- map(set_names(SURV_TIMES), risk_m3)

# Model 1 predicted risk at t (for calibration)
bh1 <- basehaz(m1, centered = FALSE)
lp1_zero <- predict(m1, type = "lp", reference = "zero")
risk_m1 <- function(t) 1 - exp(-max(c(0, bh1$hazard[bh1$time <= t])) * exp(lp1_zero))
risk_m1_t <- map(set_names(SURV_TIMES), risk_m1)

auc_one <- function(marker, t) {
  r <- timeROC(T = colon_cc$years, delta = colon_cc$status, marker = marker,
               cause = 1, weighting = "marginal", times = t, iid = TRUE)
  ci <- confint(r, level = 0.95)$CI_AUC
  tibble(year = t, auc = unname(r$AUC[2]), lo = ci[1, 1] / 100, hi = ci[1, 2] / 100)
}
set.seed(SEED)
dx$auc <- bind_rows(
  map_dfr(SURV_TIMES, ~ auc_one(lp_m1, .x)) |> mutate(model = "Model 1"),
  map_dfr(SURV_TIMES, ~ auc_one(risk_m3_t[[as.character(.x)]], .x)) |> mutate(model = "Model 3")
) |>
  mutate(txt = sprintf("%.3f (%.3f-%.3f)", auc, lo, hi))

dx$fig_auc <- ggplot(dx$auc, aes(factor(year), auc, colour = model)) +
  geom_pointrange(aes(ymin = lo, ymax = hi), position = position_dodge(width = 0.4)) +
  geom_hline(yintercept = 0.5, linetype = "dashed", colour = "grey50") +
  scale_colour_manual(values = pal_2, name = NULL) +
  coord_cartesian(ylim = c(0.45, 0.85)) +
  labs(title = "Time-dependent AUC (IPCW, cumulative/dynamic)", x = "Horizon (years)", y = "AUC (95% CI)")
save_fig(dx$fig_auc, "auc_time", width = 6.5, height = 4.5)

# ---- 6. Calibration at 5 years (risk quintiles) -----------------------------
calib <- function(pred_risk, model_name, t = 5, groups = 5) {
  d <- colon_cc |> mutate(pred = pred_risk, grp = ntile(pred, groups))
  map_dfr(seq_len(groups), function(g) {
    dg <- filter(d, grp == g)
    s <- summary(survfit(Surv(years, status) ~ 1, data = dg), times = t, extend = TRUE)
    tibble(model = model_name, group = g, n = nrow(dg), predicted = mean(dg$pred),
           observed = 1 - s$surv, obs_lo = 1 - s$upper, obs_hi = 1 - s$lower)
  })
}
dx$calibration <- bind_rows(calib(risk_m1_t[["5"]], "Model 1"), calib(risk_m3_t[["5"]], "Model 3"))

dx$fig_calibration <- ggplot(dx$calibration, aes(predicted, observed, colour = model)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey50") +
  geom_pointrange(aes(ymin = obs_lo, ymax = obs_hi), alpha = 0.8) +
  geom_line(alpha = 0.6) +
  scale_colour_manual(values = pal_2, name = NULL) +
  scale_x_continuous(labels = scales::percent, limits = c(0, 1)) +
  scale_y_continuous(labels = scales::percent, limits = c(0, 1)) +
  labs(title = "Calibration of 5-year mortality risk (quintiles of predicted risk)",
       x = "Mean predicted 5-year risk of death", y = "Observed 5-year risk (1 - KM, 95% CI)")
save_fig(dx$fig_calibration, "calibration_5y", width = 6.5, height = 5.5)

# ---- 7. Console summary for the Phase 4 checkpoint --------------------------
print_dx <- function(d = dx) {
  show <- function(x) print(x, n = Inf, width = 140)
  cat("== PH tests before (Model 1) and after (Model 3) ==\n")
  show(d$zph_compare |> mutate(across(starts_with("p_"), fmt_p)) |> select(term, p_m1, p_m3, note))
  cat("\n== Age linearity ==\n"); show(d$age_linearity_test)
  cat("\n== dfbetas: patients over 2/sqrt(n) and max |dfbetas| ==\n"); show(d$dfb_summary |> mutate(max_abs = round(max_abs, 3)))
  cat("\n== Deviance residuals ==\n"); show(d$dev_summary)
  cat("\n== Treatment effect after removing 10 most influential patients ==\n"); show(d$influence_refit)
  cat("\n== Harrell's C ==\n"); show(d$cindex)
  cat("\n== Time-dependent AUC ==\n"); show(d$auc |> select(model, year, txt))
  cat("\n== Calibration (5-year risk, quintiles) ==\n")
  show(d$calibration |> mutate(across(c(predicted, observed, obs_lo, obs_hi), ~ round(.x, 3))))
  invisible(d)
}
