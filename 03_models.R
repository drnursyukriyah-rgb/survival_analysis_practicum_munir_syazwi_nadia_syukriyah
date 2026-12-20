# =============================================================================
# 03_models.R — Univariable Cox models, Model 1 (main effects), Model 2
#               (treatment x covariate interactions), PH tests, Model 3a
#               (time split, unstratified) and Model 3 (final: time split +
#               strata(differ)), and model comparison.
# Requires R/00_setup.R and R/01_prepare.R to have been sourced.
#
# Creates the list `models`.
# =============================================================================

models <- list()

# ---- Helpers ----------------------------------------------------------------
tidy_hr <- function(fit) {
  broom::tidy(fit, exponentiate = TRUE, conf.int = TRUE) |>
    mutate(hr_txt = fmt_hr(estimate, conf.low, conf.high), p_txt = fmt_p(p.value))
}

zph_table <- function(fit) {
  z <- cox.zph(fit)
  as_tibble(z$table, rownames = "term") |>
    mutate(p_txt = fmt_p(p), violation = p < ALPHA)
}

lrt <- function(reduced, full) {
  a <- anova(reduced, full)
  tibble(chisq = a$Chisq[2], df = a$Df[2], p = a$`Pr(>|Chi|)`[2])
}

# Wald test that two coefficients are equal (e.g. early vs late effect)
wald_equal <- function(fit, a, b) {
  est <- coef(fit)[a] - coef(fit)[b]
  v   <- vcov(fit)[a, a] + vcov(fit)[b, b] - 2 * vcov(fit)[a, b]
  chisq <- unname(est^2 / v)
  tibble(contrast = paste(a, "=", b), log_hr_diff = unname(est), chisq = chisq, df = 1,
         p = pchisq(chisq, 1, lower.tail = FALSE))
}

# HR (95% CI) for each active arm vs Obs at given levels of a modifier,
# from a model with an rx:modifier interaction (linear combination of coefficients).
rx_effect_by <- function(fit, modifier, at = NULL) {
  b <- coef(fit); V <- vcov(fit); nm <- names(b)
  if (is.null(at)) at <- levels(colon[[modifier]])
  is_num <- is.numeric(colon[[modifier]])
  map_dfr(c("Lev", "Lev+5FU"), function(arm) {
    main <- paste0("rx", arm)
    map_dfr(at, function(lv) {
      L <- setNames(numeric(length(b)), nm)
      L[main] <- 1
      if (is_num) {
        L[paste0(main, ":", modifier)] <- lv
      } else if (lv != levels(colon[[modifier]])[1]) {
        L[paste0(main, ":", modifier, lv)] <- 1
      }
      est <- sum(L * b); se <- sqrt(drop(t(L) %*% V %*% L))
      tibble(modifier = modifier, level = as.character(lv), arm = arm,
             hr = exp(est), lo = exp(est - 1.96 * se), hi = exp(est + 1.96 * se),
             p = 2 * pnorm(-abs(est / se)))
    })
  }) |>
    mutate(hr_txt = fmt_hr(hr, lo, hi), p_txt = fmt_p(p))
}

# ---- 1. Univariable Cox models ----------------------------------------------
uv_vars <- c("rx", "age10", "sex", "obstruct", "adhere", "node4", "differ", "extent", "surg")

models$uv_tbl <- colon |>
  select(years, status, all_of(uv_vars)) |>
  tbl_uvregression(
    method = coxph,
    y = Surv(years, status),
    exponentiate = TRUE,
    label = var_labels[uv_vars],
    pvalue_fun = ~ style_pvalue(.x, digits = 3)
  ) |>
  add_global_p() |>
  bold_labels() |>
  modify_header(estimate ~ "**HR**")

models$uv <- map(set_names(uv_vars), function(v) {
  data <- if (v == "differ") colon_cc else colon
  coxph(as.formula(paste("Surv(years, status) ~", v)), data = data)
})
models$uv_tidy <- imap_dfr(models$uv, ~ tidy_hr(.x) |> mutate(variable = .y, n = .x$n, events = .x$nevent))

# ---- 2. Model 1: main effects (complete cases on differ) --------------------
f_m1 <- Surv(years, status) ~ rx + age10 + sex + obstruct + adhere + node4 + differ + extent + surg
models$m1 <- coxph(f_m1, data = colon_cc)

# ---- 3. Model 2: treatment x covariate interactions -------------------------
interactions <- c("rx:node4", "rx:age10", "rx:obstruct", "rx:extent")

models$m2_each <- map(set_names(interactions), ~ update(models$m1, as.formula(paste(". ~ . +", .x))))
models$m2      <- update(models$m1, . ~ . + rx:node4 + rx:age10 + rx:obstruct + rx:extent)

models$interaction_tests <- bind_rows(
  imap_dfr(models$m2_each, ~ lrt(models$m1, .x) |> mutate(term = .y)),
  lrt(models$m1, models$m2) |> mutate(term = "All four (joint, Model 2)")
) |>
  relocate(term) |>
  mutate(
    p_bonf  = if_else(term %in% interactions, pmin(1, p * length(interactions)), NA_real_),
    p_txt   = fmt_p(p),
    p_bonf_txt = if_else(is.na(p_bonf), "", fmt_p(p_bonf)),
    significant = p < ALPHA
  )

# Stratum-specific treatment effects for every interaction (presented in the
# report if the interaction is significant; shown in the full report regardless).
models$rx_by_subgroup <- bind_rows(
  rx_effect_by(models$m2_each[["rx:node4"]], "node4"),
  rx_effect_by(models$m2_each[["rx:obstruct"]], "obstruct"),
  rx_effect_by(models$m2_each[["rx:extent"]], "extent"),
  rx_effect_by(models$m2_each[["rx:age10"]], "age10", at = c(-1, 0, 1)) |>
    mutate(level = recode(level, "-1" = "Age 50", "0" = "Age 60", "1" = "Age 70"))
)

# ---- 4. PH assumption for Model 1 -------------------------------------------
models$zph_m1     <- cox.zph(models$m1)
models$zph_m1_tbl <- zph_table(models$m1)

# Robustness of the PH tests to the time transform used by cox.zph()
models$zph_m1_transforms <- map_dfr(c("km", "rank", "identity", "log"), function(tr) {
  z <- cox.zph(models$m1, transform = tr)
  tibble(transform = tr, term = rownames(z$table), p = z$table[, "p"])
}) |>
  pivot_wider(names_from = transform, values_from = p)

# Direct test of a time-varying age effect: age10 x log(t)
models$m1_tt_age <- coxph(
  update(f_m1, . ~ . + tt(age10)), tt = function(x, t, ...) x * log(t), data = colon_cc
)
models$tt_age_test <- {
  co <- summary(models$m1_tt_age)$coefficients["tt(age10)", ]
  tibble(term = "age10 x log(time)", coef = co[["coef"]], se = co[["se(coef)"]], p = co[["Pr(>|z|)"]])
}

# ---- 5. Model 3a (time split, unstratified) and Model 3 (final) -------------
# Model 1 refitted on the split data: identical partial likelihood, but on the
# same rows as 3a so anova() can compare them.
models$m1_split <- coxph(
  Surv(tstart, years, status) ~ rx + age10 + sex + obstruct + adhere + node4 + differ + extent + surg,
  data = colon_split
)
stopifnot(abs(models$m1_split$loglik[2] - models$m1$loglik[2]) < 1e-6)

models$m3a <- coxph(
  Surv(tstart, years, status) ~ rx + age10 + sex + adhere + differ + extent + surg +
    node4_early + node4_late + obst_early + obst_late,
  data = colon_split
)

models$m3 <- coxph(
  Surv(tstart, years, status) ~ rx + age10 + sex + adhere + extent + surg +
    node4_early + node4_late + obst_early + obst_late + strata(differ),
  data = colon_split
)

models$zph_m3a     <- cox.zph(models$m3a)
models$zph_m3a_tbl <- zph_table(models$m3a)
models$zph_m3      <- cox.zph(models$m3)
models$zph_m3_tbl  <- zph_table(models$m3)

# Does the effect of node4 / obstruct change at 2 years?
models$early_late_tests <- bind_rows(
  wald_equal(models$m3, "node4_early", "node4_late"),
  wald_equal(models$m3, "obst_early", "obst_late")
) |>
  mutate(p_txt = fmt_p(p))

# ---- 6. Model comparison ----------------------------------------------------
model_row <- function(fit, name, desc, data_name) {
  cc <- concordance(fit)
  tibble(
    model = name, description = desc, data = data_name,
    patients = n_distinct(if (data_name == "colon_split") colon_split$id else colon_cc$id),
    events = fit$nevent, n_coef = length(coef(fit)),
    loglik = fit$loglik[2], AIC = AIC(fit), BIC = BIC(fit),
    c_index = cc$concordance, c_se = sqrt(cc$var)
  )
}

models$comparison <- bind_rows(
  model_row(models$m1,  "Model 1",  "Main effects",                               "colon_cc"),
  model_row(models$m2,  "Model 2",  "Model 1 + four rx interactions",             "colon_cc"),
  model_row(models$m3a, "Model 3a", "Model 1 with node4/obstruct split at 2 years", "colon_split"),
  model_row(models$m3,  "Model 3",  "Model 3a with strata(differ) (final)",       "colon_split")
)

models$comparison_lrt <- bind_rows(
  lrt(models$m1, models$m2)        |> mutate(comparison = "Model 1 vs Model 2 (interactions)"),
  lrt(models$m1_split, models$m3a) |> mutate(comparison = "Model 1 vs Model 3a (2-year time split)")
) |>
  relocate(comparison) |>
  mutate(p_txt = fmt_p(p))

# ---- 7. Regression tables ---------------------------------------------------
m_labels <- var_labels[c("rx", "age10", "sex", "obstruct", "adhere", "node4", "differ", "extent", "surg",
                         "node4_early", "node4_late", "obst_early", "obst_late")]

reg_tbl <- function(fit, include_labels = m_labels) {
  tbl_regression(fit, exponentiate = TRUE,
                 label = include_labels[intersect(names(include_labels), all.vars(formula(fit)))],
                 pvalue_fun = ~ style_pvalue(.x, digits = 3)) |>
    bold_labels()
}

models$m1_tbl  <- reg_tbl(models$m1)  |> add_global_p(keep = TRUE) |> modify_header(estimate ~ "**aHR**")
models$m3a_tbl <- reg_tbl(models$m3a)
models$m3_tbl  <- reg_tbl(models$m3)  |> add_global_p(keep = TRUE) |>
  modify_header(estimate ~ "**aHR**") |>
  modify_footnote_header("aHR = adjusted hazard ratio. Stratified by tumour differentiation (no HR estimated for the stratification factor).", columns = estimate)

models$m1_vs_m3_tbl <- tbl_merge(
  list(models$m1_tbl, models$m3_tbl),
  tab_spanner = c("**Model 1: main effects**", "**Model 3: final (stratified, time-split)**"),
  quiet = TRUE
) |>
  modify_header(estimate_1 ~ "**Model 1 aHR**", estimate_2 ~ "**Model 3 aHR**",
                conf.low_1 ~ "**95% CI**", conf.low_2 ~ "**95% CI**",
                p.value_1 ~ "**p**", p.value_2 ~ "**p**")

models$tidy <- list(m1 = tidy_hr(models$m1), m2 = tidy_hr(models$m2),
                    m3a = tidy_hr(models$m3a), m3 = tidy_hr(models$m3))
models$glance <- list(m1 = broom::glance(models$m1), m2 = broom::glance(models$m2),
                      m3a = broom::glance(models$m3a), m3 = broom::glance(models$m3))

# ---- 8. Console summary for the Phase 3 checkpoint --------------------------
print_models <- function(m = models) {
  show <- function(x) print(x, n = Inf, width = 140)
  cat("== Univariable HRs ==\n")
  show(m$uv_tidy |> select(variable, term, n, events, hr_txt, p_txt))
  cat("\n== Model 1 (n =", m$m1$n, ", events =", m$m1$nevent, ") ==\n")
  show(m$tidy$m1 |> select(term, hr_txt, p_txt))
  cat("\n== Interaction LRTs (vs Model 1) ==\n")
  show(m$interaction_tests |> mutate(chisq = round(chisq, 2)) |> select(term, chisq, df, p_txt, p_bonf_txt))
  cat("\n== cox.zph Model 1 ==\n");  show(m$zph_m1_tbl |> mutate(chisq = round(chisq, 2)) |> select(term, chisq, df, p_txt))
  cat("\n== Model 3 (final) ==\n");  show(m$tidy$m3 |> select(term, hr_txt, p_txt))
  cat("\n== cox.zph Model 3a ==\n"); show(m$zph_m3a_tbl |> mutate(chisq = round(chisq, 2)) |> select(term, chisq, df, p_txt))
  cat("\n== cox.zph Model 3 ==\n");  show(m$zph_m3_tbl |> mutate(chisq = round(chisq, 2)) |> select(term, chisq, df, p_txt))
  cat("\n== Early vs late (Wald) ==\n"); show(m$early_late_tests |> mutate(chisq = round(chisq, 2)) |> select(contrast, chisq, p_txt))
  cat("\n== Model comparison ==\n")
  show(m$comparison |> mutate(across(c(loglik, AIC, BIC), ~ round(.x, 1)), across(c(c_index, c_se), ~ round(.x, 3))) |>
         select(model, events, n_coef, loglik, AIC, BIC, c_index, c_se))
  show(m$comparison_lrt |> mutate(chisq = round(chisq, 2)) |> select(comparison, chisq, df, p_txt))
  invisible(m)
}
