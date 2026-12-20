# AGENT.md — Operating rules for AI agents on this project

This file tells any AI coding agent (Claude Code, Gemini, or similar) how to work in this repository.
Read it before making any change. The detailed analysis plan lives in [`IMPLEMENTATION.md`](IMPLEMENTATION.md);
variable definitions live in [`data/data_dictionary.md`](data/data_dictionary.md).

## 1. Project in one paragraph

DrPH Survival Analysis Group Assignment. We analyse time to all-cause death in 900 patients with resected
Stage III colon cancer (`data/colon_synthetic.csv`, a synthetic copy of the death records, `etype == 2`,
of `survival::colon`). The exposure is adjuvant treatment `rx` (Obs [reference], Lev, Lev+5FU). Methods:
Kaplan–Meier estimation, log-rank tests and Cox proportional hazards regression in R, reported through
Quarto documents rendered to `output/`.

**Group authors:** Ahmad Munir bin Che Husin (24203203); Nur Syukriyah Binti Abd Rasid (24203202);
Muhammad Syazwi bin Mohammad Husham (24203197); Nadia Fatihah binti Roslan (24203198).

## 2. Epidemiological definitions (use these words everywhere)

| Element | Definition |
|---|---|
| Outcome (event) | All-cause death: `status == 1` among `etype == 2` records |
| Time origin (`t = 0`) | Date of trial registration following surgical resection |
| Time scale | Years since registration: `years = time / 365.25` |
| Censoring | Administrative right-censoring (`status == 0`) at the date of last follow-up for patients alive at study close |

## 3. Data governance (non-negotiable)

- Use **only** the synthetic file `data/colon_synthetic.csv`. Never load, upload or paste real patient data.
- `data/` is **read-only**. Never overwrite, re-save or "clean" the raw CSV in place; all derived data are created in code.
- Do not put secrets, API keys, personal e-mails or tokens in any file, prompt or output.
- Do not send data to external web services. All computation runs locally in R.

## 4. Coding rules (R)

- R ≥ 4.3; tidyverse style; pipe `|>`; `snake_case` object names.
- Read data with `readr::read_csv()`; build paths with `here::here()` — never `setwd()` or absolute paths.
- One source of truth: data preparation and model fitting live in `R/` scripts and are **sourced** by every
  `.qmd`, so all three reports show identical numbers. Do not re-implement a model inside a report.
- Factor coding and reference levels must follow `IMPLEMENTATION.md §3` exactly (`rx` reference = `"Obs"`;
  `extent` levels `"1-2"` [ref], `"3"`, `"4"`).
- `nodes` is used **only** in the sensitivity analysis. `study` and `perfor` are dropped.
- All multivariable models are fitted on the **same complete-case analysis set** (non-missing `differ`)
  so that likelihood-ratio tests, AIC and BIC are comparable. Report how many rows were excluded and why.
- `set.seed(20261220)` before anything random (bootstrap, timeROC confidence intervals).
- Label every chunk (`#| label: fig-km-rx`), give every figure/table a caption, and cross-reference them.
- Round: HRs and CIs to 2 decimals; p-values with `gtsummary::style_pvalue()` (p < 0.001 shown as "<0.001").

## 5. Reporting rules

- Three Quarto reports live in `reports/` and render to `output/` as self-contained HTML and PDF (APA 7th citations):
  `full_report`, `part_a_assignment_analytic_report` (≤ 1,000 words main text, exactly 5 section headers),
  `appendix_a_ai_workflow` (≤ 800 words main text). Word counts are computed by code, never typed by hand.
- Use the epidemiological definitions in §2 verbatim in every report.
- Report hazard ratios as "aHR (95% CI)", median survival with 95% CI (write "Not reached" when the upper
  survival curve never falls to 0.5), and median follow-up from the reverse Kaplan–Meier method.
- Interpret effects in plain language; do not claim causation beyond what a randomised comparison of `rx` supports.

## 6. How the agent should behave

- **Plan before code.** Follow `IMPLEMENTATION.md` phase by phase; do not skip ahead to rendering.
- **Ask, don't assume** when the plan is ambiguous (e.g. a model specification or word-count rule). Record
  decisions in `IMPLEMENTATION.md §11 Decision log`.
- **Do not install packages, run the full analysis or render reports** unless the user has asked for that step.
- Check results against expectations (row counts, event counts, missingness) and report discrepancies
  honestly rather than "fixing" the data.
- Log the key prompts used in each phase to `reports/prompts_log.md`; it feeds Appendix A.
- Never edit files outside this project folder.
