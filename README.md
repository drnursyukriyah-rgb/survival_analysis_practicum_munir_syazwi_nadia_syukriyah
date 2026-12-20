# Survival after Resected Stage III Colon Cancer — DrPH Survival Analysis Group Assignment

Time-to-death analysis of adjuvant treatment (observation, levamisole, levamisole + fluorouracil) using
Kaplan–Meier estimation and Cox proportional hazards regression in R, reported with Quarto.

> **Status:** All six phases complete (2026-12-20). All three reports are rendered to HTML and PDF in `output/`.
> The plan, results summary and decision log are in [`IMPLEMENTATION.md`](IMPLEMENTATION.md).

## Group members

| Name | Matric number |
|---|---|
| Ahmad Munir bin Che Husin | 24203203 |
| Nur Syukriyah Binti Abd Rasid | 24203202 |
| Muhammad Syazwi bin Mohammad Husham | 24203197 |
| Nadia Fatihah binti Roslan | 24203198 |

## Dataset

- **File:** `data/colon_synthetic.csv` — 900 rows, one per patient, 16 variables.
- **Source:** a **synthetic** dataset modelled on the death records (`etype == 2`) of `survival::colon`
  (adjuvant chemotherapy trial in Stage III colon cancer, Moertel et al.). It contains no real patient data.
- **Definitions:** see [`data/data_dictionary.md`](data/data_dictionary.md).
  - Outcome (event): all-cause death (`status == 1`, `etype == 2`).
  - Time origin: date of trial registration after surgical resection (`t = 0`); time analysed in years (`time / 365.25`).
  - Censoring: administrative right-censoring (`status == 0`) at last follow-up for patients alive at study close.
- **Known data issues:** missing values in `nodes` (18) and `differ` (22). The data dictionary notes 12 records in
  the real data where `node4` contradicts `nodes`; the synthetic file has none. `study` and `perfor` are not used.

## Folder structure

```
Survival Analysis/
├── README.md               # this file
├── AGENT.md                # rules for AI agents working on the project
├── CLAUDE.md               # pointer to AGENT.md for Claude Code
├── IMPLEMENTATION.md       # analysis plan, open questions, decision log
├── data/                   # read-only inputs
│   ├── colon_synthetic.csv
│   └── data_dictionary.md
├── R/                      # analysis scripts (00_setup … 05_sensitivity, analysis.R)
├── reports/                # Quarto sources (+ _quarto.yml, references.bib, packages.bib, apa.csl,
│                           #   prompts_log.md, gemini_prompt_refinement.md)
│   ├── full_report.qmd
│   ├── part_a_assignment_analytic_report.qmd
│   └── appendix_a_ai_workflow.qmd
└── output/                 # rendered reports, figures, saved results (regenerated, do not edit)
```

## Deliverables

| Deliverable | Source | Output |
|---|---|---|
| Report Style 1 — Full technical analytic report | `reports/full_report.qmd` | `output/full_report.html`, `.pdf` |
| Report Style 2 — Assignment Analytic Report (Part A) (959 / 1,000 words, 5 sections) | `reports/part_a_assignment_analytic_report.qmd` | `output/part_a_assignment_analytic_report.html`, `.pdf` |
| Part B — Appendix A: AI workflow (562 / 800 words) | `reports/appendix_a_ai_workflow.qmd` | `output/appendix_a_ai_workflow.html`, `.pdf` |

## Data governance statement

Only the synthetic dataset `colon_synthetic.csv` is used. No real patient data, identifiable information,
credentials or API keys were uploaded to, or shared with, any AI tool or external service. All statistical
computation runs locally in R. The raw data file is treated as read-only; every derived variable is created in code.
AI assistance was used under the rules in `AGENT.md`: Google Gemini (web interface, December 2026, Hydrogen model)
as the prompt-refinement and planning assistant, to refine the group's prompts before they were given to Claude Code, and Claude Code for planning, coding, running the analysis and drafting the reports,
and all outputs were reviewed by the group members, who take responsibility for the analysis and interpretation.

## How to reproduce

**Requirements:** R ≥ 4.3 and Quarto ≥ 1.4 (Quarto is bundled with Positron and RStudio, or install it from
<https://quarto.org>). PDF output needs TinyTeX (install once with `quarto install tinytex`) and, for the
Mermaid diagram in Appendix A, Google Chrome or Chromium.

1. Open the project folder (`Survival Analysis/`) in Positron or RStudio, or `cd` into it in a terminal.
2. Install the R packages (once):

   ```r
   install.packages(c("tidyverse", "here", "survival", "survminer", "gtsummary", "gt",
                      "broom", "timeROC", "patchwork", "knitr", "rmarkdown"))
   ```

3. Run the analysis pipeline (about 30 seconds), which prepares the data, fits all models, saves figures to
   `output/figures/` and saves all results to `output/results/results.rds`:

   ```bash
   Rscript R/analysis.R
   ```

4. Render all three reports (HTML and PDF) into `output/`:

   ```bash
   quarto render reports/
   ```

   If `quarto` is not on your `PATH` but Positron is installed (macOS):

   ```bash
   /Applications/Positron.app/Contents/Resources/app/quarto/bin/quarto render reports/
   ```

5. Open the `.html` or `.pdf` files in `output/`: `full_report`, `part_a_assignment_analytic_report` and `appendix_a_ai_workflow`.
   The word counts at the end of the Part A report and Appendix A are computed automatically during rendering
   by `R/utils_wordcount.R` (body prose only; headers, tables, figures, captions, code, references and
   sub-appendices excluded).

Notes:

- Rendering the PDFs for the first time may take a few minutes while TinyTeX installs missing LaTeX packages.
- Quarto may leave an `appendix_a_ai_workflow_files/` folder in `output/` (the diagram image used for the PDF). It
  is safe to delete.
- If R prints characters such as `<U+2013>`, R is running in a non-UTF-8 locale; `R/00_setup.R` switches to UTF-8
  automatically, but you can also start R with `LANG=en_US.UTF-8`.

### Gemini prompt-refinement summary

The Gemini summary shown in Appendix A, Sub-appendix A2, is kept in `reports/gemini_prompt_refinement.md`. Edit that
file and re-render with `quarto render reports/appendix_a_ai_workflow.qmd` to update it. It does not count towards
the 800-word limit.

Software used for the original run: R 4.6.2, Quarto 1.11.9, `survival` 3.8.12, `survminer` 0.5.2,
`gtsummary` 2.6.1, `broom` 1.0.13, `timeROC` 0.4.1, `tidyverse` 2.0.0
(full `sessionInfo()` in the appendix of the full report). Citations follow APA 7th style.
