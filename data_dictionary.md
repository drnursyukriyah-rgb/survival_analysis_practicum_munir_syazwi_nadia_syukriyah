# Data dictionary

Applies to the death records (`etype == 2`) of `survival::colon` and to `colon_synthetic.csv`. One row per patient.

| Variable | Description | Values | Missing (real data) | Use |
|---|---|---|---:|---|
| `id` | Patient number | Integer | 0 | Identifies rows |
| `study` | Study number | 1 for all | 0 | Not used |
| `rx` | Treatment | Obs = observation; Lev = levamisole; Lev+5FU = levamisole + fluorouracil | 0 | Main exposure |
| `sex` | Sex | 0 = female; 1 = male | 0 | Covariate |
| `age` | Age | Years | 0 | Covariate, per 10 years |
| `obstruct` | Colon obstructed by tumour | 0 = no; 1 = yes | 0 | Covariate, split at 2 years |
| `perfor` | Colon perforated | 0 = no; 1 = yes | 0 | Not used (27 patients) |
| `adhere` | Tumour adherent to nearby organs | 0 = no; 1 = yes | 0 | Covariate |
| `nodes` | Number of positive lymph nodes | Count | 18 | Sensitivity analysis only |
| `node4` | More than 4 positive lymph nodes | 0 = no; 1 = yes | 0 | Covariate, split at 2 years |
| `differ` | Tumour differentiation | 1 = well; 2 = moderate; 3 = poor | 23 | Stratification |
| `extent` | Extent of local spread | 1 = submucosa; 2 = muscle; 3 = serosa; 4 = contiguous structures | 0 | Covariate; 1 and 2 merged |
| `surg` | Time from surgery to registration | 0 = short; 1 = long | 0 | Covariate |
| `time` | Time from registration to death or last follow-up | Days | 0 | Follow-up time, converted to years |
| `status` | Event indicator | 0 = censored; 1 = died | 0 | Event |
| `etype` | Record type | 2 = death | 0 | Selects records |

## Created in `R/analysis.R`

| Variable | Definition |
|---|---|
| `years` | `time / 365.25` |
| `age10` | `(age - 60) / 10` |
| `node4_early`, `node4_late` | `node4` during years 0–2, and after year 2 |
| `obst_early`, `obst_late` | `obstruct` during years 0–2, and after year 2 |

In 12 real records `node4` contradicts `nodes`. The package authors note this and have left it uncorrected.
