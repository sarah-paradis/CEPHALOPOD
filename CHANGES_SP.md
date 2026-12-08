# CEPHALOPOD — changes on the `marine-sediments` branch (SP)

This branch of [sarah-paradis/CEPHALOPOD](https://github.com/sarah-paradis/CEPHALOPOD), a fork of
[alexschickele/CEPHALOPOD](https://github.com/alexschickele/CEPHALOPOD), adapts CEPHALOPOD to static marine-sediment
targets (organic carbon, sedimentation and mass accumulation rates, porosity, ...). Each change is one commit, so it
can be reviewed, reverted or offered upstream on its own:

```bash
git log --oneline main..marine-sediments     # the commits
git diff main...marine-sediments             # all changes against upstream
```

| | |
|---|---|
| Upstream commit | `b75be15` — *"Add security for outlier check in step 6. Correction of the CUT argument in step 11."* (Alexandre Schickele, 2025-05-19) |
| Keeping up to date | `git fetch upstream && git rebase upstream/main` on this branch (`upstream` = alexschickele/CEPHALOPOD) |

## Summary

| # | File | Change | Type |
|---|---|---|---|
| 1 | `code/08_hyperparameters.R` | `learn_rate` range of the BRT grid on the log10 scale | bug fix |
| 2 | `code/06_query_check.R` | ENV_COR cluster selection: `max()` → `pmax()` | bug fix |
| 3 | `code/02_run_init.R` | New `STATIC` argument: one environmental stack instead of 12 identical monthly ones | feature |
| 4 | `code/00_config.R` | tidyverse packages loaded one by one, `terra` right after them | environment |
| 5 | `code/00_config.R` | `RPostgreSQL` and `feather` no longer loaded | environment |
| 6 | `code/00_config.R` | `RETICULATE_PYTHON` kept if already set | environment |
| 7 | `function/spatial_folds.R`, `code/00_config.R`, `code/06_query_check.R` | kNNDM spatial folds; used for the RFE | feature |
| 8 | `code/09b_model_continuous.R` | Nested cross-validation with kNNDM folds | feature |
| 9 | `code/06_query_check.R`, `code/09b_model_continuous.R` | Binary / categorical features are kept (linear terms in the GAM) | bug fix |
| 10 | `code/02_run_init.R` | NA mask of the environmental stack: `x * 0 + 1` instead of `x / x` | bug fix |
| 11 | `code/04_query_env.R` | Nearest valid cell of a sample searched within a 500 km window, not over the whole grid | speed |
| 12 | `code/02_run_init.R`, `code/04_query_env.R` | New `NA_SEARCH_KM` argument: how far a sample without predictor data may be moved (0 = dropped) | feature |

Changes 3, 7, 8 and 12 are switched off by default: without `STATIC = TRUE` and `knndm_setup()` the pipeline behaves
as upstream.

---

## 1. `learn_rate` range (BRT / xgboost)

```r
# before
learn_rate(range = c(1e-1, 1e-3)),
# after
learn_rate(range = c(-3, -1)),  # log10 scale in dials >= ~1.1: 1e-3 .. 1e-1
```

`dials::learn_rate()` takes its range on a **log10** scale. The original range was (1) reversed (upper before
lower), which current `dials` versions reject with an error, and (2) in raw units, so it meant learning rates of
10^0.1–10^0.001 ≈ 1.26–1.00 instead of the intended 0.1–0.001. The new range gives 0.001–0.1 (with `LEVELS = 3`:
0.001, 0.01, 0.1).

## 2. ENV_COR cluster selection

```r
# before
dplyr::arrange(dplyr::desc(max(c(mutual_information, spearman)))) %>%
# after
dplyr::arrange(dplyr::desc(pmax(mutual_information, spearman))) %>%
```

Within each cluster of correlated predictors (`ENV_COR`), CEPHALOPOD should keep the one with the highest mutual
information / Spearman score with the target. `max()` returns a single value for the whole table, so nothing was
re-ordered and the **first predictor in `ENV_VAR` order** was kept, not the best one. `pmax()` scores each row.

## 3. `STATIC` argument of `run_init()`

New argument `STATIC = FALSE` (documented in the function header, stored in `CALL$STATIC`). With `STATIC = TRUE`,
`ENV_DATA` holds **one** environmental stack instead of 12 monthly ones, and the NA synchronisation across months
(section 5.4.1) is skipped. Marine-sediment predictors have no time dimension, so the 12 stacks were identical
copies; one stack saves memory and time in `run_init()` and in the projections. Downstream code already loops over
`seq_along(ENV_DATA)`. Use it with a constant month in the target data.

## 4. tidyverse loaded package by package

Loading the `tidyverse` meta-package together with `terra` crashed. The core tidyverse packages (ggplot2, tidyr,
readr, purrr, tibble, stringr, forcats, dplyr) are loaded one by one, followed by `terra`; its `require()` in
section 2.4 is commented out. These packages are no longer installed automatically by `00_config.R`.

## 5. `RPostgreSQL` and `feather` not loaded

Neither package could be installed on our server, and neither is used for continuous targets:
- `RPostgreSQL` needs the PostgreSQL client headers (`libpq-fe.h`). It is only used to download
  abundance/biomass (`01b`, `03b`) and MAG (`01c`, `03c`) data from the MATOU/ATLANTECO databases.
- `feather` depends on `arrow`, whose build needs a C++20 compiler. It is only used by the *proportions*
  sub-pipeline (`09c`, `10c`, `11c`, part of `12b`) to exchange data with the Python MBTR model.

To re-enable them: install `postgresql-devel` (or `libpq5-devel`) for `RPostgreSQL` (the repository also ships
`function/custom_RPostgreSQL/RPostgreSQL_0.7-5.tar.gz`); for `feather`, set `CXX20 = g++` and
`CXX20STD = -std=gnu++20` in `~/.R/Makevars` if `R CMD config CXX20` is empty, then
`Sys.setenv(NOT_CRAN = "true")` before `install.packages("feather")`.

## 6. `RETICULATE_PYTHON`

```r
# before
Sys.setenv(RETICULATE_PYTHON = ".virtualenvs/r-reticulate/bin/python")
# after
if(Sys.getenv("RETICULATE_PYTHON") == ""){Sys.setenv(RETICULATE_PYTHON = ".virtualenvs/r-reticulate/bin/python")}
```

The Python environment (only used by the MBTR model of the *proportions* sub-pipeline) can be set per machine, e.g.
in `~/.Renviron`, without editing the code. Without it the upstream default is used.

## 7. kNNDM spatial folds, used for the RFE

`function/spatial_folds.R` (sourced by `00_config.R`; needs `CAST`, now installed by `00_config.R` if missing) makes
every cross-validation step use kNNDM folds in feature space (Linnenbrink et al. 2024, GMD 17, 5897–5912,
`CAST::knndm(dist_space = "feature")`): the folds are chosen so that the nearest-neighbour distances in predictor
space between CV test and training points match those between the prediction domain and the training points.

| Step | Function | Called from |
|---|---|---|
| settings, stored in `CALL$KNNDM` | `knndm_setup()` | master, right after `run_init()` |
| RFE feature selection (step 6) | `knndm_rfe_index()` | `code/06_query_check.R` |
| tuning + evaluation folds (step 7b) | `knndm_folds()` | master, right after `folds()` |
| nested CV (step 9, continuous data) | `knndm_nested_last_fit()` | `code/09b_model_continuous.R` (change 8) |

Defaults of `knndm_setup()`: k = `NFOLD`, `maxp = 0.5`, `clustering = "kmeans"` (as in CAST's feature-space
example), 2000 prediction points sampled from the non-NA cells of the predictor grids, seed 123. They are saved in
`CALL$KNNDM` and `QUERY$CV` (with the W statistic and the fold of each sample). CAST flags kNNDM in feature space as
**experimental**.

The RFE in `06_query_check.R` used caret's **random** 5-fold CV, so spatially autocorrelated neighbours ended up in
both training and test folds and features could be selected because they help interpolate, not predict. If
`knndm_setup()` was called, the RFE uses kNNDM folds computed on the current samples and on the features left after
the univariate and correlation filters, and writes `02b_knndm_rfe.pdf` (distance distributions and map of the
folds) in the target folder. Otherwise `rfe_index` is `NULL` and the RFE is exactly as upstream.

## 8. Nested cross-validation (continuous models)

Upstream tunes the hyperparameters on the CV folds and then evaluates on **the same** folds, so the test folds have
influenced the choice of hyperparameters and the CV scores (R², variable importance in step 10) are optimistic. With
`knndm_setup(NESTED = TRUE)` and `knndm_folds()` run after `folds()`, for each outer fold:
1. inner kNNDM folds are computed on the outer fold's training part only;
2. hyperparameters are tuned on those inner folds;
3. the tuned model is fitted on the outer training part and predicts the outer test part.

The output keeps the same structure (one `last_fit()` per outer fold), so the evaluation (10b) is unchanged. The
workflow used for the **projections** (`final_wf`) is still tuned on all outer folds, as upstream. GLM (no
hyperparameters) is not re-tuned. Each outer fold's hyperparameters are written to the log
(`--- NESTED CV: outer fold ...`). Cost: tuning runs about NFOLD + 1 times instead of once.

## 9. Binary / categorical features

`query_check()` (section 5.2) dropped every feature with 5 or fewer unique values at the samples before the
`ENV_COR` clustering, and section 5.6 then replaced `ENV_VAR` with the clustering result, so binary predictors
(region masks, one-hot sediment classes) were silently removed whenever `ENV_COR` was set. Now:
- features with 2–5 unique values are set aside in 5.2, skip the Pearson clustering (not meaningful for them) and
  are added back to `ENV_VAR` in 5.6 (logged as `--- ENV_COR: keeping low-cardinality (categorical) features ...`);
  the RFE still evaluates them;
- in the GAM (`09b`), these features enter the formula as linear terms: `s(x, k = 3)` needs at least 3 distinct
  values and mgcv stops with "A term has fewer unique covariate combinations than specified maximum degrees of
  freedom". The other models (GLM, RF, BRT, SVM and MLP with `step_normalize()`) accept 0/1 features;
- the RFE plot counts its features from the RFE data (`n_feat`) instead of `ncol(features)` of the correlation
  step, which no longer matches `ENV_VAR` (and does not exist when `ENV_COR` is not set).

## 10. NA mask of the environmental stack

`run_init()` (section 5.4) aligns the NA cells of the environmental stack with a mask made from the first predictor
of the stack, `base_r <- base_r / base_r`, and multiplies every layer by it. Where that predictor is 0 the division
gives NaN, which terra treats as NA, so every predictor became NA in those cells. The first predictor is the first
`.nc` file in alphabetical order. With a 0/1 region mask first (`arctic_*`, 0 over ~85 % of the ocean), the stack
kept only the Arctic:
- `query_env()` moved every other sample to the nearest valid cell within 500 km (an Arctic cell) or dropped it;
- the projections covered the Arctic only.

A continuous predictor that is exactly 0 in some cells (e.g. depth 0 at the coast) lost those cells in the same
way. The mask is now `base_r * 0 + 1`: 1 where the first predictor has a value, NA where it has none.

## 11. Nearest valid cell searched within 500 km

`query_env()` (section 5) moves a sample whose cell has no predictor data to the nearest cell with data within 500 km
(or drops it). It did so with `terra::distance()` from the sample to every cell of the grid: about 10 s per sample
on the 0.05° grid (7200 × 3600 cells). OC alone has 466 such samples, so about 80 min per run.

The search now covers only a window that holds every cell within 500 km:
- the window spans 510 km on a sphere of radius 6371 km, plus 2 cells; the margin covers the ellipsoid that
  `terra::distance()` uses;
- it widens in longitude towards the poles, and covers all longitudes where it reaches a pole;
- it is split in two at the dateline.

Inside the window the code is the same (`terra::distance()`, cells without data and beyond 500 km excluded, first
nearest cell), so the result is the same. Tested against the old code on real OC samples and on edge cases
(dateline, near the poles, far inland): same cells and the same samples dropped.

## 12. `NA_SEARCH_KM`: how far a sample without predictor data may be moved

New argument of `run_init()`, `NA_SEARCH_KM = 500`, stored in `CALL$NA_SEARCH_KM`. `query_env()` uses it for the
search of change 11:
- a sample whose cell has no predictor data takes the values of the nearest cell with data within `NA_SEARCH_KM`;
- beyond that distance the sample is dropped;
- with `NA_SEARCH_KM = 0`, every such sample is dropped.

Upstream behaves as with 500 km, the default; a `CALL` saved without the field also gets 500.

For sediment targets a sample off the grid is mostly in an estuary, a fjord, a lagoon or on the coastline, where
the target behaves differently from the nearest open-water cell. The marine-sediment masters use 5 km: a sample
keeps the values of a cell with data only if that cell's centre is within 5 km (SAR: 37 of the 89 samples without
data kept, 52 dropped). Tested with SAR:
- 0 drops all 89 samples without data and keeps every other sample;
- 5 km drops 52 samples and 10 km drops 28, the samples farther than that;
- 500 km, and a missing field, give the same result as before.
