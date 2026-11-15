# Reproducing the results in the paper

Two separate runs produced the numbers in `Main-ACISC_R1.tex`. They used different
code, so this file records exactly which artefact produced which table.

## Tables 1-3 — simulation study (the "7 Mar run")

**Driver:** `notebooks/chunked_r_full.ipynb` (Colab, 3 Mar 2026).
It defines `run_chunk(process_name, start_run, end_run)`, sources `strauss_pp.R`
(= `R/simulation/simulate_processes.R`) and `wrapper-sim-v2.R`
(= `R/simulation/wrapper_spp.R`), and loops `for (i in start_run:end_run)` with
`set.seed(i)`. It was invoked in chunks:

```r
chunk("Poisson", 1, 100);  chunk("Poisson", 101, 200);  chunk("Poisson", 201, 300)
chunk("Thomas",  1, 100);  chunk("Thomas",  101, 200);  chunk("Thomas",  201, 300)
chunk("LGCP",    1, 100);  chunk("LGCP",    101, 200);  chunk("LGCP",    201, 300)
```

So runs 1-300 per process, of which 250 survived cleaning (`N_Valid_Runs = 250`,
matching "mean (standard deviation) over 250 replications" in the captions).

`R/simulation/run_simulation_spp.R` is the standalone runner. It is byte-identical
to the copy in the 7 Mar code folder, but it carries `N_SIMULATIONS <- 1` and was
**not** the driver for that run. Use the notebook, or set `N_SIMULATIONS` yourself.

**Hyperparameters:** fixed, not tuned (`analysis_type = "fixed"`) —
`learning_rate = 0.001`, `lambda_l1 = 0`, `lambda_l2 = 0`, `num_leaves = 63`,
`deterministic = TRUE`, `num_threads = 1`. The output folders are named
`lgb_fixed_poisson_run_<i>` etc. for this reason.

**Aggregation:** `notebooks/simulation_results_aggregation.ipynb` (10 Mar) turns the
per-run output into `FINAL_SUMMARY_CLEAN_<process>.xlsx`, kept here under
`results/7mar/`. Those files are what Tables 1-3 print, means and SDs alike. The R
code only writes the uncleaned `FINAL_SUMMARY_<process>.xlsx`; the outlier exclusion
and the `Excluded_Runs_Log` sheet come from the notebook.

Note on Table 3 (LGCP): the large `LightGBMPP_p` MISE (1.15e-2 to 2.20e-2, SD up to
8.98e-2) is driven by a few divergent replications. The paper's conclusion already
describes LightGBMPP with Poisson loss as unstable under LGCP.

## Table 6 — road accident application (12 Jul run)

`python/lgbpp.py` and `python/xgbpp.py` in this repo are the **12 Jul 2026**
versions (17,557 and 18,078 bytes as stored on Drive) — the ones that produced
Table 6. Relative to the June packaging in `naufal012/lightgbm-spatial-point-process`
they add:

- `optuna.samplers.TPESampler(seed=42)` on the study, and `'seed': 42` in the
  LightGBM params;
- `'min_child_weight': 1e-3` and `'base_score': 0.0` in the XGBoost params, to match
  LightGBM's `min_sum_hessian_in_leaf` and `phi^(0) = 0`;
- `booster.best_iteration` instead of `booster.num_trees()` for the retrain length
  (LightGBM side; XGBoost already used it).

`min_child_weight` and `base_score` change the XGBoost fit, so Table 6's XGBoostPP
rows depend on them.

**Reading the table:** `Log-Lik` is the in-sample composite log-likelihood of the
loss used for fitting and is not comparable across losses. `Time (min)` is the
final-model fit time from `final_model_time.txt` (0.51, 0.47, 0.26, 0.28 min) — not
the whole tune-plus-fit pipeline, which took 600-730 s per model.

## LPP simulation (not used in the paper)

`notebooks/lpp_simulation_results_aggregation.ipynb` produces
`final_selected_metrics_wide_Linear.xlsx` and `..._Complex.xlsx`, kept under
`results/7mar/`. No table in the paper reports network MISE or predicted events, so
these numbers are unused. Two defects to fix before they are: there is no
`complex_sparse` aggregation, and both files carry `Process = "Linear"` in the first
column, so the Complex one is mislabelled.

## What was verified against the 7 Mar code

Compared against `G:\My Drive\WAEJUC\Code` (the 27 Feb code folder):

| File here | 7 Mar counterpart | Result |
|---|---|---|
| `R/simulation/simulate_processes.R` | `strauss_pp.R` | identical |
| `R/simulation/wrapper_spp.R` | `wrapper-sim-v2.R` | identical |
| `R/simulation/run_simulation_spp.R` | `run-sim-new-all.R` | identical |
| `R/lpp/*` | `sim-lpp.R`, `wrapper-sim-lpp.R`, `run-sim-lpp.R`, `Code linquad_080524.R` | identical |
| `python/lgbpp.py`, `python/xgbpp.py` | `lgbpp.py` (23 Dec), `xgbpp.py` (6 Nov) | objective and metric functions identical; `tune_*` differs |

The `tune_*` differences do not affect Tables 1-3, because the simulation runs with
fixed hyperparameters and never calls them. The older version scored every loss with
the Poisson formula `sum(pred_event) - sum(exp(pred_dummy) * vol)`; the version here
computes the logistic composite log-likelihood when `loss == "logistic"`.

## Known gaps

- **Dependency versions are only half recorded.** `environment.yml` is the `lgbm-env`
  conda export of 2 Jan 2026 and pins the local environment: Python 3.12.7,
  lightgbm 4.6.0, xgboost 3.0.5, optuna 4.5.0, numpy 2.3.3, pandas 2.3.3,
  tqdm 4.67.1, scikit-learn 1.7.2. `requirements.txt` mirrors the Python packages.
  That environment is the one behind the application runs — but the export predates
  the 12 Jul run by six months, so the versions may have moved before Table 6 was
  produced.

  The 7 Mar simulation ran on Colab, where `notebooks/chunked_r_full.ipynb` does an
  unpinned `pip install -q xgboost lightgbm pandas optuna`. Those versions were
  never recorded and cannot be recovered. The notebook's own output does record
  spatstat 3.5-1 on the R side.
- Tables 5 and 7 (Ryno, COVID) were produced by a co-author; no source files here.
