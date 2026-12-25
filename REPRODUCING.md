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

## LPP simulation (7 Mar; not used in the paper; R1 re-run: see "Linear-network simulation" below)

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

## R1 revision code (branch `r1-rerun`)

New scripts for the review round. The 7 Mar and 12 Jul files above are unchanged
except where noted, so Tables 1-3 and 6 stay reproducible from them.

| Script | Answers | What it does |
|---|---|---|
| `R/simulation/run_simulation_r1.R` | R1.1, R1.5b | Chunked, resumable simulation driver. Sets: `core` (Tables 1-3 configs), `baselines` (XGBoost `hist` depthwise / lossguide, weighted XGBoostPP), `hist_logistic` (the two `hist` baselines with the logistic loss), `rf` (spforest), `ablation` (EFB off, GBDT instead of GOSS, `max_bin` 63 / 1023). |
| `R/simulation/r1_config.R` | — | Shared set-up: model grid (`MODEL_SETS`, each entry with its own params), data, seeding. |
| `R/simulation/aggregate_r1.R` | R1.4 | N, mean, SD, median, IQR per cell; counts far-out MISE replications instead of dropping them. |
| `R/application/accident_data.R` | — | Accident data and covariates as a reusable loader (same preprocessing as the application scripts). |
| `R/application/validate.R` | R1.3, R2.1, R1.4 | Spatial-block CV and thinning splits; held-out Poisson log-likelihood on one shared quadrature; observed vs expected counts; calibration by intensity decile. |
| `R/diagnostics/envelopes.R` | R1.5a | Global `Linhom` / `linearKinhom` envelopes and DCLF tests, simulating from the fitted intensity. |

Changes to existing files, all backward compatible (defaults reproduce the 7 Mar
behaviour):

- `wrapper_spp.R`: `F_prime` is now computed for `weighted_logistic` too (it ran
  unweighted before); new `rf` model type; optional pixel-centre MISE
  (`MISE (pixel)`, no kernel smoothing) and fit-only time appended to the summary;
  `save_outputs = FALSE` skips plots and CSVs.
- `python/lgbpp.py`: `weighted_logistic` no longer raises in `lgbpp_py` (the metric
  dispatch only accepted `logistic`); `tune_lgbpp` accepts the weighted losses.

**Not backward compatible: delta of the logistic losses (20 Dec 2026).** The
logistic likelihood of Baddeley et al. (2014) uses delta = the intensity of the
dummy points. `python/lgbpp.py` and `xgbpp.py` used delta = 1/w (w = quadrature
weight). With `quadscheme.logi` every weight is |W| / (n_data + n_dummy), so 1/w =
(n_data + n_dummy)/|W| and the fitted intensity is pushed up by about
(n_data + n_dummy)/n_dummy. Test (Poisson and Thomas, linear form, runs 1-3, the
fixed hyperparameters): with the old delta the logistic fits put 1.3-1.7x the
observed count on the pixel grid; with delta = n_dummy / sum(w) they put 0.72-0.84x,
close to the Poisson-loss fits (0.87x; both under-converged at 2000 rounds with
learning rate 0.001). MIAE roughly halves for LightGBMPP-Logistic. The default is
now the dummy intensity, in Python (objectives, metric, tuning) and in R (in-sample
and held-out logistic log-likelihoods, `logistic_delta()` in
`R/simulation/lgbpp_env.R`). To reproduce the published logistic numbers set the
old behaviour before starting R:

```
LGBPP_LOGISTIC_DELTA=inv_vol      # environment variable, or
options(lgbpp.logistic_delta = "inv_vol")   # in R, before connect_python()
```

(checked: `inv_vol` reproduces the earlier rows exactly). `run_info_*.txt` records
the setting. The 7 Mar / 12 Jul scripts source the Python files directly and get
the new default too; set `LOGISTIC_DELTA = 'inv_vol'` in Python for them.

Example: one chunk, then aggregate.

```
Rscript R/simulation/run_simulation_r1.R --process=LGCP --start=1 --end=50 --sets=core,baselines
Rscript R/simulation/aggregate_r1.R --processes=LGCP
Rscript R/application/validate.R --scheme=thin --p=0.5 --reps=1 --n_trials=20
Rscript R/diagnostics/envelopes.R --what=simulation --process=Thomas --form=linear --start=1 --end=50
```

Python is found via `RETICULATE_PYTHON`, else the conda env `lgbm-env`
(override with `LGBPP_CONDAENV` / `LGBPP_CONDA`). The `rf` set needs
`remotes::install_github("biscio/spforest")`.

Verified facts used in the letter:

- GOSS warm-up: LightGBM 4.6.0 `src/boosting/goss.hpp:33` skips sampling while
  `iter < 1 / learning_rate`. At `learning_rate = 0.001` and 2000 rounds (the fixed
  trainer passes no early-stopping callback, so all 2000 always run), GOSS samples
  in exactly the second half of training.
- `FINAL_SUMMARY_CLEAN_*.xlsx` have an empty `Excluded_Runs_Log` and
  `N_Valid_Runs = 250` in every cell: no replication was excluded as an outlier.

## Setting up a new machine (Windows, RStudio)

Prerequisites: R 4.5.1, RStudio, Anaconda or Miniconda, git with access to this
private repository.

1. Clone and switch to the branch:
   ```
   git clone https://github.com/naufal012/lightgbmpp-acisc.git
   cd lightgbmpp-acisc
   git checkout r1-rerun
   ```
2. Run the setup (PowerShell, repository root):
   ```
   powershell -ExecutionPolicy Bypass -File setup\setup_windows.ps1
   ```
   It creates the conda env `lgbm-acisc` from `environment.yml` (exact builds),
   writes `.Renviron` with `RETICULATE_PYTHON`, installs the R packages pinned in
   `renv.lock` into a project library, and runs the arrival check.
3. Read `results\r1_check\check_report.txt`. `IDENTICAL` for every model means the
   machine reproduces the reference machine's numbers exactly. Any `DIFFERENT`
   means: run every table on this one machine and do not mix in numbers from
   elsewhere (LightGBM in particular changes across environments).
4. Open `lightgbmpp-acisc.Rproj` in RStudio, edit the SETTINGS block of
   `run_r1.R` (mainly `CHUNKS_PER_PROCESS` and `RUNS`), and press Source.

With `TASK <- "all"` (the default) one Background Job runs the whole planar study
phase by phase and shows its progress: serial timing pass -> simulation (each job
does its full-data replications, then the Cronie CV) -> envelopes on CV fold 1 ->
Excel summaries. Worker logs are in `logs/p_*.log`. Each phase can be switched
off (`RUN_TIMING`, `RUN_FULL`, `RUN_CV`, `RUN_THINNED`, `RUN_ENVELOPES`); re-sourcing
resumes the simulation. Results: `OUT/<process>/FINAL_SUMMARY_R1_<process>.xlsx`,
`OUT_timing/...` (timing pass) and `OUT_envelopes/<process>/<form>/`.

Every output folder receives a `run_info_<time>.txt` with the git commit, R and
Python package versions, thread settings and machine. Commit before a long run so
the stamp names a commit rather than "uncommitted changes".

`renv.lock` is generated from the reference machine by `setup/make_lockfile.R`;
`environment.yml` is the exact `conda env export` of the reference `lgbm-env`.

### Cross-validation in the simulation (Dec 2026; replaces the thinning hold-out)

`RUN_CV <- TRUE` (or `--mode=cv` on the command line) runs the thinning CV of Cronie
et al. (2024), re-implemented from `github.com/akmalabbad/NNPP`, `MLGCP/cronie_cv_core.R`:

- splits: Multinomial, K = 2. Point labels `sample.int(K, n, replace = TRUE)` under
  seed `cronie_seed(123, i, 1, 2, 0)` = `(123 + i*1000003 + 10007 + 2*1009) %% 2147483646 + 1`
  in a fixed RNG kind (Mersenne-Twister / Inversion / Rejection), the caller's RNG
  restored afterwards; i is the replication. Saved to `<form>/cv_splits/split_<i>.rds`
  with the pattern's signature and refused if either differs.
- fold k: fit on the points with label != k (loss-specific quadrature, as for the
  full pattern), validate on label == k (p = 1/K).
- error: e_gamma = sum over validation points of x^(-gamma) - sum over grid cells of
  vol * x^(1-gamma), x = p/(1-p) * rho-hat; gamma = 0.5, 1. The grid is the 101 x 201
  pixel grid; its volumes add up to the window area (checked).
- losses over folds: L1 = mean |e|, L2 = mean e^2, L3 = (mean e)^2 (L1^2 <= L2 and
  L3 <= L2 checked). Also the held-out Poisson log-likelihood of each fold on the
  grid (comparable across losses), and observed vs expected validation counts.
- held-out logistic log-likelihood (reserve metric): validation points plus the
  dummies of the model's own training quadrature of that fold, delta as in the
  logistic loss (`logistic_delta()`); comparable only within one quadrature scheme. Each fold's
  quadrature is built under seed `cronie_seed(123, i, 1, 3, k)`, so
  `recompute_metrics.R` rebuilds the same dummies.
- MISE / MIAE of the fold fits (`CV Scaled MISE (Lambda)` etc.): rho-hat / (1-p)
  (K = 2: 2 rho-hat, since a training half has intensity lambda/2) against Lambda and
  rho on the pixel grid, mean over the folds. Lambda is the main reference. Runs made
  before 25 Dec 2026 lack it: `TASK <- "cv_mise"` in `run_r1.R`
  (`R/simulation/cv_mise.R`) computes it from the saved grids, without refitting,
  into `<form>/rows/cvmise_<start>-<end>.csv`, which the aggregator merges
  (network: `TASK <- "network_cv_mise"`, rows `CV MISE (grid)`, `CV MIAE (grid)`).
  Compare it with `Scaled MISE pixel (Lambda)` of the full-data fit (same truth, grid
  and scale; sheet `MISE_full_vs_CV`), not with the smoothed `Scaled MISE`. The CV value
  is the error of a fit to half the points. Check with a correctly specified log-linear
  Poisson model, 40 replications: total intensity / truth 0.996 for both, MISE ratio
  CV / full 2.02 (half the data, twice the variance).

Rows go to `run_<i>_<sets>_cv.csv`, folds to `<form>/cv/by_fold_<i>_<sets>.csv`; the
aggregator writes `cv_by_fold.csv`, `cv_by_replication.csv`, `cv_summary.csv` and a
`CV_summary` sheet. Code: `R/simulation/cronie_cv.R`.

### Saved fitted intensities, MIAE, importance

Every fit (full data; each CV fold) is predicted on the pixel grid and saved as
`<form>/lambda_hat/run_<i>_<sets>_<full|cv>.rds` (log scale x 1e4 as integers, xz).
Patterns and true intensities are not saved: `simulate_replication()` regenerates
them from the seed. `R/simulation/recompute_metrics.R --check` recomputes MIAE,
pixel MISE, predicted counts and the CV errors from these files, without Python, and
compares them with what the run wrote.

The full-data rows carry `MIAE (Lambda)`, `MIAE (rho)`, `MISE pixel (Lambda)`,
`MISE pixel (rho)` (and `Scaled ...` versions, intensity / 500^2): Lambda is the
realised intensity `sim$intensity`, rho the marginal `sim$base_intensity` (equal for
Poisson). The paper's smoothed MISE (`Scaled MISE`) is unchanged.

Feature importance of every full-data fit goes to
`<form>/rows/importance_<i>_<sets>.csv`: split count (XGBoost `weight`, LightGBM
`split`, as in the manuscript's figures) and gain (XGBoost `total_gain`, LightGBM
`gain`), with the covariate names. It is written whatever `--save-outputs` says.

### Linear-network simulation (Dec 2026)

`TASK <- "network"` in `run_r1.R` (settings `NET_*`) runs
`R/lpp/run_simulation_lpp_r1.R` in `NET_CHUNKS` jobs and then the Excel summary
(`aggregate_r1.R --processes=LPP`). Same workflow as the planar run: full-data fits
plus Cronie CV (Multinomial, K = 2, seed 123, gamma 0.5 and 1), held-out Poisson and
logistic log-likelihoods, saved log lambda-hat, importance, delta = dummy intensity.
Output `results/r1cv_lpp/LPP/<form>/` in the planar layout (`rows/`, `cv/`,
`cv_splits/`, `lambda_hat/`). Shared set-up in `R/lpp/lpp_r1_common.R`.

- Design of the 7 Mar network run: Nganjuk network (11,736 segments, length 59,494),
  covariates n_Lajur, n_Jalur, distance to traffic lights, coefficients
  (0.9, 0.4, -0.8), about 2000 points, forms linear / complex / complex_sparse,
  `set.seed(i)`. Hyperparameters are the planar ones; quadrature lengths are divided
  by sf (not sf^2, the 7 Mar units slip).
- The process is an inhomogeneous Poisson process on the network, so the realised
  and the marginal intensity coincide (no Lambda / rho split).
- Evaluation grid: every segment cut into equal pieces of at most 5 units
  (18,516 pieces), grid point = piece midpoint, weight = piece length (weights sum to
  the network length). `MIAE (grid)`, `MISE (grid)`, `Predicted Events (grid)` on it.
  The 7 Mar smoothed `MISE (Network)` and `MISE (quadrature)` are kept.
- Three small components of the network (332 segments, 2.4% of its length) have no
  traffic light: distance is Inf there, given to the models as missing, as in the
  7 Mar quadratures. The true intensity there is defined (and low).
- `R/lpp/recompute_lpp.R --form=<f> --start --end --check` recomputes the grid metrics
  (exact) and the CV values (lambda-hat at a point = its grid piece; close, not exact,
  because the distance covariate varies within a piece).
- Logistic dummies are random (`runiflpp`); each CV fold's quadrature is built under
  `cv_quad_seed(i, k)`, so the recompute script can regenerate them.
- No network envelopes (linearKinhom per replication is too slow).

### Thinning hold-out in the simulation (old, 12-13 Dec run)

`RUN_THINNED <- TRUE` in `run_r1.R` (or `--mode=thin --thin-p=0.5` on the command
line) thins each replication once (seed `i + 1e6`), fits the training part with the
loss-specific quadrature, and scores the held-out part: held-out Poisson
log-likelihood on one shared quadrature per replication (multiplier `(1-p)/p`),
observed vs expected held-out events, and pixel-centre MISE of `lambda-hat / p`.
Rows go to `run_<i>_<sets>_thin.csv`; the aggregator reports `mode = full` and
`mode = thin` separately. Code: `R/simulation/thinning_sim.R`.

### Envelopes (R1.5a)

`R/diagnostics/envelopes.R` follows Artis, Choiruddin, Coeurjolly & Letue
(arXiv:2512.23772, Sec. 4.2): recentred L~(r) = L(r) - r (K~ on the network), 95%
global envelope with the extreme rank length criterion (Myllymaki et al. 2017,
package GET), 199 simulations, distances outside the envelope reported. The null
intensity is the fitted LightGBMPP / XGBoostPP intensity. The null process follows
the data (`ENV_NULL <- "process"`, `--null=process`): rpoispp, rThomas or rLGCP with
the clustering parameters of `simulate_processes.R`; the "truth" row then uses the
marginal intensity rho. `--null=poisson` gives the Poisson null of the 12 Dec run.
By default (`ENV_HOLDOUT <- TRUE`, `ENV_SPLIT <- "cv"`) the tested pattern is the
validation half of CV fold 1 and the intensity is the fold-1 fit, p/(1-p) *
lambda-hat = lambda-hat for K = 2, read from the saved grids (no refit), so the
tested points were not used to fit lambda-hat (no plug-in bias). `ENV_SPLIT <-
"thin"` restores the old `THIN_P` thinning. The curves of every replication go to
`curves_<mode>_<start>_<end>.csv.gz`; PNGs only for the first 10 replications of a
chunk; `R/diagnostics/plot_envelope_from_csv.R` draws any other. The planar
window is the rectangle the simulation mask represents; every simulated pattern
uses that same window (23x faster than the mask for Thomas). About 1.5 min per
replication for the true intensity plus the four core models.

### MISE

The reported MISE is the paper's smoothed MISE (predictions at the dummy points
kernel-smoothed with `Smooth()`), in both modes (`Scaled MISE`, `Scaled MISE
(thinned)`). The pixel-centre MISE is optional (`PIXEL_MISE <- TRUE` /
`--pixel-mise=TRUE`). The smoothed MISE reuses the predictions already made at the
quadrature points instead of predicting a second time; `setup/check_reference.R`
confirms the numbers are unchanged.

Envelope normalisation: `Linhom` is computed with `normpower = 2`, which makes
the test invariant to a constant factor in the fitted intensity. With the default
(`normpower = 1`) the fitted totals' level errors (0.8x-1.3x with the fixed
hyperparameters) produced spurious departures over the whole r range; on Poisson
data (no clustering) false rejections dropped from 7/8 to 4/8 with `normpower = 2`,
while clustered Thomas data stayed rejected (7/8). Interpret the Poisson scenario's
rejection rate as each model's first-order-misfit baseline.
