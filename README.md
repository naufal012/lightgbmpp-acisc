# LightGBMPP — code behind the ACISC paper

Code, data and run records for the paper on LightGBM-based intensity estimation for
spatial point processes (`Main-ACISC_R1.tex`). The model fits the log-intensity of a
point process with gradient boosting under a Poisson or a logistic composite
likelihood, on a planar window or on a linear network.

The repository has two layers:

- **The R1 revision workflow** (branch `r1-rerun`): one launcher, `run_r1.R`, that
  runs the revised simulation study end to end. Start here to run anything new.
- **The record of the original paper runs**: the exact code behind Tables 1-3 and 6,
  kept unchanged. [REPRODUCING.md](REPRODUCING.md) maps every table to the artefact
  that produced it.

For a general-purpose, tidied packaging see
[`naufal012/lightgbm-spatial-point-process`](https://github.com/naufal012/lightgbm-spatial-point-process).

---

## Quick start (R1 workflow)

Requirements: Windows, R 4.5.1, RStudio, Anaconda or Miniconda, git.

**1. Get the code**

```
git clone https://github.com/naufal012/lightgbmpp-acisc.git
cd lightgbmpp-acisc
git checkout r1-rerun
```

**2. Set up (once per machine, about 15-30 minutes)**

```
powershell -ExecutionPolicy Bypass -File setup\setup_windows.ps1
```

This creates the conda environment `lgbm-acisc` from `environment.yml` (exact
package builds), writes `.Renviron` so R finds that Python, installs the R packages
pinned in `renv.lock` into a project library, and runs a 5-minute **arrival check**
that re-computes one replication and compares it with the reference machine. Read
`results\r1_check\check_report.txt`:

- `IDENTICAL` for every model: this machine reproduces the reference numbers exactly.
- `DIFFERENT`: fine to use, but produce every table on this one machine and do not
  mix in numbers from another one (LightGBM in particular changes across
  environments).

After `git pull`, run the setup again if `renv.lock` or `environment.yml` changed.

**3. Run**

Open `lightgbmpp-acisc.Rproj` in RStudio, open `run_r1.R`, edit the SETTINGS block
and press **Source**. The settings that usually change:

```r
TASK <- "all"                # the whole planar study, phase by phase
RUNS <- 1:250                # replications (try 1:3 first as a dry run)
CHUNKS_PER_PROCESS <- 5      # parallel jobs = 3 processes x this
```

Keep the number of parallel jobs at most the number of **physical** cores minus one,
and allow about 1.5 GB of RAM per job.

`TASK <- "all"` starts one Background Job, `pipeline`, that runs four phases in order
and reports progress in its log:

| Phase | What it does | Switch |
|---|---|---|
| 1. Timing pass | `TIMING_RUNS` replications, serially, alone on the machine. **Use these fit times in the paper** — parallel jobs slow each fit by up to ~25%. | `RUN_TIMING` |
| 2. Simulation | All scenarios (3 processes x 3 intensity forms), in parallel. Each job runs its full-data replications, then the thinned ones. | `RUN_FULL`, `RUN_THINNED` |
| 3. Envelopes | Held-out ERL envelopes for `ENV_RUNS` replications. | `RUN_ENVELOPES` |
| 4. Summaries | Excel workbooks. | always |

Pressing Source again with the same settings **resumes**: finished replications
are skipped. Results do not depend on the number of jobs (verified: 1 vs 4 jobs give
identical numbers), because every replication is seeded by its own index and every
fit is single-threaded.

Single phases are available as `TASK <- "check" | "simulation" | "timing" |
"envelopes" | "aggregate"`.

### Where the results go

```
results/r1/<process>/FINAL_SUMMARY_R1_<process>.xlsx     main results
          /<process>/<form>/rows/run_<i>_<sets>.csv       one file per replication
                                    run_<i>_<sets>_thin.csv  (thinned mode)
results/r1_timing/<process>/FINAL_SUMMARY_R1_<process>.xlsx   timings for the paper
results/r1_envelopes/<process>/<form>/erl_*.csv, L_env_*.png  envelope tests
logs/p_*.log                                              worker logs
```

Each workbook has three sheets: **Summary** (one row per form x mode x model: N,
mean, SD, median, IQR of every metric, and the number of far-out replications),
**Runs** (every replication) and **Errors**. Every output folder also gets a
`run_info_<time>.txt` with the git commit, package versions and machine.

### What is computed

**Models** (`SETS`):

| Set | Models |
|---|---|
| `core` | LightGBMPP and XGBoostPP, Poisson and logistic loss — the four configurations of Tables 1-3 |
| `baselines` | XGBoost `hist` (depth-wise and loss-guided growth), weighted XGBoostPP (Poisson, logistic) |
| `ablation` | LightGBMPP-Poisson without EFB, with GBDT instead of GOSS, with `max_bin` 63 and 1023 |
| `rf` | spatial random forest (`spforest`) — implemented, not yet tested |

All use the fixed hyperparameters of Tables 1-3 (`learning_rate = 0.001`, no L1/L2,
`num_leaves = 63` / `max_depth = 6`, 2000 rounds).

**Modes**:

- **Full-data** — each model is fitted to the whole simulated pattern. Metrics: MISE
  against the true intensity (smoothed, as in the paper; pixel-centre MISE optional
  with `PIXEL_MISE <- TRUE`), in-sample Poisson and logistic log-likelihood,
  predicted vs true number of events, fit time.
- **Thinned** — each replication is split by independent thinning (retention
  `THIN_P`); models are fitted to the training part and scored on the held-out part:
  held-out Poisson log-likelihood on one quadrature shared by all models and losses,
  observed vs expected held-out events, and MISE of lambda-hat / p.

**Envelopes**: recentred inhomogeneous L-function, L(r) - r, with a 95% global
envelope (extreme rank length, Myllymaki et al. 2017; package `GET`) from 199
simulations of a Poisson process with the **fitted** intensity — following Artis,
Choiruddin, Coeurjolly & Letue (arXiv:2512.23772). By default the model is fitted to
a thinned half and the envelope is built for the held-out half, so the tested points
were not used to fit the intensity.

### Not ready yet

- Road-network envelope (too slow; off via `ENV_NETWORK <- FALSE`).
- Road-accident hold-out validation (`TASK <- "validate"`): implemented in
  `R/application/validate.R`, not yet run with full tuning.
- `rf` set: needs `spforest`, untested.

---

## Layout

```
run_r1.R          launcher (edit SETTINGS, press Source)
R/
  pipeline.R      TASK = "all": the phases above
  jobs.R          starting worker processes and waiting for them
  simulation/
    run_simulation_r1.R   R1 driver: chunked, resumable, both modes
    r1_config.R           model grid (MODEL_SETS), data, seeding
    thinning_sim.R        thinned hold-out evaluation
    sim_worker.R          one pipeline job (full, then thinned)
    timing_pass.R         serial timing pass
    aggregate_r1.R        Excel summaries
    lgbpp_env.R           Python connection, run_info stamp
    simulate_processes.R  simulators (unchanged since 7 Mar)
    wrapper_spp.R         fit + evaluate one model (backward compatible)
    run_simulation_spp.R  original runner (unchanged, provenance)
  diagnostics/envelopes.R ERL envelopes (planar and network)
  application/
    accident_data.R       accident data loader
    validate.R            spatial-block and thinning validation
    application_poisson.R, application_logistic.R   original Table 6 scripts
  lpp/                    linear-network simulation study (not in the paper)
python/
  lgbpp.py, xgbpp.py      custom objectives, metrics, Optuna tuners
setup/
  setup_windows.ps1, setup.R   one-shot setup
  check_reference.R            arrival check; reference numbers in reference/
  make_lockfile.R              regenerates renv.lock
notebooks/        Colab driver and aggregation notebooks of the original runs
results/7mar/     the summary tables as published
data/             BCI covariates and tree patterns; Nganjuk accident data
renv.lock, environment.yml, requirements.txt
```

---

## The original paper runs

| | Simulation (Tables 1-3) | Application (Table 6) |
|---|---|---|
| When | 7 Mar 2026 | 12 Jul 2026 |
| Where | Colab, `notebooks/chunked_r_full.ipynb` | local, `lgbm-env` |
| Hyperparameters | fixed, no tuning | Optuna (trial count: see REPRODUCING.md) |
| Replications | runs 1-300 per process; runs 251-300 are listed in `error_indices_*.txt`, so 1-250 were used | single fit per model and loss |

The 7 Mar run was driven by the notebook, not by `R/simulation/run_simulation_spp.R`
(which ships with `N_SIMULATIONS <- 1`). Its package versions on Colab were never
recorded. Re-running the same code on another machine reproduces the simulated
patterns exactly but not every fit: on the replication checked (Poisson,
complex_sparse, run 1), XGBoostPP matched the 7 Mar numbers closely while LightGBMPP
differed by several standard deviations. New and old numbers should therefore not
be mixed in one table.

Fixed hyperparameters of Tables 1-3:

| | |
|---|---|
| LightGBM | `boosting_type = "goss"`, `top_rate = 0.2`, `other_rate = 0.2`, `is_enable_bundle = TRUE`, `max_conflict_rate = 0.1`, `max_bin = 255`, `bin_construct_sample_cnt = 200000`, `min_data_in_bin = 3`, `deterministic = TRUE`, `num_threads = 1` |
| XGBoost | `booster = "gbtree"`, `subsample = 1.0`, `tree_method = "exact"`, `nthread = 1` |
| Both | `learning_rate` / `eta` `= 0.001`, L1 `= 0`, L2 `= 0`, `num_leaves = 63` / `max_depth = 6`, 2000 rounds |

At `learning_rate = 0.001` LightGBM's GOSS does not sample during the first
1/learning_rate = 1000 rounds (LightGBM 4.6.0, `src/boosting/goss.hpp`), so it is
active in the second half of training only.

The original application scripts are run with
`source("R/application/application_poisson.R")` (or `_logistic.R`); they expect the
data under the original folder names, see REPRODUCING.md.

## Loss functions

All four are in `python/lgbpp.py` and `python/xgbpp.py`. The model predicts `f(u)` on
the log-intensity scale, so the estimated intensity is `lambda(u) = exp(f(u))`.

| `loss` | Use |
|---|---|
| `"poisson"` | Poisson composite likelihood |
| `"weighted_poisson"` | Poisson with an `F_prime` cluster correction |
| `"logistic"` | Baddeley logistic composite likelihood |
| `"weighted_logistic"` | logistic with the cluster correction |

`F_prime` is the inhomogeneous K-function minus its Poisson value, taken at the
median nearest-neighbour distance and clamped at zero. In the simulation it is
computed with the true intensity. The paper's tables use the unweighted losses; the
weighted ones are R1 baselines.

LightGBM's `feval` returns `(name, value, is_higher_better)`, XGBoost's returns
`(name, value)`, so the two metric implementations are not interchangeable.

## Data

**BCI forest plot** (`data/bci/`): `bci.covars.Rda` holds the covariate rasters
`convi, Cu, dem, devmean, difmean, grad, K, mrvbf, Nmin, P, pH, solar, twi`;
elevation (`elev`) is taken from spatstat's `bei.extra`. The simulation uses
`grad, elev, Cu, Nmin, P, pH, solar, twi`, standardised, on the BCI window rescaled by
`scale_factor = 500`, with 2000 expected points per replication. `tree/` holds point
patterns for eight species.

**Nganjuk traffic accidents** (`data/accident/`): events recorded by Polres Nganjuk,
East Java, in the yearly files `accident_2022.xlsx` ... `accident_2025.xlsx`,
projected with `+proj=utm +zone=49` (northern-hemisphere formulas, so northings are
negative), multiplied by 0.1 and snapped to `nganjuk_linnet_rescaled.rds`.
Covariates: network distance to the nearest traffic light (`trafficlights.csv`) and
lane / carriageway counts from the network marks.

Note: `dataall.csv` stores longitude and latitude in **degrees**, but the original
application scripts treat them as projected coordinates, so all 1,945 of its events
fall outside the network and are dropped. Table 6 therefore uses the 2022-2025
events only (4,077). `accident_data.R` reproduces this by default and can include
them correctly with `include_dataall = TRUE`.

## Citation

Add the paper citation here on acceptance.
