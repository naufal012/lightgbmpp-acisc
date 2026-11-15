# LightGBMPP — code behind the ACISC paper

Code, data and run records for the paper on LightGBM-based intensity estimation for
spatial point processes (`Main-ACISC_R1.tex`). The model fits the log-intensity of a
point process with gradient boosting under a Poisson or a logistic composite
likelihood, on a planar window (SPP) or on a linear network (LPP).

This repository holds **the versions that produced the published numbers**. For the
general-purpose, tidied packaging see
[`naufal012/lightgbm-spatial-point-process`](https://github.com/naufal012/lightgbm-spatial-point-process)
— it is close but not identical, and its README does not describe either paper run.

**[REPRODUCING.md](REPRODUCING.md) is the authoritative record**: it maps each table
in the paper to the artefact that produced it, and lists what is known to be missing.

## Layout

```
python/
  lgbpp.py      LightGBMPP: custom objectives, metrics, Optuna tuner
  xgbpp.py      XGBoostPP: the same for XGBoost (comparison model)
R/
  simulation/   planar SPP study: simulate_processes.R, wrapper_spp.R,
                run_simulation_spp.R
  lpp/          linear-network study: simulate_lpp.R, wrapper_lpp.R,
                run_simulation_lpp.R, linquad.R
  application/  application_poisson.R, application_logistic.R
notebooks/
  chunked_r_full.ipynb                    Colab driver for the 7 Mar simulation run
  simulation_results_aggregation.ipynb    builds FINAL_SUMMARY_CLEAN_<process>.xlsx
  lpp_simulation_results_aggregation.ipynb  builds final_selected_metrics_wide_*.xlsx
results/7mar/   the summary tables as published
data/
  bci/          BCI covariates (elev, grad, aspect, convex, beers) + tree1-8
  accident/     Nganjuk road network, accident records 2022-2025, weather,
                traffic lights, precomputed PCF
environment.yml / requirements.txt
```

## The two runs

| | Simulation (Tables 1-3) | Application (Table 6) |
|---|---|---|
| When | 7 Mar 2026 | 12 Jul 2026 |
| Where | Colab, via `notebooks/chunked_r_full.ipynb` | local, `lgbm-env` |
| Hyperparameters | fixed, no tuning | Optuna, 50 trials |
| Replications | runs 1-300 per process, 250 valid | single fit per model/loss |

They used different code paths, which is why both are documented separately in
REPRODUCING.md. In particular `R/simulation/run_simulation_spp.R` is **not** what
drove the 7 Mar run — the notebook is.

## Setup

```bash
conda env create -f environment.yml   # creates lgbm-env (Python 3.12.7)
conda activate lgbm-env
```

`requirements.txt` carries the same pins for pip users. R side (>= 4.1):

```r
install.packages(c(
  "reticulate", "spatstat", "spatstat.geom", "spatstat.explore",
  "spatstat.linnet", "spatstat.random", "lightgbm", "xgboost",
  "ggplot2", "viridis", "RColorBrewer", "openxlsx", "tictoc",
  "dplyr", "tidyr", "readr", "lubridate", "sf", "sp"
))
```

The 7 Mar run used spatstat 3.5-1. Point R at the conda environment before loading
anything else:

```r
library(reticulate)
use_condaenv("lgbm-env", required = TRUE)
```

## Running the simulation study

Either open `notebooks/chunked_r_full.ipynb` and call `run_chunk(process, from, to)`
as it was for the paper:

```r
chunk("Poisson", 1, 100); chunk("Poisson", 101, 200); chunk("Poisson", 201, 300)
# and likewise for "Thomas" and "LGCP"
```

or use the standalone runner, setting the replication count yourself:

```r
# R/simulation/run_simulation_spp.R, line 71
N_SIMULATIONS <- 250   # ships as 1
```

Both seed per replication with `set.seed(i)`, so runs are reproducible by index.
They write `simulation_results/<process>/<intensity>/` plus
`FINAL_SUMMARY_<process>.xlsx`. The paper's tables are the **CLEAN** files, which
come from `notebooks/simulation_results_aggregation.ipynb` — the R code does not
produce them.

Fixed hyperparameters, as used for Tables 1-3:

| | |
|---|---|
| LightGBM | `boosting_type = "goss"`, `top_rate = 0.2`, `other_rate = 0.2`, `is_enable_bundle = TRUE`, `max_conflict_rate = 0.1`, `max_bin = 255`, `bin_construct_sample_cnt = 200000`, `min_data_in_bin = 3`, `deterministic = TRUE`, `num_threads = 1` |
| XGBoost | `booster = "gbtree"`, `subsample = 1.0`, `tree_method = "exact"`, `nthread = 1` |
| Both | `learning_rate` / `eta` `= 0.001`, L1 `= 0`, L2 `= 0`, `num_leaves = 63` |

## Running the application

```r
source("R/application/application_poisson.R")    # Poisson loss
source("R/application/application_logistic.R")   # logistic loss
```

Tuning writes `lightgbm/<loss>/optuna_search_results.csv` and
`lightgbm/<loss>/final_model_time.txt` (and the `xgboost/` equivalents). The paper's
Time column is that final-model fit time, not the whole pipeline.

## Loss functions

All four are in `python/lgbpp.py`. The model predicts `f(u)` on the log-intensity
scale, so the estimated intensity is `lambda(u) = exp(f(u))`.

| `loss` | Use |
|---|---|
| `"poisson"` | Poisson composite likelihood with case-control normalisation |
| `"weighted_poisson"` | Poisson plus an `F_prime` cluster correction |
| `"logistic"` | Baddeley logistic composite likelihood |
| `"weighted_logistic"` | logistic plus the cluster correction |

`F_prime` is estimated from the inhomogeneous K-function (`Kinhom` on a window,
`Knet` on a network), taken at the median nearest-neighbour distance and clamped at
zero. The simulation study and the application both use the unweighted variants.

Note that LightGBM's `feval` must return `(name, value, is_higher_better)` while
XGBoost's returns `(name, value)`, so the two metric implementations are not
interchangeable.

## Data

**BCI forest plot** (`data/bci/`): covariate rasters `elev`, `grad`, `aspect`,
`convex`, `beers`, and point patterns for eight tree species. The simulation study
uses the BCI window, rescaled by `scale_factor = 500`, with 2000 points per
replication.

**Nganjuk traffic accidents** (`data/accident/`): events recorded by Polres Nganjuk,
East Java. The pipeline reads the yearly `.xlsx` files, parses Indonesian datetime
strings, projects WGS84 to UTM zone 49S, snaps events to
`nganjuk_linnet_rescaled.rds`, and builds the case-control dataset with linear
quadrature weights from `R/lpp/linquad.R`.

## Citation

Add the paper citation here on acceptance.
