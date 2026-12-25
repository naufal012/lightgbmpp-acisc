# =============================================================
# Shared set-up for the R1 simulation scripts
# (run_simulation_r1.R, R/diagnostics/envelopes.R)
# =============================================================
# Source with REPO set to the repository root. Defines: the Python bridge, the
# simulators and run_analysis(), the trainers, MODEL_SETS, FORMS, SIMULATE,
# bci.covars / win / scale_factor / num_sim_points, and make_cov_images().

suppressPackageStartupMessages({
  library(reticulate); library(dplyr); library(ggplot2); library(spatstat)
  library(openxlsx); library(RColorBrewer); library(viridis)
})
source(file.path(REPO, "R/simulation/lgbpp_env.R"))
# options(r1.no_python = TRUE) skips Python, for scripts that only read saved
# results (recompute_metrics.R); the trainers then cannot be called.
if (!isTRUE(getOption("r1.no_python"))) connect_python(REPO)
source(file.path(REPO, "R/simulation/simulate_processes.R"))
source(file.path(REPO, "R/simulation/wrapper_spp.R"))
source(file.path(REPO, "R/simulation/thinning_sim.R"))
source(file.path(REPO, "R/simulation/eval_grid.R"))
source(file.path(REPO, "R/simulation/cronie_cv.R"))

# Trainers called by run_analysis(). Unlike run_simulation_spp.R they add no
# hyperparameters of their own: everything comes from the MODEL_SETS entry.
train_lgbpp_fixed <- function(X, y, vol, loss, F_prime, base_params) {
  train_set <- lgb$Dataset(data = as.matrix(X), label = pd$Series(y), feature_name = names(X))
  lgbpp_py(data = train_set, vol = pd$Series(vol), params = base_params, loss = loss,
           F_prime = F_prime, num_boost_round = 2000L)
}
train_xgbpp_fixed <- function(X, y, vol, loss, F_prime, base_params) {
  dtrain <- xgb$DMatrix(data = as.matrix(X), label = pd$Series(y))
  dtrain$feature_names <- names(X)
  xgbpp_py(dtrain = dtrain, vol = pd$Series(vol), params = base_params, loss = loss,
           F_prime = F_prime, num_boost_round = 2000L)
}

# --- Model grid ------------------------------------------------------------
# Parameters of the 7 Mar run (run_simulation_spp.R lines 45, 53, 95-108), merged.
P_XGB <- list(booster = "gbtree", subsample = 1.0, nthread = 1L, tree_method = "exact",
              verbosity = 0L, eta = 0.001, alpha = 0, lambda = 0, max_depth = 6L)
P_LGB <- list(boosting_type = "goss", top_rate = 0.2, other_rate = 0.2,
              is_enable_bundle = TRUE, max_conflict_rate = 0.1, max_bin = 255L,
              bin_construct_sample_cnt = 200000L, min_data_in_bin = 3L,
              deterministic = TRUE, verbose = -1L, num_threads = 1L,
              learning_rate = 0.001, lambda_l1 = 0, lambda_l2 = 0, num_leaves = 63L)
with_p <- function(base, ...) utils::modifyList(base, list(...))

MODEL_SETS <- list(
  # The four configurations of Tables 1-3.
  core = list(
    list(id = "xgb_poisson",  type = "xgb", loss = "poisson",  disc = "pois",     params = P_XGB),
    list(id = "xgb_logistic", type = "xgb", loss = "logistic", disc = "logi_nd2", params = P_XGB),
    list(id = "lgb_poisson",  type = "lgb", loss = "poisson",  disc = "pois",     params = P_LGB),
    list(id = "lgb_logistic", type = "lgb", loss = "logistic", disc = "logi_nd2", params = P_LGB)
  ),
  # R1.1. hist + depthwise is XGBoost's histogram method with its default growth;
  # hist + lossguide grows leaf-wise like LightGBM (max_leaves = num_leaves = 63,
  # depth unlimited). Weighted XGBoostPP uses the exact method as in the core set.
  # F_prime for the weighted losses comes from Kinhom with the TRUE intensity
  # (wrapper_spp.R section 3), as in the original weighted_poisson code.
  baselines = list(
    list(id = "xgb_hist_depthwise_poisson", type = "xgb", loss = "poisson", disc = "pois",
         params = with_p(P_XGB, tree_method = "hist", grow_policy = "depthwise", max_bin = 255L)),
    list(id = "xgb_hist_lossguide_poisson", type = "xgb", loss = "poisson", disc = "pois",
         params = with_p(P_XGB, tree_method = "hist", grow_policy = "lossguide",
                         max_leaves = 63L, max_depth = 0L, max_bin = 255L)),
    list(id = "xgb_weighted_poisson",  type = "xgb", loss = "weighted_poisson",  disc = "pois",     params = P_XGB),
    list(id = "xgb_weighted_logistic", type = "xgb", loss = "weighted_logistic", disc = "logi_nd2", params = P_XGB)
  ),
  # Logistic-loss counterparts of the two hist baselines, so that XGBoost exact, XGBoost
  # hist and LightGBM are compared under both losses (25 Dec 2026). A set of its own:
  # rows are named after the sets, so the finished core+baselines rows are not refitted.
  hist_logistic = list(
    list(id = "xgb_hist_depthwise_logistic", type = "xgb", loss = "logistic", disc = "logi_nd2",
         params = with_p(P_XGB, tree_method = "hist", grow_policy = "depthwise", max_bin = 255L)),
    list(id = "xgb_hist_lossguide_logistic", type = "xgb", loss = "logistic", disc = "logi_nd2",
         params = with_p(P_XGB, tree_method = "hist", grow_policy = "lossguide",
                         max_leaves = 63L, max_depth = 0L, max_bin = 255L))
  ),
  # R1.1. Package defaults except Ntree; OOB tuning is available via params$oob_grid
  # (see train_spforest in wrapper_spp.R) but multiplies the cost by the grid size.
  rf = list(
    list(id = "rf_spforest", type = "rf", loss = "poisson", disc = "pois",
         params = list(Ntree = 100L))
  ),
  # R1.5b. One component switched off at a time, Poisson loss, against lgb_poisson.
  # Note: LightGBM's GOSS does not sample while iter < 1/learning_rate (goss.hpp:33,
  # v4.6.0), i.e. for the first 1000 of 2000 rounds at learning_rate = 0.001.
  ablation = list(
    list(id = "lgb_poisson_no_efb",  type = "lgb", loss = "poisson", disc = "pois",
         params = with_p(P_LGB, is_enable_bundle = FALSE)),
    list(id = "lgb_poisson_gbdt",    type = "lgb", loss = "poisson", disc = "pois",
         params = with_p(P_LGB, boosting_type = "gbdt", top_rate = NULL, other_rate = NULL)),
    list(id = "lgb_poisson_bin63",   type = "lgb", loss = "poisson", disc = "pois",
         params = with_p(P_LGB, max_bin = 63L)),
    list(id = "lgb_poisson_bin1023", type = "lgb", loss = "poisson", disc = "pois",
         params = with_p(P_LGB, max_bin = 1023L))
  )
)

# --- Data and scenarios (as in run_simulation_spp.R) -----------------------
load(file.path(REPO, "data/bci/bci.covars.Rda"))
data(bei, package = "spatstat.data")
bci.covars$elev <- bei.extra$elev
win <- Window(bci.covars[[1]])
scale_factor <- 500
num_sim_points <- 2000

FORMS <- list(
  linear         = list(names = c("grad","elev","Cu","Nmin","P","pH","solar","twi"),
                        coef  = c(0.03, 0.03, -0.01, 0.02, 0.01, -0.01, 0.02, -0.01)),
  complex        = list(names = c("grad","elev","Cu","Nmin","P","pH","solar","twi"),
                        coef  = c(0.03, 0.03, -0.01, 0.02, 0.01, -0.01, 0.02, -0.01)),
  complex_sparse = list(names = c("grad","elev"), coef = c(0.03, 0.03))
)
SIMULATE <- list(Poisson = simulate_poisson_process, Thomas = simulate_thomas_process,
                 LGCP = simulate_lgc_process)

# Covariate images exactly as the simulators build them (rescale, then standardise).
make_cov_images <- function(cov_names) {
  out <- lapply(cov_names, function(nm)
    standardize_im(rescale(bci.covars[[nm]], s = scale_factor, unitname = c("km", "kms"))))
  setNames(out, cov_names)
}

# Replication i of (process, form): seeded exactly as in the 7 Mar run.
simulate_replication <- function(process, form, i) {
  f <- FORMS[[form]]
  set.seed(i)
  SIMULATE[[process]](covariate_names = f$names, coefficients = f$coef, bci_covars = bci.covars,
                      bei_window = win, n_points = num_sim_points, scale_factor = scale_factor,
                      intensity_form = form)
}

pick_sim_data <- function(sim, disc) {
  switch(disc, pois = sim$sim_data_full_pois, logi = sim$sim_data_full_logi,
         logi_nd2 = sim$sim_data_full_logi_nd2)
}
