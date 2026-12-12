# =============================================================
# R1 simulation on the linear network (Nganjuk road network)
# =============================================================
#
# Network counterpart of R/simulation/run_simulation_r1.R. The 7 Mar network run
# (run_simulation_lpp.R, kept untouched as the provenance copy) is reproduced in
# design: same network, covariates, coefficients, intensity forms, simulator
# (simulate_lpp.R), seeds set.seed(i) and quadratures. Hyperparameters are those of
# the planar Tables 1-3 (R/simulation/r1_config.R), NOT of the 7 Mar network run
# (lambda / lambda_l2 = 50, colsample_bytree = 1/3): boosting starts at
# log-intensity 0 (Algorithm 4), and with an L2 penalty of 50 at learning rate
# 0.001 the 2000 rounds do not reach the level of the intensity; on a thinned
# half (about 1000 points) the fitted total was about 1% of the observed count
# (smoke test, 8 Dec 2026). The penalty was masking a units slip: wrapper_lpp.R
# divides the quadrature weights (lengths) by sf^2 as if they were areas, so the
# total measure is |L| / sf^2 ~ 0.004 and, without the penalty, the first Newton
# steps overflow. Here weights are divided by sf (length / length), total measure
# |L| / sf ~ 15, close to the planar study, and lambda = exp(f) / sf.
# Added for R1:
#   * every model carries its own params (MODEL_SETS below): the four paper
#     configurations ("core"), XGBoost hist depthwise / lossguide ("baselines",
#     R1.1), LightGBM component toggles ("ablation", R1.5b);
#   * --modes=full,thin: full-data fits as before, and the thinning hold-out of
#     thinning_sim.R (R1.3 / R1.4 / R2.1) carried over to the network;
#   * an unsmoothed MISE on the shared Poisson quadrature next to the smoothed
#     network MISE of the 7 Mar run;
#   * one CSV per replication (resumable), fit-only time, run_info_*.txt.
#
# The simulated process is an inhomogeneous Poisson process on the network
# (rpoislpp), so the weighted XGBoostPP losses are not run: their correction
# F' is zero for a Poisson process.
#
# Held-out score, as in thinning_sim.R: with train = points kept with prob. p,
#   LL_test = sum_{x in test} log(m lam(x)) - m * sum_{u in Q} lam(u) w(u),
#   m = (1 - p) / p, Q = the Poisson linequad of the FULL pattern (one per
#   replication, shared by every model and loss). lam / p estimates lambda.
#
# Usage, from the repository root:
#   Rscript R/lpp/run_simulation_lpp_r1.R --start=1 --end=5 --forms=linear \
#           --sets=core,baselines,ablation --thin-sets=core,baselines \
#           --modes=full,thin --thin-p=0.5 --out=results/r1_lpp [--save-maps=1]
# --save-maps=k saves the true and fitted intensity maps of replications <= k
# (full data, core + baselines) to <out>/LPP/<form>/maps/run_<i>.rds.

suppressPackageStartupMessages({
  library(reticulate); library(dplyr); library(spatstat); library(spatstat.linnet)
  library(spatstat.geom); library(sf)
})

parse_args <- function(defaults) {
  args <- if (exists("R1_ARGS", envir = globalenv())) get("R1_ARGS", envir = globalenv()) else commandArgs(trailingOnly = TRUE)
  for (a in args) {
    kv <- strsplit(sub("^--", "", a), "=", fixed = TRUE)[[1]]
    defaults[[gsub("-", "_", kv[1])]] <- if (length(kv) == 1) TRUE else kv[2]
  }
  defaults
}
opt <- parse_args(list(start = "1", end = "1", forms = "linear,complex,complex_sparse",
                       sets = "core,baselines", thin_sets = "core,baselines",
                       modes = "full,thin", thin_p = "0.5", out = "results/r1_lpp",
                       save_maps = "0", repo = getwd()))
opt$start <- as.integer(opt$start); opt$end <- as.integer(opt$end)
opt$thin_p <- as.numeric(opt$thin_p); stopifnot(opt$thin_p > 0, opt$thin_p < 1)
opt$save_maps <- as.integer(opt$save_maps)
for (k in c("forms", "sets", "thin_sets", "modes")) opt[[k]] <- strsplit(opt[[k]], ",")[[1]]
REPO <- normalizePath(opt$repo, winslash = "/")

source(file.path(REPO, "R/simulation/lgbpp_env.R"))
connect_python(REPO)
source(file.path(REPO, "R/lpp/linquad.R"))
# simulate_lpp.R starts with source('Code linquad_080524.R') (its 7 Mar file name,
# = R/lpp/linquad.R, sourced above). Evaluate the rest unchanged.
local({
  src <- readLines(file.path(REPO, "R/lpp/simulate_lpp.R"), warn = FALSE)
  stopifnot(grepl("linquad", src[1]))
  eval(parse(text = src[-1]), envir = globalenv())
})

# --- Network and covariates (as run_simulation_lpp.R, sections 2.1) -----------
L <- readRDS(file.path(REPO, "data/accident/nganjuk_linnet_rescaled.rds"))
datatl <- read.csv(file.path(REPO, "data/accident/trafficlights.csv"), header = TRUE, sep = ";")
# sp::spTransform to "+proj=utm +zone=49 ellps=WGS84" in the 7 Mar code; the same
# projection through sf (WGS84 is the default ellipsoid either way).
tl_sf <- st_transform(st_as_sf(datatl, coords = c("Long", "Lat"), crs = 4326),
                      "+proj=utm +zone=49 +ellps=WGS84")
tl_lpp <- lpp(0.1 * st_coordinates(tl_sf), L)
f_dist_tl <- distfun.lpp(tl_lpp)

linmarks <- marks(L$lines)
linmarks$n_Lajur <- as.numeric(as.character(linmarks$n_Lajur)); linmarks$n_Lajur[is.na(linmarks$n_Lajur)] <- 0
linmarks$n_Jalur <- as.numeric(as.character(linmarks$n_Jalur)); linmarks$n_Jalur[is.na(linmarks$n_Jalur)] <- 0
seg_fun <- function(z) { force(z); function(x, y, seg, tp) z[seg] }
COVS <- list(n_Lajur  = linfun(seg_fun(linmarks$n_Lajur), L),
             n_Jalur  = linfun(seg_fun(linmarks$n_Jalur), L),
             Jarak_TL = f_dist_tl)
COEF <- c(n_Lajur = 0.9, n_Jalur = 0.4, Jarak_TL = -0.8)
FEATS <- names(COVS)
NUM_SIM_POINTS <- 2000
TOTAL_LENGTH <- sum(lengths_psp(as.psp(L)))

# --- Models -----------------------------------------------------------------
# As P_XGB / P_LGB in R/simulation/r1_config.R (Tables 1-3).
P_XGB <- list(booster = "gbtree", subsample = 1.0, nthread = 1L, tree_method = "exact",
              verbosity = 0L, eta = 0.001, alpha = 0, lambda = 0, max_depth = 6L)
P_LGB <- list(boosting_type = "goss", top_rate = 0.2, other_rate = 0.2,
              is_enable_bundle = TRUE, max_conflict_rate = 0.1, max_bin = 255L,
              bin_construct_sample_cnt = 200000L, min_data_in_bin = 3L,
              deterministic = TRUE, verbose = -1L, num_threads = 1L,
              learning_rate = 0.001, lambda_l1 = 0, lambda_l2 = 0, num_leaves = 63L)
with_p <- function(base, ...) utils::modifyList(base, list(...))
MODEL_SETS <- list(
  core = list(
    list(id = "xgb_poisson",  type = "xgb", loss = "poisson",  disc = "pois", params = P_XGB),
    list(id = "xgb_logistic", type = "xgb", loss = "logistic", disc = "logi", params = P_XGB),
    list(id = "lgb_poisson",  type = "lgb", loss = "poisson",  disc = "pois", params = P_LGB),
    list(id = "lgb_logistic", type = "lgb", loss = "logistic", disc = "logi", params = P_LGB)),
  baselines = list(
    list(id = "xgb_hist_depthwise_poisson", type = "xgb", loss = "poisson", disc = "pois",
         params = with_p(P_XGB, tree_method = "hist", grow_policy = "depthwise", max_bin = 255L)),
    list(id = "xgb_hist_lossguide_poisson", type = "xgb", loss = "poisson", disc = "pois",
         params = with_p(P_XGB, tree_method = "hist", grow_policy = "lossguide",
                         max_leaves = 63L, max_depth = 0L, max_bin = 255L))),
  ablation = list(
    list(id = "lgb_poisson_no_efb",  type = "lgb", loss = "poisson", disc = "pois",
         params = with_p(P_LGB, is_enable_bundle = FALSE)),
    list(id = "lgb_poisson_gbdt",    type = "lgb", loss = "poisson", disc = "pois",
         params = with_p(P_LGB, boosting_type = "gbdt", top_rate = NULL, other_rate = NULL)),
    list(id = "lgb_poisson_bin63",   type = "lgb", loss = "poisson", disc = "pois",
         params = with_p(P_LGB, max_bin = 63L)),
    list(id = "lgb_poisson_bin1023", type = "lgb", loss = "poisson", disc = "pois",
         params = with_p(P_LGB, max_bin = 1023L)))
)
pick_models <- function(sets) {
  bad <- setdiff(sets, names(MODEL_SETS)); if (length(bad)) stop("Unknown set(s): ", paste(bad, collapse = ", "))
  unlist(MODEL_SETS[sets], recursive = FALSE)
}

# --- Helpers ------------------------------------------------------------------
#' Covariates at network locations given as a data frame with x, y, seg, tp.
cov_at <- function(nc) {
  out <- data.frame(x = nc$x, y = nc$y)
  for (nm in FEATS) {
    v <- COVS[[nm]](x = nc$x, y = nc$y, seg = nc$seg, tp = nc$tp)
    v[!is.finite(v)] <- NA
    out[[nm]] <- v
  }
  out
}

#' Quadrature for an lpp, built as simulate_LPP_process() builds it (steps 6-7).
build_lpp_quad <- function(X, disc) {
  Q <- switch(disc, pois = linequad(X), logi = quadscheme.logi.linnet(X, dummytype = "binomial"))
  qdf <- bind_rows(as.data.frame(Q$data), as.data.frame(Q$dummy))
  nc <- as.data.frame(coords(lpp(qdf[, c(1, 2)], L)))
  df <- cov_at(nc)
  df$label <- is.data(Q)
  df$vol <- w.quad(Q)
  df
}

#' Fit model m to a quadrature data frame (columns x, y, FEATS, label, vol).
#' Returns the log-intensity predictor (network units) and the fit time.
#' Weights are lengths: vol / sf in the loss, lambda = exp(f) / sf (see header).
fit_lpp <- function(m, qdf) {
  sf <- min(diff(range(qdf$y)), diff(range(qdf$x)))
  X <- qdf[, FEATS, drop = FALSE]; y <- ifelse(qdf$label, 1, -1); vol <- qdf$vol / sf
  t0 <- Sys.time()
  model <- if (m$type == "lgb") {
    ds <- lgb$Dataset(data = as.matrix(X), label = pd$Series(y), feature_name = FEATS)
    lgbpp_py(data = ds, vol = pd$Series(vol), params = m$params, loss = m$loss, F_prime = 0,
             num_boost_round = 2000L)
  } else {
    dm <- xgb$DMatrix(data = as.matrix(X), label = pd$Series(y)); dm$feature_names <- FEATS
    xgbpp_py(dtrain = dm, vol = pd$Series(vol), params = m$params, loss = m$loss, F_prime = 0,
             num_boost_round = 2000L)
  }
  fit_time <- as.numeric(Sys.time() - t0, units = "mins")
  logpred <- function(df) {
    f <- df[, FEATS, drop = FALSE]
    raw <- if (m$type == "xgb") model$predict(xgb$DMatrix(f)) else model$predict(as.matrix(f))
    as.vector(raw) - log(sf)
  }
  list(logpred = logpred, fit_time = fit_time)
}

#' In-sample log-likelihood of the fitting loss on its own quadrature.
fitted_loglik <- function(loss, lam, qdf) {
  d <- qdf$label
  if (loss == "poisson") return(sum(log(lam[d])) - sum(lam * qdf$vol))
  rho <- 1 / qdf$vol
  sum(log(lam[d] / (lam[d] + rho[d]))) + sum(log(rho[!d] / (lam[!d] + rho[!d])))
}

#' Smoothed network MISE of the 7 Mar run (wrapper_lpp.R section 5): fitted
#' intensities at the dummy points, kernel-smoothed in the plane, restricted to L.
smoothed_map <- function(lam, qdf) {
  dm <- !qdf$label
  pp <- ppp(qdf$x[dm], qdf$y[dm], window = as.owin(L), marks = lam[dm], check = FALSE)
  linim(L, Smooth(pp))
}
smoothed_mise <- function(truth, map) integral((truth - map)^2) / TOTAL_LENGTH

#' Unsmoothed MISE on the shared Poisson quadrature: sum w (lambda - lam)^2 / |L|.
quad_mise <- function(lam_true_q, lam_hat_q, w) sum(w * (lam_true_q - lam_hat_q)^2) / sum(w)

# --- Driver -------------------------------------------------------------------
FORM_OK <- c("linear", "complex", "complex_sparse")
stopifnot(all(opt$forms %in% FORM_OK), all(opt$modes %in% c("full", "thin")))
out_root <- file.path(REPO, opt$out, "LPP")
write_run_info(out_root, REPO)

for (form in opt$forms) {
  rows_dir <- file.path(out_root, form, "rows"); dir.create(rows_dir, recursive = TRUE, showWarnings = FALSE)
  maps_dir <- file.path(out_root, form, "maps")
  for (i in opt$start:opt$end) {
    files <- c(full = file.path(rows_dir, sprintf("run_%04d_%s.csv", i, paste(opt$sets, collapse = "+"))),
               thin = file.path(rows_dir, sprintf("run_%04d_%s_thin.csv", i, paste(opt$thin_sets, collapse = "+"))))
    todo <- opt$modes[!file.exists(files[opt$modes])]
    if (!length(todo)) { cat(sprintf("[skip] %s run %d\n", form, i)); next }
    graphics.off()
    cat(sprintf("\n=== LPP | %s | run %d | %s ===\n", form, i, paste(todo, collapse = "+")))
    set.seed(i)
    t_sim <- Sys.time()
    sim <- simulate_LPP_process(L = L, covariates_list = COVS, coefficients = COEF,
                                n_points = NUM_SIM_POINTS, intensity_form = form, n_pix = 128)
    cat(sprintf("    simulated %d points (%.2f min)\n", npoints(sim$sim_points_lpp),
                as.numeric(Sys.time() - t_sim, units = "mins")))
    truth <- sim$intensity_linim_1D
    # Shared evaluation quadrature = the Poisson quadrature of the full pattern.
    eval_q <- sim$sim_data_full
    # (truth[X] drops points; evaluate the linim as a linfun at every node.)
    eval_nc <- as.data.frame(coords(lpp(eval_q[, c("x", "y")], L)))
    lam_true_q <- as.linfun(truth)(eval_nc$x, eval_nc$y, eval_nc$seg, eval_nc$tp)
    stopifnot(length(lam_true_q) == nrow(eval_q))
    # Nodes whose pixel is not flagged as on the network get NA; take the nearest
    # network pixel of the same image instead.
    na_q <- is.na(lam_true_q)
    if (any(na_q))
      lam_true_q[na_q] <- safelookup(as.im(truth), ppp(eval_nc$x[na_q], eval_nc$y[na_q],
                                                       window = Window(as.im(truth)), check = FALSE))
    cat(sprintf("    truth at %d nodes, %d by nearest pixel (%.2f%% of length)\n", length(na_q), sum(na_q),
                100 * sum(eval_q$vol[na_q]) / sum(eval_q$vol)))
    stopifnot(!anyNA(lam_true_q))

    # ---------------- full data
    if ("full" %in% todo) {
      maps <- list()
      rows <- list()
      for (m in pick_models(opt$sets)) {
        set.seed(i)
        res <- tryCatch({
          t0 <- Sys.time()
          qdf <- if (m$disc == "pois") sim$sim_data_full else sim$sim_data_full_logi
          qdf$label <- as.logical(qdf$label)
          fit <- fit_lpp(m, qdf)
          lam <- exp(fit$logpred(qdf))
          lam_q <- exp(fit$logpred(eval_q))
          map <- smoothed_map(lam, qdf)
          if (i <= opt$save_maps && m$id %in% c(sapply(MODEL_SETS$core, `[[`, "id"),
                                                sapply(MODEL_SETS$baselines, `[[`, "id")))
            maps[[m$id]] <- map
          data.frame(Parameter = c("Log-Likelihood (fitted loss)", "Predicted Events", "True Events",
                                   "MISE (Network)", "MISE (quadrature)", "Fit Time (mins)",
                                   "Computation Time (mins)"),
                     Value = c(fitted_loglik(m$loss, lam, qdf), sum(lam * qdf$vol),
                               npoints(sim$sim_points_lpp), smoothed_mise(truth, map),
                               quad_mise(lam_true_q, lam_q, eval_q$vol), fit$fit_time,
                               as.numeric(Sys.time() - t0, units = "mins")))
        }, error = function(e) {
          message(sprintf("[error] %s run %d %s (full): %s", form, i, m$id, conditionMessage(e)))
          data.frame(Parameter = "error", Value = NA_real_)
        })
        res$run <- i; res$model_id <- m$id; res$model <- m$type; res$mode <- "full"
        res$loss <- paste0(m$loss, "_", m$disc)
        rows[[length(rows) + 1]] <- res
        cat(sprintf("    full  %-28s done\n", m$id))
      }
      write.csv(bind_rows(rows), files[["full"]], row.names = FALSE)
      if (length(maps)) {
        dir.create(maps_dir, recursive = TRUE, showWarnings = FALSE)
        saveRDS(list(truth = truth, points = sim$sim_points_lpp, fitted = maps),
                file.path(maps_dir, sprintf("run_%d.rds", i)))
      }
    }

    # ---------------- thinning
    if ("thin" %in% todo) {
      p <- opt$thin_p; mult <- (1 - p) / p
      set.seed(i + 1e6)
      keep <- runif(npoints(sim$sim_points_lpp)) < p
      train <- sim$sim_points_lpp[keep]; test <- sim$sim_points_lpp[!keep]
      cat(sprintf("    thinned: %d train / %d test (p = %.2f)\n", npoints(train), npoints(test), p))
      test_df <- cov_at(as.data.frame(coords(test)))
      train_df <- cov_at(as.data.frame(coords(train)))
      rows <- list()
      for (m in pick_models(opt$thin_sets)) {
        set.seed(i)
        res <- tryCatch({
          t0 <- Sys.time()
          tq <- build_lpp_quad(train, m$disc)
          fit <- fit_lpp(m, tq)
          lam_tq <- exp(fit$logpred(tq))
          lam_q <- exp(fit$logpred(eval_q))
          int_q <- sum(lam_q * eval_q$vol)
          ll_test <- sum(log(mult * pmax(exp(fit$logpred(test_df)), 1e-300))) - mult * int_q
          ll_train <- sum(log(pmax(exp(fit$logpred(train_df)), 1e-300))) - int_q
          map <- smoothed_map(lam_tq / p, tq)
          data.frame(Parameter = c("Holdout Log-Likelihood", "Holdout Log-Likelihood per Event",
                                   "Holdout Observed Events", "Holdout Expected Events",
                                   "Train Log-Likelihood", "Train Log-Likelihood per Event",
                                   "Train Events", "Train Expected Events",
                                   "MISE (Network, thinned)", "MISE (quadrature, thinned)",
                                   "Fit Time (mins)", "Computation Time (mins)", "Thinning p"),
                     Value = c(ll_test, ll_test / npoints(test), npoints(test), mult * int_q,
                               ll_train, ll_train / npoints(train), npoints(train), sum(lam_tq * tq$vol),
                               smoothed_mise(truth, map), quad_mise(lam_true_q, lam_q / p, eval_q$vol),
                               fit$fit_time, as.numeric(Sys.time() - t0, units = "mins"), p))
        }, error = function(e) {
          message(sprintf("[error] %s run %d %s (thin): %s", form, i, m$id, conditionMessage(e)))
          data.frame(Parameter = "error", Value = NA_real_)
        })
        res$run <- i; res$model_id <- m$id; res$model <- m$type; res$mode <- "thin"
        res$loss <- paste0(m$loss, "_", m$disc)
        rows[[length(rows) + 1]] <- res
        cat(sprintf("    thin  %-28s done\n", m$id))
      }
      write.csv(bind_rows(rows), files[["thin"]], row.names = FALSE)
    }
  }
}
cat("\n--- LPP chunk finished ---\n")
