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
#
# Set-up (network, covariates, models, quadratures, evaluation grid) lives in
# R/lpp/lpp_r1_common.R. Added for R1:
#   * every model carries its own params: the four paper configurations ("core"),
#     XGBoost hist depthwise / lossguide ("baselines", R1.1), LightGBM component
#     toggles ("ablation", R1.5b);
#   * --modes=full,cv[,thin]:
#       full  fitted to all points (as the 7 Mar run);
#       cv    thinning cross-validation of Cronie et al. (Multinomial, K = 2,
#             seed 123, gamma 0.5 and 1; R/simulation/cronie_cv.R), as the planar
#             re-run of Dec 2026: prediction errors and losses L1-L3, held-out
#             Poisson log-likelihood on the network grid, held-out logistic
#             log-likelihood with each model's own fold-training dummies;
#       thin  the old single p = 0.5 thinning hold-out (8 Dec trial; provenance);
#   * evaluation grid on the network (pieces of <= 5 units, weights = lengths):
#     MIAE, MISE and predicted count of every full-data fit; every fit's log
#     lambda-hat on the grid is saved (<form>/lambda_hat/; CV fits also at their
#     validation points, entry "fold<k>_val"), so the metrics can be recomputed
#     without refitting (R/lpp/recompute_lpp.R --check);
#   * feature importance (split counts and gain) of every full-data fit
#     (<form>/rows/importance_<i>_<sets>.csv);
#   * the smoothed network MISE of the 7 Mar run and the unsmoothed MISE on the
#     Poisson quadrature of the full pattern are kept for continuity;
#   * one CSV per replication (resumable), fit-only time, run_info_*.txt.
# Output layout <out>/LPP/<form>/... as the planar <out>/<process>/<form>/..., so
#   Rscript R/simulation/aggregate_r1.R --out=<out> --processes=LPP
# writes <out>/LPP/FINAL_SUMMARY_R1_LPP.xlsx.
#
# The simulated process is an inhomogeneous Poisson process on the network
# (rpoislpp): the realised intensity is the marginal one (Lambda = rho), and the
# weighted XGBoostPP losses are not run (their correction F' is zero).
#
# Usage, from the repository root:
#   Rscript R/lpp/run_simulation_lpp_r1.R --start=1 --end=5 --forms=linear \
#           --sets=core,baselines --modes=full,cv --out=results/r1cv_lpp [--save-maps=1]
# --save-maps=k saves the true and smoothed fitted intensity maps of replications
# <= k (full data, core + baselines) to <out>/LPP/<form>/maps/run_<i>.rds.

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
                       modes = "full,cv", thin_p = "0.5", out = "results/r1cv_lpp",
                       save_maps = "0", save_grid = "TRUE", repo = getwd()))
opt$start <- as.integer(opt$start); opt$end <- as.integer(opt$end)
opt$thin_p <- as.numeric(opt$thin_p); stopifnot(opt$thin_p > 0, opt$thin_p < 1)
opt$save_maps <- as.integer(opt$save_maps); opt$save_grid <- as.logical(opt$save_grid)
for (k in c("forms", "sets", "thin_sets", "modes")) opt[[k]] <- strsplit(opt[[k]], ",")[[1]]
REPO <- normalizePath(opt$repo, winslash = "/")
source(file.path(REPO, "R/lpp/lpp_r1_common.R"))

# --- Cronie CV on the network --------------------------------------------------
#' Fit model m to the training points of fold k; quadrature (random logistic
#' dummies) and fit under the fold's own seed, as fit_cv_fold() in the plane.
fit_lpp_cv_fold <- function(m, train, i, k) {
  cronie_with_seed(cv_quad_seed(i, k), {
    tq <- build_lpp_quad(train, m$disc)
    c(fit_lpp(m, tq), list(tq = tq))
  })
}

#' One model, all K folds of one replication (network version of run_cv_analysis()).
run_cv_lpp <- function(m, X, cvs, grid, i, truth_g, config = CV_CONFIG) {
  rows <- list(); log_grid <- list()
  for (k in seq_len(cvs$K)) {
    f <- cvs$folds[[k]]; train <- X[f$train]; test <- X[f$validation]
    status <- "OK"; detail <- ""; err <- rep(NA_real_, length(config$gamma))
    ll <- NA_real_; expd <- NA_real_; fit_time <- NA_real_; ll_logi <- NA_real_; n_dum <- NA_integer_
    ge <- data.frame(mise = NA_real_, miae = NA_real_)
    tryCatch({
      fit <- fit_lpp_cv_fold(m, train, i, k)
      fit_time <- fit$fit_time
      lg <- fit$logpred(grid)
      log_grid[[paste0("fold", k)]] <- lg
      rho_grid <- exp(lg)
      ge <- net_cv_errors(rho_grid, truth_g, grid$vol, cvs$p)
      lv <- fit$logpred(lpp_points_df(test))
      log_grid[[paste0("fold", k, "_val")]] <- lv   # validation points, for exact recompute
      rho_val <- exp(lv)
      err <- vapply(config$gamma, function(g) cronie_prediction_error(rho_val, rho_grid, grid$vol, cvs$p, g), 0)
      mult <- cvs$p / (1 - cvs$p)
      expd <- mult * sum(rho_grid * grid$vol)
      ll <- sum(log(mult * rho_val)) - expd
      tq <- fit$tq; d_all <- logistic_delta(tq$vol, !tq$label); dum <- tq[!tq$label, ]
      n_dum <- nrow(dum)
      nn <- nncross(as.ppp(test), ppp(dum$x, dum$y, window = as.owin(L), check = FALSE), what = "which")
      ll_logi <- heldout_logistic_loglik(mult * rho_val, mult * exp(fit$logpred(dum)), d_all[!tq$label], nn)
    }, error = function(e) { status <<- "failure"; detail <<- conditionMessage(e) })
    rows[[k]] <- data.frame(run = i, model_id = m$id, fold = k, K = cvs$K, p_val = cvs$p,
                            gamma = config$gamma, n_train = length(f$train), n_val = length(f$validation),
                            error = err, heldout_loglik = ll, heldout_expected = expd,
                            heldout_logistic_loglik = ll_logi, quad = m$disc, n_dummy = n_dum,
                            mise = ge$mise, miae = ge$miae,
                            fit_time_mins = fit_time, status = status, detail = detail)
  }
  list(by_fold = do.call(rbind, rows), log_grid = log_grid)
}

# --- Driver -------------------------------------------------------------------
FORM_OK <- c("linear", "complex", "complex_sparse")
stopifnot(all(opt$forms %in% FORM_OK), all(opt$modes %in% c("full", "cv", "thin")))
out_root <- file.path(REPO, opt$out, "LPP")
write_run_info(out_root, REPO)
sets_tag <- paste(opt$sets, collapse = "+")

t_grid <- Sys.time()
grid <- build_net_grid()
cat(sprintf("Network grid: %d pieces of <= %g units, total length %.6g (%.2f min)\n", nrow(grid),
            NET_GRID_H, sum(grid$vol), as.numeric(Sys.time() - t_grid, units = "mins")))
if (any(!stats::complete.cases(grid[, FEATS])))
  cat(sprintf("  note: %d grid points have a missing covariate\n", sum(!stats::complete.cases(grid[, FEATS]))))

for (form in opt$forms) {
  form_dir <- file.path(out_root, form)
  rows_dir <- file.path(form_dir, "rows"); dir.create(rows_dir, recursive = TRUE, showWarnings = FALSE)
  maps_dir <- file.path(form_dir, "maps")
  lh_dir <- file.path(form_dir, "lambda_hat"); cv_dir <- file.path(form_dir, "cv")
  for (i in opt$start:opt$end) {
    files <- c(full = file.path(rows_dir, sprintf("run_%04d_%s.csv", i, sets_tag)),
               cv   = file.path(rows_dir, sprintf("run_%04d_%s_cv.csv", i, sets_tag)),
               thin = file.path(rows_dir, sprintf("run_%04d_%s_thin.csv", i, paste(opt$thin_sets, collapse = "+"))))
    todo <- opt$modes[!file.exists(files[opt$modes])]
    if (!length(todo)) { cat(sprintf("[skip] %s run %d\n", form, i)); next }
    graphics.off()
    cat(sprintf("\n=== LPP | %s | run %d | %s ===\n", form, i, paste(todo, collapse = "+")))
    t_sim <- Sys.time()
    sim <- simulate_lpp_replication(form, i)
    X <- sim$sim_points_lpp
    cat(sprintf("    simulated %d points (%.2f min)\n", npoints(X), as.numeric(Sys.time() - t_sim, units = "mins")))
    truth <- sim$intensity_linim_1D
    truth_g <- truth_at(truth, grid)
    # Shared evaluation quadrature of the 8 Dec trial = the Poisson quadrature of
    # the full pattern ("MISE (quadrature)").
    eval_q <- sim$sim_data_full
    lam_true_q <- truth_at(truth, as.data.frame(coords(lpp(eval_q[, c("x", "y")], L))))

    # ---------------- full data
    if ("full" %in% todo) {
      maps <- list(); rows <- list(); log_grid <- list(); imp <- list()
      for (m in pick_models(opt$sets)) {
        set.seed(i)
        res <- tryCatch({
          t0 <- Sys.time()
          qdf <- if (m$disc == "pois") sim$sim_data_full else sim$sim_data_full_logi
          qdf$label <- as.logical(qdf$label)
          fit <- fit_lpp(m, qdf)
          lam <- exp(fit$logpred(qdf))
          lam_q <- exp(fit$logpred(eval_q))
          lg <- fit$logpred(grid); log_grid[[m$id]] <- list(full = lg)
          bi <- booster_importance(m$type, fit$model, FEATS)
          if (!is.null(bi)) imp[[m$id]] <- cbind(process = "LPP", form = form, run = i, model_id = m$id, bi)
          map <- smoothed_map(lam, qdf)
          if (i <= opt$save_maps && m$id %in% c(sapply(MODEL_SETS$core, `[[`, "id"),
                                                sapply(MODEL_SETS$baselines, `[[`, "id")))
            maps[[m$id]] <- map
          rbind(data.frame(Parameter = c("Log-Likelihood (fitted loss)", "Predicted Events", "True Events",
                                         "MISE (Network)", "MISE (quadrature)", "Fit Time (mins)"),
                           Value = c(fitted_loglik(m$loss, lam, qdf), sum(lam * qdf$vol),
                                     npoints(X), smoothed_mise(truth, map),
                                     quad_mise(lam_true_q, lam_q, eval_q$vol), fit$fit_time)),
                net_grid_rows(lg, truth_g, grid$vol),
                data.frame(Parameter = "Computation Time (mins)",
                           Value = as.numeric(Sys.time() - t0, units = "mins")))
        }, error = function(e) {
          message(sprintf("[error] %s run %d %s (full): %s", form, i, m$id, conditionMessage(e)))
          data.frame(Parameter = "error", Value = NA_real_)
        })
        res$run <- i; res$model_id <- m$id; res$model <- m$type; res$mode <- "full"
        res$loss <- paste0(m$loss, "_", m$disc)
        rows[[length(rows) + 1]] <- res
        cat(sprintf("    full  %-28s done\n", m$id))
      }
      if (length(imp))
        write.csv(do.call(rbind, imp), file.path(rows_dir, sprintf("importance_%04d_%s.csv", i, sets_tag)), row.names = FALSE)
      if (opt$save_grid && length(log_grid))
        save_lambda_hat(lh_dir, i, opt$sets, "full", "LPP", form, log_grid, grid)
      if (length(maps)) {
        dir.create(maps_dir, recursive = TRUE, showWarnings = FALSE)
        saveRDS(list(truth = truth, points = X, fitted = maps), file.path(maps_dir, sprintf("run_%d.rds", i)))
      }
      write.csv(bind_rows(rows), files[["full"]], row.names = FALSE)   # resume marker: last
    }

    # ---------------- Cronie CV
    if ("cv" %in% todo) {
      cvs <- cv_split(X, i, CV_CONFIG, file.path(form_dir, "cv_splits", sprintf("split_%04d.rds", i)))
      cat(sprintf("    CV: K = %d, fold sizes %s\n", cvs$K, paste(tabulate(cvs$labels, cvs$K), collapse = "/")))
      rows <- list(); by_fold <- list(); log_grid <- list()
      for (m in pick_models(opt$sets)) {
        t0 <- Sys.time()
        cv <- run_cv_lpp(m, X, cvs, grid, i, truth_g)
        by_fold[[m$id]] <- cv$by_fold
        if (length(cv$log_grid)) log_grid[[m$id]] <- cv$log_grid
        res <- rbind(cv_summary_rows(cv$by_fold),
                     net_cv_mise_rows(cv$by_fold[cv$by_fold$gamma == CV_CONFIG$gamma[1], ]),
                     data.frame(Parameter = "Computation Time (mins)", Value = as.numeric(Sys.time() - t0, units = "mins")))
        if (any(cv$by_fold$status != "OK"))
          message(sprintf("[cv failure] %s run %d %s: %s", form, i, m$id,
                          paste(unique(cv$by_fold$detail[cv$by_fold$status != "OK"]), collapse = "; ")))
        res$run <- i; res$model_id <- m$id; res$model <- m$type; res$mode <- "cv"
        res$loss <- paste0(m$loss, "_", m$disc)
        rows[[length(rows) + 1]] <- res
        cat(sprintf("    cv    %-28s done\n", m$id))
      }
      dir.create(cv_dir, recursive = TRUE, showWarnings = FALSE)
      bf <- do.call(rbind, by_fold); bf <- cbind(process = "LPP", form = form, bf)
      write.csv(bf, file.path(cv_dir, sprintf("by_fold_%04d_%s.csv", i, sets_tag)), row.names = FALSE)
      if (opt$save_grid && length(log_grid))
        save_lambda_hat(lh_dir, i, opt$sets, "cv", "LPP", form, log_grid, grid)
      write.csv(bind_rows(rows), files[["cv"]], row.names = FALSE)
    }

    # ---------------- old thinning hold-out (8 Dec trial)
    if ("thin" %in% todo) {
      p <- opt$thin_p; mult <- (1 - p) / p
      set.seed(i + 1e6)
      keep <- runif(npoints(X)) < p
      train <- X[keep]; test <- X[!keep]
      cat(sprintf("    thinned: %d train / %d test (p = %.2f)\n", npoints(train), npoints(test), p))
      test_df <- lpp_points_df(test); train_df <- lpp_points_df(train)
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
