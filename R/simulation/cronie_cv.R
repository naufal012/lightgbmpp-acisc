# =============================================================
# Thinning cross-validation of Cronie et al. (2024) for the simulation study
# (R1 re-run of Dec 2026, PLAN_R1_CV.md task T5). Replaces the single p = 0.5
# thinning hold-out of thinning_sim.R in the launched pipeline.
# =============================================================
#
# Follows the engine of github.com/akmalabbad/NNPP, MLGCP/cronie_cv_core.R
# (re-implemented here, one point type, one replication per call):
#
#   Splits ("Multinomial", K folds): every point gets a label sample.int(K, n,
#   replace = TRUE) drawn under seed
#     cronie_seed(seed, s, type = 1, method = 2, iteration = 0)
#     = (seed + s*1000003 + type*10007 + method*1009 + iteration*37) %% 2147483646 + 1
#   with s the replication number, inside a fixed RNG kind (Mersenne-Twister,
#   Inversion, Rejection); the caller's RNG state is restored afterwards.
#   Fold k: train = label != k, validation = label == k, so each point is
#   validated once; validation probability p = 1/K.
#
#   Prediction error of fold k, with rho-hat the intensity fitted to the training
#   pattern and x = p/(1-p) * rho-hat:
#     e_gamma = sum_{validation points} x^(-gamma) - sum_cells vol_c x(u_c)^(1-gamma)
#   (gamma = 1: the second term is the window area). Losses over the K folds:
#   L1 = mean |e|, L2 = mean e^2, L3 = (mean e)^2; L1^2 <= L2 and L3 <= L2.
#
# Configuration as in NNPP mlgcp_cronie_cv.R: Multinomial, K = 2, seed = 123,
# gamma = c(0.5, 1). Evaluation only: the models keep their fixed hyperparameters.
# For K = 2, p/(1-p) = 1.
#
# Splits are saved per replication (<out>/<process>/<form>/cv_splits/split_<i>.rds)
# with a signature of the pattern and the configuration; an existing file is
# reused only if both match, so every model and the envelopes see the same folds.
# Sourced by r1_config.R.

CV_CONFIG <- list(method = "Multinomial", K = 2L, seed = 123L, gamma = c(0.5, 1))

cronie_seed <- function(seed, s, type, method, iteration) {
  as.integer((as.double(seed) + s * 1000003 + type * 10007 + method * 1009 + iteration * 37) %% 2147483646 + 1)
}

#' Evaluate `expr` with a fixed RNG kind and seed, restoring the caller's RNG.
cronie_with_seed <- function(seed, expr) {
  had <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  if (had) old <- get(".Random.seed", envir = .GlobalEnv)
  old_kind <- RNGkind()
  on.exit({
    do.call(RNGkind, as.list(old_kind))
    if (had) assign(".Random.seed", old, envir = .GlobalEnv)
    else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) rm(".Random.seed", envir = .GlobalEnv)
  }, add = TRUE)
  RNGkind("Mersenne-Twister", "Inversion", "Rejection")
  set.seed(seed)
  force(expr)
}

#' Fold labels of replication i (pattern X), saved to / checked against `path`.
#' Returns list(labels, K, p, folds = list(list(train, validation) index vectors)).
cv_split <- function(X, i, config = CV_CONFIG, path = NULL) {
  signature <- list(n = npoints(X), x = X$x, y = X$y)
  cfg <- config[c("method", "K", "seed")]
  if (!is.null(path) && file.exists(path)) {
    saved <- readRDS(path)
    if (!identical(saved$signature, signature) || !identical(saved$config, cfg) || !identical(saved$run, i))
      stop("Incompatible CV split file (pattern, run or configuration differ): ", path)
    labels <- saved$labels
  } else {
    labels <- cronie_with_seed(cronie_seed(config$seed, i, 1L, 2L, 0L),
                               sample.int(config$K, npoints(X), replace = TRUE))
    if (!is.null(path)) {
      dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
      saveRDS(list(run = i, config = cfg, signature = signature, labels = labels), path)
    }
  }
  folds <- lapply(seq_len(config$K), function(k) list(train = which(labels != k), validation = which(labels == k)))
  list(labels = labels, K = config$K, p = 1 / config$K, folds = folds)
}

#' Fold k as the list(train, test, p) that fit_on_training() expects: p is the
#' retention probability of the TRAINING pattern, (K-1)/K.
cv_fold_split <- function(sim, cvs, k) {
  f <- cvs$folds[[k]]
  list(train = sim$sim_points[f$train], test = sim$sim_points[f$validation], p = 1 - cvs$p)
}

cronie_prediction_error <- function(rho_val, rho_grid, vol, p, gamma) {
  if (any(!is.finite(rho_val) | rho_val <= 0) || any(!is.finite(rho_grid) | rho_grid <= 0))
    stop("Nonpositive or nonfinite intensity")
  xv <- p / (1 - p) * rho_val; xg <- p / (1 - p) * rho_grid
  value <- sum(xv^(-gamma)) - if (gamma == 1) sum(vol) else sum(vol * xg^(1 - gamma))
  if (!is.finite(value)) stop("Prediction error overflow or underflow")
  value
}

cronie_losses <- function(errors) {
  ans <- c(L1 = mean(abs(errors)), L2 = mean(errors^2), L3 = mean(errors)^2)
  tol <- 1e-10 * max(1, ans[["L2"]])
  if (any(!is.finite(ans)) || ans[["L1"]]^2 > ans[["L2"]] + tol || ans[["L3"]] > ans[["L2"]] + tol)
    stop("Cronie loss inequality violated")
  ans
}

#' Covariates at the points of a pattern, as the predictors expect them.
points_df <- function(X, cov_images) {
  d <- data.frame(x = X$x, y = X$y)
  for (nm in names(cov_images)) d[[nm]] <- cov_images[[nm]][X]
  d
}

#' One model, all K folds of one replication.
#' Returns list(by_fold = data.frame, log_grid = list(fold1 = ..., fold2 = ...)).
#' by_fold has one row per fold x gamma: prediction error, held-out Poisson
#' log-likelihood of the validation points on the grid (intensity x = p/(1-p) rho-hat),
#' observed and expected validation counts, fit time.
run_cv_analysis <- function(m, sim, cvs, grid, cov_images, i, config = CV_CONFIG) {
  rows <- list(); log_grid <- list()
  for (k in seq_len(cvs$K)) {
    split <- cv_fold_split(sim, cvs, k)
    status <- "OK"; detail <- ""; err <- rep(NA_real_, length(config$gamma))
    ll <- NA_real_; expd <- NA_real_; fit_time <- NA_real_
    tryCatch({
      fit <- fit_on_training(m, sim, split, cov_images)
      fit_time <- fit$fit_time
      lg <- fit$logpred(grid)
      log_grid[[paste0("fold", k)]] <- lg
      rho_grid <- exp(lg)
      rho_val <- exp(fit$logpred(points_df(split$test, cov_images)))
      err <- vapply(config$gamma, function(g) cronie_prediction_error(rho_val, rho_grid, grid$vol, cvs$p, g), 0)
      mult <- cvs$p / (1 - cvs$p)
      expd <- mult * sum(rho_grid * grid$vol)
      ll <- sum(log(mult * rho_val)) - expd
    }, error = function(e) { status <<- "failure"; detail <<- conditionMessage(e) })
    rows[[k]] <- data.frame(run = i, model_id = m$id, fold = k, K = cvs$K, p_val = cvs$p,
                            gamma = config$gamma, n_train = npoints(split$train),
                            n_val = npoints(split$test), error = err,
                            heldout_loglik = ll, heldout_expected = expd,
                            fit_time_mins = fit_time, status = status, detail = detail)
  }
  list(by_fold = do.call(rbind, rows), log_grid = log_grid)
}

#' Per-replication summary rows (Parameter/Value, like run_analysis()) of one
#' model's folds: L1-L3 per gamma, held-out log-likelihood and counts summed over
#' the folds (every point is validated once), total CV fit time.
cv_summary_rows <- function(by_fold) {
  ok <- all(by_fold$status == "OK")
  par <- character(0); val <- numeric(0)
  for (g in sort(unique(by_fold$gamma))) {
    e <- by_fold$error[by_fold$gamma == g]
    L <- if (ok) cronie_losses(e) else c(L1 = NA, L2 = NA, L3 = NA)
    par <- c(par, sprintf("CV %s (gamma=%g)", names(L), g)); val <- c(val, L)
  }
  f1 <- by_fold[by_fold$gamma == by_fold$gamma[1], ]
  data.frame(Parameter = c(par, "CV Holdout Log-Likelihood", "CV Holdout Log-Likelihood per Event",
                           "CV Observed Events", "CV Expected Events", "CV Fit Time (mins)",
                           "CV K", "CV failed folds"),
             Value = c(signif(val, 8), sum(f1$heldout_loglik), sum(f1$heldout_loglik) / sum(f1$n_val),
                       sum(f1$n_val), sum(f1$heldout_expected), round(sum(f1$fit_time_mins), 4),
                       f1$K[1], sum(f1$status != "OK")))
}
