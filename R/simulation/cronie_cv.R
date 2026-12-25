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
# Held-out log-likelihoods of fold k (lambda-hat = p/(1-p) * rho-hat at the validation
# points X_v):
#   Poisson   sum_{X_v} log lambda-hat - sum_cells vol_c lambda-hat(u_c)   (pixel grid,
#             the same for every model; comparable across losses)
#   logistic  sum_{X_v} log(lambda-hat / (lambda-hat + delta))
#             + sum_{u in D} log(delta(u) / (lambda-hat(u) + delta(u)))
#             with D the dummy points of the model's OWN training quadrature of fold k
#             (pois: Poisson scheme; logi_nd2: logistic scheme) and delta the value the
#             logistic loss uses in training (logistic_delta(): the dummy intensity, or
#             1/w under the old "inv_vol" setting). At a validation point delta is that
#             of its nearest dummy (the same constant under "dummy"). Comparable only
#             between models with the same quadrature scheme (same loss). Kept as a
#             reserve metric (user, 20 Dec 2026).
# The logistic scheme's dummies are random (stratified); each fold's training
# quadrature is therefore built under seed cronie_seed(seed, i, 1, 3, k), so the
# dummies can be regenerated (recompute_metrics.R) without refitting.
#
# MISE / MIAE of fold k (Dec 2026): the training pattern keeps a point with
# probability 1-p, so rho-hat estimates (1-p) lambda and the estimate of the full
# intensity is rho-hat / (1-p) (K = 2: 2 rho-hat). It is compared on the pixel grid
# with the realised intensity Lambda (main reference, user 25 Dec 2026) and with the
# marginal rho; the replication's value is the mean over the K folds.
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
  xy <- if (inherits(X, "lpp")) as.data.frame(coords(X)) else X   # lpp: network simulation
  signature <- list(n = npoints(X), x = xy$x, y = xy$y)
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

cv_quad_seed <- function(i, k, config = CV_CONFIG) cronie_seed(config$seed, i, 1L, 3L, k)

#' Fit model `m` to the training points of fold k, its quadrature built under the
#' fold's own seed (the caller's RNG is restored).
fit_cv_fold <- function(m, sim, cvs, k, cov_images, i, config = CV_CONFIG) {
  split <- cv_fold_split(sim, cvs, k)
  cronie_with_seed(cv_quad_seed(i, k, config), fit_on_training(m, sim, split, cov_images))
}

#' The dummy points of the training quadrature of fold k for scheme `disc`, exactly
#' as fit_cv_fold() builds them (for recomputation without the model).
cv_fold_dummies <- function(sim, cvs, k, disc, cov_images, i, config = CV_CONFIG) {
  split <- cv_fold_split(sim, cvs, k)
  tq <- cronie_with_seed(cv_quad_seed(i, k, config), build_sim_quad(split$train, disc, cov_images, num_sim_points))
  tq$delta <- logistic_delta(tq$vol, tq$label == 0)
  tq[tq$label == 0, ]
}

#' Held-out logistic log-likelihood (see header). lam_val, lam_dummy: lambda-hat at
#' the validation points and at the dummies; d_dum: delta at the dummies; nn: index
#' of each validation point's nearest dummy.
heldout_logistic_loglik <- function(lam_val, lam_dummy, d_dum, nn) {
  d_val <- d_dum[nn]
  sum(log(lam_val / (lam_val + d_val))) + sum(log(d_dum / (lam_dummy + d_dum)))
}

#' MISE and MIAE of a fold fit on the grid, vs Lambda and vs rho (raw scale).
#' rho_grid: intensity fitted to the training points; p: validation probability.
cv_grid_errors <- function(rho_grid, tr, vol, p) {
  lam <- rho_grid / (1 - p)
  eL <- grid_errors(lam, tr$Lambda, vol); eR <- grid_errors(lam, tr$rho, vol)
  c(mise_Lambda = eL[["MISE"]], mise_rho = eR[["MISE"]], miae_Lambda = eL[["MIAE"]], miae_rho = eR[["MIAE"]])
}

#' Per-replication rows of the fold MISE/MIAE: mean over the folds, scaled like the
#' full-data metrics. e: one row per fold with the columns of cv_grid_errors();
#' NA if a fold failed.
cv_mise_rows <- function(e, sf) {
  data.frame(Parameter = c("CV Scaled MISE (Lambda)", "CV Scaled MISE (rho)",
                           "CV Scaled MIAE (Lambda)", "CV Scaled MIAE (rho)"),
             Value = signif(c(mean(e$mise_Lambda) / sf^4, mean(e$mise_rho) / sf^4,
                              mean(e$miae_Lambda) / sf^2, mean(e$miae_rho) / sf^2), 8))
}

#' One model, all K folds of one replication.
#' Returns list(by_fold = data.frame, log_grid = list(fold1 = ..., fold2 = ...)).
#' by_fold has one row per fold x gamma: prediction error, held-out Poisson
#' log-likelihood of the validation points on the grid (intensity x = p/(1-p) rho-hat),
#' observed and expected validation counts, MISE/MIAE on the grid, fit time.
run_cv_analysis <- function(m, sim, cvs, grid, cov_images, i, config = CV_CONFIG, tr = truth_on_grid(sim, grid)) {
  rows <- list(); log_grid <- list()
  for (k in seq_len(cvs$K)) {
    split <- cv_fold_split(sim, cvs, k)
    status <- "OK"; detail <- ""; err <- rep(NA_real_, length(config$gamma))
    ll <- NA_real_; expd <- NA_real_; fit_time <- NA_real_; ll_logi <- NA_real_; n_dum <- NA_integer_
    ge <- c(mise_Lambda = NA_real_, mise_rho = NA_real_, miae_Lambda = NA_real_, miae_rho = NA_real_)
    tryCatch({
      fit <- fit_cv_fold(m, sim, cvs, k, cov_images, i, config)
      fit_time <- fit$fit_time
      lg <- fit$logpred(grid)
      log_grid[[paste0("fold", k)]] <- lg
      rho_grid <- exp(lg)
      ge <- cv_grid_errors(rho_grid, tr, grid$vol, cvs$p)
      rho_val <- exp(fit$logpred(points_df(split$test, cov_images)))
      err <- vapply(config$gamma, function(g) cronie_prediction_error(rho_val, rho_grid, grid$vol, cvs$p, g), 0)
      mult <- cvs$p / (1 - cvs$p)
      expd <- mult * sum(rho_grid * grid$vol)
      ll <- sum(log(mult * rho_val)) - expd
      dum <- fit$tq; dum$delta <- logistic_delta(dum$vol, dum$label == -1); dum <- dum[dum$label == -1, ]
      n_dum <- nrow(dum)
      nn <- nncross(split$test, ppp(dum$x, dum$y, window = Window(split$test), check = FALSE), what = "which")
      ll_logi <- heldout_logistic_loglik(mult * rho_val, mult * exp(fit$logpred(dum)), dum$delta, nn)
    }, error = function(e) { status <<- "failure"; detail <<- conditionMessage(e) })
    rows[[k]] <- data.frame(run = i, model_id = m$id, fold = k, K = cvs$K, p_val = cvs$p,
                            gamma = config$gamma, n_train = npoints(split$train),
                            n_val = npoints(split$test), error = err,
                            heldout_loglik = ll, heldout_expected = expd,
                            heldout_logistic_loglik = ll_logi, quad = m$disc, n_dummy = n_dum,
                            mise_Lambda = ge[["mise_Lambda"]], mise_rho = ge[["mise_rho"]],
                            miae_Lambda = ge[["miae_Lambda"]], miae_rho = ge[["miae_rho"]],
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
  out <- data.frame(Parameter = c(par, "CV Holdout Log-Likelihood", "CV Holdout Log-Likelihood per Event",
                           "CV Holdout Logistic Log-Likelihood", "CV Holdout Logistic Log-Likelihood per Event",
                           "CV Observed Events", "CV Expected Events", "CV Fit Time (mins)",
                           "CV K", "CV failed folds"),
             Value = c(signif(val, 8), sum(f1$heldout_loglik), sum(f1$heldout_loglik) / sum(f1$n_val),
                       sum(f1$heldout_logistic_loglik), sum(f1$heldout_logistic_loglik) / sum(f1$n_val),
                       sum(f1$n_val), sum(f1$heldout_expected), round(sum(f1$fit_time_mins), 4),
                       f1$K[1], sum(f1$status != "OK")))
  # The network driver has no Lambda/rho fold errors; it calls this function too.
  if ("mise_Lambda" %in% names(f1)) out <- rbind(out, cv_mise_rows(f1, scale_factor))
  out
}
