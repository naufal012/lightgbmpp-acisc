# =============================================================
# Thinning-based hold-out evaluation for the simulation study
# (supervisor's note 1; R2.1 / R1.3 / R1.4 carried over to the simulation)
# =============================================================
#
# One independent p-thinning per replication (seeded by the replication number):
#   train = points kept with probability p  -> intensity p * lambda
#   test  = the others                      -> intensity (1 - p) * lambda
# The model is fitted to `train` with the loss-specific quadrature built exactly as
# the simulators build it, then scored on `test`:
#
#   held-out log-lik  = sum_{x in test} log(m lam(x)) - m * sum_{u in Q} lam(u) w(u)
#   with m = (1 - p) / p and Q ONE evaluation quadrature per replication (Poisson
#   quadscheme of the full pattern), shared by every model and loss;
#   MISE (thinned)    = MISE of lam / p against the true intensity, smoothed as in the
#                       paper (optionally also at pixel centres: pixel_mise = TRUE).
#
# lam is the fitted intensity of the training pattern, so lam / p estimates lambda.
# Sourced by r1_config.R; run_simulation_r1.R calls run_thinned_analysis() when
# --thinning=TRUE.

#' Training quadrature for a planar pattern, built the way simulate_*_process()
#' builds it for the full pattern (same nd for logi_nd2), plus covariates.
build_sim_quad <- function(X, disc, cov_images, n_points) {
  Q <- switch(disc,
              pois     = spatstat.geom::quadscheme(X),
              logi     = spatstat.geom::quadscheme.logi(X),
              logi_nd2 = spatstat.geom::quadscheme.logi(X, nd = sqrt(n_points)))
  all_pts <- ppp(c(Q$data$x, Q$dummy$x), c(Q$data$y, Q$dummy$y), window = Window(X), check = FALSE)
  df <- data.frame(x = all_pts$x, y = all_pts$y)
  for (nm in names(cov_images)) df[[nm]] <- cov_images[[nm]][all_pts]
  df$label <- as.integer(is.data(Q))
  df$vol <- w.quad(Q)
  df
}

#' Log-intensity predictor for a fitted model (boosting or spforest).
make_log_predictor <- function(model_type, model, features_cols) {
  function(df) {
    if (model_type == "rf") {
      lam <- lookup.im(as.im(model), df$x, df$y, naok = TRUE, strict = FALSE)
      return(log(pmax(lam, 1e-10)))
    }
    feats <- df[, features_cols, drop = FALSE]
    if (model_type == "xgb") model$predict(xgb$DMatrix(feats)) else model$predict(as.matrix(feats))
  }
}

#' Thin a replication once. Seed i + 1e6 keeps it independent of the simulation
#' seed i and of the model loop.
thin_replication <- function(sim, i, p) {
  set.seed(i + 1e6)
  keep <- runif(npoints(sim$sim_points)) < p
  list(train = sim$sim_points[keep], test = sim$sim_points[!keep], p = p)
}

#' Shared evaluation quadrature for one replication (Poisson scheme of the full
#' pattern), with covariates.
build_eval_quad <- function(sim, cov_images) {
  build_sim_quad(sim$sim_points, "pois", cov_images, num_sim_points)
}

#' Fit model entry `m` to the training part of a thinned replication.
#' Returns list(logpred, tq, fit_time (mins), F_prime). Used by
#' run_thinned_analysis() and by the held-out envelopes (R/diagnostics/envelopes.R).
fit_on_training <- function(m, sim, split, cov_images) {
  features_cols <- names(cov_images)
  tq <- build_sim_quad(split$train, m$disc, cov_images, num_sim_points)
  tq$label <- ifelse(tq$label == 1, 1, -1)
  X <- tq[, features_cols, drop = FALSE]; y <- tq$label; vol <- tq$vol

  # F_prime as in wrapper_spp.R, for the training pattern and its intensity p*lambda.
  F_prime <- 0
  if (m$loss %in% c("weighted_poisson", "weighted_logistic")) {
    k <- Kinhom(split$train, lambda = split$p * sim$intensity, correction = "translation")
    rr <- median(nndist(split$train))
    F_prime <- with(k[which.min(abs(k$r - rr)), ], trans - theo)
    if (is.na(F_prime) || is.infinite(F_prime) || F_prime < 0) F_prime <- 0
  }

  fit_start <- Sys.time()
  model <- switch(m$type,
                  lgb = train_lgbpp_fixed(X, y, vol, m$loss, F_prime, base_params = m$params),
                  xgb = train_xgbpp_fixed(X, y, vol, m$loss, F_prime, base_params = m$params),
                  rf  = train_spforest(split$train, cov_images, params = m$params))
  fit_time <- as.numeric(Sys.time() - fit_start, units = "mins")
  list(logpred = make_log_predictor(m$type, model, features_cols), tq = tq,
       fit_time = fit_time, F_prime = F_prime)
}

run_thinned_analysis <- function(m, sim, split, eval_q, cov_images, i, out_dir, pixel_mise = FALSE) {
  t_start <- Sys.time()
  features_cols <- names(cov_images)
  fit <- fit_on_training(m, sim, split, cov_images)
  logpred <- fit$logpred; tq <- fit$tq; fit_time <- fit$fit_time; F_prime <- fit$F_prime

  # Held-out score on the shared quadrature.
  mult <- (1 - split$p) / split$p
  test_df <- data.frame(x = split$test$x, y = split$test$y)
  for (nm in features_cols) test_df[[nm]] <- cov_images[[nm]][split$test]
  lam_test <- exp(logpred(test_df))
  lam_nodes <- exp(logpred(eval_q))
  expected_test <- mult * sum(lam_nodes * eval_q$vol)
  ll_test <- sum(log(mult * pmax(lam_test, 1e-300))) - expected_test
  lam_train <- exp(logpred(tq))
  expected_train <- sum(lam_train * tq$vol)
  # Training log-likelihood on the same shared quadrature, for lambda-hat itself
  # (the training pattern has intensity p * lambda). At p = 0.5 the held-out
  # multiplier m is 1, so training and held-out log-likelihoods share the same
  # integral term and differ only in the points: their gap measures overfitting.
  train_df <- data.frame(x = split$train$x, y = split$train$y)
  for (nm in features_cols) train_df[[nm]] <- cov_images[[nm]][split$train]
  lam_train_pts <- exp(logpred(train_df))
  ll_train <- sum(log(pmax(lam_train_pts, 1e-300))) - sum(lam_nodes * eval_q$vol)

  # MISE of lam / p against the true intensity, smoothed exactly as the paper's MISE
  # (wrapper_spp.R section 5): the predictions at the training quadrature's dummy
  # points are kernel-smoothed with Smooth() and compared on the window.
  W <- Window(sim$sim_points)
  dummy <- tq$label == -1
  dummy_ppp <- ppp(tq$x[dummy], tq$y[dummy], window = W, marks = lam_train[dummy] / split$p, check = FALSE)
  map <- as.im(Smooth(dummy_ppp), W = W)
  mise <- integral((sim$intensity - map)^2) / area.owin(W)
  mise_scaled <- integral((sim$intensity / scale_factor^2 - map / scale_factor^2)^2) / area.owin(W)

  # Optional: the same at pixel centres, without smoothing.
  mise_px <- NA_real_
  if (pixel_mise) {
    lam_hat_im <- predict_pixel_intensity(logpred, sim$intensity, cov_images, features_cols)
    lam_hat_im$v <- lam_hat_im$v / split$p
    ok <- !is.na(sim$intensity$v) & !is.na(lam_hat_im$v)
    mise_px <- mean((sim$intensity$v[ok] - lam_hat_im$v[ok])^2)
  }

  data.frame(
    Parameter = c("Holdout Log-Likelihood", "Holdout Log-Likelihood per Event",
                  "Holdout Observed Events", "Holdout Expected Events",
                  "Train Log-Likelihood", "Train Log-Likelihood per Event",
                  "Train Events", "Train Expected Events",
                  "MISE (thinned)", "Scaled MISE (thinned)",
                  "MISE (pixel, thinned)", "Scaled MISE (pixel, thinned)",
                  "Fit Time (mins)", "Computation Time (mins)", "Thinning p", "F_prime"),
    Value = c(ll_test, ll_test / npoints(split$test), npoints(split$test), expected_test,
              ll_train, ll_train / npoints(split$train),
              npoints(split$train), expected_train,
              signif(mise, 6), signif(mise_scaled, 6),
              signif(mise_px, 6), signif(mise_px / scale_factor^4, 6),
              round(fit_time, 4), round(as.numeric(Sys.time() - t_start, units = "mins"), 4),
              split$p, signif(F_prime, 6)))
}
