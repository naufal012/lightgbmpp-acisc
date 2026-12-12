# =============================================================
# Out-of-sample validation for the applications (R1.3, R2.1, R1.4)
# =============================================================
#
# Two ways of holding data out:
#   * spatial blocks  — tile the frame into k blocks; fit on the pattern outside a
#                       block, score inside it (extrapolation to unseen space);
#   * thinning        — independent p-thinning splits X into a training pattern
#                       (intensity p*lambda) and a test pattern ((1-p)*lambda) on the
#                       same region (interpolation; the supervisor's suggestion).
#
# Every held-out score uses ONE evaluation quadrature built once from the full
# pattern and shared by every method and loss, so the numbers are comparable across
# losses — the point of R1.4. Training quadratures are loss-specific, as in the
# paper, and are rebuilt on each training pattern.
#
# Held-out Poisson log-likelihood of test pattern T on region R:
#     ell = sum_{x in T} log(m * lam(x)) - m * sum_{u in Q, u in R} lam(u) w(u)
# with m = 1 for blocks and m = (1 - p) / p for thinning: the model is fitted to a
# pattern of intensity p*lambda, so lam/p estimates lambda, and the test pattern has
# intensity (1-p)*lambda. Leaving m out biases every log term by log(m).
#
# Works for lpp (network) and ppp (planar) datasets; see accident_data.R for the
# dataset format. Entry point for the road-accident data at the bottom.

suppressPackageStartupMessages({ library(dplyr); library(spatstat); library(spatstat.linnet) })

# ---------------------------------------------------------------------------
# Splitting
# ---------------------------------------------------------------------------

#' k rectangular blocks tiling the frame of W (an owin, ppp, lpp or linnet).
#' nx * ny = k with the tiles as close to square as the frame allows.
make_blocks <- function(W, k = 4) {
  fr <- as.rectangle(as.owin(W))
  asp <- diff(fr$yrange) / diff(fr$xrange)
  cand <- which(k %% seq_len(k) == 0)
  nx <- cand[which.min(abs(log((k / cand) / cand) - log(asp)))]
  ny <- k / nx
  tiles(quadrats(fr, nx = nx, ny = ny))
}

#' Independent p-thinning: train keeps each point with probability p.
thin_split <- function(X, p = 0.5) {
  keep <- runif(npoints(X)) < p
  list(train = X[keep], test = X[!keep], p = p)
}

# ---------------------------------------------------------------------------
# Quadrature
# ---------------------------------------------------------------------------

#' Quadrature for fitting, as a data.frame with x, y (and seg, tp on a network),
#' label (1 data / -1 dummy) and vol (quadrature weight, original units).
#' loss "poisson": linequad / quadscheme; loss "logistic": binomial dummy points
#' (quadscheme.logi.linnet from R/lpp/linquad.R / quadscheme.logi with nd = sqrt(n)),
#' as in the application scripts and the simulation.
build_quad <- function(X, loss = c("poisson", "logistic")) {
  loss <- match.arg(loss)
  if (is.lpp(X)) {
    Q <- if (loss == "poisson") linequad(X) else quadscheme.logi.linnet(X, dummytype = "binomial")
    xy <- rbind(as.data.frame(Q$data)[, 1:2], as.data.frame(Q$dummy)[, 1:2])
    co <- as.data.frame(coords(lpp(xy, domain(X))))   # project onto L for seg, tp
  } else {
    Q <- if (loss == "poisson") quadscheme(X) else quadscheme.logi(X, nd = sqrt(npoints(X)))
    co <- data.frame(x = c(Q$data$x, Q$dummy$x), y = c(Q$data$y, Q$dummy$y))
  }
  co$label <- ifelse(is.data(Q), 1, -1)
  co$vol <- w.quad(Q)
  co
}

#' Add covariates, drop rows the models cannot use (as run_models_LPP does).
with_covariates <- function(q, dataset) {
  q <- cbind(q, dataset$covariates(q))
  ok <- is.finite(q$vol) & q$vol > 0
  for (f in dataset$features) ok <- ok & !is.na(q[[f]]) & is.finite(as.numeric(q[[f]]))
  q[ok, , drop = FALSE]
}

in_region <- function(df, region) {
  if (is.null(region)) return(rep(TRUE, nrow(df)))
  inside.owin(df$x, df$y, region)
}

# ---------------------------------------------------------------------------
# Fitting: returns a function(coords_df) -> lambda-hat in original units
# ---------------------------------------------------------------------------

# Fixed hyperparameters of the application scripts' train_*_fixed().
APP_FIXED_LGB <- list(boosting_type = "goss", top_rate = 0.2, other_rate = 0.2,
                      is_enable_bundle = TRUE, max_conflict_rate = 0.1, max_bin = 255L,
                      bin_construct_sample_cnt = 200000L, min_data_in_bin = 3L,
                      deterministic = TRUE, verbose = -1L, num_threads = 1L,
                      learning_rate = 0.001, lambda_l1 = 0, lambda_l2 = 50, num_leaves = 63L)
APP_FIXED_XGB <- list(booster = "gbtree", subsample = 1.0, colsample_bytree = 1/3,
                      nthread = 1L, tree_method = "exact", verbosity = 0L,
                      min_child_weight = 1e-3, base_score = 0.001,
                      eta = 0.001, alpha = 0, lambda = 50, max_depth = 6L)

#' cfg: list(id, type = "lgb"/"xgb", loss = "poisson"/"logistic", tune = TRUE/FALSE,
#'           n_trials). Tuning re-runs Optuna on the training data of each fold.
fit_predictor <- function(train_q, dataset, cfg, workdir) {
  X <- train_q[, dataset$features, drop = FALSE]
  X[] <- lapply(X, as.numeric)
  y <- train_q$label
  vol <- train_q$vol / dataset$scale
  t0 <- Sys.time()
  if (isTRUE(cfg$tune)) {
    dir.create(workdir, recursive = TRUE, showWarnings = FALSE)
    old <- setwd(workdir); on.exit(setwd(old), add = TRUE)   # tune_* write to ./lightgbm, ./xgboost
    tuner <- if (cfg$type == "lgb") tune_lgbpp else tune_xgbpp
    model <- tuner(X_df = pd$DataFrame(X), y_series = pd$Series(y), vol_series = pd$Series(vol),
                   loss = cfg$loss, F_prime = 0, n_trials = as.integer(cfg$n_trials %||% 20L))$final_model
  } else if (cfg$type == "lgb") {
    ds <- lgb$Dataset(data = as.matrix(X), label = pd$Series(y), feature_name = colnames(X))
    model <- lgbpp_py(data = ds, vol = pd$Series(vol), params = APP_FIXED_LGB, loss = cfg$loss,
                      F_prime = 0, num_boost_round = 2000L)
  } else {
    dm <- xgb$DMatrix(data = as.matrix(X), label = pd$Series(y)); dm$feature_names <- colnames(X)
    model <- xgbpp_py(dtrain = dm, vol = pd$Series(vol), params = APP_FIXED_XGB, loss = cfg$loss,
                      F_prime = 0, num_boost_round = 2000L)
  }
  fit_secs <- as.numeric(Sys.time() - t0, units = "secs")

  feats <- dataset$features
  predictor <- function(co) {
    Z <- dataset$covariates(co)[, feats, drop = FALSE]; Z[] <- lapply(Z, as.numeric)
    Zm <- as.matrix(Z)
    eta <- if (cfg$type == "xgb") {
      d <- xgb$DMatrix(data = Zm); d$feature_names <- feats; model$predict(d)
    } else model$predict(Zm)
    # Both losses model log rho on the scaled weights; rho/scale is the intensity
    # per original unit of length (network) or area (planar).
    exp(as.numeric(eta)) / dataset$scale
  }
  attr(predictor, "fit_secs") <- fit_secs
  predictor
}

`%||%` <- function(a, b) if (is.null(a)) b else a

# ---------------------------------------------------------------------------
# Scores
# ---------------------------------------------------------------------------

holdout_scores <- function(lam_test_pts, lam_nodes, w_nodes, m = 1) {
  expected <- m * sum(lam_nodes * w_nodes)
  n <- length(lam_test_pts)
  ll <- sum(log(m * pmax(lam_test_pts, 1e-300))) - expected
  data.frame(n_test = n, expected = expected, loglik = ll,
             loglik_per_event = if (n > 0) ll / n else NA_real_)
}

#' Observed vs expected counts by decile of lam at the evaluation nodes, pooled
#' over folds, deciles computed separately for each model. A calibrated model has
#' observed ~ expected in every bin.
calibration_table <- function(nodes, events, n_bins = 10) {
  bind_rows(lapply(split(nodes, nodes$model_id), function(nd) {
    id <- nd$model_id[1]; ev <- events[events$model_id == id, ]
    br <- unique(quantile(nd$lam, probs = seq(0, 1, length.out = n_bins + 1), na.rm = TRUE))
    if (length(br) < 2) return(NULL)
    bin <- function(v) cut(pmin(pmax(v, min(br)), max(br)), br, include.lowest = TRUE, labels = FALSE)
    nd$bin <- bin(nd$lam); ev$bin <- bin(ev$lam)
    e <- nd %>% group_by(bin) %>% summarise(expected = sum(m * lam * w), lam_lo = min(lam),
                                            lam_hi = max(lam), .groups = "drop")
    o <- ev %>% count(bin, name = "observed")
    left_join(e, o, by = "bin") %>% mutate(model_id = id, observed = coalesce(observed, 0L), .before = 1)
  }))
}

# ---------------------------------------------------------------------------
# Driver
# ---------------------------------------------------------------------------

#' scheme "blocks": one fold per block (k folds).
#' scheme "thin":   `reps` independent thinnings with retention p.
#' Returns list(scores, calibration, eval_quad); also writes CSVs to out_dir.
run_validation <- function(dataset, configs, scheme = c("thin", "blocks"), k = 4,
                           p = 0.5, reps = 1, seed = 1, out_dir = "results/r1_validation",
                           min_test = 5) {
  scheme <- match.arg(scheme)
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  X <- dataset$X

  # Shared evaluation quadrature: built ONCE from the full pattern.
  eval_q <- with_covariates(build_quad(X, "poisson"), dataset)

  set.seed(seed)
  folds <- if (scheme == "blocks") {
    B <- make_blocks(X, k)
    lapply(seq_along(B), function(j) {
      co <- as.data.frame(coords(X)); held <- inside.owin(co$x, co$y, B[[j]])
      list(id = j, train = X[!held], test = X[held], region = B[[j]], m = 1)
    })
  } else {
    lapply(seq_len(reps), function(r) {
      s <- thin_split(X, p)
      list(id = r, train = s$train, test = s$test, region = NULL, m = (1 - p) / p)
    })
  }

  scores <- list(); cal_nodes <- list(); cal_events <- list()
  for (fd in folds) {
    # Test events where a covariate is undefined (e.g. Jarak_Lampu = Inf on network
    # components with no traffic light) are outside the modelled domain, exactly as
    # the corresponding quadrature rows are; count them and leave them out.
    test_co <- as.data.frame(coords(fd$test))
    tcv <- dataset$covariates(test_co)
    ok <- Reduce(`&`, lapply(dataset$features, function(f) is.finite(as.numeric(tcv[[f]]))), TRUE)
    n_dropped <- sum(!ok); test_co <- test_co[ok, , drop = FALSE]
    nodes <- eval_q[in_region(eval_q, fd$region), ]
    cat(sprintf("\n=== %s fold %d: %d train / %d test events (%d outside covariate domain), %d eval nodes ===\n",
                scheme, fd$id, npoints(fd$train), nrow(test_co), n_dropped, nrow(nodes)))
    if (nrow(test_co) < min_test) { cat("    too few test events, skipped\n"); next }

    for (cfg in configs) {
      set.seed(seed * 1000 + fd$id)   # logistic dummies are random
      tq <- build_quad(fd$train, cfg$loss)
      if (!is.null(fd$region)) tq <- tq[!in_region(tq, fd$region), ]   # drop the held-out block
      tq <- with_covariates(tq, dataset)
      pred <- tryCatch(fit_predictor(tq, dataset, cfg,
                                     file.path(out_dir, "tuning", scheme, fd$id, cfg$id)),
                       error = function(e) { message("[error] ", cfg$id, ": ", conditionMessage(e)); NULL })
      if (is.null(pred)) next
      lam_nodes <- pred(nodes); lam_test <- pred(test_co)
      sc <- holdout_scores(lam_test, lam_nodes, nodes$vol, fd$m)
      # In-sample check: events the model was trained on vs its own integral over the
      # training quadrature. A large gap means the fit has not converged.
      scores[[length(scores) + 1]] <- data.frame(scheme = scheme, fold = fd$id, model_id = cfg$id,
                                                 n_train = sum(tq$label == 1),
                                                 expected_train = sum(pred(tq) * tq$vol),
                                                 n_test_dropped = n_dropped, sc,
                                                 fit_secs = attr(pred, "fit_secs"))
      cal_nodes[[length(cal_nodes) + 1]] <- data.frame(model_id = cfg$id, lam = lam_nodes, w = nodes$vol, m = fd$m)
      cal_events[[length(cal_events) + 1]] <- data.frame(model_id = cfg$id, lam = lam_test)
      cat(sprintf("    %-14s loglik/event %.4f | test: observed %d, expected %.1f | train: %d events, expected %.1f\n",
                  cfg$id, sc$loglik_per_event, sc$n_test, sc$expected,
                  sum(tq$label == 1), sum(pred(tq) * tq$vol)))
    }
  }
  scores <- bind_rows(scores)
  cal <- calibration_table(bind_rows(cal_nodes), bind_rows(cal_events))
  write.csv(scores, file.path(out_dir, sprintf("scores_%s.csv", scheme)), row.names = FALSE)
  write.csv(cal, file.path(out_dir, sprintf("calibration_%s.csv", scheme)), row.names = FALSE)
  summary <- scores %>% group_by(model_id) %>%
    summarise(folds = n(), loglik_total = sum(loglik), loglik_per_event = sum(loglik) / sum(n_test),
              observed = sum(n_test), expected = sum(expected), fit_secs_mean = mean(fit_secs),
              .groups = "drop")
  write.csv(summary, file.path(out_dir, sprintf("summary_%s.csv", scheme)), row.names = FALSE)
  print(summary)
  invisible(list(scores = scores, summary = summary, calibration = cal, eval_quad = eval_q))
}

# ---------------------------------------------------------------------------
# Road accidents (Table 6). From the repository root:
#   Rscript R/application/validate.R --scheme=blocks --k=4 --n_trials=20   (not used in the paper)
#   Rscript R/application/validate.R --scheme=thin --p=0.5 --reps=1
#   add --fixed to skip Optuna (fast check)
# ---------------------------------------------------------------------------
# Runs when called by Rscript, or by run_r1.R (which sets R1_MAIN = "validate").
# Sourcing the file from elsewhere (envelopes.R) only defines the functions.
if (sys.nframe() == 0L || identical(get0("R1_MAIN", envir = globalenv()), "validate")) {
  a <- if (exists("R1_ARGS", envir = globalenv())) get("R1_ARGS", envir = globalenv()) else commandArgs(trailingOnly = TRUE)
  arg <- function(key, default) {
    hit <- grep(paste0("^--", key, "(=|$)"), a, value = TRUE)
    if (!length(hit)) return(default)
    if (!grepl("=", hit[1])) return(TRUE)
    sub(paste0("^--", key, "="), "", hit[1])
  }
  REPO <- normalizePath(arg("repo", getwd()))
  suppressPackageStartupMessages(library(reticulate))
  source(file.path(REPO, "R/simulation/lgbpp_env.R")); connect_python(REPO)
  source(file.path(REPO, "R/lpp/linquad.R"))
  source(file.path(REPO, "R/application/accident_data.R"))

  ds <- load_accident_data(REPO)
  tune <- !isTRUE(arg("fixed", FALSE)); n_trials <- as.integer(arg("n_trials", "20"))
  configs <- lapply(c("lgb", "xgb"), function(tp) lapply(c("poisson", "logistic"), function(ls)
    list(id = paste(tp, ls, sep = "_"), type = tp, loss = ls, tune = tune, n_trials = n_trials)))
  configs <- unlist(configs, recursive = FALSE)

  scheme <- arg("scheme", "thin")
  out_dir <- file.path(REPO, arg("out", "results/r1_validation"), scheme)
  write_run_info(out_dir, REPO, a)
  run_validation(ds, configs, scheme = scheme, k = as.integer(arg("k", "4")),
                 p = as.numeric(arg("p", "0.5")), reps = as.integer(arg("reps", "1")),
                 seed = as.integer(arg("seed", "1")), out_dir = out_dir)

  # R1.5b: could EFB bundle the two curb indicators?
  q <- with_covariates(build_quad(ds$X, "poisson"), ds)
  cat(sprintf("\nEFB conflict rate Kerb_L/Kerb_R: %.4f (bundling allowed if <= 0.1)\n",
              efb_conflict_rate(q$Kerb_L, q$Kerb_R)))
}
