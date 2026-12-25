# =============================================================
# Shared set-up of the R1 linear-network simulation (Nganjuk road network)
# =============================================================
# Sourced by R/lpp/run_simulation_lpp_r1.R (the driver) and R/lpp/recompute_lpp.R
# (recomputes the metrics from saved fits, no Python). Before sourcing, set REPO;
# set options(r1.no_python = TRUE) to skip the Python connection.
#
# Network, covariates, coefficients, simulator and quadratures are those of the 7 Mar
# network run (run_simulation_lpp.R, kept untouched). Hyperparameters are those of
# the planar Tables 1-3, and quadrature weights (lengths) are divided by sf, not sf^2;
# see the header of run_simulation_lpp_r1.R for why.
#
# Evaluation grid on the network (Dec 2026, counterpart of the planar pixel grid of
# R/simulation/eval_grid.R): every segment is cut into ceiling(length / NET_GRID_H)
# equal pieces (at least one); a grid point is the midpoint of a piece and its
# weight is the piece length, so the weights add up to the network length exactly.
# The grid depends on the network only (same for every replication and form).
# The true intensity is a linim built from a 128 x 128 pixel image (pixel ~37
# network units), so pieces of at most NET_GRID_H = 5 units resolve it.

suppressPackageStartupMessages({
  library(dplyr); library(spatstat); library(spatstat.linnet); library(spatstat.geom); library(sf)
})

source(file.path(REPO, "R/simulation/lgbpp_env.R"))
if (!isTRUE(getOption("r1.no_python"))) connect_python(REPO)
source(file.path(REPO, "R/lpp/linquad.R"))
source(file.path(REPO, "R/simulation/eval_grid.R"))
source(file.path(REPO, "R/simulation/cronie_cv.R"))
# simulate_lpp.R starts with source('Code linquad_080524.R') (its 7 Mar file name,
# = R/lpp/linquad.R, sourced above). Evaluate the rest unchanged.
local({
  src <- readLines(file.path(REPO, "R/lpp/simulate_lpp.R"), warn = FALSE)
  stopifnot(grepl("linquad", src[1]))
  eval(parse(text = src[-1]), envir = globalenv())
})

# --- Network and covariates (as run_simulation_lpp.R, section 2.1) ------------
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
NET_GRID_H <- 5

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
  # logistic-loss counterparts, as in R/simulation/r1_config.R (25 Dec 2026)
  hist_logistic = list(
    list(id = "xgb_hist_depthwise_logistic", type = "xgb", loss = "logistic", disc = "logi",
         params = with_p(P_XGB, tree_method = "hist", grow_policy = "depthwise", max_bin = 255L)),
    list(id = "xgb_hist_lossguide_logistic", type = "xgb", loss = "logistic", disc = "logi",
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
ALL_MODELS <- pick_models(names(MODEL_SETS))
DISC_OF <- setNames(vapply(ALL_MODELS, `[[`, "", "disc"), vapply(ALL_MODELS, `[[`, "", "id"))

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

#' Covariates at the points of an lpp.
lpp_points_df <- function(X) cov_at(as.data.frame(coords(X)))

#' One replication: the 7 Mar simulator under set.seed(i).
simulate_lpp_replication <- function(form, i) {
  set.seed(i)
  simulate_LPP_process(L = L, covariates_list = COVS, coefficients = COEF,
                       n_points = NUM_SIM_POINTS, intensity_form = form, n_pix = 128)
}

#' Quadrature for an lpp, built as simulate_LPP_process() builds it (steps 6-7).
#' disc "logi" draws random dummies (runiflpp): seed it for reproducibility.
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
#' Returns the log-intensity predictor (network units), the booster and the fit time.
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
  list(logpred = logpred, model = model, fit_time = fit_time)
}

#' In-sample log-likelihood of the fitting loss on its own quadrature
#' (logistic: delta = logistic_delta(), the dummy intensity since 20 Dec 2026).
fitted_loglik <- function(loss, lam, qdf) {
  d <- qdf$label
  if (loss == "poisson") return(sum(log(lam[d])) - sum(lam * qdf$vol))
  delta <- logistic_delta(qdf$vol, !d)
  sum(log(lam[d] / (lam[d] + delta[d]))) + sum(log(delta[!d] / (lam[!d] + delta[!d])))
}

#' Smoothed network MISE of the 7 Mar run (wrapper_lpp.R section 5): fitted
#' intensities at the dummy points, kernel-smoothed in the plane, restricted to L.
smoothed_map <- function(lam, qdf) {
  dm <- !qdf$label
  pp <- ppp(qdf$x[dm], qdf$y[dm], window = as.owin(L), marks = lam[dm], check = FALSE)
  linim(L, Smooth(pp))
}
smoothed_mise <- function(truth, map) integral((truth - map)^2) / TOTAL_LENGTH

#' Unsmoothed MISE on a quadrature: sum w (lambda - lam)^2 / sum w.
quad_mise <- function(lam_true_q, lam_hat_q, w) sum(w * (lam_true_q - lam_hat_q)^2) / sum(w)

# --- Evaluation grid on the network -----------------------------------------
#' Midpoints of equal pieces (length <= h) of every segment, with covariates,
#' seg, tp and the piece length as vol.
build_net_grid <- function(h = NET_GRID_H) {
  S <- as.psp(L); len <- lengths_psp(S); n <- pmax(1L, as.integer(ceiling(len / h)))
  seg <- rep(seq_along(len), n)
  tp <- (sequence(n) - 0.5) / n[seg]
  e <- S$ends
  nc <- data.frame(x = e$x0[seg] + tp * (e$x1[seg] - e$x0[seg]),
                   y = e$y0[seg] + tp * (e$y1[seg] - e$y0[seg]), seg = seg, tp = tp)
  g <- cov_at(nc)
  g$seg <- seg; g$tp <- tp; g$vol <- (len / n)[seg]
  attr(g, "pieces") <- n
  attr(g, "h") <- h
  if (abs(sum(g$vol) - TOTAL_LENGTH) > 1e-8 * TOTAL_LENGTH)
    stop(sprintf("Grid weights sum to %.8g, network length is %.8g", sum(g$vol), TOTAL_LENGTH))
  g
}

#' Index of the grid piece that contains each point of X (same segment, piece of tp).
net_grid_index <- function(grid, X) {
  co <- as.data.frame(coords(X)); n <- attr(grid, "pieces")
  start <- c(0L, cumsum(n))[co$seg]
  start + pmin(n[co$seg], as.integer(floor(co$tp * n[co$seg])) + 1L)
}

#' True intensity (a linim) at network locations (x, y, seg, tp). Locations whose
#' pixel is not flagged as on the network get the nearest network pixel instead.
truth_at <- function(truth, nc) {
  v <- as.linfun(truth)(nc$x, nc$y, nc$seg, nc$tp)
  na <- is.na(v)
  if (any(na)) {
    im <- as.im(truth)
    v[na] <- safelookup(im, ppp(nc$x[na], nc$y[na], window = Window(im), check = FALSE))
  }
  if (anyNA(v)) stop("True intensity is NA at some locations")
  v
}

#' MISE and MIAE of a CV fold fit on the network grid: rho_grid / (1-p) vs the truth
#' (as cv_grid_errors() in the plane; p = validation probability).
net_cv_errors <- function(rho_grid, truth_g, vol, p) {
  e <- grid_errors(rho_grid / (1 - p), truth_g, vol)
  data.frame(mise = e[["MISE"]], miae = e[["MIAE"]])
}

#' Per-replication rows: mean over the folds (e: one row per fold; NA if one failed).
net_cv_mise_rows <- function(e)
  data.frame(Parameter = c("CV MISE (grid)", "CV MIAE (grid)"), Value = signif(c(mean(e$mise), mean(e$miae)), 8))

#' Rows of the full-data fit on the network grid. The process is Poisson, so the
#' realised and the marginal intensity coincide (Lambda = rho).
net_grid_rows <- function(log_hat, truth_g, vol) {
  lh <- exp(log_hat); e <- grid_errors(lh, truth_g, vol)
  data.frame(Parameter = c("MIAE (grid)", "MISE (grid)", "Predicted Events (grid)"),
             Value = signif(c(e[["MIAE"]], e[["MISE"]], sum(lh * vol)), 8))
}
