# =============================================================
# Pixel evaluation grid, saved fitted intensities, MIAE / pixel MISE, importance
# (R1 re-run of Dec 2026, PLAN_R1_CV.md tasks T2, T3, T6)
# =============================================================
#
# One evaluation grid per intensity form: the centres of the covariate raster
# (101 x 201 pixels of 0.01 x 0.01 after rescaling, the same raster as the
# Poisson intensity and as rho of Thomas/LGCP). Every pixel has the same volume
# and the volumes add up to the window area exactly, which the Cronie CV error
# needs (its integral is a sum over these cells).
#
# Every fitted model is predicted on this grid (log scale) and the vector is
# saved, so MISE/MIAE, predicted counts, CV errors and envelopes can be recomputed
# later without refitting (R/simulation/recompute_metrics.R). Patterns, Lambda and
# rho are not saved: simulate_replication(process, form, i) regenerates them.
#
# Truth on the grid:
#   Lambda  sim$intensity, the realised random intensity (Thomas: its own 128 x 128
#           raster, looked up at the grid centres; Poisson and LGCP: same raster)
#   rho     sim$base_intensity, the marginal intensity; Poisson has none and there
#           rho = Lambda.
# Sourced by r1_config.R.

#' Grid of pixel centres with the covariates, plus the cell volume.
build_eval_grid <- function(cov_images) {
  tpl <- cov_images[[1]]
  inside <- !is.na(tpl$v)
  for (im in cov_images) inside <- inside & !is.na(im$v)
  g <- data.frame(x = rasterx.im(tpl)[inside], y = rastery.im(tpl)[inside])
  for (nm in names(cov_images)) g[[nm]] <- cov_images[[nm]]$v[inside]
  g$vol <- tpl$xstep * tpl$ystep
  attr(g, "grid_dim") <- dim(tpl$v)
  attr(g, "inside") <- which(inside)
  g
}

#' Check that the grid volumes add up to the area of window W (CV and MIAE need it).
check_grid_area <- function(grid, W) {
  a <- area.owin(W)
  if (abs(sum(grid$vol) - a) > 1e-8 * max(1, a))
    stop(sprintf("Grid volumes sum to %.8g, window area is %.8g", sum(grid$vol), a))
  invisible(TRUE)
}

#' A grid vector as an im on the covariate raster (for envelopes and plots).
grid_to_im <- function(values, grid, template) {
  v <- matrix(NA_real_, attr(grid, "grid_dim")[1], attr(grid, "grid_dim")[2])
  v[attr(grid, "inside")] <- values
  out <- template; out$v <- v
  out
}

#' True intensities at the grid centres: list(Lambda, rho).
truth_on_grid <- function(sim, grid) {
  look <- function(im) lookup.im(im, grid$x, grid$y, naok = TRUE, strict = FALSE)
  Lam <- look(sim$intensity)
  rho <- if (is.null(sim$base_intensity)) Lam else look(sim$base_intensity)
  if (anyNA(Lam) || anyNA(rho)) stop("True intensity is NA at some grid centres")
  list(Lambda = Lam, rho = rho)
}

#' MIAE and MISE of lam_hat against `truth` on the grid (NNPP mlgcp_helpers.R):
#'   MIAE = sum |lam_hat - lam| vol / sum vol,  MISE = sum (lam_hat - lam)^2 vol / sum vol.
grid_errors <- function(lam_hat, truth, vol) {
  a <- sum(vol)
  c(MIAE = sum(abs(lam_hat - truth) * vol) / a, MISE = sum((lam_hat - truth)^2 * vol) / a)
}

#' Result rows for the full-data fit: MIAE and pixel MISE vs Lambda and vs rho,
#' raw and scaled like the paper's MISE (intensity / scale_factor^2).
grid_metric_rows <- function(log_hat, tr, vol, sf) {
  lh <- exp(log_hat)
  eL <- grid_errors(lh, tr$Lambda, vol); eR <- grid_errors(lh, tr$rho, vol)
  data.frame(
    Parameter = c("MIAE (Lambda)", "MIAE (rho)", "MISE pixel (Lambda)", "MISE pixel (rho)",
                  "Scaled MIAE (Lambda)", "Scaled MIAE (rho)",
                  "Scaled MISE pixel (Lambda)", "Scaled MISE pixel (rho)",
                  "Predicted Events (grid)"),
    Value = signif(c(eL[["MIAE"]], eR[["MIAE"]], eL[["MISE"]], eR[["MISE"]],
                     eL[["MIAE"]] / sf^2, eR[["MIAE"]] / sf^2,
                     eL[["MISE"]] / sf^4, eR[["MISE"]] / sf^4,
                     sum(lh * vol)), 8))
}

# ---------------------------------------------------------------------------
# Saved fitted intensities
# ---------------------------------------------------------------------------
# File <out>/<process>/<form>/lambda_hat/run_<iiii>_<sets>_<mode>.rds, mode "full"
# or "cv":
#   list(run, process, form, mode, scale = 1e4,
#        fits = list(<model_id> = list(<fit> = integer vector)))
# with fit "full" (full-data fit) or "fold1", "fold2", ... (CV training fits). A
# value is round(log lambda-hat * 1e4): relative precision 5e-5 in lambda-hat.
# grid.rds next to them holds the grid (x, y, vol) the vectors refer to.
LOG_SCALE <- 1e4
encode_log <- function(x) as.integer(round(x * LOG_SCALE))
decode_log <- function(v) as.numeric(v) / LOG_SCALE

lambda_hat_path <- function(dir, i, sets, mode)
  file.path(dir, sprintf("run_%04d_%s_%s.rds", i, paste(sets, collapse = "+"), mode))

save_lambda_hat <- function(dir, i, sets, mode, process, form, fits, grid) {
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  gpath <- file.path(dir, "grid.rds")
  if (!file.exists(gpath)) saveRDS(grid[, c("x", "y", "vol")], gpath, compress = "xz")
  saveRDS(list(run = i, process = process, form = form, mode = mode, scale = LOG_SCALE,
               fits = lapply(fits, function(f) lapply(f, encode_log))),
          lambda_hat_path(dir, i, sets, mode), compress = "xz")
}

#' All saved fits of replication i in one mode, merged over the files of
#' different model sets: list(<model_id> = list(<fit> = log lambda-hat)).
load_lambda_hat_run <- function(dir, i, mode) {
  files <- list.files(dir, pattern = sprintf("^run_%04d_.*_%s\\.rds$", i, mode), full.names = TRUE)
  out <- list()
  for (f in files) for (id in names(fits <- readRDS(f)$fits)) out[[id]] <- lapply(fits[[id]], decode_log)
  out
}

#' Saved log lambda-hat of one fit, or NULL if not saved.
load_lambda_hat <- function(dir, i, mode, model_id, fit) load_lambda_hat_run(dir, i, mode)[[model_id]][[fit]]

# ---------------------------------------------------------------------------
# Feature importance (T3): split counts (the manuscript's figures) and gain
# ---------------------------------------------------------------------------
#' data.frame(feature, split, gain) for a fitted booster, one row per covariate
#' (features never used get 0). NULL for models without importance (rf).
booster_importance <- function(model_type, model, features) {
  if (model_type == "xgb") {
    get <- function(type) {
      s <- reticulate::py_to_r(model$get_score(importance_type = type))
      v <- setNames(rep(0, length(features)), features)
      if (length(s)) v[names(s)] <- as.numeric(unlist(s))
      v
    }
    split <- get("weight"); gain <- get("total_gain")
  } else if (model_type == "lgb") {
    nm <- as.character(reticulate::py_to_r(model$feature_name()))
    split <- setNames(as.numeric(reticulate::py_to_r(model$feature_importance(importance_type = "split"))), nm)
    gain  <- setNames(as.numeric(reticulate::py_to_r(model$feature_importance(importance_type = "gain"))), nm)
  } else {
    return(NULL)
  }
  if (!setequal(names(split), features))
    stop("Importance names (", paste(names(split), collapse = ","), ") are not the covariates (",
         paste(features, collapse = ","), ")")
  data.frame(feature = features, split = unname(split[features]), gain = unname(gain[features]))
}
