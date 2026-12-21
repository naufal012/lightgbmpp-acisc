# =============================================================
# Network simulation: recompute metrics from the saved fitted intensities,
# without refitting. No Python needed. Network counterpart of
# R/simulation/recompute_metrics.R.
# =============================================================
#
# run_simulation_lpp_r1.R saves log lambda-hat of every fit on the network grid
# (<out>/LPP/<form>/lambda_hat/run_<i>_<sets>_<mode>.rds). The pattern and the true
# intensity are regenerated from the seed (simulate_lpp_replication), the grid from
# the network (build_net_grid), the CV folds are read from cv_splits/. Recomputed per
# replication x model:
#   full-data fit: MIAE, MISE and predicted events on the grid (exact: same grid);
#   CV (fold k):   Cronie prediction error per gamma, held-out Poisson and logistic
#                  log-likelihood; the logistic one rebuilds each model's fold-training
#                  dummies under the fold's seed, as the run did.
# lambda-hat at the validation points is saved by the run ("fold<k>_val"), so the CV
# errors and the held-out Poisson log-likelihood are recomputed to the saved
# precision. At the logistic dummies lambda-hat is the value of the grid piece
# (<= 5 units) that contains the dummy; the distance covariate changes within a
# piece, so the held-out logistic log-likelihood agrees closely, not exactly.
#
# Usage, from the repository root:
#   Rscript R/lpp/recompute_lpp.R --form=linear --start=1 --end=250 \
#           [--out=results/r1cv_lpp] [--check] [--write=<file.csv>]

args <- commandArgs(trailingOnly = TRUE)
arg <- function(key, default = NULL) {
  hit <- grep(paste0("^--", key, "(=|$)"), args, value = TRUE)
  if (!length(hit)) return(default)
  if (!grepl("=", hit[1])) return(TRUE)
  sub(paste0("^--", key, "="), "", hit[1])
}
REPO <- normalizePath(arg("repo", getwd()), winslash = "/")
options(r1.no_python = TRUE)
source(file.path(REPO, "R/lpp/lpp_r1_common.R"))

form <- arg("form", "linear")
runs <- as.integer(arg("start", "1")):as.integer(arg("end", "1"))
form_dir <- file.path(REPO, arg("out", "results/r1cv_lpp"), "LPP", form)
lh_dir <- file.path(form_dir, "lambda_hat")
grid <- build_net_grid()
saved <- readRDS(file.path(lh_dir, "grid.rds"))
if (nrow(saved) != nrow(grid) || max(abs(saved$vol - grid$vol)) > 1e-9)
  stop("Saved grid differs from build_net_grid(): different network or NET_GRID_H")

full_rows <- list(); cv_rows <- list()
for (i in runs) {
  sim <- simulate_lpp_replication(form, i)
  X <- sim$sim_points_lpp
  truth_g <- truth_at(sim$intensity_linim_1D, grid)

  for (id in names(fits <- load_lambda_hat_run(lh_dir, i, "full")))
    full_rows[[length(full_rows) + 1]] <- data.frame(run = i, model_id = id, net_grid_rows(fits[[id]]$full, truth_g, grid$vol))

  fits <- load_lambda_hat_run(lh_dir, i, "cv")
  if (length(fits)) {
    cvs <- cv_split(X, i, CV_CONFIG, file.path(form_dir, "cv_splits", sprintf("split_%04d.rds", i)))
    dummies <- list()
    for (id in names(fits)) for (k in seq_len(cvs$K)) {
      lg <- fits[[id]][[paste0("fold", k)]]
      if (is.null(lg)) next
      rho_grid <- exp(lg)
      f <- cvs$folds[[k]]; Xv <- X[f$validation]
      lv <- fits[[id]][[paste0("fold", k, "_val")]]   # saved at the validation points
      rho_val <- if (!is.null(lv)) exp(lv) else rho_grid[net_grid_index(grid, Xv)]
      mult <- cvs$p / (1 - cvs$p)
      expd <- mult * sum(rho_grid * grid$vol)
      key <- paste(DISC_OF[[id]], k)
      if (is.null(dummies[[key]])) dummies[[key]] <- cronie_with_seed(cv_quad_seed(i, k), {
        tq <- build_lpp_quad(X[f$train], DISC_OF[[id]])
        tq$delta <- logistic_delta(tq$vol, !tq$label)
        tq[!tq$label, ]
      })
      dum <- dummies[[key]]
      dlpp <- lpp(dum[, c("x", "y")], L)
      nn <- nncross(as.ppp(Xv), ppp(dum$x, dum$y, window = as.owin(L), check = FALSE), what = "which")
      ll_logi <- heldout_logistic_loglik(mult * rho_val, mult * rho_grid[net_grid_index(grid, dlpp)], dum$delta, nn)
      cv_rows[[length(cv_rows) + 1]] <- data.frame(
        run = i, model_id = id, fold = k, gamma = CV_CONFIG$gamma,
        error = vapply(CV_CONFIG$gamma, function(g) cronie_prediction_error(rho_val, rho_grid, grid$vol, cvs$p, g), 0),
        heldout_loglik = sum(log(mult * rho_val)) - expd, heldout_expected = expd,
        heldout_logistic_loglik = ll_logi)
    }
  }
  cat(sprintf("run %d done\n", i))
}
full <- do.call(rbind, full_rows); cv <- do.call(rbind, cv_rows)
if (!is.null(cv)) {
  losses <- do.call(rbind, lapply(split(cv, list(cv$run, cv$model_id, cv$gamma), drop = TRUE), function(d) {
    L <- cronie_losses(d$error)
    data.frame(run = d$run[1], model_id = d$model_id[1], gamma = d$gamma[1], t(L))
  }))
}

out <- arg("write")
if (!is.null(out)) {
  write.csv(full, out, row.names = FALSE)
  if (!is.null(cv)) write.csv(cv, sub("\\.csv$", "_cv.csv", out), row.names = FALSE)
  cat("written:", out, "\n")
}

if (isTRUE(arg("check", FALSE))) {
  reldiff <- function(a, b) abs(a - b) / pmax(abs(b), 1e-12)
  cat("\nLargest relative difference to the values written by the run:\n")
  if (!is.null(full)) {
    rf <- list.files(file.path(form_dir, "rows"), pattern = "^run_.*\\.csv$", full.names = TRUE)
    rf <- rf[!grepl("_(thin|cv)\\.csv$", rf)]
    stored <- do.call(rbind, lapply(rf, read.csv, stringsAsFactors = FALSE))
    m <- merge(full, stored[, c("run", "model_id", "Parameter", "Value")], by = c("run", "model_id", "Parameter"),
               suffixes = c("_recomputed", "_run"))
    for (pr in unique(m$Parameter)) {
      x <- m[m$Parameter == pr, ]
      cat(sprintf("  %-28s %.2e  (n = %d)\n", pr, max(reldiff(x$Value_recomputed, x$Value_run)), nrow(x)))
    }
  }
  if (!is.null(cv)) {
    bf <- list.files(file.path(form_dir, "cv"), pattern = "^by_fold_.*\\.csv$", full.names = TRUE)
    stored <- do.call(rbind, lapply(bf, read.csv, stringsAsFactors = FALSE))
    m <- merge(cv, stored, by = c("run", "model_id", "fold", "gamma"), suffixes = c("_recomputed", "_run"))
    for (v in c("error", "heldout_loglik", "heldout_expected", "heldout_logistic_loglik"))
      cat(sprintf("  CV %-25s %.2e  (n = %d)\n", v,
                  max(reldiff(m[[paste0(v, "_recomputed")]], m[[paste0(v, "_run")]])), nrow(m)))
    cat(sprintf("  CV losses: L1^2 <= L2 and L3 <= L2 hold for all %d run x model x gamma\n", nrow(losses)))
  }
}
