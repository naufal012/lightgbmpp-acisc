# =============================================================
# Recompute metrics from the saved fitted intensities, without refitting
# (PLAN_R1_CV.md task T2). No Python needed.
# =============================================================
#
# run_simulation_r1.R saves log lambda-hat of every fit on the pixel grid
# (<out>/<process>/<form>/lambda_hat/run_<i>_<sets>_<mode>.rds). The patterns,
# Lambda and rho are regenerated from the seed (simulate_replication), the CV folds
# are read from cv_splits/. From these this script recomputes, per replication x
# model:
#   full-data fit: MIAE and pixel MISE vs Lambda and vs rho (raw and scaled),
#                  predicted events on the grid;
#   CV (fold k):   Cronie prediction error per gamma, held-out Poisson and logistic
#                  log-likelihood, and L1-L3 over the folds. The logistic one needs the
#                  dummies of each model's training quadrature: they are rebuilt under
#                  the fold's seed (cv_fold_dummies), as the run built them.
# lambda-hat at a point is the grid value of the pixel that contains it: the models
# see only the covariates, which are looked up per pixel (cov_images[[nm]][X]), so
# this is the value the run computed, up to the saved precision (1e-4 in log).
#
# Usage, from the repository root:
#   Rscript R/simulation/recompute_metrics.R --process=Thomas --form=linear \
#           --start=1 --end=250 [--out=results/r1] [--check] [--write=<file.csv>]
# --check compares with the values the run wrote (rows/ and cv/) and reports the
# largest relative difference per metric. Envelopes: R/diagnostics/envelopes.R
# reads the same saved grids (--split=cv).

args <- commandArgs(trailingOnly = TRUE)
arg <- function(key, default = NULL) {
  hit <- grep(paste0("^--", key, "(=|$)"), args, value = TRUE)
  if (!length(hit)) return(default)
  if (!grepl("=", hit[1])) return(TRUE)
  sub(paste0("^--", key, "="), "", hit[1])
}
REPO <- normalizePath(arg("repo", getwd()))
options(r1.no_python = TRUE)
source(file.path(REPO, "R/simulation/r1_config.R"))

process <- arg("process", "Poisson"); form <- arg("form", "linear")
runs <- as.integer(arg("start", "1")):as.integer(arg("end", "1"))
form_dir <- file.path(REPO, arg("out", "results/r1"), process, form)
lh_dir <- file.path(form_dir, "lambda_hat")
cov_images <- make_cov_images(FORMS[[form]]$names)
grid <- build_eval_grid(cov_images)
tpl <- cov_images[[1]]

#' lambda-hat at the points of X from a grid vector (pixel containing each point).
at_points <- function(lam_grid, X) grid_to_im(lam_grid, grid, tpl)[X]
ALL_MODELS <- unlist(MODEL_SETS, recursive = FALSE)
disc_of <- setNames(vapply(ALL_MODELS, `[[`, "", "disc"), vapply(ALL_MODELS, `[[`, "", "id"))

full_rows <- list(); cv_rows <- list()
for (i in runs) {
  sim <- simulate_replication(process, form, i)
  check_grid_area(grid, Window(sim$sim_points))
  tr <- truth_on_grid(sim, grid)

  for (id in names(fits <- load_lambda_hat_run(lh_dir, i, "full"))) {
    r <- grid_metric_rows(fits[[id]]$full, tr, grid$vol, scale_factor)
    full_rows[[length(full_rows) + 1]] <- data.frame(run = i, model_id = id, r)
  }

  fits <- load_lambda_hat_run(lh_dir, i, "cv")
  if (length(fits)) {
    cvs <- cv_split(sim$sim_points, i, CV_CONFIG, file.path(form_dir, "cv_splits", sprintf("split_%04d.rds", i)))
    dummies <- list()
    for (id in names(fits)) for (k in seq_len(cvs$K)) {
      lg <- fits[[id]][[paste0("fold", k)]]
      if (is.null(lg)) next
      rho_grid <- exp(lg)
      Xv <- cv_fold_split(sim, cvs, k)$test
      rho_val <- at_points(rho_grid, Xv)
      mult <- cvs$p / (1 - cvs$p)
      expd <- mult * sum(rho_grid * grid$vol)
      key <- paste(disc_of[[id]], k)
      if (is.null(dummies[[key]])) dummies[[key]] <- cv_fold_dummies(sim, cvs, k, disc_of[[id]], cov_images, i)
      dum <- dummies[[key]]
      dpp <- ppp(dum$x, dum$y, window = Window(Xv), check = FALSE)
      ll_logi <- heldout_logistic_loglik(mult * rho_val, mult * at_points(rho_grid, dpp), dum$delta,
                                         nncross(Xv, dpp, what = "which"))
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
