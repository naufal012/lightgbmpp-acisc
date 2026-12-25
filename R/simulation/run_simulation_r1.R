# =============================================================
# R1 simulation driver: original configurations + new baselines + ablation
# =============================================================
#
# Replaces the hard-coded loop in run_simulation_spp.R (kept untouched as the
# 7 Mar provenance copy). Differences:
#   * every entry of MODEL_SETS (r1_config.R) carries its own `params`, so baselines
#     and ablation settings are list entries, not code changes;
#   * runs a chunk [start, end] of one process, so chunks can run in parallel
#     (each fit uses one thread; every replication is seeded by set.seed(i));
#   * writes one CSV per replication and skips replications already on disk, so an
#     interrupted chunk resumes where it stopped;
#   * records fit-only time (and optionally pixel-centre MISE) next to the
#     original metrics.
#
# Usage, from the repository root:
#   Rscript R/simulation/run_simulation_r1.R --process=Poisson --start=1 --end=100 \
#           --sets=core,baselines [--forms=linear,complex,complex_sparse] \
#           [--out=results/r1] [--save-outputs] [--save-lambda-hat] \
#           [--mode=full|cv|thin] [--thin-p=0.5] [--pixel-mise=TRUE] [--save-grid=FALSE]
#
# MISE is the smoothed MISE of the paper; --pixel-mise=TRUE also reports it at
# pixel centres (no smoothing), at the cost of predicting at every pixel.
#
# --thinning=TRUE: instead of fitting the full pattern, thin each replication with
# retention p, fit the training part, and score the held-out part (held-out
# log-likelihood on a shared quadrature, observed vs expected counts, MISE of
# lambda-hat / p). See thinning_sim.R. Rows go to files ending in "_thin", so a
# full-data run and a thinned run of the same replications can sit side by side.
#
# --mode=cv (Dec 2026, replaces thinning in the pipeline): Cronie et al. thinning
# cross-validation, Multinomial K = 2 (cronie_cv.R). Every model is fitted to each
# fold's training points and scored on its validation points. Rows go to files
# ending in "_cv"; the per-fold table goes to <form>/cv/by_fold_<i>_<sets>.csv and
# the fold labels to <form>/cv_splits/split_<i>.rds.
# --thinning=TRUE is kept as an alias of --mode=thin (provenance of the 12-13 Dec run).
#
# Always written (Dec 2026, PLAN_R1_CV.md):
#   * <form>/rows/importance_<i>_<sets>.csv  split counts and gain of every
#     covariate, full-data fit (mode full);
#   * <form>/lambda_hat/run_<i>_<sets>_<mode>.rds  log lambda-hat on the pixel grid
#     of every fit (full-data fit; each CV training fit), so metrics and envelopes
#     can be recomputed without refitting (recompute_metrics.R). --save-grid=FALSE
#     turns this off;
#   * MIAE and pixel MISE against Lambda and rho (eval_grid.R) next to the paper's
#     smoothed MISE.
#
# Sets: core (the four Tables 1-3 configurations), baselines (R1.1: XGBoost hist
# depthwise/lossguide, weighted XGBoostPP), rf (R1.1: spatial random forest),
# ablation (R1.5b: LightGBM component toggles). Aggregate with aggregate_r1.R.
#
# Timing: parallel chunks contend for memory bandwidth and inflate wall-clock
# times. Take the times you report from a separate serial pass (one process, idle
# machine, 20-30 replications), e.g. --start=1 --end=30 with nothing else running.

parse_args <- function(defaults) {
  # R1_ARGS is set by run_r1.R when this runs as an RStudio Background Job.
  args <- if (exists("R1_ARGS", envir = globalenv())) get("R1_ARGS", envir = globalenv()) else commandArgs(trailingOnly = TRUE)
  for (a in args) {
    kv <- strsplit(sub("^--", "", a), "=", fixed = TRUE)[[1]]
    defaults[[gsub("-", "_", kv[1])]] <- if (length(kv) == 1) TRUE else kv[2]
  }
  defaults
}
opt <- parse_args(list(
  process = "Poisson", start = "1", end = "1",
  sets = "core", forms = "linear,complex,complex_sparse",
  out = "results/r1", save_outputs = FALSE, save_lambda_hat = FALSE,
  mode = "full", thinning = FALSE, thin_p = "0.5", pixel_mise = FALSE, save_grid = TRUE,
  repo = getwd()
))
opt$start <- as.integer(opt$start); opt$end <- as.integer(opt$end)
if (isTRUE(as.logical(opt$thinning))) opt$mode <- "thin"
stopifnot(opt$mode %in% c("full", "thin", "cv"))
opt$pixel_mise <- isTRUE(as.logical(opt$pixel_mise))
opt$save_grid <- isTRUE(as.logical(opt$save_grid))
opt$thin_p <- as.numeric(opt$thin_p)
stopifnot(opt$thin_p > 0, opt$thin_p < 1)
opt$sets  <- strsplit(opt$sets, ",")[[1]]
opt$forms <- strsplit(opt$forms, ",")[[1]]
stopifnot(opt$process %in% c("Poisson", "Thomas", "LGCP"))
REPO <- normalizePath(opt$repo)

source(file.path(REPO, "R/simulation/r1_config.R"))

unknown <- setdiff(opt$sets, names(MODEL_SETS))
if (length(unknown)) stop("Unknown set(s): ", paste(unknown, collapse = ", "))
MODELS <- unlist(MODEL_SETS[opt$sets], recursive = FALSE)
sets_tag <- paste(opt$sets, collapse = "+")
mode <- opt$mode
suffix <- c(full = "", thin = "_thin", cv = "_cv")[[mode]]

out_root <- file.path(REPO, opt$out, opt$process)
write_run_info(out_root, REPO)
for (form in opt$forms) {
  cov_images <- make_cov_images(FORMS[[form]]$names)
  grid <- build_eval_grid(cov_images)
  form_dir <- file.path(out_root, form)
  rows_dir <- file.path(form_dir, "rows")
  dir.create(rows_dir, recursive = TRUE, showWarnings = FALSE)

  for (i in opt$start:opt$end) {
    row_file <- file.path(rows_dir, sprintf("run_%04d_%s%s.csv", i, sets_tag, suffix))
    if (file.exists(row_file)) { cat(sprintf("[skip] %s %s run %d (%s)\n", opt$process, form, i, mode)); next }
    graphics.off()
    cat(sprintf("\n=== %s | %s | run %d | %s ===\n", opt$process, form, i, mode))
    sim <- simulate_replication(opt$process, form, i)
    check_grid_area(grid, Window(sim$sim_points))
    tr <- truth_on_grid(sim, grid)
    if (mode == "thin") {
      split <- thin_replication(sim, i, opt$thin_p)
      eval_q <- build_eval_quad(sim, cov_images)
      cat(sprintf("    thinned: %d train / %d test events (p = %.2f)\n",
                  npoints(split$train), npoints(split$test), opt$thin_p))
    }
    if (mode == "cv") {
      cvs <- cv_split(sim$sim_points, i, CV_CONFIG, file.path(form_dir, "cv_splits", sprintf("split_%04d.rds", i)))
      cat(sprintf("    CV %s K = %d: fold sizes %s\n", CV_CONFIG$method, cvs$K,
                  paste(tabulate(cvs$labels, cvs$K), collapse = " / ")))
    }

    run_rows <- list(); imp_rows <- list(); grids <- list(); folds <- list()
    for (m in MODELS) {
      set.seed(i)   # only spforest draws from R's RNG; keeps it independent of MODELS order
      res <- tryCatch(
        if (mode == "thin") {
          run_thinned_analysis(m, sim, split, eval_q, cov_images, i,
                               file.path(form_dir, sprintf("run_%d", i), m$id),
                               pixel_mise = opt$pixel_mise)
        } else if (mode == "cv") {
          cv <- run_cv_analysis(m, sim, cvs, grid, cov_images, i, CV_CONFIG, tr)
          folds[[m$id]] <- cv$by_fold
          if (length(cv$log_grid)) grids[[m$id]] <- cv$log_grid
          bad <- cv$by_fold$status != "OK"
          if (any(bad)) message(sprintf("[cv failure] %s run %d %s: %s", form, i, m$id,
                                        paste(unique(cv$by_fold$detail[bad]), collapse = "; ")))
          cv_summary_rows(cv$by_fold)
        } else {
          r <- run_analysis(model_type = m$type, loss_type = m$loss, sim_data = pick_sim_data(sim, m$disc),
                            sim_intensity = sim$intensity, sim_points = sim$sim_points,
                            base_output_dir = file.path(form_dir, sprintf("run_%d", i), m$id),
                            run_number = i, base_params = m$params, analysis_type = "fixed",
                            scale_factor = scale_factor, cov_images = cov_images,
                            save_outputs = isTRUE(opt$save_outputs),
                            save_lambda_hat = isTRUE(opt$save_lambda_hat),
                            pixel_mise = opt$pixel_mise, eval_grid = grid, grid_truth = tr)
          grids[[m$id]] <- list(full = attr(r, "log_grid"))
          imp <- attr(r, "importance")
          if (!is.null(imp)) imp_rows[[m$id]] <- data.frame(process = opt$process, form = form, run = i,
                                                            model_id = m$id, imp)
          attr(r, "log_grid") <- NULL; attr(r, "importance") <- NULL
          r
        },
        error = function(e) {
          message(sprintf("[error] %s run %d %s: %s", form, i, m$id, conditionMessage(e)))
          data.frame(Parameter = "error", Value = NA_real_)
        })
      res$run <- i; res$model_id <- m$id; res$model <- m$type; res$mode <- mode
      res$loss <- paste0(m$loss, "_", m$disc)
      run_rows[[length(run_rows) + 1]] <- res
    }
    # Side outputs first, the row file last: the row file marks the replication done.
    if (length(imp_rows))
      write.csv(do.call(rbind, imp_rows), file.path(rows_dir, sprintf("importance_%04d_%s.csv", i, sets_tag)),
                row.names = FALSE)
    if (length(folds)) {
      cv_dir <- file.path(form_dir, "cv"); dir.create(cv_dir, showWarnings = FALSE)
      bf <- do.call(rbind, folds); bf <- cbind(process = opt$process, form = form, bf)
      write.csv(bf, file.path(cv_dir, sprintf("by_fold_%04d_%s.csv", i, sets_tag)), row.names = FALSE)
    }
    if (opt$save_grid && length(grids) && mode != "thin")
      save_lambda_hat(file.path(form_dir, "lambda_hat"), i, opt$sets, mode, opt$process, form, grids, grid)
    write.csv(bind_rows(run_rows), row_file, row.names = FALSE)
  }
}
cat("\n--- chunk finished ---\n")
