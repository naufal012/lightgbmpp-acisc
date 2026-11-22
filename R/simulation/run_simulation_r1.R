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
#   * records fit-only time and pixel-centre MISE next to the original metrics.
#
# Usage, from the repository root:
#   Rscript R/simulation/run_simulation_r1.R --process=Poisson --start=1 --end=100 \
#           --sets=core,baselines [--forms=linear,complex,complex_sparse] \
#           [--out=results/r1] [--save-outputs] [--save-lambda-hat]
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
  repo = getwd()
))
opt$start <- as.integer(opt$start); opt$end <- as.integer(opt$end)
opt$sets  <- strsplit(opt$sets, ",")[[1]]
opt$forms <- strsplit(opt$forms, ",")[[1]]
stopifnot(opt$process %in% c("Poisson", "Thomas", "LGCP"))
REPO <- normalizePath(opt$repo)

source(file.path(REPO, "R/simulation/r1_config.R"))

unknown <- setdiff(opt$sets, names(MODEL_SETS))
if (length(unknown)) stop("Unknown set(s): ", paste(unknown, collapse = ", "))
MODELS <- unlist(MODEL_SETS[opt$sets], recursive = FALSE)

out_root <- file.path(REPO, opt$out, opt$process)
write_run_info(out_root, REPO)
for (form in opt$forms) {
  cov_images <- make_cov_images(FORMS[[form]]$names)
  rows_dir <- file.path(out_root, form, "rows")
  dir.create(rows_dir, recursive = TRUE, showWarnings = FALSE)

  for (i in opt$start:opt$end) {
    row_file <- file.path(rows_dir, sprintf("run_%04d_%s.csv", i, paste(opt$sets, collapse = "+")))
    if (file.exists(row_file)) { cat(sprintf("[skip] %s %s run %d\n", opt$process, form, i)); next }
    graphics.off()
    cat(sprintf("\n=== %s | %s | run %d ===\n", opt$process, form, i))
    sim <- simulate_replication(opt$process, form, i)

    run_rows <- list()
    for (m in MODELS) {
      set.seed(i)   # only spforest draws from R's RNG; keeps it independent of MODELS order
      res <- tryCatch(
        run_analysis(model_type = m$type, loss_type = m$loss, sim_data = pick_sim_data(sim, m$disc),
                     sim_intensity = sim$intensity, sim_points = sim$sim_points,
                     base_output_dir = file.path(out_root, form, sprintf("run_%d", i), m$id),
                     run_number = i, base_params = m$params, analysis_type = "fixed",
                     scale_factor = scale_factor, cov_images = cov_images,
                     save_outputs = isTRUE(opt$save_outputs),
                     save_lambda_hat = isTRUE(opt$save_lambda_hat)),
        error = function(e) {
          message(sprintf("[error] %s run %d %s: %s", form, i, m$id, conditionMessage(e)))
          data.frame(Parameter = "error", Value = NA_real_)
        })
      res$run <- i; res$model_id <- m$id; res$model <- m$type
      res$loss <- paste0(m$loss, "_", m$disc)
      run_rows[[length(run_rows) + 1]] <- res
    }
    write.csv(bind_rows(run_rows), row_file, row.names = FALSE)
  }
}
cat("\n--- chunk finished ---\n")
