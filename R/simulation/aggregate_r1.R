# =============================================================
# Aggregate the per-replication rows written by run_simulation_r1.R
# =============================================================
#
#   Rscript R/simulation/aggregate_r1.R [--out=results/r1] [--processes=Poisson,Thomas,LGCP]
#   Rscript R/simulation/aggregate_r1.R --out=results/r1cv_lpp --processes=LPP   (network)
#
# Writes <out>/<process>/FINAL_SUMMARY_R1_<process>.xlsx with sheets
#   Summary     one row per (intensity form, mode, model_id): N, mean, SD, median, IQR
#               (mode full = fitted to all points, cv = Cronie CV, thin = old thinning)
#   Runs        every replication, wide format
#   Errors      replications whose fit failed
#   Importance  split counts and gain per covariate x model x form (full-data fit):
#               mean, SD, mean share of the model's total, mean rank (1 = most used)
#   CV_summary  Cronie CV losses per form x model x gamma x loss (mean, SD, median, IQR)
#   MISE_full_vs_CV  the two MISEs that measure the same thing, paired by replication:
#               full-data fit and CV fold fits / (1-p), both vs Lambda on the pixel grid,
#               same scale. NOT `MISE` of the Summary sheet (the paper's smoothed one).
#               The CV one is the error of a fit to half the points, so it is
#               not expected to be equal, usually larger.
# and, when CV rows exist, <out>/<process>/cv_by_fold.csv, cv_by_replication.csv and
# cv_summary.csv (as NNPP's cronie_write_results), plus importance_all.csv.
#
# No replication is dropped. Instead `N_far_out_MISE` counts replications whose
# scaled MISE lies beyond Q3 + 3 IQR of that cell (Tukey's "far out"), which is the
# number Table 3's TODO(R1-rerun) asks for. Report median (IQR) where it is large.

suppressPackageStartupMessages({ library(dplyr); library(tidyr); library(openxlsx) })

# R1_ARGS is set when this runs as a job from run_r1.R / R/pipeline.R.
args <- if (exists("R1_ARGS", envir = globalenv())) get("R1_ARGS", envir = globalenv()) else commandArgs(trailingOnly = TRUE)
get_arg <- function(key, default) {
  hit <- grep(paste0("^--", key, "="), args, value = TRUE)
  if (length(hit)) sub(paste0("^--", key, "="), "", hit[1]) else default
}
OUT <- get_arg("out", "results/r1")
PROCESSES <- strsplit(get_arg("processes", "Poisson,Thomas,LGCP"), ",")[[1]]

METRICS <- c(LogLik = "Scaled Log-Likelihood", Logistic = "Logistic Log-Likelihood",
             MISE = "Scaled MISE", MISE_pixel = "Scaled MISE (pixel)",
             FitTime = "Fit Time (mins)", Time = "Computation Time (mins)",
             PredEvents = "Predicted Events",
             # thinned hold-out (mode = "thin")
             HoldoutLL = "Holdout Log-Likelihood", HoldoutLL_per_event = "Holdout Log-Likelihood per Event",
             HoldoutObs = "Holdout Observed Events", HoldoutExp = "Holdout Expected Events",
             TrainObs = "Train Events", TrainExp = "Train Expected Events",
             MISE_thin = "Scaled MISE (thinned)", MISE_thin_pixel = "Scaled MISE (pixel, thinned)",
             # pixel grid, full-data fit (Dec 2026): Lambda = realised, rho = marginal
             MIAE_Lambda = "Scaled MIAE (Lambda)", MIAE_rho = "Scaled MIAE (rho)",
             MISEpx_Lambda = "Scaled MISE pixel (Lambda)", MISEpx_rho = "Scaled MISE pixel (rho)",
             MIAE_Lambda_raw = "MIAE (Lambda)", MIAE_rho_raw = "MIAE (rho)",
             MISEpx_Lambda_raw = "MISE pixel (Lambda)", MISEpx_rho_raw = "MISE pixel (rho)",
             PredEvents_grid = "Predicted Events (grid)",
             # linear network (--processes=LPP, R/lpp/run_simulation_lpp_r1.R): network
             # grid (Lambda = rho, Poisson process), 7 Mar smoothed MISE, quadrature MISE
             MIAE_net = "MIAE (grid)", MISE_net = "MISE (grid)",
             MISE_net_smoothed = "MISE (Network)", MISE_net_quad = "MISE (quadrature)",
             LogLik_fitted = "Log-Likelihood (fitted loss)",
             # Cronie CV (mode = "cv")
             CV_L1_g0.5 = "CV L1 (gamma=0.5)", CV_L2_g0.5 = "CV L2 (gamma=0.5)", CV_L3_g0.5 = "CV L3 (gamma=0.5)",
             CV_L1_g1 = "CV L1 (gamma=1)", CV_L2_g1 = "CV L2 (gamma=1)", CV_L3_g1 = "CV L3 (gamma=1)",
             CV_HoldoutLL = "CV Holdout Log-Likelihood",
             CV_HoldoutLL_per_event = "CV Holdout Log-Likelihood per Event",
             CV_HoldoutLogiLL = "CV Holdout Logistic Log-Likelihood",
             CV_HoldoutLogiLL_per_event = "CV Holdout Logistic Log-Likelihood per Event",
             CV_Obs = "CV Observed Events", CV_Exp = "CV Expected Events", CV_FitTime = "CV Fit Time (mins)",
             # fold fits / (1-p) vs the truth on the pixel grid, mean over the folds
             CV_MISE_Lambda = "CV Scaled MISE (Lambda)", CV_MISE_rho = "CV Scaled MISE (rho)",
             CV_MIAE_Lambda = "CV Scaled MIAE (Lambda)", CV_MIAE_rho = "CV Scaled MIAE (rho)",
             CV_MISE_net = "CV MISE (grid)", CV_MIAE_net = "CV MIAE (grid)")

far_out <- function(v) {
  v <- v[is.finite(v)]
  if (length(v) < 4) return(NA_integer_)
  q <- stats::quantile(v, c(.25, .75)); sum(v > q[2] + 3 * diff(q))
}
far_out_col <- function(d, col) if (col %in% names(d)) far_out(d[[col]]) else NA_integer_

for (proc in PROCESSES) {
  proc_dir <- file.path(OUT, proc)
  if (!dir.exists(proc_dir)) { cat("[skip] no results for", proc, "\n"); next }
  files <- list.files(proc_dir, pattern = "^run_.*\\.csv$", recursive = TRUE, full.names = TRUE)
  files <- files[basename(dirname(files)) == "rows" & !startsWith(basename(files), "importance_")]
  # CV MISE computed afterwards from the saved grids (R/simulation/cv_mise.R)
  files <- c(files, list.files(proc_dir, pattern = "^cvmise_.*\\.csv$", recursive = TRUE, full.names = TRUE))
  if (!length(files)) next

  long <- bind_rows(lapply(files, function(f) {
    d <- read.csv(f, check.names = FALSE, stringsAsFactors = FALSE)
    d$form <- basename(dirname(dirname(f))); d$file <- basename(f)
    if (!"mode" %in% names(d)) d$mode <- "full"   # rows written before thinning existed
    d
  }))
  # If a replication was run twice (e.g. core, then core+baselines), keep the later file.
  long <- long %>% group_by(form, mode, run, model_id, Parameter) %>% slice_tail(n = 1) %>% ungroup()

  errors <- long %>% filter(Parameter == "error") %>% select(form, mode, run, model_id, file)
  wide <- long %>% filter(Parameter != "error") %>%
    select(form, mode, run, model_id, model, loss, Parameter, Value) %>%
    pivot_wider(names_from = Parameter, values_from = Value)

  # mode "full" = fitted to the whole pattern; "thin" = thinning hold-out. Never mixed.
  summary <- wide %>% group_by(form, mode, model_id, model, loss) %>%
    group_modify(function(d, key) {
      cols <- unname(METRICS[METRICS %in% names(d)])
      cols <- cols[vapply(cols, function(cl) any(is.finite(d[[cl]])), logical(1))]
      stats <- lapply(cols, function(cl) {
        v <- d[[cl]]
        setNames(data.frame(mean(v, na.rm = TRUE), sd(v, na.rm = TRUE), median(v, na.rm = TRUE),
                            unname(quantile(v, .25, na.rm = TRUE)), unname(quantile(v, .75, na.rm = TRUE))),
                 paste0(cl, "__", c("mean", "sd", "median", "q25", "q75")))
      })
      cbind(data.frame(N = nrow(d)), do.call(cbind, stats),
            data.frame(N_far_out_MISE = far_out_col(d, "Scaled MISE"),
                       N_far_out_MISE_pixel = far_out_col(d, "Scaled MISE (pixel)"),
                       N_far_out_MISE_thin = far_out_col(d, "Scaled MISE (thinned)"),
                       N_far_out_MISEpx_Lambda = far_out_col(d, "Scaled MISE pixel (Lambda)"),
                       N_far_out_CV_MISE_Lambda = far_out_col(d, "CV Scaled MISE (Lambda)")))
    }) %>% ungroup() %>%
    left_join(errors %>% count(form, mode, model_id, name = "N_errors"), by = c("form", "mode", "model_id")) %>%
    mutate(N_errors = coalesce(N_errors, 0L),
           form = factor(form, c("linear", "complex", "complex_sparse"))) %>%
    arrange(mode, form, model_id)

  # Short column names: Scaled MISE__mean -> MISE_mean
  for (k in names(METRICS)) {
    pre <- paste0(METRICS[[k]], "__"); hit <- startsWith(names(summary), pre)
    names(summary)[hit] <- paste0(k, "_", substring(names(summary)[hit], nchar(pre) + 1))
  }

  # ---- feature importance (full-data fit) ----
  imp_files <- list.files(proc_dir, pattern = "^importance_.*\\.csv$", recursive = TRUE, full.names = TRUE)
  imp_files <- imp_files[basename(dirname(imp_files)) == "rows"]
  imp_summary <- NULL
  if (length(imp_files)) {
    imp <- bind_rows(lapply(imp_files, read.csv, stringsAsFactors = FALSE)) %>%
      group_by(form, run, model_id, feature) %>% slice_tail(n = 1) %>% ungroup() %>%
      group_by(form, run, model_id) %>%
      mutate(split_share = split / sum(split), gain_share = gain / sum(gain),
             split_rank = rank(-split, ties.method = "average"), gain_rank = rank(-gain, ties.method = "average")) %>%
      ungroup()
    imp_summary <- imp %>% group_by(form, model_id, feature) %>%
      summarise(N = n(), split_mean = mean(split), split_sd = sd(split), split_share_mean = mean(split_share),
                split_rank_mean = mean(split_rank), gain_mean = mean(gain), gain_sd = sd(gain),
                gain_share_mean = mean(gain_share), gain_rank_mean = mean(gain_rank), .groups = "drop") %>%
      mutate(form = factor(form, c("linear", "complex", "complex_sparse"))) %>%
      arrange(form, model_id, split_rank_mean)
    write.csv(imp, file.path(proc_dir, "importance_all.csv"), row.names = FALSE)
  }

  # ---- Cronie CV (as NNPP cronie_write_results) ----
  cv_files <- list.files(proc_dir, pattern = "^by_fold_.*\\.csv$", recursive = TRUE, full.names = TRUE)
  cv_files <- cv_files[basename(dirname(cv_files)) == "cv"]
  cv_summary <- NULL
  if (length(cv_files)) {
    folds <- bind_rows(lapply(cv_files, read.csv, stringsAsFactors = FALSE)) %>%
      group_by(form, run, model_id, fold, gamma) %>% slice_tail(n = 1) %>% ungroup()
    if (!"heldout_logistic_loglik" %in% names(folds)) folds$heldout_logistic_loglik <- NA_real_   # before 20 Dec
    by_rep <- folds %>% group_by(process, form, run, model_id, K, p_val, gamma) %>%
      summarise(n_ok = sum(status == "OK"), n_failed = sum(status != "OK"),
                L1 = if (all(status == "OK")) mean(abs(error)) else NA_real_,
                L2 = if (all(status == "OK")) mean(error^2) else NA_real_,
                L3 = if (all(status == "OK")) mean(error)^2 else NA_real_,
                heldout_loglik = sum(heldout_loglik), n_val = sum(n_val), heldout_expected = sum(heldout_expected),
                heldout_logistic_loglik = sum(heldout_logistic_loglik),
                cv_fit_time_mins = sum(fit_time_mins), .groups = "drop")
    if (any(with(by_rep, L1^2 > L2 * (1 + 1e-10) | L3 > L2 * (1 + 1e-10)), na.rm = TRUE))
      stop("Cronie loss inequality violated in ", proc)
    cv_summary <- by_rep %>% pivot_longer(c(L1, L2, L3), names_to = "loss") %>%
      group_by(process, form, model_id, gamma, loss) %>%
      summarise(N_valid = sum(is.finite(value)), N_failed = sum(!is.finite(value)),
                mean = mean(value, na.rm = TRUE), sd = sd(value, na.rm = TRUE),
                median = median(value, na.rm = TRUE), q25 = quantile(value, .25, na.rm = TRUE),
                q75 = quantile(value, .75, na.rm = TRUE), .groups = "drop") %>%
      mutate(IQR = q75 - q25, form = factor(form, c("linear", "complex", "complex_sparse"))) %>%
      arrange(form, gamma, loss, model_id)
    write.csv(folds, file.path(proc_dir, "cv_by_fold.csv"), row.names = FALSE)
    write.csv(by_rep, file.path(proc_dir, "cv_by_replication.csv"), row.names = FALSE)
    write.csv(cv_summary, file.path(proc_dir, "cv_summary.csv"), row.names = FALSE)
  }

  # ---- full-data MISE next to the CV MISE (same truth, grid and scale) ----
  mise_pair <- NULL
  pair <- if (proc == "LPP") c("MISE (grid)", "CV MISE (grid)") else c("Scaled MISE pixel (Lambda)", "CV Scaled MISE (Lambda)")
  if (all(pair %in% names(wide))) {
    side <- function(md, col, nm) wide %>% filter(mode == md) %>% select(form, run, model_id, all_of(setNames(col, nm)))
    both <- inner_join(side("full", pair[1], "full"), side("cv", pair[2], "cv"),
                       by = c("form", "run", "model_id")) %>% filter(is.finite(full), is.finite(cv))
    if (nrow(both)) mise_pair <- both %>% group_by(form, model_id) %>%
      summarise(N = n(), full_mean = mean(full), full_sd = sd(full), full_median = median(full),
                cv_mean = mean(cv), cv_sd = sd(cv), cv_median = median(cv),
                ratio_cv_full_median = median(cv / full), .groups = "drop") %>%
      group_by(form) %>% mutate(rank_full = rank(full_median), rank_cv = rank(cv_median)) %>% ungroup() %>%
      mutate(form = factor(form, c("linear", "complex", "complex_sparse"))) %>% arrange(form, rank_full)
  }

  wb <- createWorkbook()
  addWorksheet(wb, "Summary"); writeData(wb, "Summary", summary)
  addWorksheet(wb, "Runs");    writeData(wb, "Runs", wide)
  addWorksheet(wb, "Errors");  writeData(wb, "Errors", errors)
  if (!is.null(imp_summary)) { addWorksheet(wb, "Importance"); writeData(wb, "Importance", imp_summary) }
  if (!is.null(cv_summary))  { addWorksheet(wb, "CV_summary"); writeData(wb, "CV_summary", cv_summary) }
  if (!is.null(mise_pair))   { addWorksheet(wb, "MISE_full_vs_CV"); writeData(wb, "MISE_full_vs_CV", mise_pair) }
  path <- file.path(proc_dir, paste0("FINAL_SUMMARY_R1_", proc, ".xlsx"))
  saveWorkbook(wb, path, overwrite = TRUE)
  cat(sprintf("%s: %d replication rows, %d errors -> %s\n", proc, nrow(wide), nrow(errors), path))
}
