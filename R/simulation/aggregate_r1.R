# =============================================================
# Aggregate the per-replication rows written by run_simulation_r1.R
# =============================================================
#
#   Rscript R/simulation/aggregate_r1.R [--out=results/r1] [--processes=Poisson,Thomas,LGCP]
#
# Writes <out>/<process>/FINAL_SUMMARY_R1_<process>.xlsx with sheets
#   Summary  one row per (intensity form, model_id): N, mean, SD, median, IQR
#   Runs     every replication, wide format
#   Errors   replications whose fit failed
#
# No replication is dropped. Instead `N_far_out_MISE` counts replications whose
# scaled MISE lies beyond Q3 + 3 IQR of that cell (Tukey's "far out"), which is the
# number Table 3's TODO(R1-rerun) asks for. Report median (IQR) where it is large.

suppressPackageStartupMessages({ library(dplyr); library(tidyr); library(openxlsx) })

args <- commandArgs(trailingOnly = TRUE)
get_arg <- function(key, default) {
  hit <- grep(paste0("^--", key, "="), args, value = TRUE)
  if (length(hit)) sub(paste0("^--", key, "="), "", hit[1]) else default
}
OUT <- get_arg("out", "results/r1")
PROCESSES <- strsplit(get_arg("processes", "Poisson,Thomas,LGCP"), ",")[[1]]

METRICS <- c(LogLik = "Scaled Log-Likelihood", Logistic = "Logistic Log-Likelihood",
             MISE = "Scaled MISE", MISE_pixel = "Scaled MISE (pixel)",
             FitTime = "Fit Time (mins)", Time = "Computation Time (mins)",
             PredEvents = "Predicted Events")

far_out <- function(v) {
  v <- v[is.finite(v)]
  if (length(v) < 4) return(NA_integer_)
  q <- stats::quantile(v, c(.25, .75)); sum(v > q[2] + 3 * diff(q))
}

for (proc in PROCESSES) {
  proc_dir <- file.path(OUT, proc)
  if (!dir.exists(proc_dir)) { cat("[skip] no results for", proc, "\n"); next }
  files <- list.files(proc_dir, pattern = "^run_.*\\.csv$", recursive = TRUE, full.names = TRUE)
  files <- files[basename(dirname(files)) == "rows"]
  if (!length(files)) next

  long <- bind_rows(lapply(files, function(f) {
    d <- read.csv(f, check.names = FALSE, stringsAsFactors = FALSE)
    d$form <- basename(dirname(dirname(f))); d$file <- basename(f); d
  }))
  # If a replication was run twice (e.g. core, then core+baselines), keep the later file.
  long <- long %>% group_by(form, run, model_id, Parameter) %>% slice_tail(n = 1) %>% ungroup()

  errors <- long %>% filter(Parameter == "error") %>% select(form, run, model_id, file)
  wide <- long %>% filter(Parameter != "error") %>%
    select(form, run, model_id, model, loss, Parameter, Value) %>%
    pivot_wider(names_from = Parameter, values_from = Value)

  summary <- wide %>% group_by(form, model_id, model, loss) %>%
    summarise(
      N = n(),
      across(all_of(unname(METRICS[METRICS %in% names(wide)])),
             list(mean = ~mean(.x, na.rm = TRUE), sd = ~sd(.x, na.rm = TRUE),
                  median = ~median(.x, na.rm = TRUE),
                  q25 = ~unname(quantile(.x, .25, na.rm = TRUE)),
                  q75 = ~unname(quantile(.x, .75, na.rm = TRUE))),
             .names = "{.col}__{.fn}"),
      N_far_out_MISE = far_out(`Scaled MISE`),
      N_far_out_MISE_pixel = if ("Scaled MISE (pixel)" %in% names(wide)) far_out(`Scaled MISE (pixel)`) else NA_integer_,
      .groups = "drop") %>%
    left_join(errors %>% count(form, model_id, name = "N_errors"), by = c("form", "model_id")) %>%
    mutate(N_errors = coalesce(N_errors, 0L),
           form = factor(form, c("linear", "complex", "complex_sparse"))) %>%
    arrange(form, model_id)

  # Short column names: Scaled MISE__mean -> MISE_mean
  for (k in names(METRICS)) {
    pre <- paste0(METRICS[[k]], "__"); hit <- startsWith(names(summary), pre)
    names(summary)[hit] <- paste0(k, "_", substring(names(summary)[hit], nchar(pre) + 1))
  }

  wb <- createWorkbook()
  addWorksheet(wb, "Summary"); writeData(wb, "Summary", summary)
  addWorksheet(wb, "Runs");    writeData(wb, "Runs", wide)
  addWorksheet(wb, "Errors");  writeData(wb, "Errors", errors)
  path <- file.path(proc_dir, paste0("FINAL_SUMMARY_R1_", proc, ".xlsx"))
  saveWorkbook(wb, path, overwrite = TRUE)
  cat(sprintf("%s: %d replication rows, %d errors -> %s\n", proc, nrow(wide), nrow(errors), path))
}
