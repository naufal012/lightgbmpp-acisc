# =============================================================
# The whole planar study in one go (run_r1.R, TASK = "all")
# =============================================================
# Runs as ONE background job and starts the computing as separate worker
# processes, phase by phase, each phase waiting for the previous one:
#
#   1. timing pass   - one serial job, alone on the machine (fit times for the paper)
#   2. simulation    - processes x chunks jobs; each does full-data, then Cronie CV
#                      (K = 2), saving lambda-hat on the pixel grid
#   3. envelopes     - processes x forms x env_chunks jobs: ERL envelope of CV fold 1's
#                      validation points under the fold-1 fit (read from the saved
#                      grids, no refit), null = the data's process
#   4. aggregation   - FINAL_SUMMARY_R1_<process>.xlsx
#
# Settings come from R1_SETTINGS (set by run_r1.R). Worker logs: logs/p_*.log.
# Restarting with the same settings resumes the simulation (finished replications
# are skipped); envelopes are recomputed.

repo <- normalizePath(getwd(), winslash = "/")
source(file.path(repo, "R/jobs.R"))
s <- get("R1_SETTINGS", envir = globalenv())
stamp <- format(Sys.time(), "%Y%m%d_%H%M")
csv <- function(x) paste(x, collapse = ",")
chunks <- function(x, k) {
  k <- min(k, length(x))
  if (k <= 1) return(list(x))   # cut() cannot split a single value into 1 interval
  split(x, cut(seq_along(x), k, labels = FALSE))
}
all_jobs <- character(0)
t_start <- Sys.time()

cat(sprintf("Pipeline started %s\n  processes: %s | forms: %s | runs: %d-%d | sets: %s\n  output: %s\n",
            format(t_start), csv(s$processes), csv(s$forms), min(s$runs), max(s$runs), csv(s$sets), s$out))

# ---- 1. timing pass -------------------------------------------------------
if (isTRUE(s$run_timing)) {
  name <- paste0("p_timing_", stamp)
  d <- spawn_jobs(repo, list(list(name = name, script = "R/simulation/timing_pass.R", args = c(
    paste0("--processes=", csv(s$processes)), paste0("--start=", min(s$timing_runs)),
    paste0("--end=", max(s$timing_runs)), paste0("--sets=", csv(s$sets)),
    paste0("--forms=", csv(s$forms)), paste0("--out=", s$out, "_timing"),
    paste0("--pixel-mise=", isTRUE(s$pixel_mise))))))
  all_jobs <- c(all_jobs, name)
  wait_for(d, "1/4 timing pass (serial)")
}

# ---- 2. simulation ----------------------------------------------------------
modes <- c(if (isTRUE(s$run_full)) "full", if (isTRUE(s$run_cv)) "cv", if (isTRUE(s$run_thinned)) "thin")
if (length(modes)) {
  jobs <- list()
  for (p in s$processes) for (ch in chunks(s$runs, s$chunks)) {
    jobs[[length(jobs) + 1]] <- list(
      name = sprintf("p_sim_%s_%d-%d_%s", p, min(ch), max(ch), stamp),
      script = "R/simulation/sim_worker.R",
      args = c(paste0("--process=", p), paste0("--start=", min(ch)), paste0("--end=", max(ch)),
               paste0("--sets=", csv(s$sets)), paste0("--forms=", csv(s$forms)), paste0("--out=", s$out)),
      settings = list(modes = modes, thin_p = s$thin_p, pixel_mise = isTRUE(s$pixel_mise)))
  }
  expected <- length(s$processes) * length(s$forms) * length(s$runs) * length(modes)
  rows_done <- function() {
    f <- list.files(file.path(repo, s$out), pattern = "^run_.*\\.csv$", recursive = TRUE)
    # only this launch's model sets: OUT may already hold rows of other sets
    f <- f[grepl(paste0("_", paste(s$sets, collapse = "+")), f, fixed = TRUE)]
    f <- f[grepl("/rows/", f) & grepl(paste0("^(", paste(s$processes, collapse = "|"), ")/"), f)]
    md <- ifelse(grepl("_thin\\.csv$", f), "thin", ifelse(grepl("_cv\\.csv$", f), "cv", "full"))
    n <- sum(md %in% modes)
    sprintf("%d/%d replication files", n, expected)
  }
  d <- spawn_jobs(repo, jobs)
  all_jobs <- c(all_jobs, vapply(jobs, `[[`, "", "name"))
  wait_for(d, sprintf("2/4 simulation (%s), %d jobs", csv(modes), length(jobs)), progress = rows_done)
}

# ---- 3. envelopes -----------------------------------------------------------
if (isTRUE(s$run_envelopes)) {
  jobs <- list()
  for (p in s$processes) for (f in s$env_forms) for (ch in chunks(s$env_runs, s$env_chunks)) {
    jobs[[length(jobs) + 1]] <- list(
      name = sprintf("p_env_%s_%s_%d-%d_%s", p, f, min(ch), max(ch), stamp),
      script = "R/diagnostics/envelopes.R", main = "envelopes",
      args = c("--what=simulation", paste0("--process=", p), paste0("--form=", f),
               paste0("--start=", min(ch)), paste0("--end=", max(ch)), paste0("--nsim=", s$env_nsim),
               paste0("--holdout=", s$env_holdout), paste0("--split=", s$env_split),
               paste0("--null=", s$env_null), paste0("--sim-out=", s$out),
               paste0("--thin-p=", s$thin_p), paste0("--out=", s$out, "_envelopes")))
  }
  d <- spawn_jobs(repo, jobs)
  all_jobs <- c(all_jobs, vapply(jobs, `[[`, "", "name"))
  wait_for(d, sprintf("3/4 envelopes, %d jobs", length(jobs)))
}

# ---- 4. aggregation ---------------------------------------------------------
name <- paste0("p_aggregate_", stamp)
d <- spawn_jobs(repo, list(list(name = name, script = "R/simulation/aggregate_r1.R",
                                args = c(paste0("--out=", s$out), paste0("--processes=", csv(s$processes))))))
all_jobs <- c(all_jobs, name)
wait_for(d, "4/4 aggregation", every = 10)
if (isTRUE(s$run_timing)) {
  name <- paste0("p_aggregate_timing_", stamp)
  d <- spawn_jobs(repo, list(list(name = name, script = "R/simulation/aggregate_r1.R",
                                  args = c(paste0("--out=", s$out, "_timing"), paste0("--processes=", csv(s$processes))))))
  all_jobs <- c(all_jobs, name)
  wait_for(d, "4/4 aggregation (timing pass)", every = 10)
}

# ---- report -----------------------------------------------------------------
bad <- logs_with_errors(repo, all_jobs)
cat(sprintf("\nPipeline finished %s (%.1f h)\n", format(Sys.time()),
            as.numeric(Sys.time() - t_start, units = "hours")))
cat(if (length(bad)) sprintf("ERRORS in: %s (see logs/)\n", csv(bad)) else "No errors in any job log.\n")
cat(sprintf("Results:\n  simulation  %s/<process>/FINAL_SUMMARY_R1_<process>.xlsx\n", s$out),
    if (isTRUE(s$run_timing)) sprintf("  timing      %s_timing/<process>/FINAL_SUMMARY_R1_<process>.xlsx\n", s$out),
    if (isTRUE(s$run_envelopes)) sprintf("  envelopes   %s_envelopes/<process>/<form>/erl_*.csv, curves_*.csv.gz, *.png\n", s$out),
    if ("cv" %in% modes) sprintf("  CV          %s/<process>/<form>/cv/ and cv_*.csv\n", s$out),
    sep = "")
