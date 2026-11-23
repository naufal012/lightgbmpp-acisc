# =============================================================
# R1 launcher for RStudio
# =============================================================
# 1. Open lightgbmpp-acisc.Rproj in RStudio (sets the working directory).
# 2. Edit the SETTINGS block below.
# 3. Press "Source" (Ctrl+Shift+S). Each job appears in the Background Jobs pane,
#    runs in its own R session, and leaves its log in logs/.
#
# Re-sourcing with the same settings RESUMES: replications whose row file exists
# are skipped. Every output folder gets a run_info_*.txt describing the
# environment (git commit, package versions, machine).
#
# Outside RStudio (or with USE_RSTUDIO_JOBS = FALSE) the jobs are started as
# background Rscript processes instead; follow them in logs/.

# ------------------------------ SETTINGS ------------------------------
TASK <- "simulation"
#   "check"       5-minute arrival check: one replication vs the reference numbers
#   "simulation"  the simulation grid (Tables 1-3 + new baselines + ablation)
#   "timing"      serial timing pass: ONE job, run with nothing else on the machine
#   "aggregate"   build FINAL_SUMMARY_R1_<process>.xlsx from finished replications
#   "validate"    application hold-out validation (blocks and thinning)
#   "envelopes"   K/L envelopes (simulation scenarios, then the road network)

# simulation / timing
PROCESSES <- c("Poisson", "Thomas", "LGCP")
RUNS      <- 1:250                       # replications; seed of replication i is i
FORMS     <- c("linear", "complex", "complex_sparse")
SETS      <- c("core", "baselines")      # + "rf" (needs spforest), "ablation"
CHUNKS_PER_PROCESS <- 2                  # total jobs = length(PROCESSES) * this, e.g. 5 -> 15 jobs on 16 cores;
                                         # keep total <= physical cores - 1
TIMING_RUNS <- 1:30                      # for TASK = "timing"
OUT <- "results/r1"

# Thinning hold-out (simulation and timing tasks)
#   FALSE: fit the full simulated pattern (as in Tables 1-3; MISE, in-sample fit)
#   TRUE:  thin each replication with retention THIN_P, fit the training part,
#          score the held-out part (held-out log-likelihood, observed vs expected
#          events, MISE of lambda-hat / p). Separate row files, so both can be run.
THINNING <- FALSE
THIN_P   <- 0.5

# MISE: the smoothed MISE of the paper is always reported. TRUE also reports it at
# pixel centres (no smoothing); costs a prediction at every pixel.
PIXEL_MISE <- FALSE

# validate
N_TRIALS <- 20L                          # Optuna trials per fold (manuscript says 20)

# envelopes
ENV_PROCESSES <- c("Poisson", "Thomas", "LGCP")
ENV_FORMS <- c("linear", "complex", "complex_sparse")
ENV_RUNS <- 1:50; ENV_NSIM <- 199L
ENV_CHUNKS <- 1       # jobs per (process, form); total = 3 x 3 x ENV_CHUNKS
ENV_NETWORK <- FALSE  # road-network envelope: off until its speed problem is fixed
ENV_NSIM_NETWORK <- 99L
ENV_HOLDOUT <- TRUE   # TRUE: fit on a THIN_P training half, test the held-out half
                      # (removes the plug-in bias); FALSE: fit and test on all points

USE_RSTUDIO_JOBS <- TRUE
# ----------------------------------------------------------------------

REPO <- normalizePath(getwd(), winslash = "/")
if (!file.exists(file.path(REPO, "R/simulation/run_simulation_r1.R")))
  stop("Working directory is not the repository root. Open lightgbmpp-acisc.Rproj first.")
dir.create(file.path(REPO, "jobs"), showWarnings = FALSE)
dir.create(file.path(REPO, "logs"), showWarnings = FALSE)

use_jobs <- USE_RSTUDIO_JOBS && requireNamespace("rstudioapi", quietly = TRUE) && rstudioapi::isAvailable()

#' Start one job: a tiny script that sets R1_ARGS / R1_MAIN and sources `script`.
launch <- function(name, script, args, main = NULL) {
  js <- file.path(REPO, "jobs", paste0(name, ".R"))
  done <- file.path(REPO, "logs", paste0(name, ".done"))
  unlink(done)
  writeLines(c(
    sprintf("setwd(%s)", deparse(REPO)),
    # one thread for numpy/MKL too, so parallel jobs do not compete for cores
    'Sys.setenv(OMP_NUM_THREADS = "1", MKL_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1")',
    sprintf("R1_ARGS <- %s", paste(deparse(args), collapse = "")),
    if (!is.null(main)) sprintf("R1_MAIN <- %s", deparse(main)),
    # the .done marker is written whether the job succeeds or fails
    sprintf("tryCatch(source(%s, echo = FALSE), finally = writeLines(format(Sys.time()), %s))",
            deparse(file.path(REPO, script)), deparse(done))
  ), js)
  launched <<- c(launched, done)
  if (use_jobs) {
    rstudioapi::jobRunScript(js, name = name, workingDir = REPO, importEnv = FALSE)
  } else {
    log <- file.path(REPO, "logs", paste0(name, ".log"))
    if (.Platform$OS.type == "windows") {
      # shQuote() defaults to single quotes, which Windows does not understand; go
      # through cmd with double quotes and let it redirect both streams.
      win <- function(p) gsub("/", "\\\\", p)
      rscript <- win(file.path(R.home("bin"), "Rscript.exe"))
      system(sprintf('cmd /c ""%s" "%s" > "%s" 2>&1"', rscript, win(js), win(log)),
             wait = FALSE, invisible = TRUE)
    } else {
      system(sprintf("'%s' '%s' > '%s' 2>&1", file.path(R.home("bin"), "Rscript"), js, log), wait = FALSE)
    }
    cat("started", name, "-> log:", log, "\n")
  }
}

launched <- character(0)
chunks <- function(x, k) split(x, cut(seq_along(x), min(k, length(x)), labels = FALSE))
csv <- function(x) paste(x, collapse = ",")

switch(TASK,
  check = launch("check", "setup/check_reference.R", character(0)),

  simulation = for (p in PROCESSES) for (ch in chunks(RUNS, CHUNKS_PER_PROCESS)) {
    launch(sprintf("sim_%s_%d-%d%s", p, min(ch), max(ch), if (THINNING) "_thin" else ""),
           "R/simulation/run_simulation_r1.R",
           c(paste0("--process=", p), paste0("--start=", min(ch)), paste0("--end=", max(ch)),
             paste0("--sets=", csv(SETS)), paste0("--forms=", csv(FORMS)), paste0("--out=", OUT),
             paste0("--thinning=", THINNING), paste0("--thin-p=", THIN_P),
             paste0("--pixel-mise=", PIXEL_MISE)))
  },

  # One job, processes in sequence, separate output folder so its times are not
  # mixed with the parallel run's.
  timing = launch("timing", "R/simulation/timing_pass.R",
                  c(paste0("--processes=", csv(PROCESSES)), paste0("--start=", min(TIMING_RUNS)),
                    paste0("--end=", max(TIMING_RUNS)), paste0("--sets=", csv(SETS)),
                    paste0("--forms=", csv(FORMS)), paste0("--out=", OUT, "_timing"),
                    paste0("--thinning=", THINNING), paste0("--thin-p=", THIN_P),
                    paste0("--pixel-mise=", PIXEL_MISE))),

  aggregate = {
    launch("aggregate", "R/simulation/aggregate_r1.R", c(paste0("--out=", OUT), paste0("--processes=", csv(PROCESSES))))
  },

  validate = for (sc in c("blocks", "thin")) {
    launch(paste0("validate_", sc), "R/application/validate.R",
           c(paste0("--scheme=", sc), paste0("--n_trials=", N_TRIALS)), main = "validate")
  },

  envelopes = {
    for (p in ENV_PROCESSES) for (f in ENV_FORMS) for (ch in chunks(ENV_RUNS, ENV_CHUNKS))
      launch(sprintf("env_%s_%s_%d-%d", p, f, min(ch), max(ch)), "R/diagnostics/envelopes.R",
             c("--what=simulation", paste0("--process=", p), paste0("--form=", f),
               paste0("--start=", min(ch)), paste0("--end=", max(ch)),
               paste0("--nsim=", ENV_NSIM), paste0("--holdout=", ENV_HOLDOUT),
               paste0("--thin-p=", THIN_P)), main = "envelopes")
    if (ENV_NETWORK)
      launch("env_network", "R/diagnostics/envelopes.R",
             c("--what=application", paste0("--nsim=", ENV_NSIM_NETWORK), paste0("--n_trials=", N_TRIALS)),
             main = "envelopes")
  },
  stop("Unknown TASK: ", TASK)
)

# Without RStudio jobs, Windows ends child processes when a non-interactive parent
# (Rscript run_r1.R) exits, so wait here until every job has written its marker.
if (!use_jobs && !interactive() && length(launched)) {
  cat(sprintf("Waiting for %d job(s); logs in %s\n", length(launched), file.path(REPO, "logs")))
  repeat {
    n_done <- sum(file.exists(launched))
    if (n_done == length(launched)) break
    Sys.sleep(30)
  }
  cat("All jobs finished. Check logs/ for errors.\n")
}
