# =============================================================
# R1 launcher for RStudio
# =============================================================
# 1. Open lightgbmpp-acisc.Rproj in RStudio (sets the working directory).
# 2. Edit the SETTINGS block below.
# 3. Press "Source" (Ctrl+Shift+S).
#
# TASK = "all" runs the whole planar study as ONE Background Job that shows the
# progress of each phase; the computing happens in worker processes (logs/p_*.log):
#   timing pass (serial)  ->  simulation (full-data + thinned)  ->  envelopes
#   ->  Excel summaries.
# Re-sourcing with the same settings RESUMES the simulation: finished
# replications are skipped. Every output folder gets a run_info_*.txt describing
# the environment (git commit, package versions, machine).

# ------------------------------ SETTINGS ------------------------------
TASK <- "all"
#   "all"         everything below, phase by phase (recommended)
#   "check"       5-minute arrival check: one replication vs the reference numbers
#   "simulation"  only the simulation (mode set by THINNING)
#   "timing"      only the serial timing pass (run with nothing else on the machine)
#   "envelopes"   only the envelopes
#   "aggregate"   only the Excel summaries
#   "validate"    road-accident hold-out validation (not part of "all")

# Phases of TASK = "all"
RUN_TIMING    <- TRUE    # serial timing pass first (fit times for the paper)
RUN_FULL      <- TRUE    # simulation fitted to all points (Tables 1-3 design)
RUN_THINNED   <- TRUE    # simulation with thinning hold-out
RUN_ENVELOPES <- TRUE    # held-out ERL envelopes

# Simulation
PROCESSES <- c("Poisson", "Thomas", "LGCP")
FORMS     <- c("linear", "complex", "complex_sparse")
RUNS      <- 1:250                       # replications; seed of replication i is i
SETS      <- c("core", "baselines")      # + "ablation"; "rf" needs spforest (untested)
CHUNKS_PER_PROCESS <- 5                  # parallel jobs = 3 processes x this (5 -> 15 jobs).
                                         # Keep <= physical cores - 1, and ~1.5 GB RAM per job.
TIMING_RUNS <- 1:30                      # replications in the serial timing pass
OUT <- "results/r1"                      # simulation results; envelopes go to OUT_envelopes,
                                         # timing pass to OUT_timing
THIN_P     <- 0.5                        # retention probability of the thinning
THINNING   <- FALSE                      # only for TASK = "simulation": TRUE = thinned mode
PIXEL_MISE <- FALSE                      # also report pixel-centre MISE (slower)

# Envelopes
ENV_FORMS  <- c("linear", "complex", "complex_sparse")
ENV_RUNS   <- 1:50                       # replications with an envelope test
ENV_NSIM   <- 199L                       # simulations per envelope
ENV_CHUNKS <- 1                          # jobs per (process, form): 3 x 3 x this
ENV_HOLDOUT <- TRUE                      # fit on a THIN_P half, test the held-out half
ENV_NETWORK <- FALSE                     # road-network envelope (too slow; off)

# Validate (road accidents)
N_TRIALS <- 20L                          # Optuna trials per thinning split
VALIDATE_REPS <- 1L                      # independent thinnings (1 for now; was 5)

USE_RSTUDIO_JOBS <- TRUE
# ----------------------------------------------------------------------

REPO <- normalizePath(getwd(), winslash = "/")
if (!file.exists(file.path(REPO, "R/simulation/run_simulation_r1.R")))
  stop("Working directory is not the repository root. Open lightgbmpp-acisc.Rproj first.")
source(file.path(REPO, "R/jobs.R"))
use_jobs <- USE_RSTUDIO_JOBS && requireNamespace("rstudioapi", quietly = TRUE) && rstudioapi::isAvailable()

launched <- character(0)
#' Start one job: an RStudio Background Job if available, else a background Rscript.
launch <- function(name, script, args = character(0), main = NULL, settings = NULL) {
  js <- write_job_script(REPO, name, script, args, main, settings)
  launched <<- c(launched, done_path(REPO, name))
  if (use_jobs) {
    rstudioapi::jobRunScript(js, name = name, workingDir = REPO, importEnv = FALSE)
  } else {
    log <- spawn_rscript(REPO, name, js)
    cat("started", name, "-> log:", log, "\n")
  }
}
chunks <- function(x, k) {
  k <- min(k, length(x))
  if (k <= 1) return(list(x))   # cut() cannot split a single value into 1 interval
  split(x, cut(seq_along(x), k, labels = FALSE))
}
csv <- function(x) paste(x, collapse = ",")
sim_args <- function(p, ch) c(paste0("--process=", p), paste0("--start=", min(ch)), paste0("--end=", max(ch)),
                              paste0("--sets=", csv(SETS)), paste0("--forms=", csv(FORMS)), paste0("--out=", OUT))
env_args <- function(p, f, ch) c("--what=simulation", paste0("--process=", p), paste0("--form=", f),
                                 paste0("--start=", min(ch)), paste0("--end=", max(ch)),
                                 paste0("--nsim=", ENV_NSIM), paste0("--holdout=", ENV_HOLDOUT),
                                 paste0("--thin-p=", THIN_P), paste0("--out=", OUT, "_envelopes"))

switch(TASK,
  all = launch("pipeline", "R/pipeline.R", settings = list(
    processes = PROCESSES, forms = FORMS, runs = RUNS, sets = SETS, chunks = CHUNKS_PER_PROCESS,
    out = OUT, thin_p = THIN_P, pixel_mise = PIXEL_MISE,
    run_timing = RUN_TIMING, timing_runs = TIMING_RUNS, run_full = RUN_FULL, run_thinned = RUN_THINNED,
    run_envelopes = RUN_ENVELOPES, env_forms = ENV_FORMS, env_runs = ENV_RUNS, env_nsim = ENV_NSIM,
    env_chunks = ENV_CHUNKS, env_holdout = ENV_HOLDOUT)),

  check = launch("check", "setup/check_reference.R"),

  simulation = for (p in PROCESSES) for (ch in chunks(RUNS, CHUNKS_PER_PROCESS))
    launch(sprintf("sim_%s_%d-%d%s", p, min(ch), max(ch), if (THINNING) "_thin" else ""),
           "R/simulation/run_simulation_r1.R",
           c(sim_args(p, ch), paste0("--thinning=", THINNING), paste0("--thin-p=", THIN_P),
             paste0("--pixel-mise=", PIXEL_MISE))),

  timing = launch("timing", "R/simulation/timing_pass.R",
                  c(paste0("--processes=", csv(PROCESSES)), paste0("--start=", min(TIMING_RUNS)),
                    paste0("--end=", max(TIMING_RUNS)), paste0("--sets=", csv(SETS)),
                    paste0("--forms=", csv(FORMS)), paste0("--out=", OUT, "_timing"),
                    paste0("--thinning=", THINNING), paste0("--thin-p=", THIN_P),
                    paste0("--pixel-mise=", PIXEL_MISE))),

  envelopes = {
    for (p in PROCESSES) for (f in ENV_FORMS) for (ch in chunks(ENV_RUNS, ENV_CHUNKS))
      launch(sprintf("env_%s_%s_%d-%d", p, f, min(ch), max(ch)), "R/diagnostics/envelopes.R",
             env_args(p, f, ch), main = "envelopes")
    if (ENV_NETWORK)
      launch("env_network", "R/diagnostics/envelopes.R",
             c("--what=application", paste0("--n_trials=", N_TRIALS)), main = "envelopes")
  },

  aggregate = launch("aggregate", "R/simulation/aggregate_r1.R",
                     c(paste0("--out=", OUT), paste0("--processes=", csv(PROCESSES)))),

  validate = for (sc in "thin")   # blocked validation not used in the paper (letter, R1 C3)
    launch(paste0("validate_", sc), "R/application/validate.R",
           c(paste0("--scheme=", sc), paste0("--n_trials=", N_TRIALS),
             paste0("--reps=", VALIDATE_REPS)), main = "validate"),

  stop("Unknown TASK: ", TASK)
)

# Without RStudio jobs, Windows ends child processes when a non-interactive parent
# (Rscript run_r1.R) exits, so wait here until every job has written its marker.
if (!use_jobs && !interactive() && length(launched)) wait_for(launched, "jobs", every = 30)
