# =============================================================
# Start the linear-network simulation as soon as the planar run on this machine ends
# =============================================================
# For HoDS (Dec 2026): the planar run (TASK = "all", started 20 Dec) must not see
# its scripts change under it, so the code is updated only after it has finished.
# This script waits for logs/pipeline.done (written when R/pipeline.R ends, whether
# it succeeded or not), then runs `git pull --ff-only` and run_r1.R with
# TASK = "network" (NET_* settings in run_r1.R), which ends with the Excel summary.
#
# It is not in the checkout until the pull, so start it from the fetched branch,
# in a new terminal at the repository root:
#   git fetch origin
#   git show origin/r1-rerun:setup/chain_network.R > chain_network.R
#   Rscript chain_network.R
# Leave that terminal open (it runs the network jobs and waits for them).

REPO <- normalizePath(getwd(), winslash = "/")
if (!file.exists(file.path(REPO, "run_r1.R"))) stop("Run this from the repository root")
done <- file.path(REPO, "logs", "pipeline.done")
stamp <- function() format(Sys.time(), "%a %d %b %H:%M")
cat(stamp(), "waiting for", done, "\n")
n <- 0
while (!file.exists(done)) {
  Sys.sleep(60); n <- n + 1
  if (n %% 30 == 0) cat(stamp(), "planar run still going\n")
}
cat(stamp(), "planar run finished:", readLines(done, warn = FALSE)[1], "\n")
log <- file.path(REPO, "logs", "pipeline.log")
if (file.exists(log)) {
  tail_log <- tail(readLines(log, warn = FALSE), 5)
  cat("last lines of pipeline.log:\n", paste(" ", tail_log, collapse = "\n"), "\n")
}
Sys.sleep(120)   # let the planar parent process exit
if (system("git pull --ff-only") != 0) stop("git pull failed: update by hand, then run run_r1.R with TASK = \"network\"")
cat(stamp(), "code now at", system("git rev-parse --short HEAD", intern = TRUE), "- starting network run\n")
Sys.setenv(R1_TASK = "network")
source(file.path(REPO, "run_r1.R"))
cat(stamp(), "network run finished\n")
