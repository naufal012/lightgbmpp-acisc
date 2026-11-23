# Helpers for starting R scripts as separate worker processes and waiting for them.
# Used by run_r1.R (outside RStudio) and by R/pipeline.R.
#
# Every job is a tiny generated script in jobs/ that sets R1_ARGS (and R1_MAIN /
# R1_SETTINGS when given) and sources the real script; its output goes to
# logs/<name>.log and, whether it succeeds or fails, it writes logs/<name>.done.

#' Write the job script for `script` with arguments `args`. Returns its path.
write_job_script <- function(repo, name, script, args = character(0), main = NULL, settings = NULL) {
  dir.create(file.path(repo, "jobs"), showWarnings = FALSE)
  dir.create(file.path(repo, "logs"), showWarnings = FALSE)
  js <- file.path(repo, "jobs", paste0(name, ".R"))
  done <- done_path(repo, name)
  unlink(done)
  writeLines(c(
    sprintf("setwd(%s)", deparse(repo)),
    # one thread for numpy/MKL too, so parallel jobs do not compete for cores
    'Sys.setenv(OMP_NUM_THREADS = "1", MKL_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1")',
    sprintf("R1_ARGS <- %s", paste(deparse(args), collapse = "")),
    if (!is.null(main)) sprintf("R1_MAIN <- %s", deparse(main)),
    if (!is.null(settings)) sprintf("R1_SETTINGS <- %s", paste(deparse(settings), collapse = "")),
    sprintf("tryCatch(source(%s, echo = FALSE), finally = writeLines(format(Sys.time()), %s))",
            deparse(file.path(repo, script)), deparse(done))
  ), js)
  js
}

done_path <- function(repo, name) file.path(repo, "logs", paste0(name, ".done"))

#' Start a job script as a background Rscript process, output to logs/<name>.log.
spawn_rscript <- function(repo, name, js) {
  log <- file.path(repo, "logs", paste0(name, ".log"))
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
  invisible(log)
}

#' Start several jobs: `jobs` is a list of list(name, script, args, main).
#' Returns the paths of their .done markers.
spawn_jobs <- function(repo, jobs) {
  vapply(jobs, function(j) {
    js <- write_job_script(repo, j$name, j$script, j$args, j$main, j$settings)
    spawn_rscript(repo, j$name, js)
    done_path(repo, j$name)
  }, character(1))
}

#' Block until every marker exists, printing progress every `every` seconds.
#' `progress` is an optional function returning a short status string.
wait_for <- function(dones, label, every = 60, progress = NULL) {
  t0 <- Sys.time()
  repeat {
    n <- sum(file.exists(dones))
    msg <- sprintf("[%s] %s: %d/%d jobs finished, %.0f min elapsed", format(Sys.time(), "%H:%M"),
                   label, n, length(dones), as.numeric(Sys.time() - t0, units = "mins"))
    if (!is.null(progress)) msg <- paste0(msg, " | ", progress())
    cat(msg, "\n", sep = ""); flush.console()
    if (n == length(dones)) break
    Sys.sleep(every)
  }
  invisible(as.numeric(Sys.time() - t0, units = "mins"))
}

#' Names of the logs (among `names`) that contain an R error or a model error.
logs_with_errors <- function(repo, names) {
  names[vapply(names, function(nm) {
    f <- file.path(repo, "logs", paste0(nm, ".log"))
    file.exists(f) && any(grepl("^Error|^\\[error\\]", readLines(f, warn = FALSE)))
  }, logical(1))]
}
