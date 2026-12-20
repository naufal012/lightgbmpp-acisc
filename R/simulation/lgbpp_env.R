# Connect R to the Python side (lgbpp.py / xgbpp.py) for the R1 drivers.
#
# Python is chosen in this order:
#   1. RETICULATE_PYTHON, if set (path to a python executable);
#   2. the conda environment named by LGBPP_CONDAENV (default "lgbm-env", the
#      environment exported to environment.yml), using LGBPP_CONDA as the conda
#      binary if given.
# On success the globals xgb, lgb, pd and the functions lgbpp_py, xgbpp_py,
# tune_lgbpp, tune_xgbpp exist in the global environment.
connect_python <- function(repo = getwd()) {
  if (!nzchar(Sys.getenv("RETICULATE_PYTHON"))) {
    conda <- Sys.getenv("LGBPP_CONDA", "auto")
    reticulate::use_condaenv(Sys.getenv("LGBPP_CONDAENV", "lgbm-env"),
                             conda = conda, required = TRUE)
  }
  reticulate::source_python(file.path(repo, "python/lgbpp.py"), envir = globalenv())
  reticulate::source_python(file.path(repo, "python/xgbpp.py"), envir = globalenv())
  reticulate::py_run_string(sprintf("LOGISTIC_DELTA = '%s'", logistic_delta_mode()))
  assign("xgb", reticulate::import("xgboost"),  envir = globalenv())
  assign("lgb", reticulate::import("lightgbm"), envir = globalenv())
  assign("pd",  reticulate::import("pandas"),   envir = globalenv())
  cfg <- reticulate::py_config()
  cat(sprintf("--- Python %s | lightgbm %s | xgboost %s | logistic delta: %s ---\n", cfg$version,
              get("lgb", globalenv())$`__version__`, get("xgb", globalenv())$`__version__`,
              logistic_delta_mode()))
  invisible(cfg)
}

#' delta of the logistic losses (python/lgbpp.py, xgbpp.py), read from option
#' lgbpp.logistic_delta or environment variable LGBPP_LOGISTIC_DELTA:
#'   "dummy"   n_dummy / sum(vol): the dummy intensity, as Baddeley et al. (2014)
#'             require (default from 20 Dec 2026);
#'   "inv_vol" 1 / vol: the code behind the published tables. With quadscheme.logi
#'             this is (n_data + n_dummy)/|W| and inflates the fitted intensity by
#'             about (n_data + n_dummy)/n_dummy.
#' Set it before connect_python(); R and Python then use the same value.
logistic_delta_mode <- function() {
  m <- getOption("lgbpp.logistic_delta", Sys.getenv("LGBPP_LOGISTIC_DELTA", "dummy"))
  if (!m %in% c("dummy", "inv_vol")) stop("logistic delta must be 'dummy' or 'inv_vol', not '", m, "'")
  m
}

#' delta at every row of a quadrature (vol = weights, is_dummy = dummy rows).
logistic_delta <- function(vol, is_dummy, mode = logistic_delta_mode()) {
  if (mode == "inv_vol") return(1 / pmax(vol, 1e-9))
  rep(sum(is_dummy) / sum(vol), length(vol))
}

#' Arguments for the R1 scripts: R1_ARGS (set by run_r1.R for RStudio Background
#' Jobs) if it exists, else the Rscript command line.
r1_args <- function() {
  if (exists("R1_ARGS", envir = globalenv())) get("R1_ARGS", envir = globalenv())
  else commandArgs(trailingOnly = TRUE)
}

#' Write run_info_<timestamp>.txt into `dir`: everything needed to say which
#' environment produced the numbers next to it (git commit, R and package versions,
#' Python stack, machine). Call after connect_python().
write_run_info <- function(dir, repo = getwd(), args = r1_args()) {
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  git <- function(...) tryCatch(system2("git", c("-C", shQuote(repo), ...), stdout = TRUE, stderr = FALSE),
                                error = function(e) "git not available")
  dirty <- git("status", "--porcelain", "--untracked-files=no")
  py_ver <- function(mod) tryCatch(reticulate::import(mod)$`__version__`, error = function(e) "not importable")
  r_pkgs <- c("spatstat", "spatstat.geom", "spatstat.explore", "spatstat.linnet", "spatstat.random",
              "reticulate", "dplyr", "sf", "spforest")
  r_ver <- vapply(r_pkgs, function(p) tryCatch(as.character(packageVersion(p)), error = function(e) "not installed"), "")
  si <- Sys.info()
  lines <- c(
    sprintf("time:        %s", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")),
    sprintf("machine:     %s (%s %s), %d logical cores", si[["nodename"]], si[["sysname"]], si[["release"]],
            parallel::detectCores()),
    sprintf("git commit:  %s%s", paste(git("rev-parse", "HEAD"), collapse = ""),
            if (length(dirty)) "  (UNCOMMITTED CHANGES in tracked files)" else ""),
    sprintf("git branch:  %s", paste(git("rev-parse", "--abbrev-ref", "HEAD"), collapse = "")),
    sprintf("arguments:   %s", paste(args, collapse = " ")),
    sprintf("logistic delta: %s", logistic_delta_mode()),
    sprintf("threads:     OMP_NUM_THREADS=%s MKL_NUM_THREADS=%s", Sys.getenv("OMP_NUM_THREADS", "unset"),
            Sys.getenv("MKL_NUM_THREADS", "unset")),
    sprintf("R:           %s", R.version.string),
    sprintf("R packages:  %s", paste(sprintf("%s %s", names(r_ver), r_ver), collapse = ", ")),
    sprintf("Python:      %s (%s)", reticulate::py_config()$version, reticulate::py_config()$python),
    sprintf("Py packages: lightgbm %s, xgboost %s, numpy %s, pandas %s, optuna %s",
            py_ver("lightgbm"), py_ver("xgboost"), py_ver("numpy"), py_ver("pandas"), py_ver("optuna")),
    if (length(dirty)) c("", "uncommitted changes:", dirty) else NULL,
    "", "sessionInfo():", utils::capture.output(print(utils::sessionInfo()))
  )
  path <- file.path(dir, sprintf("run_info_%s.txt", format(Sys.time(), "%Y%m%d_%H%M%S")))
  writeLines(lines, path)
  invisible(path)
}
