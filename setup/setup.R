# R side of the setup (called by setup_windows.ps1; can also be run alone from
# the repository root with Rscript setup/setup.R).
# Creates a project library with renv and installs exactly the versions in
# renv.lock, including spforest at its pinned commit.
options(repos = c(CRAN = "https://packagemanager.posit.co/cran/latest"))
if (getRversion() < "4.5.0" || getRversion() >= "4.6.0")
  warning(sprintf("renv.lock was made with R 4.5.1; this is R %s. Package binaries may differ.", getRversion()))
if (!requireNamespace("renv", quietly = TRUE)) install.packages("renv")
# activate() writes renv/activate.R and .Rprofile without touching renv.lock
renv::activate(project = getwd())
renv::restore(project = getwd(), lockfile = "renv.lock", prompt = FALSE)

need <- c("spatstat", "spatstat.linnet", "reticulate", "dplyr", "tidyr", "openxlsx", "sf", "spforest", "rstudioapi")
ok <- vapply(need, requireNamespace, logical(1), quietly = TRUE)
if (!all(ok)) stop("Failed to install: ", paste(need[!ok], collapse = ", "))
cat(sprintf("\nR packages ready (spatstat %s, reticulate %s, spforest %s).\n",
            packageVersion("spatstat"), packageVersion("reticulate"), packageVersion("spforest")))

py <- Sys.getenv("RETICULATE_PYTHON")
if (!nzchar(py) || !file.exists(py)) stop("RETICULATE_PYTHON is not set to an existing python.exe (see .Renviron).")
reticulate::use_python(py, required = TRUE)
v <- sapply(c("lightgbm", "xgboost", "numpy", "optuna"), function(m) reticulate::import(m)$`__version__`)
cat("Python packages:", paste(names(v), v, collapse = ", "), "\n")
if (v[["lightgbm"]] != "4.6.0" || v[["xgboost"]] != "3.0.5")
  warning("lightgbm/xgboost differ from the reference machine (4.6.0 / 3.0.5).")
