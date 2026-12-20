# Arrival check for a new machine (about 5 minutes).
# Re-runs replication 1 of Poisson / complex_sparse with the core and baselines
# sets and compares with setup/reference/poisson_complex_sparse_run1.csv, produced
# on the reference machine (Windows 11, R 4.5.1, lightgbm 4.6.0, xgboost 3.0.5).
#
#   identical simulated pattern  -> R side (spatstat, seeds) matches
#   identical fitted metrics     -> Python side (lightgbm, xgboost, numpy) matches
# LightGBM is known to change materially across environments (the 7 Mar Colab
# run differs from the reference by several SDs), so a LightGBM mismatch means
# the new machine must not be mixed with numbers from another one.
#   Rscript setup/check_reference.R
REPO <- normalizePath(getwd(), winslash = "/")
# The reference was made before the logistic-delta fix (28453df, 20 Dec 2026): compare
# with the old delta, which reproduces it exactly. The R1 runs use the new default.
options(lgbpp.logistic_delta = "inv_vol")
out <- "results/r1_check"
unlink(file.path(REPO, out), recursive = TRUE)
assign("R1_ARGS", c("--process=Poisson", "--start=1", "--end=1", "--forms=complex_sparse",
                    "--sets=core,baselines", paste0("--out=", out)), envir = globalenv())
source(file.path(REPO, "R/simulation/run_simulation_r1.R"))

ref <- read.csv(file.path(REPO, "setup/reference/poisson_complex_sparse_run1.csv"), check.names = FALSE)
new <- read.csv(list.files(file.path(REPO, out, "Poisson/complex_sparse/rows"), "^run_.*\\.csv$", full.names = TRUE)[1],
                check.names = FALSE)
metrics <- c("True Events", "Scaled Log-Likelihood", "Logistic Log-Likelihood", "Predicted Events",
             "Scaled MISE", "Scaled MISE (pixel)", "F_prime")
m <- merge(ref[ref$Parameter %in% metrics, c("model_id", "Parameter", "Value")],
           new[new$Parameter %in% metrics, c("model_id", "Parameter", "Value")],
           by = c("model_id", "Parameter"), suffixes = c("_reference", "_this_machine"))
# pixel MISE is optional (off by default): compare only values present in both
m <- m[!is.na(m$Value_reference) & !is.na(m$Value_this_machine), ]
m$rel_diff <- abs(m$Value_this_machine - m$Value_reference) / pmax(abs(m$Value_reference), 1e-12)
m$match <- m$rel_diff < 1e-6

events_ok <- all(m$match[m$Parameter == "True Events"])
by_model <- tapply(m$match, m$model_id, all)
lines <- c(
  sprintf("Simulated pattern (True Events): %s", if (events_ok) "IDENTICAL" else "DIFFERENT - R side differs (spatstat version or RNG)"),
  "", "Fitted metrics per model (all within 1e-6 relative?):",
  sprintf("  %-28s %s", names(by_model), ifelse(by_model, "IDENTICAL", "DIFFERENT")),
  "", if (all(by_model)) "VERDICT: this machine reproduces the reference numbers exactly." else
    "VERDICT: differences found - see the table below. Do not mix this machine's numbers with the reference machine's.",
  "", utils::capture.output(print(m[!m$match | m$Parameter == "Scaled MISE", ], row.names = FALSE)))
writeLines(lines, file.path(REPO, out, "check_report.txt"))
cat("\n", paste(lines, collapse = "\n"), "\n", sep = "")
