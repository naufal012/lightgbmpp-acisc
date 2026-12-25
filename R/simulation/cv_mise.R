# =============================================================
# MISE / MIAE of the CV fold fits, from the saved fitted intensities
# =============================================================
#
# Runs made before 25 Dec 2026 (results/r1cv on HoDS) have the CV prediction error
# but not the MISE of the fold fits. It needs no refit: log lambda-hat of every fold
# fit is saved on the pixel grid (<form>/lambda_hat/run_<i>_<sets>_cv.rds) and the
# truth is regenerated from the seed. No Python needed. Definition: cronie_cv.R
# (rho-hat / (1-p) vs Lambda and vs rho, mean over the folds).
#
# Usage, from the repository root (or TASK = "cv_mise" in run_r1.R):
#   Rscript R/simulation/cv_mise.R --process=Thomas --form=linear --start=1 --end=250 \
#           --out=results/r1cv
# --process=LPP --out=results/r1cv_lpp: the linear network (Lambda = rho there).
# Writes <form>/rows/cvmise_<start>-<end>.csv, which aggregate_r1.R merges into the
# cv rows. The files of the run itself are not touched.

args <- if (exists("R1_ARGS", envir = globalenv())) get("R1_ARGS", envir = globalenv()) else commandArgs(trailingOnly = TRUE)
arg <- function(key, default) {
  hit <- grep(paste0("^--", key, "="), args, value = TRUE)
  if (length(hit)) sub(paste0("^--", key, "="), "", hit[1]) else default
}
REPO <- normalizePath(arg("repo", getwd()))
options(r1.no_python = TRUE)
process <- arg("process", "Poisson"); form <- arg("form", "linear")
net <- process == "LPP"   # linear network (results/r1cv_lpp)
source(file.path(REPO, if (net) "R/lpp/lpp_r1_common.R" else "R/simulation/r1_config.R"))

start <- as.integer(arg("start", "1")); end <- as.integer(arg("end", "1"))
form_dir <- file.path(REPO, arg("out", "results/r1cv"), process, form)
grid <- if (net) build_net_grid() else build_eval_grid(make_cov_images(FORMS[[form]]$names))
truth_of <- function(i) {
  if (net) truth_at(simulate_lpp_replication(form, i)$intensity_linim_1D, grid)
  else truth_on_grid(simulate_replication(process, form, i), grid)
}
fold_errors <- function(rho_grid, tr) {
  if (net) net_cv_errors(rho_grid, tr, grid$vol, p)
  else as.data.frame(as.list(cv_grid_errors(rho_grid, tr, grid$vol, p)))
}
NA_ERR <- if (net) data.frame(mise = NA_real_, miae = NA_real_) else
  data.frame(mise_Lambda = NA_real_, mise_rho = NA_real_, miae_Lambda = NA_real_, miae_rho = NA_real_)
rep_rows <- function(e) if (net) net_cv_mise_rows(e) else cv_mise_rows(e, scale_factor)
MODELS <- unlist(unname(MODEL_SETS), recursive = FALSE)
names(MODELS) <- vapply(MODELS, `[[`, "", "id")
p <- 1 / CV_CONFIG$K

rows <- list(); missing <- integer(0)
for (i in start:end) {
  fits <- load_lambda_hat_run(file.path(form_dir, "lambda_hat"), i, "cv")
  if (!length(fits)) { missing <- c(missing, i); next }
  tr <- truth_of(i)
  for (id in names(fits)) {
    f <- fits[[id]][paste0("fold", seq_len(CV_CONFIG$K))]
    e <- do.call(rbind, lapply(f, function(lg)
      if (is.null(lg)) NA_ERR else fold_errors(exp(lg), tr)))
    m <- MODELS[[id]]
    rows[[length(rows) + 1]] <- data.frame(rep_rows(e), run = i, model_id = id,
                                           model = m$type, mode = "cv", loss = paste0(m$loss, "_", m$disc))
  }
  if (i %% 25 == 0) cat(sprintf("%s %s run %d done\n", process, form, i))
}
if (length(missing)) cat("No saved CV grids for run(s):", paste(missing, collapse = ", "), "\n")
if (!length(rows)) stop("No saved CV grids in ", form_dir)
out <- file.path(form_dir, "rows", sprintf("cvmise_%04d-%04d.csv", start, end))
write.csv(do.call(rbind, rows), out, row.names = FALSE)
cat("written:", out, "\n")
