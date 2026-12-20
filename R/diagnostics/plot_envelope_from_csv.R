# =============================================================
# Redraw an envelope plot from the saved curves (envelopes.R, curves_*.csv.gz)
# =============================================================
# envelopes.R saves PNGs only for the first 10 replications of a chunk but the
# curves of every replication. This draws the same plot for any of them, with the
# same function (plot_envelope_curves), so no envelope is recomputed.
#
# Usage, from the repository root:
#   Rscript R/diagnostics/plot_envelope_from_csv.R --process=Thomas --form=linear \
#           --run=37 --model=lgb_poisson [--dir=results/r1_envelopes] [--mode=<mode>] \
#           [--out=<file.png>]
# --model=all draws every intensity of that run. --mode is needed only when the
# folder holds curves of more than one mode (e.g. both nulls).

suppressPackageStartupMessages({ library(ggplot2) })
args <- commandArgs(trailingOnly = TRUE)
arg <- function(key, default = NULL) {
  hit <- grep(paste0("^--", key, "="), args, value = TRUE)
  if (length(hit)) sub(paste0("^--", key, "="), "", hit[1]) else default
}
REPO <- normalizePath(arg("repo", getwd()))

# plot_envelope_curves() without sourcing the whole driver (it needs spatstat/GET).
src <- readLines(file.path(REPO, "R/diagnostics/envelopes.R"))
a <- grep("^plot_envelope_curves <- function", src)
b <- a + which(src[(a + 1):length(src)] == "}")[1]
eval(parse(text = src[a:b]))

process <- arg("process"); form <- arg("form"); run <- as.integer(arg("run"))
model <- arg("model", "all"); mode <- arg("mode")
if (is.null(process) || is.null(form) || is.na(run)) stop("--process, --form and --run are required")
dir <- file.path(REPO, arg("dir", "results/r1_envelopes"), process, form)
files <- list.files(dir, pattern = "^curves_.*\\.csv\\.gz$", full.names = TRUE)
if (!is.null(mode)) files <- files[startsWith(basename(files), paste0("curves_", mode, "_"))]
if (!length(files)) stop("No curves_*.csv.gz in ", dir)

d <- do.call(rbind, lapply(files, function(f) {
  x <- read.csv(f, stringsAsFactors = FALSE)
  x[x$run == run, , drop = FALSE]
}))
if (!nrow(d)) stop("Run ", run, " is not in ", paste(basename(files), collapse = ", "))
if (length(unique(d$mode)) > 1) stop("Several modes for this run (", paste(unique(d$mode), collapse = ", "),
                                     "): give --mode")
ids <- if (model == "all") unique(d$model_id) else model
for (id in ids) {
  x <- d[d$model_id == id, ]
  if (!nrow(x)) stop("Model ", id, " not found; available: ", paste(unique(d$model_id), collapse = ", "))
  path <- arg("out", file.path(dir, sprintf("L_env_%s_run%d_%s.png", x$mode[1], run, id)))
  if (length(ids) > 1 && !is.null(arg("out"))) path <- sub("\\.png$", paste0("_", id, ".png"), path)
  p <- plot_envelope_curves(x, sprintf("%s / %s / run %d / %s / %s", process, form, run, x$mode[1], id),
                            x$erl_p_value[1])
  ggsave(path, p, width = 7, height = 5, dpi = 130)
  cat("written:", path, "\n")
}
