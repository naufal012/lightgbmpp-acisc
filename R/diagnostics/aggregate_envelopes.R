# =============================================================
# Summary of the held-out ERL envelope tests (envelopes.R --what=simulation)
# =============================================================
# Reads every erl_<mode>_<start>_<end>.csv under --dir (one row per replication x
# fitted intensity) and writes, per process x form x model:
#   rejection_rate   share of replications with ERL p < alpha (95% global envelope)
#   mc_se            binomial standard error of that share, sqrt(r(1-r)/n)
#   mean_p           mean ERL p-value
#   share_above      share of replications whose data curve leaves the envelope
#                    from above at some r (more clustering than lambda-hat implies)
#   share_below      same, from below (more regular than lambda-hat implies)
#   mean_frac_above / mean_frac_below
#                    mean fraction of the r-range [0, r_max] outside the envelope;
#                    near 1 = departure over the whole range (first-order misfit),
#                    small with share_above high = departure at a few r (clustering)
#   share_small_r    among rejections, share whose departures all lie in r < r_max/4
# "truth" is the true intensity (thinned like the data): its rejection rate should
# be close to alpha, and on Poisson data every model's rate is its first-order
# misfit baseline (see the header of envelopes.R).
#
# Usage, from the repository root:
#   Rscript R/diagnostics/aggregate_envelopes.R [--dir=results/r1_envelopes] [--alpha=0.05]
# Writes <dir>/erl_summary.csv, <dir>/erl_rejection_wide.csv and <dir>/erl_summary.xlsx.

args <- if (exists("R1_ARGS", envir = globalenv())) get("R1_ARGS", envir = globalenv()) else commandArgs(trailingOnly = TRUE)
arg <- function(key, default) {
  hit <- grep(paste0("^--", key, "="), args, value = TRUE)
  if (length(hit)) sub(paste0("^--", key, "="), "", hit[1]) else default
}
dir   <- arg("dir", "results/r1_envelopes")
alpha <- as.numeric(arg("alpha", "0.05"))

files <- list.files(dir, pattern = "^erl_.*\\.csv$", recursive = TRUE, full.names = TRUE)
files <- files[!grepl("^erl_(summary|rejection_wide)", basename(files))]
if (!length(files)) stop("No erl_*.csv files under ", dir)
d <- do.call(rbind, lapply(files, function(f) {
  x <- read.csv(f, stringsAsFactors = FALSE, colClasses = c(r_above = "character", r_below = "character"))
  if (!"r_max" %in% names(x)) x$r_max <- NA_real_   # files written before r_max was recorded
  x[, c("process", "form", "run", "mode", "model_id", "n_test", "erl_p_value", "r_above", "r_below", "r_max", "nsim")]
}))
d$r_above[is.na(d$r_above)] <- ""; d$r_below[is.na(d$r_below)] <- ""
# A replication can appear in two files if a chunk was rerun with other bounds: keep the last.
d <- d[!duplicated(d[, c("process", "form", "mode", "run", "model_id")], fromLast = TRUE), ]

# "a-b; c-d" -> matrix of [lo, hi] rows (a single r gives lo == hi)
parse_ranges <- function(s) {
  if (!nzchar(s)) return(matrix(numeric(0), ncol = 2))
  parts <- strsplit(strsplit(s, ";\\s*")[[1]], "-(?=[0-9.])", perl = TRUE)
  do.call(rbind, lapply(parts, function(p) as.numeric(p[c(1, length(p))])))
}
# r_max fallback for old files: the largest r reported in that process x form cell
cell <- paste(d$process, d$form)
for (k in unique(cell[is.na(d$r_max)])) {
  i <- cell == k
  ends <- unlist(lapply(c(d$r_above[i], d$r_below[i]), function(s) parse_ranges(s)[, 2]))
  d$r_max[i & is.na(d$r_max)] <- if (length(ends)) max(ends) else NA_real_
}
frac_out <- function(s, rmax) { m <- parse_ranges(s); if (!nrow(m) || is.na(rmax)) 0 else sum(m[, 2] - m[, 1]) / rmax }
max_r    <- function(s) { m <- parse_ranges(s); if (nrow(m)) max(m[, 2]) else NA_real_ }

d$reject     <- d$erl_p_value < alpha
d$frac_above <- mapply(frac_out, d$r_above, d$r_max)
d$frac_below <- mapply(frac_out, d$r_below, d$r_max)
d$max_r_out  <- pmax(sapply(d$r_above, max_r), sapply(d$r_below, max_r), na.rm = TRUE)
d$small_r    <- d$reject & !is.na(d$max_r_out) & d$max_r_out < d$r_max / 4

MODEL_ORDER <- c("truth", "xgb_poisson", "xgb_logistic", "lgb_poisson", "lgb_logistic")
key <- d[!duplicated(d[, c("process", "form", "mode", "model_id")]), c("process", "form", "mode", "model_id")]
s <- do.call(rbind, lapply(seq_len(nrow(key)), function(j) {
  k <- key[j, ]
  x <- d[d$process == k$process & d$form == k$form & d$mode == k$mode & d$model_id == k$model_id, ]
  r <- mean(x$reject)
  data.frame(k, n_runs = nrow(x), nsim = x$nsim[1], mean_n_test = round(mean(x$n_test), 1),
             rejection_rate = round(r, 3), mc_se = round(sqrt(r * (1 - r) / nrow(x)), 3),
             mean_p = round(mean(x$erl_p_value), 3),
             share_above = round(mean(nzchar(x$r_above)), 3), share_below = round(mean(nzchar(x$r_below)), 3),
             mean_frac_above = round(mean(x$frac_above), 3), mean_frac_below = round(mean(x$frac_below), 3),
             share_small_r = if (any(x$reject)) round(mean(x$small_r[x$reject]), 3) else NA_real_)
}))
s$process <- factor(s$process, intersect(c("Poisson", "Thomas", "LGCP"), unique(s$process)))
s$form    <- factor(s$form, intersect(c("linear", "complex", "complex_sparse"), unique(s$form)))
s$model_id <- factor(s$model_id, c(intersect(MODEL_ORDER, unique(s$model_id)), setdiff(unique(s$model_id), MODEL_ORDER)))
s <- s[order(s$mode, s$process, s$form, s$model_id), ]

# Wide view: rejection rate, models x (process / form)
s$cell <- paste(s$process, s$form, sep = " / ")
w <- reshape(s[, c("mode", "model_id", "cell", "rejection_rate")], idvar = c("mode", "model_id"),
             timevar = "cell", direction = "wide")
names(w) <- sub("^rejection_rate\\.", "", names(w))
w <- w[order(w$mode, w$model_id), ]
s$cell <- NULL

write.csv(s, file.path(dir, "erl_summary.csv"), row.names = FALSE)
write.csv(w, file.path(dir, "erl_rejection_wide.csv"), row.names = FALSE)
if (requireNamespace("openxlsx", quietly = TRUE)) {
  openxlsx::write.xlsx(list(summary = s, rejection_wide = w, per_replication = d[, setdiff(names(d), "small_r")]),
                       file.path(dir, "erl_summary.xlsx"), overwrite = TRUE)
}
cat(sprintf("%d replication rows from %d files; alpha = %.2f\n", nrow(d), length(files), alpha))
cat("Rejection rate (share of replications with ERL p <", alpha, "):\n")
print(w, row.names = FALSE)
cat("\nWritten:", file.path(dir, c("erl_summary.csv", "erl_rejection_wide.csv", "erl_summary.xlsx")), sep = "\n  ")
