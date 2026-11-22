# =============================================================
# Second-order diagnostics: inhomogeneous K/L envelopes from the fitted intensity
# (R1.5a, supervisor's note 2)
# =============================================================
#
# Question asked of each fitted model: is the pattern consistent with a Poisson
# process whose intensity is the boosted lambda-hat? Simulate rpoispp(lambda-hat)
# (rpoislpp on the network), compute the inhomogeneous L-function (linear K on the
# network) of each simulation and of the data, all with the SAME lambda-hat, and
# compare. Global envelopes (Myllymaki et al.) plus a DCLF test give one p-value
# per fit.
#
# Read the result as a goodness-of-fit check of first-order fit + Poisson
# assumption: for the Poisson scenario the data should sit inside the envelope;
# for Thomas/LGCP it should leave it above (clustering the first-order model does
# not explain). This is NOT the residual K of Baddeley et al. (Kres/Kcom), which
# needs a ppm object.
#
# Usage, from the repository root:
#   Rscript R/diagnostics/envelopes.R --what=simulation --process=Thomas \
#           --form=linear --start=1 --end=50 [--nsim=199] [--sets=core]
#   Rscript R/diagnostics/envelopes.R --what=application [--nsim=99] [--fixed]

suppressPackageStartupMessages({ library(spatstat); library(spatstat.linnet) })

# ---------------------------------------------------------------------------
# Core functions
# ---------------------------------------------------------------------------

#' Planar: X ppp, lambda_hat im. Returns list(env, dclf) — env is a global
#' envelope of Linhom, dclf the DCLF test with p-value.
envelope_planar <- function(X, lambda_hat, nsim = 199, rmax = NULL, correction = "translate") {
  sim_expr <- expression(rpoispp(lambda_hat))
  env <- envelope(X, Linhom, nsim = nsim, simulate = sim_expr, lambda = lambda_hat,
                  correction = correction, global = TRUE, rmax = rmax,
                  savefuns = TRUE, verbose = FALSE)
  dclf <- dclf.test(env, rmax = rmax, verbose = FALSE)   # reuses the simulated functions
  list(env = env, dclf = dclf)
}

#' Network: X lpp, lambda_hat a function(x, y, seg, tp) on domain(X).
#' K is computed with the exact function at the points; the pixelated linim is
#' used only to simulate (looking a linim up at data points can return NA).
envelope_network <- function(X, lambda_hat, nsim = 99, rmax = NULL) {
  lam_fun <- linfun(lambda_hat, domain(X))
  lam_X <- lam_fun(X)
  if (any(!is.finite(lam_X) | lam_X <= 0))
    stop(sprintf("lambda-hat is non-finite or <= 0 at %d data points", sum(!is.finite(lam_X) | lam_X <= 0)))
  lam_im <- as.linim(lam_fun)
  sim_expr <- expression(rpoislpp(lam_im))
  env <- envelope(X, linearKinhom, nsim = nsim, simulate = sim_expr, lambda = lam_fun,
                  global = TRUE, r = if (is.null(rmax)) NULL else seq(0, rmax, length.out = 513),
                  savefuns = TRUE, verbose = FALSE)
  dclf <- dclf.test(env, verbose = FALSE)
  list(env = env, dclf = dclf)
}

save_envelope_plot <- function(res, path, main) {
  png(path, width = 900, height = 700, res = 130)
  plot(res$env, main = sprintf("%s\nDCLF p = %.3f", main, res$dclf$p.value), legend = FALSE)
  dev.off()
}

# ---------------------------------------------------------------------------
# Drivers
# ---------------------------------------------------------------------------
if (sys.nframe() == 0L || identical(get0("R1_MAIN", envir = globalenv()), "envelopes")) {
  a <- if (exists("R1_ARGS", envir = globalenv())) get("R1_ARGS", envir = globalenv()) else commandArgs(trailingOnly = TRUE)
  arg <- function(key, default) {
    hit <- grep(paste0("^--", key, "(=|$)"), a, value = TRUE)
    if (!length(hit)) return(default)
    if (!grepl("=", hit[1])) return(TRUE)
    sub(paste0("^--", key, "="), "", hit[1])
  }
  REPO <- normalizePath(arg("repo", getwd()))
  what <- arg("what", "simulation")
  nsim <- as.integer(arg("nsim", if (what == "simulation") "199" else "99"))
  out_root <- file.path(REPO, arg("out", "results/r1_envelopes"))

  if (what == "simulation") {
    source(file.path(REPO, "R/simulation/r1_config.R"))
    process <- arg("process", "Thomas"); form <- arg("form", "linear")
    runs <- as.integer(arg("start", "1")):as.integer(arg("end", "1"))
    models <- unlist(MODEL_SETS[strsplit(arg("sets", "core"), ",")[[1]]], recursive = FALSE)
    out_dir <- file.path(out_root, process, form); dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
    write_run_info(out_dir, REPO, a)
    cov_images <- make_cov_images(FORMS[[form]]$names)
    out_file <- file.path(out_dir, sprintf("dclf_%d_%d.csv", min(runs), max(runs)))

    rows <- list()
    for (i in runs) {
      sim <- simulate_replication(process, form, i)
      X <- sim$sim_points
      # Reference: the true intensity. For Poisson this should not reject.
      fits <- list(truth = sim$intensity)
      for (m in models) {
        tmp <- file.path(tempdir(), sprintf("env_%s_%d_%s", process, i, m$id))
        run_analysis(model_type = m$type, loss_type = m$loss, sim_data = pick_sim_data(sim, m$disc),
                     sim_intensity = sim$intensity, sim_points = X, base_output_dir = tmp,
                     run_number = i, base_params = m$params, analysis_type = "fixed",
                     scale_factor = scale_factor, cov_images = cov_images,
                     save_outputs = FALSE, save_lambda_hat = TRUE)
        fits[[m$id]] <- readRDS(file.path(tmp, paste0(m$type, "_fixed"), m$loss, "lambda_hat_pixel.rds"))
      }
      for (id in names(fits)) {
        set.seed(i)
        res <- envelope_planar(X, fits[[id]], nsim = nsim)
        rows[[length(rows) + 1]] <- data.frame(process = process, form = form, run = i, model_id = id,
                                               dclf_stat = unname(res$dclf$statistic),
                                               p_value = res$dclf$p.value, nsim = nsim)
        if (i == runs[1]) save_envelope_plot(res, file.path(out_dir, sprintf("L_env_run%d_%s.png", i, id)),
                                             sprintf("%s / %s / run %d / %s", process, form, i, id))
        cat(sprintf("run %d %-14s DCLF p = %.3f\n", i, id, res$dclf$p.value))
      }
      write.csv(do.call(rbind, rows), out_file, row.names = FALSE)   # after every replication
    }
    rej <- aggregate(p_value ~ model_id, do.call(rbind, rows), function(p) mean(p < 0.05))
    names(rej)[2] <- "rejection_rate_5pct"; print(rej)

  } else if (what == "application") {
    suppressPackageStartupMessages(library(reticulate))
    source(file.path(REPO, "R/simulation/lgbpp_env.R")); connect_python(REPO)
    source(file.path(REPO, "R/lpp/linquad.R"))
    source(file.path(REPO, "R/application/accident_data.R"))
    source(file.path(REPO, "R/application/validate.R"))   # build_quad, fit_predictor
    ds <- load_accident_data(REPO)
    tune <- !isTRUE(arg("fixed", FALSE))

    # The intensity is undefined where a covariate is (Jarak_Lampu = Inf on network
    # components without a traffic light), and the fits never saw those rows. Test
    # on the sub-network where every covariate is finite. Covariates are indexed by
    # the full network's segments, so keep the map sub-segment -> full segment.
    L <- ds$L
    mid <- midpoints.psp(as.psp(L))
    seg_cov <- ds$covariates(data.frame(x = mid$x, y = mid$y, seg = seq_len(nsegments(L)), tp = 0.5))
    keep <- Reduce(`&`, lapply(ds$features, function(f) is.finite(as.numeric(seg_cov[[f]]))))
    seg_map <- which(keep)
    X_sub <- thinNetwork(ds$X, retainedges = keep)
    cat(sprintf("--- envelope on %d of %d segments (%d of %d events) ---\n",
                sum(keep), length(keep), npoints(X_sub), npoints(ds$X)))
    out_dir <- file.path(out_root, "accident"); dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
    write_run_info(out_dir, REPO, a)
    rows <- list()
    for (tp in c("lgb", "xgb")) for (ls in c("poisson", "logistic")) {
      cfg <- list(id = paste(tp, ls, sep = "_"), type = tp, loss = ls, tune = tune,
                  n_trials = as.integer(arg("n_trials", "20")))
      set.seed(1)
      q <- with_covariates(build_quad(ds$X, ls), ds)
      pred <- fit_predictor(q, ds, cfg, file.path(out_dir, "tuning", cfg$id))
      lam <- function(x, y, seg, tp) pred(data.frame(x = x, y = y, seg = seg_map[seg], tp = tp))
      set.seed(1)
      res <- envelope_network(X_sub, lam, nsim = nsim)
      save_envelope_plot(res, file.path(out_dir, sprintf("K_env_%s.png", cfg$id)),
                         sprintf("Accidents / %s", cfg$id))
      rows[[length(rows) + 1]] <- data.frame(model_id = cfg$id, dclf_stat = unname(res$dclf$statistic),
                                             p_value = res$dclf$p.value, nsim = nsim)
      cat(sprintf("%-14s DCLF p = %.3f\n", cfg$id, res$dclf$p.value))
    }
    write.csv(do.call(rbind, rows), file.path(out_dir, "dclf_accident.csv"), row.names = FALSE)
  }
}
