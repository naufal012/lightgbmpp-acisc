# =============================================================
# Second-order diagnostics: inhomogeneous L / linear-network K envelopes from the
# fitted intensity (R1.5a, supervisor's note 2)
# =============================================================
#
# Question asked of each fitted model: is the pattern consistent with a Poisson
# process whose intensity is the boosted lambda-hat? Simulate rpoispp(lambda-hat)
# (rpoislpp on the network), compute the inhomogeneous L-function (linear-network
# K on the network) of the data and of each simulation, all with the SAME
# lambda-hat, and compare.
#
# Following Artis, Choiruddin, Coeurjolly & Letue (arXiv:2512.23772, Sec. 4.2):
#   * recentred functions: L~(r) = L(r) - r (planar), K~(r) = K(r) - r (network),
#     so the Poisson null is the flat line 0; > 0 clustering, < 0 repulsion;
#   * planar: Kinhom with normpower = 2, so a constant level error in lambda-hat
#     does not masquerade as clustering (see envelope_planar);
#   * 95% global envelope with the extreme rank length (ERL) criterion of
#     Myllymaki et al. (2017), via the GET package, 199 simulations;
#   * the distances r where the data leave the envelope are reported (the red
#     points in the plots).
# Unlike that paper's exploratory envelope (kernel intensity), the null intensity
# here is the FITTED LightGBMPP / XGBoostPP intensity, so the test checks the
# fitted first-order model + Poisson assumption. A rejection can come from
# clustering OR from a wrongly shaped fitted intensity. Read the Poisson scenario's
# rejection rate as each model's baseline (first-order misfit only, since Poisson
# data have no clustering); rejections on Thomas/LGCP beyond that baseline point to
# clustering the model does not capture. A departure over the whole r range is the
# signature of first-order misfit; clustering shows mainly at small r. This is not
# the residual K of Baddeley et al. (Kres/Kcom), which needs a ppm object.
#
# Usage, from the repository root:
#   Rscript R/diagnostics/envelopes.R --what=simulation --process=Thomas \
#           --form=linear --start=1 --end=50 [--nsim=199] [--sets=core] \
#           [--holdout=TRUE] [--split=cv|thin] [--null=process|poisson] \
#           [--sim-out=results/r1] [--thin-p=0.5]
#
# Which points are tested (--holdout=TRUE, default): the tested points were not
# used to fit lambda-hat (no plug-in bias).
#   --split=cv (default, Dec 2026): fold 1 of the Cronie CV of run_simulation_r1.R
#     --mode=cv (Multinomial, K = 2, same split file): lambda-hat is fitted to the
#     fold-1 training points (label 2) and the envelope is built for the fold-1
#     validation points (label 1) with intensity p/(1-p) * lambda-hat = lambda-hat
#     (p = 1/K = 0.5). lambda-hat is read from <sim-out>/<process>/<form>/lambda_hat
#     (saved by the CV run), so nothing is refitted; if it is missing, the model is
#     fitted here on the same fold. Only fold 1 is tested: one test per replication.
#   --split=thin: the old single p-thinning (thin_replication, 12-13 Dec run), test
#     intensity (1-p)/p * lambda-hat.
# --holdout=FALSE fits and tests the full pattern.
#
# Null (--null):
#   process (default, Dec 2026): simulate the process that generated the data
#     (Poisson, Thomas or LGCP) with its TRUE clustering parameters and lambda-hat
#     as intensity: "is lambda-hat suitable for this process?". Only lambda-hat can
#     then cause a rejection. The "truth" row uses the marginal intensity rho(u)
#     (base_intensity), not the realised surface Lambda(u): a Cox process given
#     Lambda is Poisson, so Lambda under a cluster null says nothing.
#   poisson: rpoispp(lambda-hat), "is there clustering that lambda-hat does not
#     explain?" (the 12 Dec run); "truth" is Lambda.
#
# Output per (process, form), chunk start-end:
#   erl_<mode>_<start>_<end>.csv     one row per replication x intensity: ERL p, r-ranges
#   curves_<mode>_<start>_<end>.csv.gz  the envelope curves of EVERY replication
#                                    (r, obs, central, lo, hi), so any run can be
#                                    redrawn with R/diagnostics/plot_envelope_from_csv.R
#   L_env_<mode>_run<i>_<model>.png  plots for the first 10 replications of the chunk
#   Rscript R/diagnostics/envelopes.R --what=application [--nsim=99] [--fixed]

suppressPackageStartupMessages({ library(spatstat); library(spatstat.linnet); library(GET) })

# ---------------------------------------------------------------------------
# Core functions
# ---------------------------------------------------------------------------

#' ERL global envelope test on a spatstat envelope object (savefuns = TRUE).
#' r = 0 is dropped (every recentred curve is 0 there). Returns the GET result,
#' the p-value and the r-ranges where the data lie above / below the envelope.
erl_test <- function(env, alpha = 0.05) {
  cs <- GET::crop_curves(env, r_min = env$r[2])
  res <- GET::global_envelope_test(cs, type = "erl", alpha = alpha)
  d <- as.data.frame(res)
  ranges <- function(flag) {
    if (!any(flag)) return("")
    rl <- rle(flag); ends <- cumsum(rl$lengths); starts <- ends - rl$lengths + 1
    k <- which(rl$values)
    paste(sprintf("%.3g-%.3g", d$r[starts[k]], d$r[ends[k]]), collapse = "; ")
  }
  list(test = res, p_value = attr(res, "p"),
       above = ranges(d$obs > d$hi), below = ranges(d$obs < d$lo))
}

#' Expression simulating one pattern with intensity `lambda_hat` in window `W` under
#' the null process. Clustering parameters are those of simulate_processes.R (keep
#' in step). Independent p-thinning leaves them unchanged and only scales the
#' intensity, so the same values hold for the held-out half.
null_simulator <- function(process = c("Poisson", "LGCP", "Thomas")) {
  switch(match.arg(process),
    Poisson = expression(rpoispp(lambda_hat, win = W, forcewin = TRUE)),
    # E exp(N(m, 1)) = exp(m + 1/2), hence the -1/2: the intensity is lambda_hat.
    LGCP = expression(rLGCP(model = "gauss", mu = log(eval.im(pmax(lambda_hat, 1e-10))) - 1/2,
                            win = W, var = 1, scale = 0.05, saveLambda = FALSE)),
    Thomas = expression(rThomas(kappa = kappa, scale = 5e-2 * sum(W$xrange),
                                mu = lambda_hat / kappa, win = W)))
}

#' Planar: X ppp, lambda_hat im. Recentred inhomogeneous L, ERL envelope.
#'
#' Speed and consistency: the simulation windows are pixel masks that fill their
#' whole frame, i.e. rectangles. On a mask the translation edge correction is
#' computed numerically and is ~30x slower than the closed form for a rectangle,
#' and the Thomas intensity lives on its own larger grid, so patterns simulated
#' from it inherited a different mask window. Here the window is replaced by the
#' rectangle it represents, lambda_hat is resampled onto it, and every simulated
#' pattern is generated in that same window (forcewin), so data and simulations
#' share one window exactly.
#'
#' normpower = 2: Kinhom's renormalisation then makes L independent of a constant
#' factor in lambda_hat. With the default (1) a level error k in lambda_hat (fitted
#' totals were 0.8x to 1.3x the truth) biases the data's K by about 1/k and shows
#' up as spurious clustering or regularity at every r; on Poisson data that caused
#' about half of the false rejections. The test then concerns the shape of the
#' intensity and the second-order structure, not the overall level.
envelope_planar <- function(X, lambda_hat, nsim = 199, rmax = NULL, correction = "translate",
                            normpower = 2, null = "Poisson") {
  W <- Window(X)
  if (W$type == "mask" && all(W$m)) W <- as.rectangle(W)
  X <- ppp(X$x, X$y, window = W)
  lambda_hat <- as.im(lambda_hat, W = W, dimyx = c(101, 201))
  kappa <- sum(W$yrange) * 5 * area(W)          # Thomas parent intensity
  sim_expr <- null_simulator(null)
  env <- envelope(X, Linhom, nsim = nsim, simulate = sim_expr, lambda = lambda_hat,
                  correction = correction, rmax = rmax, normpower = normpower,
                  transform = expression(. - r), savefuns = TRUE, verbose = FALSE)
  c(list(env = env), erl_test(env))
}

#' Network: X lpp, lambda_hat a function(x, y, seg, tp) on domain(X).
#' Recentred inhomogeneous linear-network K, ERL envelope. K is computed with the
#' exact function at the points; the pixelated linim is used only to simulate
#' (looking a linim up at data points can return NA).
envelope_network <- function(X, lambda_hat, nsim = 99, rmax = NULL) {
  lam_fun <- linfun(lambda_hat, domain(X))
  lam_X <- lam_fun(X)
  if (any(!is.finite(lam_X) | lam_X <= 0))
    stop(sprintf("lambda-hat is non-finite or <= 0 at %d data points", sum(!is.finite(lam_X) | lam_X <= 0)))
  lam_im <- as.linim(lam_fun)
  sim_expr <- expression(rpoislpp(lam_im))
  env <- envelope(X, linearKinhom, nsim = nsim, simulate = sim_expr, lambda = lam_fun,
                  r = if (is.null(rmax)) NULL else seq(0, rmax, length.out = 513),
                  transform = expression(. - r), savefuns = TRUE, verbose = FALSE)
  c(list(env = env), erl_test(env))
}

#' The curves of an ERL test as a data.frame (r, obs, central, lo, hi).
envelope_curves <- function(res) {
  d <- as.data.frame(res$test)
  data.frame(r = d$r, obs = d$obs, central = d$central, lo = d$lo, hi = d$hi)
}

#' Plot envelope curves (from envelope_curves() or a curves CSV). Drawn here rather
#' than with GET's plot(), whose legend labels the grey band "Data function".
#' Grey band: 95% global ERL envelope; dashed: central function (mean of the
#' simulations); black: the data; red points: r where the data leave the band.
plot_envelope_curves <- function(d, main, p_value, ylab = expression(tilde(L)(r) == L(r) - r)) {
  out <- d[d$obs > d$hi | d$obs < d$lo, ]
  ggplot2::ggplot(d, ggplot2::aes(x = r)) +
    ggplot2::geom_ribbon(ggplot2::aes(ymin = lo, ymax = hi, fill = "95% global envelope (ERL)")) +
    ggplot2::geom_line(ggplot2::aes(y = central, linetype = "Central function"), colour = "grey30") +
    ggplot2::geom_line(ggplot2::aes(y = obs, linetype = "Data"), colour = "black") +
    ggplot2::geom_point(data = out, ggplot2::aes(y = obs, colour = "Data outside envelope"), size = 1) +
    ggplot2::scale_fill_manual(NULL, values = "grey75") +
    ggplot2::scale_linetype_manual(NULL, values = c("Central function" = "dashed", "Data" = "solid")) +
    ggplot2::scale_colour_manual(NULL, values = "red") +
    ggplot2::labs(title = main, subtitle = sprintf("95%% global ERL envelope, p = %.3f", p_value),
                  x = "r", y = ylab) +
    ggplot2::theme_bw() + ggplot2::theme(legend.position = "bottom")
}

save_envelope_plot <- function(res, path, main, ylab = expression(tilde(L)(r) == L(r) - r)) {
  ggplot2::ggsave(path, plot_envelope_curves(envelope_curves(res), main, res$p_value, ylab),
                  width = 7, height = 5, dpi = 130)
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
    holdout <- !identical(tolower(as.character(arg("holdout", "TRUE"))), "false")
    split_kind <- match.arg(arg("split", "cv"), c("cv", "thin"))
    p <- as.numeric(arg("thin-p", "0.5"))
    null_arg <- match.arg(arg("null", "process"), c("process", "poisson"))
    null <- if (null_arg == "process") process else "Poisson"
    sim_out <- file.path(REPO, arg("sim-out", "results/r1"), process, form)
    mode <- if (!holdout) "full" else if (split_kind == "cv")
      sprintf("cv%s_k%d_fold1", CV_CONFIG$method, CV_CONFIG$K) else sprintf("holdout_p%s", p)
    mode <- paste0(mode, if (null_arg == "process") "_nullprocess" else "_nullpoisson")
    out_file <- file.path(out_dir, sprintf("erl_%s_%d_%d.csv", mode, min(runs), max(runs)))
    curve_file <- file.path(out_dir, sprintf("curves_%s_%d_%d.csv.gz", mode, min(runs), max(runs)))
    grid <- build_eval_grid(cov_images)
    tpl <- cov_images[[1]]

    rows <- list(); curves <- list(); n_refit <- 0L
    for (i in runs) {
      sim <- simulate_replication(process, form, i)
      # Truth: rho under the process null (Lambda given the realisation is Poisson),
      # Lambda under the Poisson null.
      ref <- if (null_arg == "process" && !is.null(sim$base_intensity)) sim$base_intensity else sim$intensity
      if (holdout && split_kind == "cv") {
        cvs <- cv_split(sim$sim_points, i, CV_CONFIG, file.path(sim_out, "cv_splits", sprintf("split_%04d.rds", i)))
        split <- cv_fold_split(sim, cvs, 1L)
        X <- split$test; mult <- cvs$p / (1 - cvs$p)
        truth <- ref; truth$v <- truth$v * cvs$p     # intensity of the validation points
        fits <- list(truth = truth)
        saved <- load_lambda_hat_run(file.path(sim_out, "lambda_hat"), i, "cv")
        for (m in models) {
          lg <- saved[[m$id]][["fold1"]]
          if (is.null(lg)) {                            # not saved: fit fold 1 here
            lg <- fit_cv_fold(m, sim, cvs, 1L, cov_images, i)$logpred(grid); n_refit <- n_refit + 1L
          }
          fits[[m$id]] <- grid_to_im(mult * exp(lg), grid, tpl)
        }
      } else if (holdout) {
        split <- thin_replication(sim, i, p)          # same split as run_simulation_r1.R --mode=thin
        X <- split$test; mult <- (1 - p) / p
        # Reference: the true intensity of the held-out pattern, (1-p) * lambda.
        truth <- ref; truth$v <- truth$v * (1 - p)
        fits <- list(truth = truth)
        for (m in models) {
          fit <- fit_on_training(m, sim, split, cov_images)
          lh <- predict_pixel_intensity(fit$logpred, sim$intensity, cov_images, names(cov_images))
          lh$v <- lh$v * mult
          fits[[m$id]] <- lh
        }
      } else {
        X <- sim$sim_points
        # Reference: the true intensity. For Poisson this should not reject.
        fits <- list(truth = ref)
        saved <- load_lambda_hat_run(file.path(sim_out, "lambda_hat"), i, "full")
        for (m in models) {
          lg <- saved[[m$id]][["full"]]
          if (!is.null(lg)) { fits[[m$id]] <- grid_to_im(exp(lg), grid, tpl); next }
          tmp <- file.path(tempdir(), sprintf("env_%s_%d_%s", process, i, m$id))
          run_analysis(model_type = m$type, loss_type = m$loss, sim_data = pick_sim_data(sim, m$disc),
                       sim_intensity = sim$intensity, sim_points = X, base_output_dir = tmp,
                       run_number = i, base_params = m$params, analysis_type = "fixed",
                       scale_factor = scale_factor, cov_images = cov_images,
                       save_outputs = FALSE, save_lambda_hat = TRUE)
          fits[[m$id]] <- readRDS(file.path(tmp, paste0(m$type, "_fixed"), m$loss, "lambda_hat_pixel.rds"))
          n_refit <- n_refit + 1L
        }
      }
      for (id in names(fits)) {
        set.seed(i)
        res <- envelope_planar(X, fits[[id]], nsim = nsim, null = null)
        rows[[length(rows) + 1]] <- data.frame(process = process, form = form, run = i, mode = mode,
                                               model_id = id, n_test = npoints(X),
                                               erl_p_value = res$p_value, r_above = res$above,
                                               r_below = res$below, r_max = max(res$env$r), nsim = nsim)
        curves[[length(curves) + 1]] <- data.frame(process = process, form = form, run = i, mode = mode,
                                                   model_id = id, null = null, erl_p_value = res$p_value,
                                                   envelope_curves(res))
        if (i < runs[1] + 10) save_envelope_plot(res, file.path(out_dir, sprintf("L_env_%s_run%d_%s.png", mode, i, id)),
                                             sprintf("%s / %s / run %d / %s / %s", process, form, i, mode, id))
        cat(sprintf("run %d %-14s ERL p = %.3f | above envelope at r: %s\n", i, id, res$p_value,
                    if (nzchar(res$above)) res$above else "-"))
      }
      # after every replication
      write.csv(do.call(rbind, rows), out_file, row.names = FALSE)
      gz <- gzfile(curve_file, "w"); write.csv(do.call(rbind, curves), gz, row.names = FALSE); close(gz)
    }
    if (n_refit) cat(sprintf("note: %d fits were not in %s and were refitted here\n", n_refit, sim_out))
    rej <- aggregate(erl_p_value ~ model_id, do.call(rbind, rows), function(p) mean(p < 0.05))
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
                         sprintf("Accidents / %s", cfg$id), ylab = expression(tilde(K)(r) == K(r) - r))
      rows[[length(rows) + 1]] <- data.frame(model_id = cfg$id, erl_p_value = res$p_value,
                                             r_above = res$above, r_below = res$below, r_max = max(res$env$r), nsim = nsim)
      cat(sprintf("%-14s ERL p = %.3f\n", cfg$id, res$p_value))
    }
    write.csv(do.call(rbind, rows), file.path(out_dir, "erl_accident.csv"), row.names = FALSE)
  }
}
