#' @title Menjalankan Analisis Model ML (Versi Final Fleksibel)
#' @description Fungsi ini dapat menjalankan analisis dengan parameter tetap ("fixed")
#' atau dengan tuning ("tuned"). Ia juga menangani perbedaan input antara
#' LightGBM dan XGBoost.
#'
#' @param analysis_type String, "fixed" atau "tuned". Menentukan skenario analisis.
#'
#' R1 additions (all optional; with the defaults the function behaves exactly as
#' in the 7 Mar run, so Tables 1-3 stay reproducible):
#' @param cov_images Named list of covariate `im`s on the same (rescaled,
#'   standardised) scale as the columns of `sim_data`. Required for
#'   `model_type = "rf"`, for `pixel_mise` and for `save_lambda_hat`.
#' @param pixel_mise If TRUE (and `cov_images` given), also report MISE at pixel
#'   centres ("MISE (pixel)", no kernel smoothing). Off by default: the paper uses
#'   the smoothed MISE, and predicting at every pixel is the most expensive
#'   evaluation step for LightGBM.
#' @param save_outputs If FALSE, skip the PNGs, CSVs and feature-importance files
#'   (they dominate disk use in a 250-replication run). summary_results.xlsx is
#'   always written.
#' @param save_lambda_hat If TRUE and `cov_images` is given, save the pixel-centre
#'   fitted intensity as `lambda_hat_pixel.rds` (used by R/diagnostics/envelopes.R).
#' @param eval_grid,grid_truth Optional (R1, Dec 2026): the evaluation grid of
#'   build_eval_grid() and truth_on_grid() for it. If given, the fit is predicted on
#'   the grid, MIAE / pixel MISE vs Lambda and rho are appended, and the log
#'   intensities are returned as attribute "log_grid".
#' model_type "rf" fits the spatial random forest of Biscio et al. (spforest).

run_analysis <- function(model_type, loss_type, sim_data, sim_intensity, sim_points,
                         base_output_dir, run_number, base_params, analysis_type = "fixed",
                         scale_factor = scale_factor, cov_images = NULL,
                         save_outputs = TRUE, save_lambda_hat = FALSE, pixel_mise = FALSE,
                         eval_grid = NULL, grid_truth = NULL) {

  # --- 1. Setup Awal ---
  start_time <- Sys.time()
  model_name_descriptive <- paste0(model_type, "_", analysis_type)
  cat(sprintf("\n--- Menganalisis: Model = %s, Loss = %s ---\n", toupper(model_name_descriptive), toupper(loss_type)))
  
  output_folder <- file.path(base_output_dir, model_name_descriptive, loss_type)
  viz_folder <- file.path(output_folder, "visualizations")
  if (!dir.exists(viz_folder)) dir.create(viz_folder, recursive = TRUE)
  
  # --- 2. Persiapan Data ---
  sim_data$label <- ifelse(sim_data$label == 1, 1, -1)
  features_cols <- setdiff(names(sim_data), c("x", "y", "label", "vol"))
  X <- sim_data[, features_cols]; y <- sim_data$label; vol <- sim_data$vol
  
  # --- 3. Menghitung F_prime (jika perlu) ---
  F_prime <- 0
  # R1: weighted_logistic needs F_prime too; before, it silently ran with F_prime = 0,
  # i.e. as the unweighted logistic loss.
  if (loss_type %in% c("weighted_poisson", "weighted_logistic")) {
    k_function <- Kinhom(sim_points, lambda = sim_intensity, correction = 'translation')
    rata_rata_jarak <- median(nndist(sim_points))
    F_prime <- with(k_function[which.min(abs(k_function$r - rata_rata_jarak)), ], trans - theo)
    if (is.na(F_prime) || is.infinite(F_prime) || F_prime < 0) F_prime <- 0
  }
  
  # --- 4. Memanggil & Melatih Model ---
  # Log-intensity at arbitrary locations. `df` needs the feature columns (boosting)
  # or x, y (rf). Defined here, used after final_model exists.
  predict_log_intensity <- function(df) {
    if (model_type == "rf") {
      lam <- lookup.im(as.im(final_model), df$x, df$y, naok = TRUE, strict = FALSE)
      return(log(pmax(lam, 1e-10)))   # forest can return exact zeros
    }
    feats <- df[, features_cols, drop = FALSE]
    if (model_type == "xgb") final_model$predict(xgb$DMatrix(feats)) else final_model$predict(as.matrix(feats))
  }

  fit_start <- Sys.time()
  if (analysis_type == "fixed") {
    if (model_type == "lgb") {
      final_model <- train_lgbpp_fixed(X, y, vol, loss_type, F_prime, base_params = base_params)
    } else if (model_type == "rf") {
      if (is.null(cov_images)) stop("model_type = 'rf' needs cov_images.")
      final_model <- train_spforest(sim_points, cov_images[features_cols], params = base_params)
    } else { # xgb
      final_model <- train_xgbpp_fixed(X, y, vol, loss_type, F_prime, base_params = base_params)
    }
    fit_time <- Sys.time() - fit_start
    # Hitung metrik secara manual
    all_preds <- predict_log_intensity(sim_data)
    delta <- logistic_delta(vol, y != 1)
    log_likelihood <- sum(all_preds[y == 1]) - sum(exp(all_preds) * vol)
    left_scaled_log_likelihood <- sum(all_preds[y == 1] - log((scale_factor)^2))
    right_scaled_log_likelihood <- sum(exp(all_preds) * vol)
    scaled_log_likelihood <- left_scaled_log_likelihood - right_scaled_log_likelihood
    
    # Baddeley
    #logistic_log_likelihood <- sum(log(exp(all_preds[y==1])/(exp(all_preds[y==1]) + delta[y==1]))) + sum(log(delta[y == -1]/(exp(all_preds[y == -1]) + delta[y == -1])))
    
    left_logistic_log_likelihood <- sum((log(exp(all_preds[y == 1])/(delta[y == 1] + exp(all_preds[y == 1])))))
    right_logistic_log_likelihood <- sum((log(delta[y == -1]/(delta[y == -1] + exp(all_preds[y == -1])))))
    logistic_log_likelihood <- left_logistic_log_likelihood + right_logistic_log_likelihood
    num_events <- sum(exp(all_preds) * vol)
    
  } else if (analysis_type == "tuned") {
    cat(sprintf("--- Memanggil TUNER Python untuk %s...\n", toupper(model_type)))
    if (model_type == "lgb") {
      tuning_results <- tune_lgbpp(X_df = X, y_series = y, vol_series = vol, loss = loss_type, F_prime = F_prime, constrain_events = TRUE, n_trials=20L)
    } else { # xgb
      tuning_results <- tune_xgbpp(X_df = X, y_series = y, vol_series = vol, loss = loss_type, F_prime = F_prime, constrain_events = TRUE, n_trials=20L)
    }
    final_model <- tuning_results$final_model
    fit_time <- Sys.time() - fit_start   # includes the Optuna search
    all_preds <- predict_log_intensity(sim_data)
    log_likelihood <- tuning_results$best_log_likelihood
    left_scaled_log_likelihood <- 0
    right_scaled_log_likelihood <- 0
    scaled_log_likelihood <- 0
    logistic_log_likelihood <- 0
    left_logistic_log_likelihood <- 0
    right_logistic_log_likelihood <- 0
    num_events <- tuning_results$num_events
  } else {
    stop("analysis_type tidak valid. Gunakan 'fixed' atau 'tuned'.")
  }
  
  # --- 5. Membuat Peta Intensitas & Hitung Metrik Tambahan ---
  
  # Membuat peta intensitas prediksi ML
  dummy_ppp <- ppp(x = sim_data$x[sim_data$label == -1], y = sim_data$y[sim_data$label == -1], window = Window(sim_points))
  # R1: the dummy rows were already predicted in all_preds (same model, same rows,
  # same order); reuse them instead of predicting a second time. Identical values.
  prediksi_dummy_ml <- all_preds[sim_data$label == -1]

  num_events_true <- npoints(sim_points)
  
  marks(dummy_ppp) <- as.vector(exp(prediksi_dummy_ml))
  intensity_map_ml <- Smooth(dummy_ppp)
  
  # Metrik Baru: MISE (Mean Integrated Squared Error)
  intensity_map_ml_compat <- as.im(intensity_map_ml, W = sim_points$window)
  squared_error_im <- (sim_intensity - intensity_map_ml_compat)^2
  squared_error_im_scaled <- (sim_intensity/(scale_factor)^2 - intensity_map_ml_compat/(scale_factor)^2)^2
  mise <- integral(squared_error_im)/area.owin(Window(sim_points))
  mise_scaled <- integral(squared_error_im_scaled)/area.owin(Window(sim_points))

  # R1: MISE at pixel centres. The MISE above kernel-smooths the predictions at the
  # loss-specific dummy points, so it mixes the smoother's bias into the error and
  # differs between quadrature schemes. Here the model is evaluated directly on the
  # true-intensity raster; pixels have equal area, so the mean is integral/area.
  # Optional (pixel_mise = TRUE); the pixel image is also needed to save lambda-hat
  # for the full-data envelopes.
  mise_pixel <- NA_real_; mise_pixel_scaled <- NA_real_
  if (!is.null(cov_images) && (pixel_mise || save_lambda_hat)) {
    lambda_hat_im <- predict_pixel_intensity(predict_log_intensity, sim_intensity,
                                             cov_images, features_cols)
    if (pixel_mise) {
      ok <- !is.na(sim_intensity$v) & !is.na(lambda_hat_im$v)
      mise_pixel <- mean((sim_intensity$v[ok] - lambda_hat_im$v[ok])^2)
      mise_pixel_scaled <- mise_pixel / scale_factor^4
    }
    if (save_lambda_hat) saveRDS(lambda_hat_im, file.path(output_folder, "lambda_hat_pixel.rds"))
  }

  # True Log-Lik
  true_log_likelihood <- sum(log(sim_intensity[sim_points])) - integral(sim_intensity)
  left_scaled_true_log_likelihood <- sum(log(sim_intensity[sim_points]/(scale_factor)^2))
  right_scaled_true_log_likelihood <- integral(sim_intensity)
  scaled_true_log_likelihood <- left_scaled_true_log_likelihood - right_scaled_true_log_likelihood
  
  ### Logistic
  #true_rho_all <- sim_intensity[ppp(sim_data$x, sim_data$y, window = Window(sim_points))]
  #delta <- 1 / sim_data$vol
  #loglik_events_part <- log(true_rho_all[y == 1] / (true_rho_all[y == 1] + delta[y == 1]))
  #loglik_dummy_part <- log(delta[y == -1] / (true_rho_all[y == -1] + delta[y == -1]))
  #true_logistic_log_likelihood <- sum(loglik_events_part) + sum(loglik_dummy_part)
  
  true_rho_all <- sim_intensity[ppp(sim_data$x, sim_data$y, window = Window(sim_points))]
  delta <- logistic_delta(sim_data$vol, y != 1)
  vol <- sim_data$vol
  
  left_true_logistic_log_likelihood <- sum(log(true_rho_all[y == 1] / (delta[y == 1] + true_rho_all[y == 1])))
  right_true_logistic_log_likelihood <- sum((delta[y == -1] * log((true_rho_all[y == -1] + delta[y == -1]) / delta[y == -1])) * vol[y == -1])
  true_logistic_log_likelihood <-  left_true_logistic_log_likelihood - right_true_logistic_log_likelihood
  
  # --- 6. Membuat Laporan ---
  computation_time <- Sys.time() - start_time
  results_summary <- data.frame(
    Parameter = c("True Log-Likelihood", "Scaled True Log-Likelihood", "Left Scaled True Log-Likelihood", "Right Scaled True Log-Likelihood",
                  "True Logistic Log-Likelihood", "Left True Logistic Log-Likelihood", "Right True Logistic Log-Likelihood", "Log-Likelihood",
                  "Scaled Log-Likelihood", "Left Scaled Log-Likelihood", "Right Scaled Log-Likelihood", "Left Logistic Log-Likelihood",
                  "Right Logistic Log-Likelihood", "Logistic Log-Likelihood", "Predicted Events", "True Events", "MISE",
                  "Scaled MISE", "Computation Time (mins)"),
    Value = c(round(true_log_likelihood, 4), round(scaled_true_log_likelihood, 4), round(left_scaled_true_log_likelihood, 4),round(right_scaled_true_log_likelihood, 4),
              round(true_logistic_log_likelihood,4), round(left_true_logistic_log_likelihood, 4), round(right_true_logistic_log_likelihood, 4), round(log_likelihood, 4),
              round(scaled_log_likelihood, 4), round(left_scaled_log_likelihood, 4), round(right_scaled_log_likelihood, 4), round(left_logistic_log_likelihood, 4),
              round(right_logistic_log_likelihood, 4), round(logistic_log_likelihood, 4), round(num_events, 4), num_events_true, round(mise, 4),
              round(mise_scaled,8), round(as.numeric(computation_time, units = "mins"), 2))
  )
  # R1 rows, appended so the 19 original rows keep their order and rounding.
  # Fit time excludes F_prime, prediction, MISE and plotting; it is the number to
  # quote for the timing claim. Times are rounded to 4 dp (the original 2 dp hides
  # differences between sub-minute fits).
  results_summary <- rbind(results_summary, data.frame(
    Parameter = c("MISE (pixel)", "Scaled MISE (pixel)", "Fit Time (mins)", "F_prime"),
    Value = c(signif(mise_pixel, 6), signif(mise_pixel_scaled, 6),
              round(as.numeric(fit_time, units = "mins"), 4), signif(F_prime, 6))
  ))
  # R1 (Dec 2026): fitted intensity on the evaluation grid (eval_grid.R), MIAE and
  # pixel MISE against Lambda and rho, and feature importance. Returned as
  # attributes "log_grid" and "importance"; the driver saves them. Importance no
  # longer depends on save_outputs (the 12-13 Dec run lost it that way).
  if (!is.null(eval_grid)) {
    log_grid <- predict_log_intensity(eval_grid)
    results_summary <- rbind(results_summary,
                             grid_metric_rows(log_grid, grid_truth, eval_grid$vol, scale_factor))
    attr(results_summary, "log_grid") <- log_grid
  }
  if (model_type %in% c("lgb", "xgb"))
    attr(results_summary, "importance") <- booster_importance(model_type, final_model, features_cols)

  wb <- createWorkbook(); addWorksheet(wb, "Summary"); writeData(wb, "Summary", results_summary)
  saveWorkbook(wb, file.path(output_folder, "summary_results.xlsx"), overwrite = TRUE)

  if (!save_outputs) {
    cat(sprintf("--- Analisis Selesai: %s - %s ---\n", toupper(model_name_descriptive), toupper(loss_type)))
    return(results_summary)
  }

  results_df <- sim_data
  
  results_df$log_predicted_intensity <- as.vector(exp(all_preds))
  results_df$predicted_intensity <- as.vector(exp(all_preds))
  results_df$pred <- results_df$predicted_intensity * results_df$vol
  
  output_data_path <- file.path(output_folder, "results_dataframe.csv")
  write.csv(results_df, output_data_path, row.names = FALSE)
  
  # --- 6. Membuat Visualisasi ---
  # --- PLOT 1: Intensitas simulasi ASLI (DENGAN overlay titik) ---
  sim_plot_title <- sprintf("Simulated Intensity & Points - Run %d", run_number)
  sim_file_name <- sprintf("simulated_intensity_run_%d.png", run_number)
  png(file.path(output_folder, sim_file_name), width = 800, height = 800, res = 120)
  plot(sim_intensity, main = sim_plot_title, col = viridis(100))
  points(sim_points, pch = 1, cex = 0.5, col = "white")
  dev.off()
  
  # --- TAMBAHAN: PLOT INTENSITAS SIMULASI (TANPA overlay titik) ---
  sim_plot_title_no_points <- sprintf("Simulated Intensity ONLY - Run %d", run_number)
  sim_file_name_no_points <- sprintf("simulated_intensity_only_run_%d.png", run_number)
  png(file.path(output_folder, sim_file_name_no_points), width = 800, height = 800, res = 120)
  # Perhatikan: baris 'points(...)' dihilangkan di sini
  plot(sim_intensity, main = sim_plot_title_no_points, col = viridis(100))
  dev.off()
  
  # --- TAMBAHAN: PLOT INTENSITAS SIMULASI (TANPA overlay titik) ---
  sim_plot_title_no_points <- sprintf("Simulated Intensity ONLY BACKED - Run %d", run_number)
  sim_file_name_no_points <- sprintf("simulated_intensity_only_backed_run_%d.png", run_number)
  png(file.path(output_folder, sim_file_name_no_points), width = 800, height = 800, res = 120)
  # Perhatikan: baris 'points(...)' dihilangkan di sini
  plot(sim_intensity/(scale_factor)^2, main = sim_plot_title_no_points, col = viridis(100))
  dev.off()
  
  # --------------------------------------------------------------------------
  
  # Menghitung prediksi intensitas dari model ML
  # The plots reuse the smoothed map computed for the MISE in section 5 (same
  # predictions, same smoother): no third prediction, no second smoothing.

  # --- PLOT 2: Intensitas prediksi ML (DENGAN overlay titik) ---
  model_name <- toupper(model_name_descriptive)
  loss_name <- tools::toTitleCase(gsub("_", " ", loss_type))
  ml_plot_title <- sprintf("Intensity %s %s & Points - Run %d", model_name, loss_name, run_number)
  ml_file_name <- sprintf("intensity_%s_%s_run_%d.png", tolower(model_name_descriptive), tolower(gsub("_", "", loss_type)), run_number)
  png(file.path(viz_folder, ml_file_name), width = 800, height = 800, res = 120)
  plot(intensity_map_ml, main = ml_plot_title, col = viridis(100))
  plot(sim_points, pch = 1, cex = 0.5, col = "white", add = TRUE)
  dev.off()
  
  # --- TAMBAHAN: PLOT INTENSITAS PREDIKSI ML (TANPA overlay titik) ---
  ml_plot_title_no_points <- sprintf("Intensity %s %s ONLY - Run %d", model_name, loss_name, run_number)
  ml_file_name_no_points <- sprintf("intensity_only_%s_%s_run_%d.png", tolower(model_name_descriptive), tolower(gsub("_", "", loss_type)), run_number)
  png(file.path(viz_folder, ml_file_name_no_points), width = 800, height = 800, res = 120)
  # Perhatikan: baris kedua 'plot(sim_points, ...)' dihilangkan di sini
  plot(intensity_map_ml, main = ml_plot_title_no_points, col = viridis(100))
  dev.off()
  
  # --- TAMBAHAN: PLOT INTENSITAS PREDIKSI ML (TANPA overlay titik) ---
  ml_plot_title_no_points <- sprintf("Intensity %s %s ONLY BACKED - Run %d", model_name, loss_name, run_number)
  ml_file_name_no_points <- sprintf("intensity_only_backed_%s_%s_run_%d.png", tolower(model_name_descriptive), tolower(gsub("_", "", loss_type)), run_number)
  png(file.path(viz_folder, ml_file_name_no_points), width = 800, height = 800, res = 120)
  # Perhatikan: baris kedua 'plot(sim_points, ...)' dihilangkan di sini
  plot(intensity_map_ml/(scale_factor)^2, main = ml_plot_title_no_points, col = viridis(100))
  dev.off()
  
  plot_feature_importance_xgb <- function(model, features_cols) {
    # Get feature importance from the Python model
    py_feature_importances <- model$get_score(importance_type = 'gain')
    
    # Convert to R data frame
    importance_df <- data.frame(
      feature = names(py_feature_importances),
      importance = as.numeric(py_feature_importances)
    )
    importance_df$importance_pct <- importance_df$importance / sum(importance_df$importance)
    
    # Create the plot
    p <-  ggplot(importance_df, aes(x = reorder(feature, importance), y = importance)) +
          geom_bar(stat = "identity", fill = "steelblue") +
          coord_flip() +
          labs(
            title = "XGBoost Feature Importance (Gain)",
            x = "Feature",
            y = "Importance"
          ) +
          theme_minimal(base_size = 14) +
          theme(plot.title = element_text(hjust = 0.5, face = "bold"))
    
    return(list(plot = p, data = importance_df))
  }
  
  plot_feature_importance_lgb <- function(model) {
    # Get gain importance from Python LightGBM model
    gain_imp <- py_to_r(model$feature_importance(importance_type = "gain"))
    
    # Get feature names
    feat_names <- py_to_r(model$feature_name())
    
    # Build data frame
    importance_df <- data.frame(
      feature = feat_names,
      importance = as.numeric(gain_imp),
      stringsAsFactors = FALSE
    )
    importance_df$importance_pct <- importance_df$importance / sum(importance_df$importance) * 100
    
    # Plot
    p <- ggplot(importance_df, aes(x = reorder(feature, importance), y = importance)) +
         geom_bar(stat = "identity", fill = "steelblue") +
          coord_flip() +
          labs(
            title = "LightGBM Feature Importance (Gain)",
            x = "Feature",
            y = "Importance"
          ) +
          theme_minimal(base_size = 14) +
          theme(plot.title = element_text(hjust = 0.5, face = "bold"))
    
    return(list(plot = p, data = importance_df))
  }
  
  fi_result <- if (model_type == "xgb") {
    plot_feature_importance_xgb(final_model)
  } else if (model_type == "lgb") {
    plot_feature_importance_lgb(final_model)
  } else {
    NULL   # rf: gain importance does not exist; spforest::vip() is the analogue
  }

  if (!is.null(fi_result)) {
    write.csv(
      fi_result$data,
      file.path(output_folder, "feature_ranks.csv"),
      row.names = FALSE
    )

    if (!is.null(fi_result$plot)) {
      ggsave(filename = file.path(viz_folder, "feature_importance_plot.png"), plot = fi_result$plot, width = 8, height = 6)
    }
  }

  cat(sprintf("--- Analisis Selesai: %s - %s ---\n", toupper(model_name_descriptive), toupper(loss_type)))
  return(results_summary)
}


# =============================================================
# R1 helpers
# =============================================================

#' Fitted intensity on the raster of `template` (an im), with no smoothing.
#' Covariates are looked up at each pixel centre, so this works whatever grid the
#' covariate images use (the Thomas/LGCP `Lambda` attribute has its own grid).
predict_pixel_intensity <- function(predict_log_intensity, template, cov_images, features_cols) {
  xx <- rasterx.im(template); yy <- rastery.im(template)
  inside <- !is.na(template$v)
  px <- data.frame(x = xx[inside], y = yy[inside])
  for (nm in features_cols) {
    px[[nm]] <- lookup.im(cov_images[[nm]], px$x, px$y, naok = TRUE, strict = FALSE)
  }
  out <- template
  v <- matrix(NA_real_, nrow(template$v), ncol(template$v))
  v[inside] <- exp(predict_log_intensity(px))
  out$v <- v
  out
}

#' Spatial random forest baseline (Biscio et al., github.com/biscio/spforest).
#' `params` are passed to spforest::spforest(). If `params$oob_grid` is a list with
#' entries mtry, minpts, minvol (and optionally Ntree), the combination with the
#' largest out-of-bag log score is chosen first with spforest::OOBoptim() — the
#' package's own tuning, so no hand-tuning on our side.
train_spforest <- function(X, cov_images, params = list()) {
  if (!requireNamespace("spforest", quietly = TRUE)) {
    stop("Package 'spforest' is not installed: remotes::install_github('biscio/spforest')")
  }
  cat("--- Melatih spatial random forest (spforest)...\n")
  args <- utils::modifyList(list(Ntree = 100L, parallel = FALSE), params)
  oob_grid <- args$oob_grid; args$oob_grid <- NULL
  if (!is.null(oob_grid)) {
    oob <- spforest::OOBoptim(X = X, listcovariates = cov_images, params = oob_grid,
                              parallel = FALSE)
    best <- oob[which.max(oob$OOB), ]
    args$mtry <- best$mtry; args$minpts <- best$minpts; args$minvol <- best$minvol
    cat(sprintf("    OOB choice: mtry=%s minpts=%s minvol=%s\n", best$mtry, best$minpts, best$minvol))
  }
  do.call(spforest::spforest, c(list(X = X, listcovariates = cov_images), args))
}