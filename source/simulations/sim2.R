# Simulation 2 uses calibrated main and second-order coefficient contributions.
options(stringsAsFactors = FALSE)
SIM2_P <- 5L
.sim2_covariance_cache <- new.env(parent = emptyenv())

stop_sim2 <- function(...) stop(paste0(...), call. = FALSE)

sim2_trapezoid_weights <- function(grid) {
  grid <- as.numeric(grid)
  if (length(grid) < 2L || is.unsorted(grid, strictly = TRUE)) {
    stop_sim2("grid must contain at least two strictly increasing points.")
  }
  d <- diff(grid)
  w <- numeric(length(grid))
  w[1L] <- d[1L] / 2
  w[length(grid)] <- d[length(d)] / 2
  if (length(grid) > 2L) {
    w[2L:(length(grid) - 1L)] <- (d[- length(d)] + d[- 1L]) / 2
  }
  w
}

sim2_covariance_cholesky <- function(grid, jitter = 1e-10) {
  grid <- as.numeric(grid)
  key <- paste0(paste(format(grid, digits = 17, scientific = FALSE), collapse = "|"),
    "::", format(jitter, digits = 17))
  if (exists(key, envir = .sim2_covariance_cache, inherits = FALSE)) {
    return(get(key, envir = .sim2_covariance_cache, inherits = FALSE))
  }
  K <- exp(- 100 * outer(grid, grid, "-")^2)
  R <- chol(K + diag(jitter, length(grid)))
  assign(key, R, envir = .sim2_covariance_cache)
  R
}

generate_sim2_latent_predictors <- function(n, grid, Lag, p = SIM2_P, jitter = 1e-10) {
  n <- as.integer(n)[1L]
  Lag <- as.integer(Lag)[1L]
  p <- as.integer(p)[1L]
  grid <- as.numeric(grid)
  if (n < 1L) stop_sim2("n must be positive.")
  if (p != 5L) stop_sim2("The published design uses p = 5.")
  if (!(Lag %in% c(2L, 4L))) {
    stop_sim2("Lag must be 2 or 4 for the published design.")
  }
  R <- sim2_covariance_cholesky(grid, jitter = jitter)
  V <- vector("list", p + Lag)
  for (j in seq_len(p + Lag)) {
    V[[j]] <- matrix(rnorm(n * length(grid)), nrow = n) %*% R
  }
  X <- array(0, dim = c(n, p, length(grid)))
  for (a in seq_len(p)) {
    Xa <- matrix(0, nrow = n, ncol = length(grid))
    for (ell in 0L:Lag) Xa <- Xa + V[[a + ell]]
    X[, a,] <- Xa / sqrt(Lag + 1)
  }
  dimnames(X)[[2L]] <- paste0("X", seq_len(p))
  X
}

sim2_main_coefficient <- function(index, s, t) {
  index <- as.integer(index)[1L]
  S <- outer(as.numeric(s), rep(1, length(t)))
  T <- outer(rep(1, length(s)), as.numeric(t))
  switch(as.character(index), "1" = 3 * exp(- 100 * (S - 0.7)^2) * sin(2 * pi * T),
    "2" = 2 * sin(4 * pi * S) * exp(- T), "3" = 2.5 * exp(- 50 * ((S - 0.35)^2 + (T - 0.4)^2)),
    "4" = 2 * sin(3 * pi * S) * cos(2 * pi * T), stop_sim2("Fine beta index must be 1, 2, 3 or 4."))
}

sim2_predictor_list <- function(X) {
  lapply(seq_len(dim(X)[2L]), function(a) {
    matrix(X[, a,], nrow = dim(X)[1L], ncol = dim(X)[3L])
  })
}
SIM2_SETTINGS <- "sim2"
SIM2_DEFAULT_TARGET_SIGNAL_SNR <- 0.50
SIM2_DEFAULT_INTERACTION_MAIN_RATIO <- 0.50
SIM2_DEFAULT_CALIBRATION_N <- 5000L
SIM2_DEFAULT_CALIBRATION_SEED <- 2026092901L
# Predictor helpers above are shared by generation and calibration.

normalize_sim2_setting <- function(setting) {
  if (length(setting) != 1L) {
    stop("Simulation setting must have length one.", call. = FALSE)
  }
  if (is.numeric(setting)) {
    setting <- paste0("sim", as.integer(setting)[1L])
  }
  setting <- tolower(trimws(as.character(setting)[1L]))
  if (!(setting %in% SIM2_SETTINGS)) {
    stop("The published sim2 design requires setting sim2.", call. = FALSE)
  }
  setting
}

sim2_design_label <- function(setting) {
  setting <- normalize_sim2_setting(setting)
  switch(setting, sim2 = "sim2_smooth_interactions_4M3I")
}

sim2_true_support <- function(setting) {
  setting <- normalize_sim2_setting(setting)
  interaction <- rbind(c(1L, 1L), c(2L, 3L), c(3L, 4L))
  colnames(interaction) <- c("a", "b")
  list(main = c(1L, 2L, 3L, 4L), interaction = interaction, p = 5L, setting = setting, design =
    sim2_design_label(setting))
}

sim2_integration_weights <- function(grid) {
  sim2_trapezoid_weights(grid)
}

sim2_centered_energy <- function(curves, grid) {
  curves <- as.matrix(curves)
  w <- sim2_integration_weights(grid)
  Z <- sweep(curves, 2L, colMeans(curves), "-")
  mean(rowSums(sweep(Z^2, 2L, w, "*")))
}

sim2_centered_cross_energy <- function(A, B, grid) {
  A <- as.matrix(A)
  B <- as.matrix(B)
  w <- sim2_integration_weights(grid)
  Ac <- sweep(A, 2L, colMeans(A), "-")
  Bc <- sweep(B, 2L, colMeans(B), "-")
  mean(rowSums(sweep(Ac * Bc, 2L, w, "*")))
}

# Localised and oscillatory main-effect coefficient shapes.

sim2_main_components <- function(X, s_grid, t_grid) {
  Xl <- sim2_predictor_list(X)
  s <- as.numeric(s_grid)
  tt <- as.numeric(t_grid)
  w <- sim2_integration_weights(s)
  main_1 <- Xl[[1L]] %*% (sim2_main_coefficient(1L, s, tt) * w)
  main_2 <- Xl[[2L]] %*% (sim2_main_coefficient(2L, s, tt) * w)
  main_3 <- Xl[[3L]] %*% (sim2_main_coefficient(3L, s, tt) * w)
  main_4 <- Xl[[4L]] %*% (sim2_main_coefficient(4L, s, tt) * w)
  list(total = main_1 + main_2 + main_3 + main_4, MAIN_1 = main_1, MAIN_2 = main_2, MAIN_3 =
    main_3, MAIN_4 = main_4)
}

# Raw interaction shapes are rescaled by model-free calibration.

sim2_interaction_components <- function(X, s_grid, t_grid) {
  Xl <- sim2_predictor_list(X)
  s <- as.numeric(s_grid)
  tt <- as.numeric(t_grid)
  w <- sim2_integration_weights(s)
  m <- length(s)
  # gamma_11(s,r,t) = s r sqrt(t)
  a11 <- as.numeric(Xl[[1L]] %*% (w * s))
  int_11 <- outer(a11^2, sqrt(tt))
  # gamma_23(s,r,t) = exp{-3(s+r-1)^2} cos(pi t)
  S <- matrix(rep(s, times = m), nrow = m, ncol = m)
  R <- matrix(rep(s, each = m), nrow = m, ncol = m)
  G23 <- exp(- 3 * (S + R - 1)^2)
  q23 <- rowSums((Xl[[2L]] %*% (G23 * outer(w, w))) * Xl[[3L]])
  int_23 <- outer(q23, cos(pi * tt))
  # gamma_34(s,r,t) = (s-.5)(r-.5)(1+t) + .75 sin(pi s) sin(pi r) sqrt(t)
  c3 <- as.numeric(Xl[[3L]] %*% (w * (s - 0.5)))
  c4 <- as.numeric(Xl[[4L]] %*% (w * (s - 0.5)))
  d3 <- as.numeric(Xl[[3L]] %*% (w * sin(pi * s)))
  d4 <- as.numeric(Xl[[4L]] %*% (w * sin(pi * s)))
  int_34 <- outer(c3 * c4, 1 + tt) + outer(d3 * d4, 0.75 * sqrt(tt))
  list(INT_1_1 = int_11, INT_2_3 = int_23, INT_3_4 = int_34)
}

sim2_raw_components <- function(X, s_grid, t_grid, setting) {
  setting <- normalize_sim2_setting(setting)
  main <- sim2_main_components(X = X, s_grid = s_grid, t_grid = t_grid)
  ints <- sim2_interaction_components(X = X, s_grid = s_grid, t_grid = t_grid)
  list(main = main, interaction = ints)
}

calibrate_sim2_components <- function(main_total, interaction_list, t_grid,
  response_noise_var = 4, target_signal_snr = SIM2_DEFAULT_TARGET_SIGNAL_SNR,
  target_interaction_main_ratio = SIM2_DEFAULT_INTERACTION_MAIN_RATIO) {
  if (!is.finite(response_noise_var) || response_noise_var <= 0) {
    stop("response_noise_var must be positive for calibration.", call. = FALSE)
  }
  if (!is.finite(target_signal_snr) || target_signal_snr <= 0) {
    stop("target_signal_snr must be positive.", call. = FALSE)
  }
  if (!is.finite(target_interaction_main_ratio) || target_interaction_main_ratio <= 0) {
    stop("target_interaction_main_ratio must be positive.", call. = FALSE)
  }
  int_names <- names(interaction_list)
  if (!length(int_names)) {
    stop("interaction_list is empty.", call. = FALSE)
  }
  E_main <- sim2_centered_energy(main_total, t_grid)
  E_int_raw <- vapply(interaction_list, sim2_centered_energy, numeric(1L), grid = t_grid)
  if (!is.finite(E_main) || E_main <= 0 || any(!is.finite(E_int_raw) | E_int_raw <= 0)) {
    stop("Degenerate latent component energy during simulation 2 calibration.", call. = FALSE)
  }
  # Equalise marginal interaction contribution energy.
  unit_scales <- 1 / sqrt(E_int_raw)
  J_unit <- matrix(0, nrow = nrow(main_total), ncol = ncol(main_total))
  for (nm in int_names) {
    J_unit <- J_unit + unit_scales[nm] * interaction_list[[nm]]
  }
  E_J_unit <- sim2_centered_energy(J_unit, t_grid)
  # Gaussian third moments vanish, so main and centred quadratic terms are orthogonal.
  # E_I/E_M = q and (E_M + E_I)/sigma^2 = SNR imply E_M = sigma^2*SNR/(1+q).
  # This fixes main energy independently of interaction shape.
  target_main_energy <- response_noise_var * target_signal_snr / (1 + target_interaction_main_ratio)
  target_interaction_energy <- target_interaction_main_ratio * target_main_energy
  main_scale <- sqrt(target_main_energy / E_main)
  interaction_common_scale <- sqrt(target_interaction_energy / E_J_unit)
  int_scales <- interaction_common_scale * unit_scales
  # Diagnostics after calibration
  M_final <- main_scale * main_total
  I_final <- matrix(0, nrow = nrow(main_total), ncol = ncol(main_total))
  int_final_energy <- numeric(length(int_names))
  names(int_final_energy) <- int_names
  for (nm in int_names) {
    zg <- int_scales[nm] * interaction_list[[nm]]
    I_final <- I_final + zg
    int_final_energy[nm] <- sim2_centered_energy(zg, t_grid)
  }
  total_final <- M_final + I_final
  E_main_final <- sim2_centered_energy(M_final, t_grid)
  E_int_final <- sim2_centered_energy(I_final, t_grid)
  E_total_final <- sim2_centered_energy(total_final, t_grid)
  E_cross_final <- sim2_centered_cross_energy(M_final, I_final, t_grid)
  list(main_scale = as.numeric(main_scale), interaction_scales = as.numeric(int_scales),
    interaction_names = int_names, raw_main_energy = E_main, raw_interaction_energy = E_int_raw,
    raw_unit_interaction_total_energy = E_J_unit, target_main_energy = target_main_energy,
    target_interaction_energy = target_interaction_energy, final_main_energy = E_main_final,
    final_interaction_energy = E_int_final, final_interaction_marginal_energy = int_final_energy,
    final_main_interaction_cross_energy = E_cross_final, final_total_signal_energy = E_total_final,
    achieved_signal_snr = E_total_final / response_noise_var, achieved_interaction_main_ratio =
    E_int_final / E_main_final, target_signal_snr = target_signal_snr,
    target_interaction_main_ratio = target_interaction_main_ratio, response_noise_var = response_noise_var)
}

calibrate_sim2 <- function(n_cal = SIM2_DEFAULT_CALIBRATION_N, m_grid = 100L,
  response_noise_var = 4, target_signal_snr = SIM2_DEFAULT_TARGET_SIGNAL_SNR,
  target_interaction_main_ratio = SIM2_DEFAULT_INTERACTION_MAIN_RATIO, seed =
  SIM2_DEFAULT_CALIBRATION_SEED, verbose = TRUE) {
  n_cal <- as.integer(n_cal)
  m_grid <- as.integer(m_grid)
  if (n_cal < 500L) {
    stop("Use n_cal >= 500 for stable simulation 2 calibration.", call. = FALSE)
  }
  s_grid <- seq(0, 1, length.out = m_grid)
  t_grid <- s_grid
  out <- list()
  for (Lag in c(2L, 4L)) {

    # A calibration-only seed, deliberately disjoint from simulation seeds.
    set.seed(as.integer(seed + 1000L * Lag))
    X <- generate_sim2_latent_predictors(n = n_cal, grid = s_grid, Lag = Lag, p = 5L)
    main <- sim2_main_components(X = X, s_grid = s_grid, t_grid = t_grid)
    for (setting in "sim2") {
      ints <- sim2_interaction_components(X = X, s_grid = s_grid, t_grid = t_grid)
      cal <- calibrate_sim2_components(main_total = main$total, interaction_list = ints, t_grid =
        t_grid, response_noise_var = response_noise_var, target_signal_snr = target_signal_snr,
        target_interaction_main_ratio = target_interaction_main_ratio)
      names(cal$interaction_scales) <- cal$interaction_names
      cal$setting <- setting
      cal$Lag <- Lag
      cal$n_cal <- n_cal
      cal$m_grid <- m_grid
      cal$calibration_seed <- as.integer(seed + 1000L * Lag)
      out[[paste0(setting, "_Lag", Lag)]] <- cal
      rm(ints, cal)
      gc(verbose = FALSE)
    }
    rm(X, main)
    gc(verbose = FALSE)
  }
  class(out) <- c("sim2_calibration", "list")
  if (isTRUE(verbose)) {
    cat("\nSimulation 2 calibration complete.\n")
    tab <- sim2_calibration_table(out)
    print(tab, row.names = FALSE, digits = 6)
  }
  out
}

sim2_calibration_table <- function(calibration) {
  rows <- list()
  rr <- 1L
  for (nm in names(calibration)) {
    z <- calibration[[nm]]
    rows[[rr]] <- data.frame(setting = z$setting, Lag = z$Lag, n_cal = z$n_cal, main_scale =
      z$main_scale, scale_INT_1_1 = z$interaction_scales["INT_1_1"], scale_INT_2_3 =
      z$interaction_scales["INT_2_3"], scale_INT_3_4 = z$interaction_scales["INT_3_4"],
      final_main_energy = z$final_main_energy, final_interaction_energy = z$final_interaction_energy,
      marginal_INT_1_1_energy = z$final_interaction_marginal_energy["INT_1_1"],
      marginal_INT_2_3_energy = z$final_interaction_marginal_energy["INT_2_3"],
      marginal_INT_3_4_energy = z$final_interaction_marginal_energy["INT_3_4"], total_signal_energy =
      z$final_total_signal_energy, achieved_signal_snr = z$achieved_signal_snr,
      achieved_interaction_main_ratio = z$achieved_interaction_main_ratio,
      main_interaction_cross_energy = z$final_main_interaction_cross_energy, stringsAsFactors = FALSE
    )
    rr <- rr + 1L
  }
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  out[order(out$setting, out$Lag),, drop = FALSE]
}

get_sim2_calibration <- function(calibration, setting, Lag) {
  setting <- normalize_sim2_setting(setting)
  Lag <- as.integer(Lag)
  key <- paste0(setting, "_Lag", Lag)
  if (is.null(calibration) || is.null(calibration[[key]])) {
    stop("Missing calibration object for ", key, ".", call. = FALSE)
  }
  calibration[[key]]
}

sim2_scaled_components <- function(X, s_grid, t_grid, setting, calibration_entry) {
  setting <- normalize_sim2_setting(setting)
  if (setting != "sim2") {
    stop("Scaled simulation 2 components require sim2.", call. = FALSE)
  }
  raw <- sim2_raw_components(X = X, s_grid = s_grid, t_grid = t_grid, setting = setting)
  main_parts <- raw$main
  int_parts <- raw$interaction
  main_scale <- calibration_entry$main_scale
  int_scales <- calibration_entry$interaction_scales
  scaled_main_parts <- lapply(main_parts[c("MAIN_1", "MAIN_2", "MAIN_3", "MAIN_4")],
    function(z) {
    main_scale * z
  })
  scaled_int_parts <- lapply(names(int_parts), function(nm) {
    int_scales[nm] * int_parts[[nm]]
  })
  names(scaled_int_parts) <- names(int_parts)
  main_total <- Reduce(`+`, scaled_main_parts)
  int_total <- Reduce(`+`, scaled_int_parts)
  list(main = main_total, interaction = int_total, total = main_total + int_total, main_parts =
    scaled_main_parts, interaction_parts = scaled_int_parts, raw = raw)
}
# Generate predictors, signal and noise in the published draw order.

generate_sim2_data <- function(setting, Lag, n_train = 100L, n_test = 200L, m_grid = 100L,
  response_noise_var = 4, predictor_noise_var = 4, seed = 1L, calibration = NULL,
  keep_components = FALSE) {
  setting <- normalize_sim2_setting(setting)
  Lag <- as.integer(Lag)
  n_train <- as.integer(n_train)
  n_test <- as.integer(n_test)
  m_grid <- as.integer(m_grid)
  if (!(Lag %in% c(2L, 4L))) {
    stop("Lag must be 2 or 4.", call. = FALSE)
  }
  # Published sim2 calibrated design
  cal <- get_sim2_calibration(calibration = calibration, setting = setting, Lag = Lag)
  s_grid <- seq(0, 1, length.out = m_grid)
  t_grid <- s_grid
  n_total <- n_train + n_test

  # RNG order deliberately mirrors the frozen generator:
  # X_clean -> response noise -> predictor measurement noise.
  set.seed(as.integer(seed)[1L])
  X_clean <- generate_sim2_latent_predictors(n = n_total, grid = s_grid, Lag = Lag, p = 5L)
  comp <- sim2_scaled_components(X = X_clean, s_grid = s_grid, t_grid = t_grid, setting =
    setting, calibration_entry = cal)
  signal <- as.matrix(comp$total)
  response_noise <- matrix(rnorm(n_total * length(t_grid), sd = sqrt(response_noise_var)),
    nrow = n_total, ncol = length(t_grid))
  Y <- signal + response_noise
  predictor_noise <- array(rnorm(n_total * 5L * length(s_grid), sd = sqrt(predictor_noise_var
  )), dim = c(n_total, 5L, length(s_grid)))
  X_observed <- X_clean + predictor_noise
  dimnames(X_observed)[[2L]] <- paste0("X", 1:5)
  train_id <- seq_len(n_train)
  test_id <- n_train + seq_len(n_test)
  truth <- sim2_true_support(setting)
  out <- list(setting = setting, generator_setting = setting, design = sim2_design_label(setting),
    Lag = Lag, p = 5L, n_train = n_train, n_test = n_test, n_total = n_total, m_grid = m_grid,
    s_grid = s_grid, t_grid = t_grid, response_noise_var = response_noise_var, predictor_noise_var =
    predictor_noise_var, seed = as.integer(seed)[1L], train_id = train_id, test_id = test_id,
    X_train = X_observed[train_id,,, drop = FALSE], X_test = X_observed[test_id,,, drop =
    FALSE], Y_train = Y[train_id,, drop = FALSE], Y_test = Y[test_id,, drop = FALSE],
    signal_train = signal[train_id,, drop = FALSE], signal_test = signal[test_id,, drop = FALSE
  ], true_main = truth$main, true_interactions = truth$interaction, predictor_names = paste0("X",
    1:5), calibration = list(main_scale = cal$main_scale, interaction_scales =
    cal$interaction_scales, target_signal_snr = cal$target_signal_snr,
    target_interaction_main_ratio = cal$target_interaction_main_ratio, achieved_signal_snr =
    cal$achieved_signal_snr, achieved_interaction_main_ratio = cal$achieved_interaction_main_ratio)
  )
  if (isTRUE(keep_components)) {
    out$signal_components <- list(main = comp$main, interaction = comp$interaction, total =
      comp$total, main_parts = comp$main_parts, interaction_parts = comp$interaction_parts)
  }
  rm(X_clean, predictor_noise, response_noise, Y, signal, comp)
  gc(verbose = FALSE)
  out
}
