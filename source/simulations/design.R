# sim1 / sim2, seeds, truth and training folds.
simulation_task_seeds <- function(cfg) {
  if (cfg$rep > 100L) {
    return(list(dgp = extended_task_seed(cfg$study, cfg$rep, "dgp"),
      folds = extended_task_seed(cfg$study, cfg$rep, "folds"),
      pls = extended_task_seed(cfg$study, cfg$rep, "pls"),
      sc = extended_task_seed(cfg$study, cfg$rep, "sc")))
  }
  setting_index <- match(cfg$setting, c("sim1", "sim2"))
  seed <- cfg$sim_seed
  lag <- cfg$lag
  rep <- cfg$rep
  list(dgp = as.integer(seed + 10000000L * setting_index + 100000L * lag + rep),
    folds = as.integer(seed + 30000000L + 10000000L * setting_index + 1000L * lag + rep),
    pls = as.integer(seed + 60000000L + 10000000L * setting_index + 10000L * lag + rep),
    sc = as.integer(seed + 80000000L + 10000000L * setting_index + 10000L * lag + rep))
}

simulation_truth <- function(setting) {
  switch(setting, sim1 = list(main = c(2L, 3L, 4L, 5L),
    interaction = matrix(c(2L, 2L, 3L, 4L, 4L, 5L), ncol = 2L, byrow = TRUE)), sim2 = list(main = c(1L, 2L, 3L, 4L),
    interaction = matrix(c(1L, 1L, 2L, 3L, 3L, 4L), ncol = 2L, byrow = TRUE)), stop("Unknown setting: ", setting))
}

make_simulation_split <- function(cfg) {
  seeds <- simulation_task_seeds(cfg)
  if (cfg$setting == "sim1") {
    z <- generate_sim1_data(setting = 1L, Lag = cfg$lag,
      n_train = cfg$n_train, n_test = cfg$n_test, m = cfg$n_grid, sigma_y2 = cfg$sigma_y2, sigma_x2 = cfg$sigma_x2,
      seed = seeds$dgp, integration = "trapezoid")
    X_train <- z$Xobs[z$train_id,,, drop = FALSE]
    X_test <- z$Xobs[z$test_id,,, drop = FALSE]
    Y_train <- z$Yobs[z$train_id,, drop = FALSE]
    Y_test <- z$Yobs[z$test_id,, drop = FALSE]
    signal_test <- z$Ysignal[z$test_id,, drop = FALSE]
    signal_train <- z$Ysignal[z$train_id,, drop = FALSE]
    grid <- z$grid
    dgp_calibration <- NULL
  } else {

    calibration <- calibrate_sim2(n_cal = SIM2_DEFAULT_CALIBRATION_N, m_grid = cfg$n_grid,
      response_noise_var = cfg$sigma_y2, target_signal_snr = cfg$sim2_target_snr,
      target_interaction_main_ratio = cfg$sim2_interaction_main_ratio,
      seed = SIM2_DEFAULT_CALIBRATION_SEED, verbose = FALSE)
    z <- generate_sim2_data(setting = "sim2", Lag = cfg$lag,
      n_train = cfg$n_train, n_test = cfg$n_test, m_grid = cfg$n_grid,
      response_noise_var = cfg$sigma_y2, predictor_noise_var = cfg$sigma_x2,
      seed = seeds$dgp, calibration = calibration, keep_components = FALSE)
    # Frozen final response-noise protocol: redraw at dgp seed + 50000000L.
    # Retain the generator's earlier response draws: they precede predictor noise.
    set.seed(as.integer(seeds$dgp + 50000000L))
    X_train <- z$X_train
    X_test <- z$X_test
    Y_train <- z$signal_train + sqrt(cfg$sigma_y2) * matrix(rnorm(cfg$n_train * cfg$n_grid), cfg$n_train, cfg$n_grid)
    Y_test <- z$signal_test + sqrt(cfg$sigma_y2) * matrix(rnorm(cfg$n_test * cfg$n_grid), cfg$n_test, cfg$n_grid)
    signal_test <- z$signal_test
    signal_train <- z$signal_train
    grid <- z$s_grid
    dgp_calibration <- z$calibration
  }
  stopifnot(identical(as.integer(dim(X_train)), c(cfg$n_train, 5L, cfg$n_grid)),
    identical(as.integer(dim(Y_test)), c(cfg$n_test, cfg$n_grid)))
  dat <- prepare_functional_data(X_train = X_train, Y_train = Y_train, X_test = X_test, Y_test = Y_test,
    s_grid = grid, t_grid = grid, signal_test = signal_test, predictor_names = paste0("X", 1:5))
  dat$signal_train <- as.matrix(signal_train)
  folds <- make_cv_folds(cfg$n_train, cfg$inner_folds, seed = seeds$folds)
  list(dat = dat, folds = folds, seeds = seeds, truth = simulation_truth(cfg$setting),
    dgp_calibration = dgp_calibration, split_seed = seeds$dgp, fold_seed = seeds$folds,
    train = seq_len(cfg$n_train), test = seq_len(cfg$n_test))
}
