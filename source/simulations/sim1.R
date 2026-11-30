# Simulation 1 uses coefficient family 1. Coefficient family 2 is kept for reference but not used.

stop_sim1 <- function(...) stop(paste0(...), call. = FALSE)
sim1_trapezoid_weights <- function(g) {
  if (length(g) < 2L || is.unsorted(g, strictly = TRUE)) stop_sim1("Bad grid")
  h <- diff(g)
  w <- c(h[1] / 2, if (length(h) > 1)(head(h,- 1) + tail(h,- 1)) / 2, tail(h, 1) / 2)
  w
}
sim1_quadrature_weights <- function(g, rule = "trapezoid") {
  if (rule == "trapezoid") return(sim1_trapezoid_weights(g))
  if (rule == "rectangle") return(rep((max(g) - min(g)) / length(g), length(g)))
  stop_sim1("integration must be trapezoid or rectangle")
}
sim1_true_support <- function(setting) {
  if (setting == 1L) return(list(main = c(2L, 3L, 4L, 5L),
    interaction = matrix(c(2, 2, 3, 4, 4, 5), byrow = TRUE, ncol = 2)))
  if (setting == 2L) return(list(main = c(1L, 2L, 4L, 5L),
    interaction = matrix(c(1, 1, 1, 2, 1, 5, 2, 4, 4, 5, 5, 5), byrow = TRUE, ncol = 2)))
  stop_sim1("Coefficient-family index must be 1 or 2; sim1 uses family 1")
}
sim1_main_coefficient <- function(setting, j, s, t) {
  if (!(j %in% sim1_true_support(setting)$main)) return(matrix(0, length(s), length(t)))
  if (setting == 1L) {
    if (j == 2L) return(outer(s, t, function(s, t) exp(- 3 * (s - 1)^2 - 5 * (t - .5)^2)))
    if (j == 3L) return(outer(s, t, function(s, t)
      exp(- 5 * (s - .5)^2 - 5 * (t - .5)^2) + 8 * exp(- 5 * (s - 1.5)^2 - 5 * (t - .5)^2)))
    if (j == 4L) return(outer(s, t, function(s, t) sin(1.5 * pi * s) * sin(pi * t)))
    if (j == 5L) return(outer(s, t, function(s, t) sqrt(s * t)))
  }
  if (j == 1L) return(outer(s, t, function(s, t) abs(s - 2 * t)^(2 / 3)))
  if (j == 2L) return(outer(s, t, function(s, t) 2 * log1p(s)^2 * sin(2 * pi * (t - .5))))
  if (j == 4L) return(outer(s, t, function(s, t)(cos(1 - s) + sqrt(t)) / 3))
  if (j == 5L) return(outer(s, t, function(s, t)(1 + s)^2 / (3 * (1 + t^2))))
  stop_sim1("Coefficient not found")
}
sim1_signal <- function(Xlatent, setting, grid, w) {
  n <- dim(Xlatent)[1]
  m <- length(grid)
  sup <- sim1_true_support(setting)
  t <- grid
  main <- list()
  inter <- list()
  integrate_predictor <- function(j, f) as.numeric(matrix(Xlatent[, j,], nrow = n, ncol = m) %*% (w * f(grid)))
  for (j in sup$main) {
    nm <- sprintf("M%d", j)
    xj <- matrix(Xlatent[, j,], nrow = n, ncol = m)
    main[[nm]] <- sweep(xj, 2, w, "*") %*% sim1_main_coefficient(setting, j, grid, t)
  }
  integrated_score <- function(j, f) integrate_predictor(j, f)
  constant_weight <- function(s) rep(1, length(s))
  linear_weight <- function(s) s
  if (setting == 1L) {
    inter$I22 <- outer(5 * integrated_score(2, linear_weight)^2, sqrt(t))
    inter$I34 <- outer(5 * integrated_score(3, function(s) cos(pi * s)) * integrated_score(4, function(s) sin(2 * pi * s)), cos(2 * pi * t))
    inter$I45 <- outer(.5 * integrated_score(4, exp) * integrated_score(5, function(s) exp(2 * s)), exp(- t))
  } else {
    inter$I11 <- outer(4 * integrated_score(1, linear_weight) * integrated_score(1, constant_weight), t^2)
    inter$I12 <- outer(.01 * (integrated_score(1, function(s) s^2) * integrated_score(2, constant_weight) - integrated_score(1, constant_weight) * integrated_score(2, function(s) s^3)), rep(1, m)) +
      outer(.01 * integrated_score(1, constant_weight) * integrated_score(2, constant_weight), t)
    inter$I15 <- outer(.01 * integrated_score(1, function(s) exp(2 * s)) * integrated_score(5, function(s) exp(- s)), exp(3 * t))
    inter$I24 <- outer(.01 * (2 * integrated_score(2, linear_weight) * integrated_score(4, constant_weight) - integrated_score(2, constant_weight) * integrated_score(4, linear_weight)), rep(1, m)) +
      outer(.03 * integrated_score(2, constant_weight) * integrated_score(4, constant_weight), t)
    inter$I45 <- outer(.01 * integrated_score(4, function(s) log1p(2 * s)) * integrated_score(5, constant_weight), 1 / (1 + t))
    inter$I55 <- outer(integrated_score(5, function(s) cos(pi * s))^2 - integrated_score(5, function(s) sin(pi * s))^2, rep(1, m)) +
      outer(3 * integrated_score(5, constant_weight)^2, sqrt(t))
  }
  ymain <- Reduce("+", main)
  yinter <- Reduce("+", inter)
  list(main = main, interaction = inter, main_total = ymain, interaction_total = yinter, signal = ymain + yinter)
}

# Independent samples and noise
generate_sim1_data <- function(setting, Lag, n_train = 100L, n_test = 200L,
  m = 100L, sigma_y2 = 4, sigma_x2 = 4, seed = 1L, integration = "trapezoid") {
  stopifnot(setting %in% c(1L, 2L), Lag %in% c(2L, 4L), n_train >= 1, n_test >= 1)
  set.seed(seed)
  grid <- seq(0, 1, length.out = m)
  w <- sim1_quadrature_weights(grid, integration)
  C <- exp(- 100 * (outer(grid, grid, "-"))^2)

  U <- chol(C + diag(1e-10, m))
  n <- n_train + n_test
  n_GP <- 5L + Lag
  V <- matrix(rnorm(n * n_GP * m), nrow = n * n_GP, ncol = m) %*% U
  V <- array(V, dim = c(n, n_GP, m))
  Xlatent <- array(0, c(n, 5L, m))
  for (j in 1:5) for (k in 0:Lag) {
    Xlatent[, j,] <- Xlatent[, j,] + matrix(V[, j + k,], nrow = n, ncol = m) / sqrt(Lag + 1)
  }
  signal_parts <- sim1_signal(Xlatent, setting, grid, w)
  # iid pointwise N(0,4) noise

  x_noise <- array(rnorm(n * 5L * m, sd = sqrt(sigma_x2)), c(n, 5L, m))
  eps <- matrix(rnorm(n * m, sd = sqrt(sigma_y2)), nrow = n, ncol = m)
  Xobs <- Xlatent + x_noise
  Yobs <- signal_parts$signal + eps
  list(setting = setting, Lag = Lag, grid = grid, w = w, seed = seed,
    train_id = seq_len(n_train), test_id = seq.int(n_train + 1L, n),
    Xlatent = Xlatent, Xobs = Xobs, x_noise = x_noise, Ysignal = signal_parts$signal, Yobs = Yobs, eps = eps,
    parts = signal_parts, support = sim1_true_support(setting),
    sigma_y2 = sigma_y2, sigma_x2 = sigma_x2, integration = integration)
}
