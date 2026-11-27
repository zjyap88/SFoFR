# Spline Gram geometry, functional scaling and interaction coordinates.

make_gram_bspline_basis <- function(grid, nbasis, degree = 3L,
  rangeval = range(grid), ridge = 1e-10) {
  grid <- as.numeric(grid)
  nbasis <- as.integer(nbasis)
  degree <- as.integer(degree)
  norder <- degree + 1L
  if (nbasis < norder) stop_with_message("nbasis must be at least degree + 1.")
  if (nbasis > length(grid) + degree - 1L) {
    stop_with_message("nbasis is too large for the supplied observation grid.")
  }

  basis_obj <- fda::create.bspline.basis(rangeval = rangeval, nbasis = nbasis, norder = norder)
  B <- as.matrix(fda::eval.basis(grid, basis_obj))
  G <- as.matrix(fda::inprod(basis_obj, basis_obj))

  list(basis_obj = basis_obj, grid = grid, rangeval = rangeval, nbasis = nbasis, degree = degree,
    norder = norder, B = B, gram = G, sqrt_gram = symmetric_matrix_sqrt(G),
    inv_sqrt_gram = symmetric_matrix_inverse_sqrt(G, ridge = ridge))
}

smooth_basis_coefficients <- function(curves, basis) {
  curves <- as_double_matrix(curves, "curves")
  coefs <- t(fda::smooth.basis(argvals = basis$grid, y = t(curves), fdParobj = basis$basis_obj
  )$fd$coefs)
  storage.mode(coefs) <- "double"
  coefs
}

gram_coordinates <- function(curves, basis, prefix = "U") {
  coefs <- smooth_basis_coefficients(curves, basis)
  U <- coefs %*% basis$sqrt_gram
  colnames(U) <- paste0(prefix, seq_len(ncol(U)))
  attr(U, "basis_coefficients") <- coefs
  U
}

project_response_coordinates <- function(Y_centered, basis_y) {
  coefs <- smooth_basis_coefficients(Y_centered, basis_y)
  C <- coefs %*% basis_y$sqrt_gram
  colnames(C) <- paste0("YC", seq_len(ncol(C)))
  C
}

reconstruct_response_curves <- function(C, basis_y) {
  C <- as_double_matrix(C, "response coordinates")
  coef <- C %*% basis_y$inv_sqrt_gram
  coef %*% t(basis_y$B)
}

estimate_predictor_scaling <- function(X_train, s_grid, center = TRUE, scale = TRUE,
  eps = SR_DEFAULT_NUMERIC_EPS) {
  X_train <- as_predictor_array(X_train)
  n <- dim(X_train)[1L]
  p <- dim(X_train)[2L]
  m <- dim(X_train)[3L]
  w <- trapezoid_weights(s_grid, normalize = TRUE)

  mean_function <- matrix(0, p, m)
  rms_scale <- rep(1, p)

  for (a in seq_len(p)) {
    Xa <- matrix(X_train[, a,], nrow = n)
    mu <- if (isTRUE(center)) colMeans(Xa) else rep(0, m)
    Xc <- sweep(Xa, 2L, mu, "-")
    sc <- if (isTRUE(scale)) {
      energy <- rowSums(sweep(Xc^2, 2L, w, "*"))
      sqrt(mean(energy))
    } else {
      1
    }
    if (!is.finite(sc) || sc <= eps) sc <- 1
    mean_function[a,] <- mu
    rms_scale[a] <- sc
  }

  list(mean_function = mean_function, rms_scale = rms_scale, weights_normalized = w,
    center = isTRUE(center), scale = isTRUE(scale),
    definition = "one integrated RMS scale per centered functional predictor")
}

apply_predictor_scaling <- function(X, prep) {
  X <- as_predictor_array(X)
  n <- dim(X)[1L]
  p <- dim(X)[2L]
  m <- dim(X)[3L]
  if (!all(dim(prep$mean_function) == c(p, m))) {
    stop_with_message("Predictor preprocessing statistics do not match X dimensions.")
  }
  out <- X
  for (a in seq_len(p)) {
    Xa <- matrix(X[, a,], nrow = n)
    Xa <- sweep(Xa, 2L, prep$mean_function[a,], "-")
    Xa <- Xa / prep$rms_scale[a]
    out[, a,] <- Xa
  }
  out
}

# Tensor columns follow the existing outer-a/inner-b loop order.
make_interaction_block <- function(Ua, Ub) {
  Ua <- as_double_matrix(Ua, "Ua")
  Ub <- as_double_matrix(Ub, "Ub")
  if (nrow(Ua) != nrow(Ub)) stop_with_message("Interaction score matrices have different n.")
  n <- nrow(Ua)
  Ka <- ncol(Ua)
  Kb <- ncol(Ub)
  Z <- matrix(NA_real_, n, Ka * Kb)
  cc <- 1L
  for (k in seq_len(Ka)) {
    for (l in seq_len(Kb)) {
      Z[, cc] <- Ua[, k] * Ub[, l]
      cc <- cc + 1L
    }
  }
  colnames(Z) <- unlist(lapply(seq_len(Ka), function(k) {
    paste(colnames(Ua)[k], colnames(Ub), sep = ":")
  }), use.names = FALSE)
  Z
}
