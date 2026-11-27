# PLS design, support screening, held-out rank selection and admissible refitting.

as_finite_matrix <- function(x, name = "matrix") {
  x <- as.matrix(x)
  storage.mode(x) <- "double"
  if (length(dim(x)) != 2L || any(!is.finite(x))) {
    stop(name, " must be a finite numeric matrix.", call. = FALSE)
  }
  x
}

as_finite_predictor_list <- function(X) {
  if (is.list(X)) {
    out <- lapply(seq_along(X), function(j) {
      as_finite_matrix(X[[j]], paste0("X[[", j, "]]"))
    })
    nr <- vapply(out, nrow, integer(1L))
    nc <- vapply(out, ncol, integer(1L))
    if (length(unique(nr)) != 1L || length(unique(nc)) != 1L) {
      stop("All predictor matrices must have common dimensions.", call. = FALSE)
    }
    return(out)
  }

  X <- as.array(X)
  storage.mode(X) <- "double"
  if (length(dim(X)) != 3L || any(!is.finite(X))) {
    stop("X must be a finite n x p x m array or a list of p matrices.", call. = FALSE)
  }
  lapply(seq_len(dim(X)[2L]), function(j) {
    matrix(X[, j,], nrow = dim(X)[1L], ncol = dim(X)[3L])
  })
}

normalize_pls_support <- function(main, interaction = NULL, p) {
  main <- sort(unique(as.integer(main)))
  main <- main[is.finite(main) & main >= 1L & main <= p]

  if (is.null(interaction) || length(interaction) == 0L) {
    interaction <- matrix(integer(0), ncol = 2L)
  } else {
    interaction <- matrix(as.integer(interaction), ncol = 2L)
    interaction <- interaction[complete.cases(interaction),, drop = FALSE]
    if (nrow(interaction) > 0L) {
      interaction <- t(apply(interaction, 1L, sort))
      interaction <- interaction[interaction[, 1L] >= 1L & interaction[, 2L] <= p,, drop = FALSE]
      interaction <- unique(interaction[order(interaction[, 1L], interaction[, 2L]),, drop = FALSE]
      )
    }
  }
  if (nrow(interaction) == 0L) {
    interaction <- matrix(integer(0), ncol = 2L)
  }
  colnames(interaction) <- c("a", "b")

  if (nrow(interaction) > 0L) {
    main <- sort(unique(c(main, as.integer(interaction))))
  }

  list(main = main, interaction = interaction, p = as.integer(p))
}

# PLS retains expm::sqrtm; SR uses an eigenvalue-based square root.
pls_gram_sqrt <- function(G) {
  G <- (as.matrix(G) + t(as.matrix(G))) / 2
  out <- expm::sqrtm(G)
  out <- Re(out)
  (out + t(out)) / 2
}

row_kronecker_product <- function(A, B) {
  A <- as_finite_matrix(A, "A")
  B <- as_finite_matrix(B, "B")
  if (nrow(A) != nrow(B)) {
    stop("A and B must have the same number of rows.", call. = FALSE)
  }
  n <- nrow(A)
  out <- matrix(NA_real_, nrow = n, ncol = ncol(A) * ncol(B))
  for (i in seq_len(n)) {
    out[i,] <- as.vector(kronecker(A[i,], B[i,]))
  }
  out
}

smooth_pls_coefficients <- function(M, grid, basis, label) {
  M <- as_finite_matrix(M, label)
  grid <- as.numeric(grid)
  if (ncol(M) != length(grid)) {
    stop(label, ": ncol does not match grid length.", call. = FALSE)
  }
  fit <- fda::smooth.basis(argvals = grid, y = t(M), fdParobj = basis)
  coef <- t(fit$fd$coefs)
  as_finite_matrix(coef, paste0(label, " coefficients"))
}

make_pls_design <- function(Y_train, X_train, X_test, main, interaction = NULL, L_main,
  L_int = L_main, L_y, s_grid = NULL, t_grid = NULL) {

  Y_train <- as_finite_matrix(Y_train, "Y_train")
  X_train <- as_finite_predictor_list(X_train)
  X_test <- as_finite_predictor_list(X_test)

  p <- length(X_train)
  if (length(X_test) != p) {
    stop("X_train and X_test must have the same number of predictors.", call. = FALSE)
  }
  if (any(vapply(X_train, nrow, integer(1L)) != nrow(Y_train))) {
    stop("Every training predictor must have nrow(Y_train) rows.", call. = FALSE)
  }

  m_s <- ncol(X_train[[1L]])
  m_t <- ncol(Y_train)
  if (is.null(s_grid)) s_grid <- seq(0, 1, length.out = m_s)
  if (is.null(t_grid)) t_grid <- seq(0, 1, length.out = m_t)
  s_grid <- as.numeric(s_grid)
  t_grid <- as.numeric(t_grid)

  L_main <- as.integer(L_main)[1L]
  L_int <- as.integer(L_int)[1L]
  L_y <- as.integer(L_y)[1L]
  if (L_main < 4L || L_int < 4L || L_y < 4L) {
    stop("Cubic B-spline basis counts must be at least four.", call. = FALSE)
  }

  support <- normalize_pls_support(main, interaction, p)
  if (length(support$main) == 0L) {
    stop("The fixed support must contain at least one main effect.", call. = FALSE)
  }

  basis_main <- fda::create.bspline.basis(c(0, 1), nbasis = L_main)
  basis_int <- fda::create.bspline.basis(c(0, 1), nbasis = L_int)
  basis_y <- fda::create.bspline.basis(c(0, 1), nbasis = L_y)

  B_y <- fda::eval.basis(t_grid, basis_y)
  S_main <- pls_gram_sqrt(fda::inprod(basis_main, basis_main))
  S_int <- pls_gram_sqrt(fda::inprod(basis_int, basis_int))
  S_y <- pls_gram_sqrt(fda::inprod(basis_y, basis_y))
  S_y_inv <- solve(S_y)

  X_main_train_coef <- lapply(seq_len(p), function(j) {
    smooth_pls_coefficients(X_train[[j]], s_grid, basis_main, paste0("X_train main predictor ", j))
  })
  X_main_test_coef <- lapply(seq_len(p), function(j) {
    smooth_pls_coefficients(X_test[[j]], s_grid, basis_main, paste0("X_test main predictor ", j))
  })

  U_main_train <- lapply(X_main_train_coef, function(A) A %*% S_main)
  U_main_test <- lapply(X_main_test_coef, function(A) A %*% S_main)

  train_blocks <- list()
  test_blocks <- list()
  block_names <- character(0)

  for (a in support$main) {
    train_blocks[[length(train_blocks) + 1L]] <- U_main_train[[a]]
    test_blocks[[length(test_blocks) + 1L]] <- U_main_test[[a]]
    block_names <- c(block_names, paste0("M", a))
  }

  if (nrow(support$interaction) > 0L) {
    X_int_train_coef <- lapply(seq_len(p), function(j) {
      smooth_pls_coefficients(X_train[[j]], s_grid, basis_int,
        paste0("X_train interaction predictor ", j))
    })
    X_int_test_coef <- lapply(seq_len(p), function(j) {
      smooth_pls_coefficients(X_test[[j]], s_grid, basis_int,
        paste0("X_test interaction predictor ", j))
    })
    U_int_train <- lapply(X_int_train_coef, function(A) A %*% S_int)
    U_int_test <- lapply(X_int_test_coef, function(A) A %*% S_int)

    for (r in seq_len(nrow(support$interaction))) {
      a <- support$interaction[r, 1L]
      b <- support$interaction[r, 2L]
      train_blocks[[length(train_blocks) + 1L]] <- row_kronecker_product(U_int_train[[a]], U_int_train[[b]])
      test_blocks[[length(test_blocks) + 1L]] <- row_kronecker_product(U_int_test[[a]], U_int_test[[b]])
      block_names <- c(block_names, paste0("I", a, "x", b))
    }
  }

  Z_train <- do.call(cbind, train_blocks)
  Z_test <- do.call(cbind, test_blocks)

  Y_coef <- smooth_pls_coefficients(Y_train, t_grid, basis_y, "Y_train")
  C_train <- Y_coef %*% S_y
  Y_smooth <- Y_coef %*% t(B_y)

  list(Z_train = as_finite_matrix(Z_train, "Z_train"),
    Z_test = as_finite_matrix(Z_test, "Z_test"), C_train = as_finite_matrix(C_train, "C_train"),
    Y_smooth = as_finite_matrix(Y_smooth, "Y_smooth"), B_y = B_y, S_y_inv = S_y_inv,
    support = support, block_names = block_names, L_main = L_main, L_int = L_int, L_y = L_y,
    predictor_dim = ncol(Z_train), n_train = nrow(Z_train), n_test = nrow(Z_test), s_grid = s_grid,
    t_grid = t_grid,
    coefficient_basis = if (save_native_fit()) list(basis_main = basis_main, basis_int = basis_int,
      basis_y = basis_y, S_main = S_main, S_int = S_int, S_y_inv = S_y_inv,
      block_names = block_names, s_grid = s_grid, t_grid = t_grid) else NULL)
}

extract_pls_intercept_coefficients <- function(fit, q) {
  B <- as.matrix(fit$reg.coefs)
  if (nrow(B) != q + 1L) {
    stop("Unexpected plsreg2 coefficient dimension: expected ", q + 1L,
      " rows but found ", nrow(B), ".", call. = FALSE)
  }
  # plsdepot::plsreg2 stores the intercept in the last row.  This
  # Move that intercept to the first row before augmented-design prediction.
  rbind(B[nrow(B),, drop = FALSE], B[- nrow(B),, drop = FALSE])
}

fit_pls_rank <- function(Z, C, ncomp) {
  Z <- as_finite_matrix(Z, "Z")
  C <- as_finite_matrix(C, "C")
  ncomp <- as.integer(ncomp)[1L]

  if (ncomp < 1L || ncomp > min(nrow(Z) - 1L, ncol(Z))) {
    stop("Requested PLS component count is not admissible.", call. = FALSE)
  }

  fit <- plsdepot::plsreg2(predictors = Z, responses = C, comps = ncomp, crosval = FALSE)
  coef_aug <- extract_pls_intercept_coefficients(fit, ncol(Z))
  list(fit = fit, coef_aug = coef_aug)
}

predict_pls_coefficients <- function(Z, coef_aug) {
  cbind(1, as_finite_matrix(Z, "Z prediction")) %*% as.matrix(coef_aug)
}

reconstruct_pls_curves <- function(C, design) {
  as.matrix(C) %*% design$S_y_inv %*% t(design$B_y)
}

fit_pls_support_and_rank <- function(dat, arch, variant, cfg, seed, truth = NULL) {
  set.seed(as.integer(seed))
  p <- dim(dat$X_train)[2L]
  kx <- as.integer(arch$K_x)
  ky <- as.integer(arch$K_y)

  if (variant == "main") {
    support <- main_effect_support(p)
  } else if (variant == "all") {
    support <- all_effect_support(p, allow_self = TRUE)
  } else if (variant == "oracle") {
    if (is.null(truth)) stop("Oracle PLS requires the true support")
    support <- make_effect_support(truth$main, truth$interaction, p)
  } else if (variant == "selected") {
    selector <- select_pls_effects(response = dat$Y_train,
      predictors_train = predictor_array_to_list(dat$X_train), nbf_x = kx, nbf_y = ky, verbose = FALSE)
    support <- make_effect_support(selector$selected_main_effects,
      selector$selected_interaction_effects, p)
  } else {
    stop("Unknown simulation PLS variant: ", variant)
  }

  design <- make_pls_design(Y_train = dat$Y_train, X_train = dat$X_train, X_test = dat$X_test,
    main = support$main, interaction = support$interaction, L_main = kx, L_int = kx, L_y = ky,
    s_grid = dat$s_grid, t_grid = dat$t_grid)

  split <- make_pls_rank_split(nrow(dat$Y_train), seed)
  tuning <- tune_pls_rank(design = design, component_grid = cfg$pls_components, split = split)
  refit <- refit_pls_admissible_rank(design = design, tuning = tuning,
    label = paste0("PLS_", variant, "_KX", kx, "_KY", ky))

  list(pred = as.matrix(refit$pred), ncomp = as.integer(refit$selected_rank), support = support,
    native_cv = as.numeric(refit$selected_cv),
    numerical_fallback = isTRUE(refit$numerical_admissibility_fallback),
    numerical_admissibility_reason = as.character(refit$numerical_admissibility_reason),
    nominal_ncomp = as.integer(refit$nominal_best_rank),
    rank_at_boundary = isTRUE(refit$selected_at_boundary),
    nominal_at_boundary = isTRUE(refit$nominal_at_boundary),
    nominal_refit_ok = isTRUE(refit$nominal_refit_ok), rank_validation_curve = tuning$curve,
    refit_attempts = refit$attempts,
    selector_screen_log = if (variant == "selected") selector$support_screen_log else data.frame(),
    selector_failed_screen_fits = if (variant == "selected")
    as.integer(selector$n_failed_screen_fits) else 0L,
    predictor_dim = as.integer(design$predictor_dim), fitted_model = refit$fitted_model)
}


fit_pls_model <- function(dat, folds, arch, variant, cfg, seed, truth = NULL) {
  if (isTRUE(cfg$is_sim)) {
    set.seed(seed)
    return(fit_pls_support_and_rank(dat, arch, variant, cfg, seed, truth))
  }
  fit_pls_support_and_rank(dat, arch, variant, cfg, seed, truth = NULL)
}

make_training_validation_split <- function(dat, train, val) {
  prepare_functional_data(X_train = dat$X_train[train,,, drop = FALSE],
    Y_train = dat$Y_train[train,, drop = FALSE], X_test = dat$X_train[val,,, drop = FALSE],
    Y_test = dat$Y_train[val,, drop = FALSE], s_grid = dat$s_grid, t_grid = dat$t_grid,
    predictor_names = dat$predictor_names)
}

# PLS architecture selection: explicitly refit each entire variant on inner training folds.

cross_validate_pls_architecture <- function(dat, arch, variant, cfg, seeds, truth = NULL) {
  k_outer <- cfg$pls_arch_cv_folds
  n <- nrow(dat$Y_train)
  if (k_outer < 2L || k_outer >= n) stop("Invalid PLS architecture CV folds")
  outer <- make_cv_folds(n, k_outer, seed = seeds$pls + 100000L)
  errors <- numeric(k_outer)
  for (k in seq_len(k_outer)) {
    val <- outer[[k]]
    tr <- setdiff(seq_len(n), val)
    z <- make_training_validation_split(dat, tr, val)
    inner_seed <- as.integer(seeds$folds + 200000L + k)
    inner_folds <- make_cv_folds(length(tr), cfg$inner_folds, seed = inner_seed)
    fit <- fit_pls_model(z, inner_folds, arch, variant, cfg,
      seed = as.integer(seeds$pls + 200000L + k), truth = truth)
    if (!identical(dim(fit$pred), dim(z$Y_test)))
      stop("PLS validation prediction dimensions do not match")
    errors[k] <- mean((fit$pred - z$Y_test)^2)
  }
  mean(errors)
}


collect_fit_memory <- function() {
  invisible(gc(full = TRUE, verbose = FALSE))
}

as_pls_screen_predictors <- function(X) {
  if (is.list(X)) {
    return(lapply(X, function(z) {
      as.matrix(z)
    }))
  } else {
    X <- as.array(X)
    return(lapply(seq_len(dim(X)[2L]), function(j) {
      matrix(X[, j,], nrow = dim(X)[1L])
    }))
  }
}

format_pls_support <- function(main, interaction) {
  if (length(main) > 0L) {
    main_txt <- paste(sort(unique(as.integer(main))), collapse = "|")
  } else {
    main_txt <- "NONE"
  }

  if (is.null(interaction) || length(interaction) == 0L) {
    int_txt <- "NONE"
  } else {
    A <- matrix(as.integer(interaction), ncol = 2L)
    if (nrow(A) > 0L) {
      A <- A[order(A[, 1L], A[, 2L]),, drop = FALSE]
      int_txt <- paste(paste0(A[, 1L], "x", A[, 2L]), collapse = "|")
    } else {
      int_txt <- "NONE"
    }
  }

  list(main = main_txt, interaction = int_txt)
}

make_pls_rank_split <- function(n, seed) {
  set.seed(as.integer(seed))
  tr <- sort(sample(seq_len(n), floor(n / 2), replace = FALSE))
  va <- setdiff(seq_len(n), tr)
  list(train = tr, valid = va)
}

reconstruct_pls_screen_curves <- function(Z_aug, coef_aug, S_y_inv, B_y) {
  C_hat <- as.matrix(Z_aug) %*% as.matrix(coef_aug)
  as.matrix(C_hat) %*% as.matrix(S_y_inv) %*% t(as.matrix(B_y))
}

fit_pls_screen_candidate <- function(Z_no_intercept, C, Z_aug, Y_target, ncomp, S_y_inv, B_y,
  label = "candidate") {
  Z_no_intercept <- as.matrix(Z_no_intercept)
  C <- as.matrix(C)
  Z_aug <- as.matrix(Z_aug)
  Y_target <- as.matrix(Y_target)
  ncomp <- as.integer(ncomp)[1L]

  max_h <- min(nrow(Z_no_intercept) - 1L, ncol(Z_no_intercept))
  if (!is.finite(max_h) || max_h < 1L) {
    return(list(ok = FALSE, mse = Inf, error = paste0(label, ": no admissible PLS components")))
  }
  h_use <- min(ncomp, max_h)

  ans <- tryCatch({
    fit <- plsdepot::plsreg2(predictors = Z_no_intercept, responses = C, comps = h_use,
      crosval = FALSE)
    coef_aug <- extract_pls_intercept_coefficients(fit, ncol(Z_no_intercept))
    Y_hat <- reconstruct_pls_screen_curves(Z_aug, coef_aug, S_y_inv, B_y)
    mse <- mean((Y_target - Y_hat)^2)
    if (!is.finite(mse)) {
      stop("non-finite support-screen MSE")
    }
    rm(fit, coef_aug, Y_hat)
    collect_fit_memory()
    list(ok = TRUE, mse = mse, error = "", ncomp = h_use)
  }, error = function(e) {
    list(ok = FALSE, mse = Inf, error = conditionMessage(e), ncomp = h_use)
  })

  ans
}

select_pls_effects <- function(response, predictors_train, nbf_x, nbf_y, verbose = FALSE) {
  response <- as.matrix(response)
  predictors_train <- as_pls_screen_predictors(predictors_train)
  np <- length(predictors_train)
  mtp <- seq(0, 1, length.out = ncol(response))

  basis_x <- fda::create.bspline.basis(c(0, 1), nbasis = nbf_x)
  basis_y <- fda::create.bspline.basis(c(0, 1), nbasis = nbf_y)
  B_y <- fda::eval.basis(mtp, basis_y)

  G_x <- fda::inprod(basis_x, basis_x)
  G_y <- fda::inprod(basis_y, basis_y)

  S_x <- pls_gram_sqrt(G_x)
  S_y <- pls_gram_sqrt(G_y)

  # qr.solve is used only as a numerical safeguard
  S_y_inv <- tryCatch(solve(S_y), error = function(e) {
    qr.solve(S_y, diag(nrow(S_y)), tol = 1e-12)
  })

  X_coef <- lapply(seq_len(np), function(j) {
    smooth_pls_coefficients(predictors_train[[j]], mtp, basis_x, paste0("PLS selector X", j))
  })

  Y_coef <- smooth_pls_coefficients(response, mtp, basis_y, "PLS selector Y")

  C <- Y_coef %*% S_y
  Y_smooth <- Y_coef %*% t(B_y)
  U <- lapply(X_coef, function(A) {
    as.matrix(A) %*% S_x
  })

  screen_log <- list()
  rr <- 1L

  score_pls_screen_design <- function(Z_aug, ncomp, stage, effect) {
    ans <- fit_pls_screen_candidate(Z_no_intercept = Z_aug[,- 1L, drop = FALSE], C = C,
      Z_aug = Z_aug, Y_target = Y_smooth, ncomp = ncomp, S_y_inv = S_y_inv, B_y = B_y,
      label = paste(stage, effect))
    if (isTRUE(ans$ok)) {
      mse_for_log <- ans$mse
    } else {
      mse_for_log <- NA_real_
    }
    screen_log[[rr]] <<- data.frame(stage = stage, effect = effect, ok = isTRUE(ans$ok),
      mse = mse_for_log, ncomp = ans$ncomp, error = ans$error, stringsAsFactors = FALSE)
    rr <<- rr + 1L
    ans$mse
  }

  # Native main-effect forward selector.
  error_main <- rep(Inf, np)
  for (j in seq_len(np)) {
    Z <- cbind(1, U[[j]])
    error_main[j] <- score_pls_screen_design(Z, 4L, "MAIN_ORDER", paste0("M", j))
    rm(Z)
  }

  if (!any(is.finite(error_main))) {
    stop("Robust PLS selector: all one-main models failed numerically.")
  }

  imp_var <- order(error_main)
  first <- imp_var[which.min(error_main[imp_var])]
  Z_main <- cbind(1, U[[first]])
  forward_error <- error_main[first]
  np_forw <- c(first, rep(NA_integer_, np - 1L))

  selected_main_screened <- first

  if (np >= 2L) {
    for (step in 2:np) {
      remaining <- imp_var[!(imp_var %in% selected_main_screened)]
      if (length(remaining) == 0L) {
        break
      }

      errs <- rep(Inf, length(remaining))
      for (k in seq_along(remaining)) {
        j <- remaining[k]
        Z_try <- cbind(Z_main, U[[j]])
        errs[k] <- score_pls_screen_design(Z_try, 4L, "MAIN_FORWARD", paste0("M", j))
        rm(Z_try)
      }

      if (!any(is.finite(errs))) {
        break
      }

      kbest <- which.min(errs)
      var_next <- remaining[kbest]
      err_next <- errs[kbest]
      selected_main_screened <- c(selected_main_screened, var_next)

      if (err_next < forward_error) {
        Z_main <- cbind(Z_main, U[[var_next]])
        forward_error <- err_next
        np_forw[step] <- var_next
      }
    }
  }

  selected_main <- sort(as.integer(np_forw[!is.na(np_forw)]))
  if (length(selected_main) == 0L) {
    stop("PLS selector selected no main effects.")
  }

  Z_main <- cbind(1, do.call(cbind, U[selected_main]))

  pairs <- do.call(rbind, lapply(seq_along(selected_main), function(ii) {
    a <- selected_main[ii]
    b <- selected_main[ii:length(selected_main)]
    cbind(a, b)
  }))
  pairs <- matrix(as.integer(pairs), ncol = 2L)

  int_blocks <- vector("list", nrow(pairs))
  for (r in seq_len(nrow(pairs))) {
    a <- pairs[r, 1L]
    b <- pairs[r, 2L]
    int_blocks[[r]] <- row_kronecker_product(U[[a]], U[[b]])
  }

  no_int <- nrow(pairs)
  error_int <- rep(Inf, no_int)
  if (no_int > 0L) {
    for (r in seq_len(no_int)) {
      Z_try <- cbind(Z_main, int_blocks[[r]])
      error_int[r] <- score_pls_screen_design(Z_try, 8L, "INT_ORDER",
        paste0("I", pairs[r, 1L], "x", pairs[r, 2L]))
      rm(Z_try)
    }
  }

  accepted_int <- integer(0)
  Z_current <- Z_main

  if (no_int > 0L && any(is.finite(error_int))) {
    int_var <- order(error_int)
    screened_int <- integer(0)

    for (step in seq_len(no_int)) {
      remaining <- int_var[!(int_var %in% screened_int)]
      if (length(remaining) == 0L) {
        break
      }

      errs <- rep(Inf, length(remaining))
      for (k in seq_along(remaining)) {
        r <- remaining[k]
        Z_try <- cbind(Z_current, int_blocks[[r]])
        errs[k] <- score_pls_screen_design(Z_try, 8L, "INT_FORWARD",
          paste0("I", pairs[r, 1L], "x", pairs[r, 2L]))
        rm(Z_try)
      }

      if (!any(is.finite(errs))) {
        break
      }

      kbest <- which.min(errs)
      int_next <- remaining[kbest]
      err_next <- errs[kbest]
      screened_int <- c(screened_int, int_next)

      if (err_next < forward_error) {
        Z_current <- cbind(Z_current, int_blocks[[int_next]])
        forward_error <- err_next
        accepted_int <- c(accepted_int, int_next)
      }
    }
  }

  if (length(accepted_int) > 0L) {
    selected_interaction <- pairs[sort(unique(accepted_int)),, drop = FALSE]
  } else {
    selected_interaction <- matrix(integer(0), nrow = 0L, ncol = 2L)
  }
  colnames(selected_interaction) <- c("var1", "var2")

  log_table <- if (length(screen_log) > 0L) {
    do.call(rbind, screen_log)
  } else {
    data.frame()
  }

  if (isTRUE(verbose)) {
    txt <- format_pls_support(selected_main, selected_interaction)
    cat("Selected main effects:", txt$main, "| Selected interaction effects:", txt$interaction, "\n")
  }

  if (nrow(log_table) > 0L) {
    n_failed_screen_fits <- sum(!log_table$ok)
  } else {
    n_failed_screen_fits <- 0L
  }

  out <- list(selected_main_effects = selected_main,
    selected_interaction_effects = selected_interaction, support_screen_log = log_table,
    n_failed_screen_fits = n_failed_screen_fits)

  rm(X_coef, Y_coef, C, Y_smooth, U, int_blocks, Z_main, Z_current, S_x, S_y, S_y_inv, B_y,
    screen_log)
  collect_fit_memory()

  out
}

tune_pls_rank <- function(design, component_grid, split) {
  candidate <- sort(unique(as.integer(component_grid)))
  max_h <- min(length(split$train) - 1L, design$predictor_dim)
  candidate <- candidate[candidate >= 1L & candidate <= max_h]

  if (length(candidate) == 0L) {
    stop("No admissible PLS PLS ranks for this support/design.")
  }

  rows <- vector("list", length(candidate))
  for (ii in seq_along(candidate)) {
    h <- candidate[ii]
    t0 <- proc.time()[3L]
    ans <- tryCatch({
      fit <- fit_pls_rank(design$Z_train[split$train,, drop = FALSE],
        design$C_train[split$train,, drop = FALSE], h)
      C_hat <- predict_pls_coefficients(design$Z_train[split$valid,, drop = FALSE], fit$coef_aug)
      Y_hat <- reconstruct_pls_curves(C_hat, design)
      mse <- mean((design$Y_smooth[split$valid,, drop = FALSE] - Y_hat)^2)
      if (!is.finite(mse)) {
        stop("non-finite validation MSE")
      }
      rm(fit, C_hat, Y_hat)
      collect_fit_memory()
      list(ok = TRUE, mse = mse, error = "")
    }, error = function(e) {
      list(ok = FALSE, mse = NA_real_, error = conditionMessage(e))
    })

    rows[[ii]] <- data.frame(ncomp = h, ok = isTRUE(ans$ok), validation_mse = ans$mse,
      elapsed_sec = unname(proc.time()[3L] - t0), error = ans$error, stringsAsFactors = FALSE)
    rm(ans)
    collect_fit_memory()
  }

  curve <- do.call(rbind, rows)
  good <- curve$ok & is.finite(curve$validation_mse)
  if (!any(good)) {
    stop("Every PLS PLS rank failed for this support/design.")
  }

  ord <- which(good)[order(curve$validation_mse[good], curve$ncomp[good])]
  list(curve = curve, ranked_rows = ord, nominal_best_rank = as.integer(curve$ncomp[ord[1L]]),
    nominal_best_cv = curve$validation_mse[ord[1L]],
    nominal_at_boundary = as.integer(curve$ncomp[ord[1L]]) == max(curve$ncomp[good]))
}

refit_pls_admissible_rank <- function(design, tuning, label = "PLS") {
  # Choose the smallest validation MSE among ranks that can be refit numerically.

  good_curve <- tuning$curve$ok & is.finite(tuning$curve$validation_mse)
  admissible_grid <- as.integer(tuning$curve$ncomp[good_curve])
  if (length(admissible_grid) == 0L) {
    stop(label, ": no validation-admissible PLS ranks.")
  }
  max_candidate_rank <- max(admissible_grid)

  attempts <- vector("list", length(tuning$ranked_rows))

  for (ii in seq_along(tuning$ranked_rows)) {
    row_id <- tuning$ranked_rows[ii]
    h <- as.integer(tuning$curve$ncomp[row_id])
    t0 <- proc.time()[3L]

    ans <- tryCatch({
      # Rank fitting uses crosval = FALSE; the enclosing training split selects rank.
      fit <- fit_pls_rank(design$Z_train, design$C_train, h)
      C_pred <- predict_pls_coefficients(design$Z_test, fit$coef_aug)
      pred <- reconstruct_pls_curves(C_pred, design)
      if (any(!is.finite(pred))) {
        stop("non-finite prediction")
      }
      fitted_model <- if (save_native_fit()) list(coef_aug = fit$coef_aug,
        basis = design$coefficient_basis, support = design$support, ncomp = h) else NULL
      rm(fit, C_pred)
      collect_fit_memory()
      list(ok = TRUE, pred = pred, error = "", fitted_model = fitted_model)
    }, error = function(e) {
      list(ok = FALSE, pred = NULL, error = conditionMessage(e))
    })

    attempts[[ii]] <- data.frame(attempt = ii, ncomp = h,
      validation_mse = tuning$curve$validation_mse[row_id], ok = isTRUE(ans$ok),
      elapsed_sec = unname(proc.time()[3L] - t0), error = ans$error, stringsAsFactors = FALSE)

    if (isTRUE(ans$ok)) {
      fallback_used <- ii > 1L
      if (isTRUE(fallback_used)) {
        fallback_reason <- attempts[[1L]]$error[1L]
      } else {
        fallback_reason <- ""
      }

      return(list(pred = ans$pred, selected_rank = h,
        selected_cv = tuning$curve$validation_mse[row_id],
        selected_at_boundary = h == max_candidate_rank,
        nominal_best_rank = as.integer(tuning$nominal_best_rank),
        nominal_best_cv = as.numeric(tuning$nominal_best_cv),
        nominal_at_boundary = isTRUE(tuning$nominal_at_boundary), nominal_refit_ok = ii == 1L,
        numerical_admissibility_fallback = fallback_used,
        numerical_admissibility_reason = fallback_reason,
        attempts = do.call(rbind, attempts[seq_len(ii)]), fitted_model = ans$fitted_model))
    }

    rm(ans)
    collect_fit_memory()
  }

  stop(label, ": PLS rank failed")
}
