# SR dual-ridge kernels, penalty tuning, final fit and coefficient reconstruction.

fit_sr_design_blocks <- function(X_standardized, basis_main, basis_int, predictor_names = NULL,
  allow_self = SR_DEFAULT_ALLOW_SELF_INTERACTIONS) {
  X_standardized <- as_predictor_array(X_standardized)
  n <- dim(X_standardized)[1L]
  p <- dim(X_standardized)[2L]
  if (is.null(predictor_names) || length(predictor_names) != p) {
    predictor_names <- paste0("X", seq_len(p))
  }

  fine <- vector("list", p)
  coarse <- vector("list", p)
  fine_mean <- vector("list", p)
  coarse_mean <- vector("list", p)

  for (a in seq_len(p)) {
    Xa <- matrix(X_standardized[, a,], nrow = n)
    Ma <- gram_coordinates(Xa, basis_main, prefix = "M")
    Ua <- gram_coordinates(Xa, basis_int, prefix = "U")

    fine_mean[[a]] <- colMeans(Ma)
    coarse_mean[[a]] <- colMeans(Ua)
    fine[[a]] <- sweep(Ma, 2L, fine_mean[[a]], "-")
    coarse[[a]] <- sweep(Ua, 2L, coarse_mean[[a]], "-")
  }

  blocks <- list()
  block_type <- character(0)
  block_pair <- list()
  interaction_mean <- list()

  for (a in seq_len(p)) {
    nm <- paste0("MAIN_", a)
    blocks[[nm]] <- fine[[a]]
    block_type[nm] <- "main"
    block_pair[[nm]] <- c(a, NA_integer_)
  }

  for (a in seq_len(p)) {
    for (b in seq_len(p)) {
      ok <- if (isTRUE(allow_self)) a <= b else a < b
      if (!ok) next
      nm <- paste0("INT_", a, "_", b)
      Q <- make_interaction_block(coarse[[a]], coarse[[b]])
      interaction_mean[[nm]] <- colMeans(Q)
      blocks[[nm]] <- sweep(Q, 2L, interaction_mean[[nm]], "-")
      block_type[nm] <- "interaction"
      block_pair[[nm]] <- c(a, b)
    }
  }

  stats <- list(fine_mean = fine_mean, coarse_mean = coarse_mean,
    interaction_mean = interaction_mean, allow_self = isTRUE(allow_self))

  list(blocks = blocks, fine_coordinates = fine, coarse_coordinates = coarse, stats = stats,
    block_type = block_type, block_pair = block_pair, predictor_names = predictor_names,
    scaling = "none after Gram correction")
}

apply_sr_design_blocks <- function(X_standardized, basis_main, basis_int, stats,
  predictor_names = NULL) {
  X_standardized <- as_predictor_array(X_standardized)
  n <- dim(X_standardized)[1L]
  p <- dim(X_standardized)[2L]
  if (is.null(predictor_names) || length(predictor_names) != p) {
    predictor_names <- paste0("X", seq_len(p))
  }

  fine <- vector("list", p)
  coarse <- vector("list", p)
  for (a in seq_len(p)) {
    Xa <- matrix(X_standardized[, a,], nrow = n)
    Ma <- gram_coordinates(Xa, basis_main, prefix = "M")
    Ua <- gram_coordinates(Xa, basis_int, prefix = "U")
    fine[[a]] <- sweep(Ma, 2L, stats$fine_mean[[a]], "-")
    coarse[[a]] <- sweep(Ua, 2L, stats$coarse_mean[[a]], "-")
  }

  blocks <- list()
  block_type <- character(0)
  block_pair <- list()
  for (a in seq_len(p)) {
    nm <- paste0("MAIN_", a)
    blocks[[nm]] <- fine[[a]]
    block_type[nm] <- "main"
    block_pair[[nm]] <- c(a, NA_integer_)
  }
  for (a in seq_len(p)) {
    for (b in seq_len(p)) {
      ok <- if (isTRUE(stats$allow_self)) a <= b else a < b
      if (!ok) next
      nm <- paste0("INT_", a, "_", b)
      Q <- make_interaction_block(coarse[[a]], coarse[[b]])
      blocks[[nm]] <- sweep(Q, 2L, stats$interaction_mean[[nm]], "-")
      block_type[nm] <- "interaction"
      block_pair[[nm]] <- c(a, b)
    }
  }

  list(blocks = blocks, fine_coordinates = fine, coarse_coordinates = coarse, stats = stats,
    block_type = block_type, block_pair = block_pair, predictor_names = predictor_names,
    scaling = "none after Gram correction")
}

assemble_sr_design <- function(blocks, support, p) {
  names <- support_block_names(support, p)
  if (length(names) == 0L) {
    n <- nrow(blocks[[1L]])
    return(list(Z = matrix(0, n, 0L), block_names = character(0), slices = list()))
  }
  missing <- setdiff(names, names(blocks))
  if (length(missing) > 0L) stop_with_message("Missing block(s): ", paste(missing, collapse = ", "))
  mats <- blocks[names]
  dims <- vapply(mats, ncol, integer(1))
  Z <- do.call(cbind, mats)
  slices <- list()
  start <- 1L
  for (j in seq_along(names)) {
    slices[[names[j]]] <- start:(start + dims[j] - 1L)
    start <- start + dims[j]
  }
  list(Z = Z, block_names = names, slices = slices)
}

prepare_sr_fold <- function(X_fit, Y_fit, X_eval, Y_eval, s_grid, t_grid,
  basis_main, basis_int, basis_y, predictor_names,
  allow_self = SR_DEFAULT_ALLOW_SELF_INTERACTIONS) {
  X_fit <- as_predictor_array(X_fit)
  X_eval <- as_predictor_array(X_eval)
  Y_fit <- as_double_matrix(Y_fit, "Y_fit")
  Y_eval <- as_double_matrix(Y_eval, "Y_eval")

  x_prep <- estimate_predictor_scaling(X_fit, s_grid, center = TRUE, scale = TRUE)
  X_fit_std <- apply_predictor_scaling(X_fit, x_prep)
  X_eval_std <- apply_predictor_scaling(X_eval, x_prep)

  blocks_fit <- fit_sr_design_blocks(X_fit_std, basis_main, basis_int,
    predictor_names = predictor_names, allow_self = allow_self)
  blocks_eval <- apply_sr_design_blocks(X_eval_std, basis_main, basis_int,
    stats = blocks_fit$stats, predictor_names = predictor_names)

  Y_mean <- colMeans(Y_fit)
  Y_fit_centered <- sweep(Y_fit, 2L, Y_mean, "-")
  C_fit <- project_response_coordinates(Y_fit_centered, basis_y)

  list(x_preprocess = x_prep, blocks_fit = blocks_fit, blocks_eval = blocks_eval,
    Y_mean = Y_mean, C_fit = C_fit, Y_fit = Y_fit, Y_eval = Y_eval, basis_main = basis_main,
    basis_int = basis_int, basis_y = basis_y)
}

cache_sr_block_kernels <- function(blocks_fit, blocks_eval, block_type) {
  out <- list()
  for (nm in names(blocks_fit)) {
    Ztr <- blocks_fit[[nm]]
    Zev <- blocks_eval[[nm]]
    out[[nm]] <- list(type = unname(block_type[nm]), Ktt = tcrossprod(Ztr),
      Ket = tcrossprod(Zev, Ztr), ncol = ncol(Ztr))
  }
  out
}

cache_sr_resolution <- function(dat, folds, L_main, L_y, L_int, resolution_id,
  degree_x = SR_DEFAULT_DEGREE_X, degree_y = SR_DEFAULT_DEGREE_Y,
  allow_self = SR_DEFAULT_ALLOW_SELF_INTERACTIONS, verbose = FALSE) {
  p <- dim(dat$X_train)[2L]
  basis_main <- make_gram_bspline_basis(dat$s_grid, L_main, degree_x)
  basis_int <- make_gram_bspline_basis(dat$s_grid, L_int, degree_x)
  basis_y <- make_gram_bspline_basis(dat$t_grid, L_y, degree_y)

  fold_cache <- vector("list", length(folds))
  n <- nrow(dat$Y_train)
  for (ff in seq_along(folds)) {
    va <- folds[[ff]]
    tr <- setdiff(seq_len(n), va)
    split <- prepare_sr_fold(X_fit = dat$X_train[tr,,, drop = FALSE],
      Y_fit = dat$Y_train[tr,, drop = FALSE], X_eval = dat$X_train[va,,, drop = FALSE],
      Y_eval = dat$Y_train[va,, drop = FALSE], s_grid = dat$s_grid, t_grid = dat$t_grid,
      basis_main = basis_main, basis_int = basis_int, basis_y = basis_y,
      predictor_names = dat$predictor_names, allow_self = allow_self)
    fold_cache[[ff]] <- list(tr = tr, va = va, ntr = length(tr), nva = length(va),
      Ctr = split$C_fit, Yva = split$Y_eval, Y_mean = split$Y_mean, basis_y = basis_y,
      blocks = cache_sr_block_kernels(split$blocks_fit$blocks, split$blocks_eval$blocks,
      split$blocks_fit$block_type))
  }

  full <- prepare_sr_fold(X_fit = dat$X_train, Y_fit = dat$Y_train, X_eval = dat$X_test,
    Y_eval = dat$Y_test, s_grid = dat$s_grid, t_grid = dat$t_grid, basis_main = basis_main,
    basis_int = basis_int, basis_y = basis_y, predictor_names = dat$predictor_names,
    allow_self = allow_self)

  full_blocks <- cache_sr_block_kernels(full$blocks_fit$blocks, full$blocks_eval$blocks,
    full$blocks_fit$block_type)

  print_if_verbose(verbose, "Basis dimensions:", paste0("L_main = ", L_main,
    ", L_y = ", L_y, ", L_int = ", L_int))

  list(resolution_id = as.integer(resolution_id), L_main = as.integer(L_main),
    L_y = as.integer(L_y), L_int = as.integer(L_int), p = p, fold_cache = fold_cache, full = full,
    full_blocks = full_blocks, block_names = names(full_blocks))
}

cache_sr_basis_grid <- function(dat, p = dim(dat$X_train)[2L], folds = NULL,
  menu = SR_DEFAULT_RESOLUTION_MENU, K = SR_DEFAULT_K_CV, seed = 1L,
  degree_x = SR_DEFAULT_DEGREE_X, degree_y = SR_DEFAULT_DEGREE_Y,
  allow_self = SR_DEFAULT_ALLOW_SELF_INTERACTIONS, lambda_grid = SR_DEFAULT_LAMBDA_GRID,
  rho_grid = SR_DEFAULT_RHO_GRID, verbose = FALSE) {
  if (is.null(dat$s_grid)) dat$s_grid <- dat$grid
  if (is.null(dat$t_grid)) dat$t_grid <- if (!is.null(dat$grid)) dat$grid else seq(0, 1, length.out = ncol(dat$Y_train))
  if (is.null(dat$predictor_names)) dat$predictor_names <- paste0("X", seq_len(p))
  if (is.null(folds)) folds <- make_cv_folds(nrow(dat$Y_train), K = K, seed = seed)
  menu <- check_basis_menu(menu)

  caches <- vector("list", nrow(menu))
  for (ii in seq_len(nrow(menu))) {
    caches[[ii]] <- cache_sr_resolution(dat = dat, folds = folds, L_main = menu$L_main[ii],
      L_y = menu$L_y[ii], L_int = menu$L_int[ii], resolution_id = ii, degree_x = degree_x,
      degree_y = degree_y, allow_self = allow_self, verbose = verbose)
  }

  structure(list(method = "SR dual ridge", p = p, dat = dat, folds = folds, menu = menu,
    caches = caches, lambda_grid = sort(unique(as.numeric(lambda_grid))),
    rho_grid = sort(unique(as.numeric(rho_grid))), allow_self = isTRUE(allow_self),
    preprocessing = list(predictor_centering = "training mean function",
    predictor_scaling = "one training integrated RMS scale per predictor",
    coordinate_geometry = "Gram-corrected B-spline coordinates",
    main_centering = "training score-column means",
    interaction_centering = "training product-column means", post_projection_scaling = "none",
    curvature = "none", response = "training-mean centered and Gram-corrected")
  ), class = "sr_basis_cache")
}

empty_sr_kernel_sums <- function(n_eval, n_train) {
  list(A_tt = matrix(0, n_train, n_train), B_tt = matrix(0, n_train, n_train),
    A_et = matrix(0, n_eval, n_train), B_et = matrix(0, n_eval, n_train))
}

sum_sr_fold_kernels <- function(fold, support, p) {
  names <- support_block_names(support, p)
  out <- empty_sr_kernel_sums(fold$nva, fold$ntr)
  for (nm in names) {
    z <- fold$blocks[[nm]]
    if (is.null(z)) stop_with_message("Block ", nm, " is absent from fold cache.")
    if (identical(z$type, "main")) {
      out$A_tt <- out$A_tt + z$Ktt
      out$A_et <- out$A_et + z$Ket
    } else {
      out$B_tt <- out$B_tt + z$Ktt
      out$B_et <- out$B_et + z$Ket
    }
  }
  out
}

sum_sr_training_kernels <- function(cache, support, p) {
  names <- support_block_names(support, p)
  ntr <- nrow(cache$full$Y_fit)
  nev <- nrow(cache$full$Y_eval)
  out <- empty_sr_kernel_sums(nev, ntr)
  for (nm in names) {
    z <- cache$full_blocks[[nm]]
    if (is.null(z)) stop_with_message("Block ", nm, " is absent from full cache.")
    if (identical(z$type, "main")) {
      out$A_tt <- out$A_tt + z$Ktt
      out$A_et <- out$A_et + z$Ket
    } else {
      out$B_tt <- out$B_tt + z$Ktt
      out$B_et <- out$B_et + z$Ket
    }
  }
  out$block_names <- names
  out
}

tune_sr_penalties <- function(cache, support, p, lambda_grid, rho_grid) {
  support <- normalize_effect_support(support, p)
  has_interaction <- nrow(support$interaction) > 0L
  rho_use <- if (has_interaction) rho_grid else 1
  lambda_grid <- sort(unique(as.numeric(lambda_grid)))
  rho_use <- sort(unique(as.numeric(rho_use)))
  if (any(lambda_grid <= 0) || any(!is.finite(lambda_grid))) stop_with_message("lambda_grid must be positive and finite.")
  if (any(rho_use <= 0) || any(!is.finite(rho_use))) stop_with_message("rho_grid must be positive and finite.")

  nR <- length(rho_use)
  nL <- length(lambda_grid)
  nF <- length(cache$fold_cache)
  fold_loss <- array(NA_real_, dim = c(nR, nL, nF))

  for (ff in seq_along(cache$fold_cache)) {
    fc <- cache$fold_cache[[ff]]
    sums <- sum_sr_fold_kernels(fc, support, p)

    for (ri in seq_along(rho_use)) {
      rho0 <- rho_use[ri]
      Ktr <- symmetrize_matrix(sums$A_tt + sums$B_tt / rho0)
      Kev <- sums$A_et + sums$B_et / rho0

      ee <- eigen(Ktr, symmetric = TRUE)
      d <- pmax(ee$values, 0)
      U <- ee$vectors
      UC <- crossprod(U, fc$Ctr)
      KU <- Kev %*% U

      for (li in seq_along(lambda_grid)) {
        lambda0 <- lambda_grid[li]
        den <- pmax(d + fc$ntr * lambda0, SR_DEFAULT_NUMERIC_EPS)
        Cev <- KU %*% sweep(UC, 1L, den, "/")
        Yev_centered <- reconstruct_response_curves(Cev, fc$basis_y)
        Yhat <- sweep(Yev_centered, 2L, fc$Y_mean, "+")
        fold_loss[ri, li, ff] <- mean((fc$Yva - Yhat)^2)
      }
    }
  }

  rows <- list()
  rr <- 1L
  for (ri in seq_along(rho_use)) {
    for (li in seq_along(lambda_grid)) {
      x <- fold_loss[ri, li,]
      x <- x[is.finite(x)]
      if (length(x) == 0L) next
      rows[[rr]] <- data.frame(rho = if (has_interaction) rho_use[ri] else NA_real_,
        lambda_main = lambda_grid[li],
        lambda_int = if (has_interaction) lambda_grid[li] * rho_use[ri] else NA_real_,
        rank = NA_integer_,   # retained only as a compatibility field; no reduced-rank regression is fitted
        cv_mspe = mean(x), cv_se = if (length(x) > 1L) stats::sd(x) / sqrt(length(x)) else 0,
        stringsAsFactors = FALSE)
      rr <- rr + 1L
    }
  }

  if (length(rows) == 0L) stop_with_message("No finite dual-ridge CV values.")
  tab <- do.call(rbind, rows)
  # On numerical ties, prefer stronger interaction shrinkage and then stronger
  # overall shrinkage. Main-only supports have no meaningful rho.
  rho_order <- ifelse(is.finite(tab$rho), tab$rho, 1)
  tab <- tab[order(tab$cv_mspe,- rho_order,- tab$lambda_main),, drop = FALSE]
  rownames(tab) <- NULL
  list(best = tab[1L,, drop = FALSE], cv_table = tab, fold_loss = fold_loss)
}

refit_sr <- function(cache_grid, support, best, p = cache_grid$p) {
  support <- normalize_effect_support(support, p)
  rid <- as.integer(best$resolution_id[1L])
  cache <- cache_grid$caches[[rid]]
  full <- cache$full
  sums <- sum_sr_training_kernels(cache, support, p)

  has_interaction <- nrow(support$interaction) > 0L
  rho0 <- if (has_interaction) as.numeric(best$rho[1L]) else 1
  lambda0 <- as.numeric(best$lambda_main[1L])
  Ktr <- symmetrize_matrix(sums$A_tt + sums$B_tt / rho0)
  Kev <- sums$A_et + sums$B_et / rho0
  ntr <- nrow(Ktr)

  ee <- eigen(Ktr, symmetric = TRUE)
  d <- pmax(ee$values, 0)
  U <- ee$vectors
  den <- pmax(d + ntr * lambda0, SR_DEFAULT_NUMERIC_EPS)
  alpha <- U %*% sweep(crossprod(U, full$C_fit), 1L, den, "/")

  Ctest <- Kev %*% alpha
  Ytest_centered <- reconstruct_response_curves(Ctest, full$basis_y)
  Yhat <- sweep(Ytest_centered, 2L, full$Y_mean, "+")

  Ctrain <- Ktr %*% alpha
  Ytrain_centered <- reconstruct_response_curves(Ctrain, full$basis_y)
  fitted_train <- sweep(Ytrain_centered, 2L, full$Y_mean, "+")

  # Primal block coefficients are extracted for interpretation only.
  # Main blocks: Z_g' alpha.
  # Interaction blocks: Z_g' alpha / rho.
  coef_blocks <- list()
  selected_names <- support_block_names(support, p)
  for (nm in selected_names) {
    Zg <- full$blocks_fit$blocks[[nm]]
    if (grepl("^MAIN_", nm)) coef_blocks[[nm]] <- crossprod(Zg, alpha)
    else coef_blocks[[nm]] <- crossprod(Zg, alpha) / rho0
  }

  design <- assemble_sr_design(full$blocks_fit$blocks, support, p)

  structure(list(method = "SR dual ridge", support = support, best = best, Yhat = Yhat,
    fitted_train = fitted_train, Ctest = Ctest, alpha = alpha, coef_blocks = coef_blocks,
    block_names = selected_names, n_blocks = length(selected_names), raw_dim = ncol(design$Z),
    effective_df = sum(d / den), rho = if (has_interaction) rho0 else NA_real_,
    lambda_main = lambda0, lambda_int = if (has_interaction) lambda0 * rho0 else NA_real_,
    resolution_id = rid, L_main = cache$L_main, L_y = cache$L_y, L_int = cache$L_int, obj = full,
    cache = cache, preprocessing = cache_grid$preprocessing), class = "sr_fit")
}

reconstruct_sr_coefficients <- function(fit, original_predictor_units = TRUE,
  include_interactions = TRUE) {
  if (!inherits(fit, c("sr_fit", "polar_clean_fit"))) {
    if (!is.null(fit$fit) && inherits(fit$fit, c("sr_fit", "polar_clean_fit"))) fit <- fit$fit
    else stop_with_message("fit must be an sr_fit object or contain one in $fit.")
  }

  obj <- fit$obj
  Phi_main <- obj$basis_main$B %*% obj$basis_main$inv_sqrt_gram
  Phi_int <- obj$basis_int$B %*% obj$basis_int$inv_sqrt_gram
  response_map <- obj$basis_y$inv_sqrt_gram %*% t(obj$basis_y$B)
  xscale <- obj$x_preprocess$rms_scale

  main <- list()
  interaction <- list()

  for (nm in names(fit$coef_blocks)) {
    Bcoef <- fit$coef_blocks[[nm]]
    if (grepl("^MAIN_", nm)) {
      a <- as.integer(sub("^MAIN_", "", nm))
      surf <- Phi_main %*% Bcoef %*% response_map
      if (isTRUE(original_predictor_units)) surf <- surf / xscale[a]
      main[[nm]] <- surf
    } else if (isTRUE(include_interactions) && grepl("^INT_", nm)) {
      ab <- as.integer(strsplit(sub("^INT_", "", nm), "_", fixed = TRUE)[[1L]])
      a <- ab[1L]
      b <- ab[2L]
      coef_t <- Bcoef %*% response_map
      K <- ncol(Phi_int)
      mt <- ncol(coef_t)
      arr <- array(NA_real_, dim = c(nrow(Phi_int), nrow(Phi_int), mt))
      for (tt in seq_len(mt)) {
        A <- matrix(coef_t[, tt], nrow = K, ncol = K, byrow = TRUE)
        arr[,, tt] <- Phi_int %*% A %*% t(Phi_int)
      }
      if (isTRUE(original_predictor_units)) arr <- arr / (xscale[a] * xscale[b])
      interaction[[nm]] <- arr
    }
  }

  list(main = main, interaction = interaction, s_grid = obj$basis_main$grid,
    interaction_grid = obj$basis_int$grid, t_grid = obj$basis_y$grid,
    original_predictor_units = isTRUE(original_predictor_units))
}

screen_sr_support <- function(cache_grid, support, current_best, p = cache_grid$p,
  first_interaction_rho = SR_FIRST_INTERACTION_SCREEN_RHO) {
  support <- normalize_effect_support(support, p)

  rid <- as.integer(current_best$resolution_id[1L])

  if (!is.finite(rid) || rid < 1L || rid > length(cache_grid$caches)) {
    stop("Invalid SR resolution_id.", call. = FALSE)
  }

  lambda0 <- as.numeric(current_best$lambda_main[1L])

  if (!is.finite(lambda0) || lambda0 <= 0) {
    stop("Invalid SR lambda_main.", call. = FALSE)
  }

  has_candidate_interaction <- nrow(support$interaction) > 0L

  rho0 <- if (has_candidate_interaction) {
    current_rho <- as.numeric(current_best$rho[1L])

    if (is.finite(current_rho) && current_rho > 0) {
      current_rho
    } else {
      as.numeric(first_interaction_rho)[1L]
    }
  } else {
    1
  }

  ans <- tune_sr_penalties(cache = cache_grid$caches[[rid]], support = support, p = p,
    lambda_grid = lambda0, rho_grid = rho0)

  b0 <- ans$best
  b0$L_main <- cache_grid$caches[[rid]]$L_main
  b0$L_y <- cache_grid$caches[[rid]]$L_y
  b0$L_int <- cache_grid$caches[[rid]]$L_int
  b0$resolution_id <- rid

  list(best = b0, cv_table = ans$cv_table)
}

fit_sr_model <- function(dat, folds, arch, variant, control, truth = NULL, seed = 1L) {
  p <- dim(dat$X_train)[2L]
  li <- if (variant == "main") min(control$L_int_reference) else as.integer(arch$L_int)
  menu <- data.frame(L_main = as.integer(arch$L_main),
    L_int = as.integer(li), L_y = as.integer(arch$L_y))
  set.seed(seed)
  cache <- cache_sr_basis_grid(dat = dat, p = p, folds = folds, menu = menu, K = length(folds), seed = seed,
    allow_self = control$allow_self, lambda_grid = control$lambda_grid,
    rho_grid = if (variant == "main") 1 else control$rho_grid, verbose = FALSE)
  if (variant == "stepwise") {
    score_cache <- new.env(parent = emptyenv())
    score_sr_support <- function(support) {
      support <- normalize_effect_support(support, p)
      key <- effect_support_key(support, p)
      if (exists(key, envir = score_cache, inherits = FALSE))
        return(get(key, envir = score_cache, inherits = FALSE))
      z <- tryCatch(cross_validate_sr_support(cache, support, p), error = function(e) e)
      assign(key, z, envir = score_cache)
      z
    }
    z <- select_sr_effects(cache_grid = cache, score_support_full = score_sr_support,
      p = p, allow_self = control$allow_self, max_steps = control$max_steps,
      first_interaction_rho = control$first_interaction_rho,
      acceptance_tolerance = control$min_rel_improve, verbose = FALSE)
    return(list(pred = as.matrix(z$Yhat), cv_mspe = as.numeric(z$best$cv_mspe[1L]),
      support = z$support, lambda = as.numeric(z$best$lambda_main[1L]),
      rho = as.numeric(z$best$rho[1L]), path = z$path,
      fitted_model = if (save_native_fit()) compact_sr_fit(z$fit) else NULL))
  }
  support <- switch(variant, main = main_effect_support(p),
    all = all_effect_support(p, control$allow_self),
    oracle = make_effect_support(truth$main, truth$interaction, p),
    stop("Unknown SR variant: ", variant))
  cv <- cross_validate_sr_support(cache, support, p)
  fit <- refit_sr(cache, support, cv$best, p)
  list(pred = as.matrix(fit$Yhat), cv_mspe = as.numeric(cv$best$cv_mspe[1L]),
    support = support, lambda = as.numeric(cv$best$lambda_main[1L]),
    rho = if (variant == "main") NA_real_ else as.numeric(cv$best$rho[1L]), path = NULL,
    fitted_model = if (save_native_fit()) compact_sr_fit(fit) else NULL)
}


# Retain the coefficient representation without the training and CV caches.
compact_sr_fit <- function(fit) {
  result <- fit[c("coef_blocks", "support", "best", "lambda_main", "lambda_int",
    "rho", "L_main", "L_int", "L_y")]
  result$obj <- fit$obj[c("basis_main", "basis_int", "basis_y", "x_preprocess", "Y_mean")]
  structure(result, class = "sr_fit")
}
