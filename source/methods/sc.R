# SC package adaptation, supplied folds and model fitting.

predict_sc <- function(fit_sc, X_test, t_y_test = NULL) {
  X_test <- lapply(X_test, as_double_matrix)
  if (exists("pred.ff.interaction", where = asNamespace("FRegSigCom"), inherits = FALSE)) {
    fun <- get("pred.ff.interaction", envir = asNamespace("FRegSigCom"))
    fml <- names(formals(fun))
    args <- list()
    if ("fit.obj" %in% fml) args$fit.obj <- fit_sc
    if ("object" %in% fml) args$object <- fit_sc
    if ("fit" %in% fml) args$fit <- fit_sc
    if ("X.test" %in% fml) args$X.test <- X_test
    if ("X_test" %in% fml) args$X_test <- X_test
    if ("newdata" %in% fml) args$newdata <- X_test
    if (!is.null(t_y_test)) {
      if ("t.y.test" %in% fml) args$t.y.test <- t_y_test
      if ("t_y_test" %in% fml) args$t_y_test <- t_y_test
      if ("t.y" %in% fml) args$t.y <- t_y_test
    }
    return(as_double_matrix(do.call(fun, args), "SC prediction"))
  }
  as_double_matrix(stats::predict(fit_sc, newdata = X_test), "SC prediction")
}

# Temporarily supply exact training folds to FRegSigCom, restoring the binding on exit.
# The internal helper name is retained; the supplied folds need not be grouped.
with_sc_grouped_folds <- function(folds, expr) {
  ns <- asNamespace("FRegSigCom")
  binding_name <- "cv.folds"
  if (!exists(binding_name, envir = ns, inherits = FALSE)) {
    stop("FRegSigCom is incompatible with the published supplied-fold CV protocol: ",
      "its namespace does not expose cv.folds. Install and verify the ",
      "required compatible version; package-controlled folds are not an acceptable substitute.",
      call. = FALSE)
  }
  old_fun <- get(binding_name, envir = ns, inherits = FALSE)
  was_locked <- bindingIsLocked(binding_name, ns)
  replacement <- local({
    folds0 <- lapply(folds, as.integer)
    function(n, nfolds = 5) {
      if (length(folds0) != as.integer(nfolds)) stop("Requested nfolds does not match supplied folds.")
      used <- sort(unlist(folds0, use.names = FALSE))
      if (!identical(used, seq_len(as.integer(n)))) stop("Supplied folds do not partition 1:n exactly.")
      folds0
    }
  })
  if (was_locked) unlockBinding(binding_name, ns)
  assign(binding_name, replacement, envir = ns)
  if (was_locked) lockBinding(binding_name, ns)
  on.exit({
    if (bindingIsLocked(binding_name, ns)) unlockBinding(binding_name, ns)
    assign(binding_name, old_fun, envir = ns)
    if (was_locked) lockBinding(binding_name, ns)
  }, add = TRUE)
  force(expr)
}

fit_sc_package_variant <- function(dat, variant = c("main", "all", "stepwise"), folds = NULL,
  s_n_basis = 40L, t_n_basis = 40L, inter_n_basis = 20L, upper_comp = 8L, thresh = 0.01, K = 5L) {
  variant <- match.arg(variant)
  if (!requireNamespace("FRegSigCom", quietly = TRUE)) stop("FRegSigCom is required.", call. = FALSE)
  p <- dim(dat$X_train)[2L]
  xc <- list(train = predictor_array_to_list(dat$X_train), test = predictor_array_to_list(dat$X_test))
  tx <- rep(list(dat$s_grid), p)
  if (is.null(folds)) folds <- make_cv_folds(nrow(dat$Y_train), K = K, seed = 1L)
  t0 <- proc.time()[3L]
  fit_expr <- if (variant == "stepwise") {
    quote(FRegSigCom::step.ff.interaction(X = xc$train, Y = as_double_matrix(dat$Y_train), t.x = tx, t.y = dat$t_grid,
      s.n.basis = s_n_basis, t.n.basis = t_n_basis, inter.n.basis = inter_n_basis, basis.type.x = "Bspline", basis.type.y = "Bspline",
      adaptive = FALSE, K.cv = length(folds), upper.comp = upper_comp, thresh = thresh))
  } else {
    ints <- if (variant == "all") all_interaction_pairs(p, TRUE) else NULL
    substitute(FRegSigCom::cv.ff.interaction(X = xc$train, Y = as_double_matrix(dat$Y_train), t.x = tx, t.y = dat$t_grid,
      main.effect = seq_len(p), interaction.effect = INTS, adaptive = FALSE, s.n.basis = s_n_basis, t.n.basis = t_n_basis,
      inter.n.basis = inter_n_basis, basis.type.x = "Bspline", basis.type.y = "Bspline", K.cv = length(folds), upper.comp = upper_comp, thresh = thresh),
      list(INTS = ints))
  }
  fit <- with_sc_grouped_folds(folds, eval(fit_expr))
  pred <- predict_sc(fit, xc$test, dat$t_grid)
  ans <- list(method = "SC", variant = variant, pred = pred, fit = fit, elapsed_sec = unname(proc.time()[3L] - t0))
  class(ans) <- c("sc_fit", "functional_regression_fit")
  ans
}

fit_sc_model <- function(dat, folds, variant, cfg, seed, truth = NULL) {
  sc <- cfg$sc
  p <- dim(dat$X_train)[2L]
  set.seed(seed)
  if (variant != "oracle") {
    fit <- fit_sc_package_variant(dat = dat, variant = variant, folds = folds,
      s_n_basis = sc$s, t_n_basis = sc$t, inter_n_basis = sc$int, upper_comp = sc$upper_comp, thresh = sc$thresh,
      K = length(folds))
    support <- if (variant == "main") {
      main_effect_support(p)
    } else if (variant == "all") {
      all_effect_support(p, TRUE)
    } else {
      sm <- fit$fit$opt.main.effects
      si <- fit$fit$opt.interaction.effects
      if (is.null(sm)) stop("SC stepwise support cannot be recovered from native fit")
      make_effect_support(as.integer(sm), si, p)
    }
    opt_K <- find_nested_field(fit$fit, c("opt.K"))
    crit <- find_nested_field(fit$fit, c("min.error", "min_error", "cv.error", "cv_error"))
    return(list(pred = as.matrix(fit$pred), support = support,
      cv_mspe = if (length(crit)) as.numeric(crit[1L]) else NA_real_,
      ncomp = if (length(opt_K)) as.integer(opt_K[1L]) else NA_integer_,
      fitted_model = if (save_native_fit()) fit$fit else NULL))
  }
  if (is.null(truth)) stop("SC True requires the true support.")
  p <- dim(dat$X_train)[2L]
  Xtr <- predictor_array_to_list(dat$X_train)
  Xte <- predictor_array_to_list(dat$X_test)
  tx <- rep(list(dat$s_grid), p)
  fit <- with_sc_grouped_folds(folds, FRegSigCom::cv.ff.interaction(
    X = Xtr, Y = dat$Y_train, t.x = tx, t.y = dat$t_grid, main.effect = as.integer(truth$main),
    interaction.effect = matrix(as.integer(truth$interaction), ncol = 2L),
    adaptive = FALSE, s.n.basis = sc$s, t.n.basis = sc$t,
    inter.n.basis = sc$int, basis.type.x = "Bspline", basis.type.y = "Bspline",
    K.cv = length(folds), upper.comp = sc$upper_comp, thresh = sc$thresh))
  pred <- predict_sc(fit, Xte, dat$t_grid)
  opt_K <- find_nested_field(fit, c("opt.K"))
  crit <- find_nested_field(fit, c("min.error", "min_error", "cv.error", "cv_error"))
  list(pred = as.matrix(pred), support = make_effect_support(truth$main, truth$interaction, p),
    cv_mspe = if (length(crit)) as.numeric(crit[1L]) else NA_real_,
    ncomp = if (length(opt_K)) as.integer(opt_K[1L]) else NA_integer_,
    fitted_model = if (save_native_fit()) fit else NULL)
}
