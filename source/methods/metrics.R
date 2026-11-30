# Prediction errors and support recovery in the published units.

prediction_metrics <- function(pred, dat) {
  pred <- as.matrix(pred)
  target <- as.matrix(dat$Y_test)
  if (!identical(dim(pred), dim(target))) {
    stop("Predictions must have the same matrix dimensions as Y_test")
  }
  if (any(!is.finite(pred))) stop("Predictions contain non-finite values.")
  err <- target - pred
  mspe <- mean(err^2)
  metric <- c(MSPE = mspe, RMSPE = sqrt(mspe), MAE = mean(abs(err)))
  baseline <- matrix(colMeans(dat$Y_train), nrow = nrow(target), ncol = ncol(target), byrow = TRUE)
  den <- sum((target - baseline)^2)
  metric <- c(metric, R2pred = if (den > 0) 1 - sum(err^2) / den else NA_real_)
  if (!is.null(dat$signal_test)) {
    signal <- as.matrix(dat$signal_test)
    stopifnot(identical(dim(signal), dim(target)))
    metric <- c(metric, MSEE = mean((signal - pred)^2),
      realized_test_noise_MSPE = mean((target - signal)^2))
  }
  metric
}

support_recovery_metrics <- function(support, truth, p = 5L) {
  # Main and quadratic/interaction support are evaluated separately.
  out <- c(main_TP = NA_integer_, main_FP = NA_integer_, main_FN = NA_integer_,
    main_TN = NA_integer_, main_TPR = NA_real_, main_FPR = NA_real_,
    int_TP = NA_integer_, int_FP = NA_integer_, int_FN = NA_integer_,
    int_TN = NA_integer_, int_TPR = NA_real_, int_FPR = NA_real_, exact_support = NA_integer_)
  if (is.null(truth) || is.null(support)) return(out)
  a <- make_effect_support(support$main, support$interaction, p)
  b <- make_effect_support(truth$main, truth$interaction, p)
  mi <- sort(unique(as.integer(a$main)))
  mt <- sort(unique(as.integer(b$main)))
  interaction_pair_keys <- function(z) {
    if (is.null(z) || !nrow(z)) return(character(0))
    apply(as.matrix(z), 1L, function(row) paste(sort(as.integer(row)), collapse = "_"))
  }
  ia <- unique(interaction_pair_keys(a$interaction))
  it <- unique(interaction_pair_keys(b$interaction))
  out["main_TP"] <- length(intersect(mi, mt))
  out["main_FP"] <- length(setdiff(mi, mt))
  out["main_FN"] <- length(setdiff(mt, mi))
  out["main_TN"] <- p - out["main_TP"] - out["main_FP"] - out["main_FN"]
  out["main_TPR"] <- if (length(mt)) out["main_TP"] / length(mt) else NA_real_
  out["main_FPR"] <- if (p > length(mt)) out["main_FP"] / (p - length(mt)) else NA_real_
  q <- p * (p + 1L) / 2L
  out["int_TP"] <- length(intersect(ia, it))
  out["int_FP"] <- length(setdiff(ia, it))
  out["int_FN"] <- length(setdiff(it, ia))
  out["int_TN"] <- q - out["int_TP"] - out["int_FP"] - out["int_FN"]
  out["int_TPR"] <- if (length(it)) out["int_TP"] / length(it) else NA_real_
  out["int_FPR"] <- if (q > length(it)) out["int_FP"] / (q - length(it)) else NA_real_
  out["exact_support"] <- as.integer(setequal(mi, mt) && setequal(ia, it))
  out
}

support_result_labels <- function(support, p = 5L) {
  if (is.null(support)) return(c(selected_main = NA_character_, selected_interactions = NA_character_))
  s <- make_effect_support(support$main, support$interaction, p)
  join_support_labels <- function(x) if (length(x)) paste(x, collapse = "|") else "NONE"
  ints <- if (nrow(s$interaction)) apply(s$interaction, 1L, function(z) paste(as.integer(z), collapse = "x")) else character(0)
  c(selected_main = join_support_labels(s$main), selected_interactions = join_support_labels(ints))
}
