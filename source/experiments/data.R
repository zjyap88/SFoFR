# Ocean and strictly complete Sapflow curves, frozen splits and training folds.

load_ocean_data <- function() {
  if (!requireNamespace("FRegSigCom", quietly = TRUE)) stop("FRegSigCom is required for ocean data.", call. = FALSE)
  e <- new.env(parent = emptyenv())
  utils::data("ocean", package = "FRegSigCom", envir = e)
  ocean <- e$ocean
  Y <- as.matrix(ocean[[1L]])
  Xl <- lapply(ocean[2:5], as.matrix)
  n <- nrow(Y)
  p <- length(Xl)
  ms <- ncol(Xl[[1L]])
  X <- array(NA_real_, c(n, p, ms))
  for (a in seq_len(p)) X[, a,] <- Xl[[a]]
  list(X = X, Y = Y, s_grid = seq(0, 1, length.out = ms), t_grid = seq(0, 1, length.out = ncol(Y)),
    predictor_names = c("Potential density", "Temperature", "Oxygen", "Chloropigment"), id = seq_len(n))
}

# Ocean and AUS_WOM data preparation
read_application_data <- function(cfg) {
  if (cfg$dataset == "ocean") return(load_ocean_data())
  x <- cfg$sapflow
  env <- read.csv(file.path(cfg$sapflow_dir, paste0(x$site, "_env_data.csv")), check.names = FALSE)
  sap <- read.csv(file.path(cfg$sapflow_dir, paste0(x$site, "_sapf_data.csv")), check.names = FALSE)
  predictors <- unname(x$predictor_map)
  if (!all(c("solar_TIMESTAMP", predictors) %in% names(env))) stop("Environmental columns missing")
  if (!all(c("solar_TIMESTAMP", x$tree) %in% names(sap))) stop("Sapflow columns missing")
  all_trees <- setdiff(names(sap), c("TIMESTAMP", "solar_TIMESTAMP"))
  year <- sprintf("%04d", x$year)
  env <- env[substr(env$solar_TIMESTAMP, 1L, 4L) == year, c("solar_TIMESTAMP", predictors), drop = FALSE]
  sap <- sap[substr(sap$solar_TIMESTAMP, 1L, 4L) == year, c("solar_TIMESTAMP", all_trees), drop = FALSE]
  z <- merge(env, sap, by = "solar_TIMESTAMP", all = FALSE, sort = TRUE)
  z$date <- substr(z$solar_TIMESTAMP, 1L, 10L)
  dates <- sort(unique(z$date))
  # Require complete observations for all predictors and every tree at all daily slots.
  required <- c(predictors, all_trees)
  good <- vapply(dates, function(day) {
    d <- z[z$date == day,, drop = FALSE]
    nrow(d) == x$slots && !anyDuplicated(d$solar_TIMESTAMP) &&
      all(complete.cases(d[, required, drop = FALSE]))
  }, logical(1L))
  dates <- dates[good]
  n <- length(dates)
  if (n < 100L) stop("Too few strictly complete sapflow days: ", n)
  p <- length(predictors)
  X <- array(NA_real_, dim = c(n, p, x$slots))
  Y <- matrix(NA_real_, nrow = n, ncol = x$slots)
  for (i in seq_along(dates)) {
    d <- z[z$date == dates[i],, drop = FALSE]
    d <- d[order(d$solar_TIMESTAMP),, drop = FALSE]
    for (j in seq_len(p)) X[i, j,] <- as.numeric(d[[predictors[j]]])
    Y[i,] <- as.numeric(d[[x$tree]])
  }
  if (any(!is.finite(X)) || any(!is.finite(Y))) stop("Non-finite values in sapflow curves.")
  list(X = X, Y = Y, s_grid = seq(0, 1, length.out = x$slots), t_grid = seq(0, 1, length.out = x$slots),
    predictor_names = names(x$predictor_map), id = dates)
}

make_application_split <- function(data, cfg) {
  if (!is.null(cfg$scenario)) return(make_temporal_split(data, cfg))
  n <- nrow(data$Y)
  if (cfg$dataset == "ocean") {
    train_n <- cfg$ocean_train_n
    split_seed <- cfg$seed_ocean + cfg$split
    fold_seed <- cfg$seed_ocean + 1000L * cfg$split
    model_seed <- cfg$seed_ocean + 2000L * cfg$split
  } else {
    train_n <- floor(cfg$train_fraction * n)
    split_seed <- cfg$seed_sapflow + 100000L + cfg$split
    fold_seed <- cfg$seed_sapflow + 200000L + cfg$split
    model_seed <- cfg$seed_sapflow + 300000L + cfg$split
  }
  if (cfg$split > 100L) {
    split_seed <- extended_task_seed(cfg$study, cfg$split, "dgp")
    fold_seed <- extended_task_seed(cfg$study, cfg$split, "folds")
    model_seed <- extended_task_seed(cfg$study, cfg$split, "pls")
  }
  set.seed(split_seed)
  train <- sort(sample.int(n, train_n))
  test <- setdiff(seq_len(n), train)
  if (length(test) == 0L) stop("No held-out observations")
  if (cfg$dataset == "ocean") {
    folds <- make_cv_folds(train_n, K = cfg$inner_folds, seed = fold_seed)
  } else {
    set.seed(fold_seed)
    ids <- sample(rep(seq_len(cfg$inner_folds), length.out = train_n))
    folds <- lapply(seq_len(cfg$inner_folds), function(i) which(ids == i))
  }
  dat <- prepare_functional_data(X_train = data$X[train,,, drop = FALSE], Y_train = data$Y[train,, drop = FALSE],
    X_test = data$X[test,,, drop = FALSE], Y_test = data$Y[test,, drop = FALSE],
    s_grid = data$s_grid, t_grid = data$t_grid, train_id = train,
    test_id = test, predictor_names = data$predictor_names)
  list(dat = dat, folds = folds, train = train, test = test, model_seed = model_seed,
    split_seed = split_seed, fold_seed = fold_seed)
}

# Frozen calendar partitions. The row indices are tied to the original strictly
# complete daily curves, never to positions in a shortened or re-drawn calendar.
read_temporal_manifest <- function(root) {
  folder <- file.path(root, "tasks", "temporal")
  expected <- read.table(file.path(folder, "MD5SUMS"), stringsAsFactors = FALSE,
    col.names = c("hash", "filename"))
  files <- c("eligible_dates.csv", "date_roles.csv", "partition_manifest.csv", "buffered_monthly_inner_folds.csv")
  stopifnot(identical(expected$filename, files),
    identical(unname(tools::md5sum(file.path(folder, files))), expected$hash))
  read <- function(name) read.csv(file.path(folder, name), stringsAsFactors = FALSE)
  list(dates = read("eligible_dates.csv"), partitions = read("partition_manifest.csv"),
    roles = read("date_roles.csv"), monthly_folds = read("buffered_monthly_inner_folds.csv"))
}

make_temporal_split <- function(data, cfg, manifest = read_temporal_manifest("..")) {
  stopifnot(cfg$dataset == "sapflow", cfg$inner_folds == 5L,
    identical(dim(data$X), c(358L, 5L, 48L)), identical(dim(data$Y), c(358L, 48L)),
    identical(manifest$dates$row_index, seq_len(358L)),
    identical(as.character(data$id), manifest$dates$date))
  p <- manifest$partitions[manifest$partitions$scenario == cfg$scenario &
    manifest$partitions$split == cfg$split,, drop = FALSE]
  roles <- manifest$roles[manifest$roles$scenario == cfg$scenario &
    manifest$roles$split == cfg$split,, drop = FALSE]
  stopifnot(nrow(p) == 1L, identical(roles$row_index, seq_len(358L)),
    identical(roles$date, manifest$dates$date), all(roles$role %in% c("train", "test", "excluded")))
  train <- which(roles$role == "train")
  test <- which(roles$role == "test")
  excluded <- which(roles$role == "excluded")
  stopifnot(length(train) == p$n_train, length(test) == p$n_test,
    length(excluded) == p$n_excluded, length(train) >= 100L, length(test) >= 5L)
  dates <- as.Date(roles$date)
  separation <- min(abs(outer(as.integer(dates[train]), as.integer(dates[test]), "-")))
  stopifnot(separation == p$min_train_test_days,
    separation >= p$gap_calendar_days + 1L)
  split_seed <- as.integer(cfg$seed_sapflow + 100000L + cfg$split)
  fold_seed <- as.integer(cfg$seed_sapflow + 200000L + cfg$split)
  model_seed <- as.integer(cfg$seed_sapflow + 300000L + cfg$split)
  stopifnot(split_seed == p$split_seed, fold_seed == p$fold_seed, model_seed == p$model_seed)
  # Same random balanced inner allocation, on sorted outer-training rows only.
  set.seed(fold_seed)
  ids <- sample(rep(seq_len(cfg$inner_folds), length.out = length(train)))
  folds <- lapply(seq_len(cfg$inner_folds), function(i) which(ids == i))
  stopifnot(identical(sort(unlist(folds, use.names = FALSE)), seq_along(train)))
  if (cfg$scenario == "buffered_monthly") {
    f <- manifest$monthly_folds[manifest$monthly_folds$split == cfg$split,, drop = FALSE]
    stopifnot(identical(f$train_position, seq_along(train)),
      identical(f$original_row_index, train), identical(f$date, roles$date[train]),
      identical(f$inner_fold, ids), all(f$fold_seed == fold_seed))
  }
  dat <- prepare_functional_data(X_train = data$X[train,,, drop = FALSE],
    Y_train = data$Y[train,, drop = FALSE], X_test = data$X[test,,, drop = FALSE],
    Y_test = data$Y[test,, drop = FALSE], s_grid = data$s_grid, t_grid = data$t_grid,
    train_id = train, test_id = test, predictor_names = data$predictor_names)
  list(dat = dat, folds = folds, train = train, test = test, excluded = excluded,
    split_seed = split_seed, fold_seed = fold_seed, model_seed = model_seed)
}

# Sufficient statistics in original response units; use the outer training mean,
# not a pooled/global or test mean. Repeated test-day appearances are intentional.
temporal_error_totals <- function(prediction, observed, training) {
  prediction <- as.matrix(prediction)
  observed <- as.matrix(observed)
  training <- as.matrix(training)
  stopifnot(identical(dim(prediction), dim(observed)), ncol(observed) == 48L,
    ncol(training) == 48L, nrow(training) > 0L, nrow(observed) > 0L,
    all(is.finite(prediction)), all(is.finite(observed)), all(is.finite(training)))
  baseline <- matrix(colMeans(training), nrow = nrow(observed), ncol = 48L, byrow = TRUE)
  totals <- c(test_SSE = sum((prediction - observed)^2),
    training_mean_baseline_SSE = sum((observed - baseline)^2))
  stopifnot(all(is.finite(totals)), totals[2L] > 0)
  totals
}
