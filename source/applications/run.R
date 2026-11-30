#!/usr/bin/env Rscript
# Architecture, support and rank choices use only the training data.
options(stringsAsFactors = FALSE, warn = 1, width = 180)
Sys.setenv(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1", MKL_NUM_THREADS = "1",
  BLIS_NUM_THREADS = "1", VECLIB_MAXIMUM_THREADS = "1", NUMEXPR_NUM_THREADS = "1")
if (requireNamespace("RhpcBLASctl", quietly = TRUE)) {
  try(RhpcBLASctl::blas_set_num_threads(1L), silent = TRUE)
  try(RhpcBLASctl::omp_set_num_threads(1L), silent = TRUE)
}
source("../methods/load.R")
source("../experiments/protocol.R")
source("../experiments/data.R")
source("../experiments/checkpoints.R")
source("../experiments/tasks.R")
source("../experiments/execution.R")
root <- normalizePath("..", mustWork = TRUE)
snapshot_path <- Sys.getenv("SR_RUN_SNAPSHOT")
if (!nzchar(snapshot_path)) stop("Use the top-level run.R script")
snapshot <- read_run_snapshot(snapshot_path, root)
Sys.setenv(SR_SAVE_FITS = if (isTRUE(snapshot$config$save_fits)) "1" else "0")
packages <- check_scientific_packages(snapshot$config)
execution_index <- suppressWarnings(as.integer(Sys.getenv("SR_EXECUTION_INDEX")))
task <- snapshot$tasks[snapshot$tasks$execution_index == execution_index &
  snapshot$tasks$area == "applications",, drop = FALSE]
if (nrow(task) != 1L || anyNA(task)) stop("Task is absent from the run snapshot")
family <- task$method[[1L]]
index <- task$task_id[[1L]]
task_id <- index
study <- task$study[[1L]]
variant <- task$variant[[1L]]
scenario <- if ("scenario" %in% names(task)) task$scenario[[1L]] else "random_daily"
cfg <- make_experiment_config(study, index, task$unit[[1L]], snapshot$config, scenario)
if (scenario != "random_daily") cfg$scenario <- scenario
cfg$dataset <- cfg$study
cfg$sr$L_int_reference <- cfg$bases$interaction
cfg$run_id <- snapshot$fingerprint$id

inputs <- scientific_input_files(cfg)
if (length(inputs) && any(!file.exists(inputs))) stop("Missing sapflow data files")
signature <- scientific_source_signature(cfg, inputs, packages)
run_dir <- if (is.null(cfg$scenario))
  file.path(cfg$output_dir, study, sprintf("split_%03d", cfg$split), family, variant) else
  file.path(dirname(cfg$output_dir), "temporal", cfg$scenario, sprintf("split_%03d", cfg$split), family, variant)
dir.create(run_dir, recursive = TRUE, showWarnings = FALSE)
signature_file <- file.path(run_dir, "signature.txt")
if (file.exists(signature_file)) {
  previous <- paste(readLines(signature_file, warn = FALSE), collapse = "\n")
  if (!identical(previous, signature)) stop("Incompatible checkpoint signature in ", run_dir,
    "; use a new output directory instead of mixing protocols")
} else writeLines(signature, signature_file, useBytes = TRUE)
if (file.exists(file.path(run_dir, "final_result.csv")) &&
  file.exists(file.path(run_dir, "selected_fit.rds"))) {
  old <- tryCatch(readRDS(file.path(run_dir, "selected_fit.rds")), error = function(e) NULL)
  if (!is.null(old) && identical(old$source_signature, signature)) {
    cat(study, scenario, family, variant, "| Split", cfg$split, "already completed.\n")
    if (!isTRUE(snapshot$config$keep_checkpoints))
      unlink(file.path(run_dir, "checkpoints"), recursive = TRUE)
    quit(save = "no", status = 0L)
  }
}
cat("Running", study, scenario, family, variant, "| Split", cfg$split, "\n")
data <- read_application_data(cfg)
split <- make_application_split(data, cfg)
split$seeds <- list(dgp = split$split_seed, folds = split$fold_seed,
  pls = as.integer(split$model_seed + 600000L), sc = as.integer(split$model_seed + 800000L))
if (cfg$split > 100L) {
  split$seeds$sc <- extended_task_seed(cfg$study, cfg$split, "sc")
}
split$truth <- NULL
meta <- list(config = cfg, task = task, source_signature = signature,
  seeds = split$seeds, train_rows = split$train, test_rows = split$test,
  train_ids = data$id[split$train], test_ids = data$id[split$test], folds = split$folds,
  R = R.version.string,
  created = as.character(Sys.time()))
if (!is.null(cfg$scenario)) {
  meta$scenario <- cfg$scenario
  meta$excluded_rows <- split$excluded
  meta$excluded_ids <- data$id[split$excluded]
  meta$split_seed <- split$split_seed
  meta$fold_seed <- split$fold_seed
  meta$model_seed <- split$model_seed
}
save_checkpoint_atomic(meta, file.path(run_dir, "metadata.rds"))
architectures <- model_basis_candidates(cfg, family, variant)
workers <- if (family == "SC") 1L else min(nrow(architectures), architecture_worker_count(cfg))
cat("Candidate architectures:", nrow(architectures), "| Workers:", workers, "\n")

fit_architecture_checkpoint <- function(i) {
  arch <- architectures[i,, drop = FALSE]
  file <- file.path(run_dir, "checkpoints", sprintf("arch_%03d.rds", arch$arch_id))
  if (file.exists(file)) {
    z <- tryCatch(readRDS(file), error = function(e) NULL)
    if (is.null(z) || !identical(z$signature, signature))
      stop("Corrupted or incompatible architecture checkpoint: ", file)
    if (isTRUE(z$ok) || Sys.getenv("SR_RETRY_FAILED", "0") != "1") return(z)
  }
  start <- Sys.time()
  t0 <- proc.time()[3L]
  z <- tryCatch({
    if (family == "SR") {
      fit <- fit_sr_model(split$dat, split$folds, arch, variant,
        cfg$sr, truth = NULL, seed = as.integer(split$seeds$folds + 400000L))
      list(cv_mspe = fit$cv_mspe, pred = fit$pred, support = fit$support,
        lambda = fit$lambda, rho = fit$rho, path = fit$path, fitted_model = fit$fitted_model)
    } else if (family == "PLS") {
      cv <- cross_validate_pls_architecture(split$dat, arch, variant, cfg, split$seeds, truth = NULL)
      fit <- fit_pls_model(split$dat, split$folds, arch, variant, cfg,
        seed = as.integer(split$seeds$pls + 500000L), truth = NULL)
      c(list(cv_mspe = cv, pred = fit$pred, support = fit$support),
        fit[setdiff(names(fit), c("pred", "support"))])
    } else {
      fit <- fit_sc_model(split$dat, split$folds, variant, cfg, seed = split$seeds$sc, truth = NULL)
      list(cv_mspe = fit$cv_mspe, pred = fit$pred, support = fit$support, sc_ncomp = fit$ncomp, fitted_model = fit$fitted_model)
    }
  }, error = function(e) list(error = conditionMessage(e)))
  ok <- is.null(z$error) && (family == "SC" || (length(z$cv_mspe) == 1L && is.finite(z$cv_mspe)))
  if (!ok && is.null(z$error)) z$error <- "Non-finite training CV."
  result <- c(list(ok = ok, signature = signature, architecture = as.list(arch),
    started_at = as.character(start), ended_at = as.character(Sys.time()),
    elapsed_sec = unname(proc.time()[3L] - t0)), z)
  if (!ok) { result$cv_mspe <- Inf
    result$pred <- NULL }
  save_checkpoint_atomic(result, file)
  cat("Architecture", arch$label, if (ok) "completed" else paste("failed:", result$error),
    paste0("(", round(result$elapsed_sec, 1), " seconds)\n"))
  result
}

indices <- seq_len(nrow(architectures))
candidates <- if (workers > 1L && .Platform$OS.type != "windows")
parallel::mclapply(indices, fit_architecture_checkpoint, mc.cores = workers,
  mc.preschedule = FALSE, mc.set.seed = FALSE) else lapply(indices, fit_architecture_checkpoint)
if (any(vapply(candidates, inherits, logical(1L), "try-error")))
  stop("Uncaught architecture worker failure")
rows <- do.call(rbind, lapply(seq_along(candidates), function(i) {
  z <- candidates[[i]]
  data.frame(architecture = architectures$label[i], cv_mspe = z$cv_mspe,
    ok = isTRUE(z$ok), elapsed_sec = z$elapsed_sec,
    error = if (isTRUE(z$ok)) "" else z$error, stringsAsFactors = FALSE)
}))
valid <- which(vapply(candidates, function(z) isTRUE(z$ok), logical(1L)))
if (length(valid) != nrow(architectures)) stop("Architecture grid incomplete: ",
  length(valid), "/", nrow(architectures), " for ", study, " ", family, " ", variant)
selected <- if (family == "SC") valid[1L] else valid[which.min(rows$cv_mspe[valid])]
z <- candidates[[selected]]
z$metrics <- prediction_metrics(z$pred, split$dat)
result <- make_fit_record(z, cfg, family, variant, architectures[selected,, drop = FALSE], truth = NULL)
result$split <- cfg$split
result$n_train <- length(split$train)
result$n_test <- length(split$test)
result$n_predictors <- dim(split$dat$X_train)[2L]
result$split_seed <- split$split_seed
result$fold_seed <- split$fold_seed
result$pls_tuning_protocol <- if (family == "PLS") "halfsplit_rank_outer5CV_admissible_refit" else NA_character_
if (!is.null(cfg$scenario)) {
  totals <- temporal_error_totals(z$pred, split$dat$Y_test, split$dat$Y_train)
  result$scenario <- cfg$scenario
  result$n_excluded <- length(split$excluded)
  result$model_seed <- split$model_seed
  result$n_grid <- ncol(split$dat$Y_test)
  result$test_SSE <- totals[["test_SSE"]]
  result$training_mean_baseline_SSE <- totals[["training_mean_baseline_SSE"]]
}
write.csv(result, file.path(run_dir, "final_result.csv"), row.names = FALSE)
# Pointwise accuracy for integrated error profiles and representative plots.
err <- as.matrix(z$pred) - as.matrix(split$dat$Y_test)
tgrid <- split$dat$t_grid
pointwise <- data.frame(study = study, split = cfg$split, method = family, variant = variant,
  t_index = seq_along(tgrid), t = tgrid,
  MSE = colMeans(err^2), RMSE = sqrt(colMeans(err^2)), MAE = colMeans(abs(err)),
  bias = colMeans(err), stringsAsFactors = FALSE)
if (!is.null(cfg$scenario)) pointwise$scenario <- cfg$scenario
write.csv(pointwise, file.path(run_dir, "pointwise_test_metrics.csv"), row.names = FALSE)
save_checkpoint_atomic(list(selected_architecture = architectures[selected,, drop = FALSE],
  metrics = z$metrics, prediction = z$pred, observed = split$dat$Y_test,
  n_architectures = nrow(architectures),
  test_rows = split$test, test_ids = data$id[split$test], train_rows = split$train,
  grid = tgrid, support = z$support, training_cv = z$cv_mspe, fitted_model = z$fitted_model,
  source_signature = signature), file.path(run_dir, "selected_fit.rds"))
if (!isTRUE(snapshot$config$keep_checkpoints))
  unlink(file.path(run_dir, "checkpoints"), recursive = TRUE)
print(result, row.names = FALSE)
cat(study, scenario, family, variant, "| Split", cfg$split, "completed.\n")
