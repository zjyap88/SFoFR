#!/usr/bin/env Rscript
options(stringsAsFactors = FALSE, warn = 1, width = 160)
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
source("../simulations/sim2.R")
source("../simulations/sim1.R")
source("../simulations/design.R")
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
  snapshot$tasks$area == "simulations",, drop = FALSE]
if (nrow(task) != 1L || anyNA(task)) stop("Task is absent from the run snapshot")
family <- task$method[[1L]]
index <- task$task_id[[1L]]
task_id <- index
study <- task$study[[1L]]
variant <- task$variant[[1L]]
cfg <- make_experiment_config(study, index, task$unit[[1L]], snapshot$config)
cfg$dataset <- cfg$study
cfg$sr$L_int_reference <- cfg$bases$interaction
cfg$run_id <- snapshot$fingerprint$id

inputs <- scientific_input_files(cfg)
if (length(inputs) && any(!file.exists(inputs))) {
  stop("Missing original input files: ", paste(inputs[!file.exists(inputs)], collapse = ", "))
}
signature <- scientific_source_signature(cfg, inputs, packages)
run_dir <- file.path(cfg$output_dir, cfg$study, sprintf("rep_%03d", cfg$rep), family, variant)
dir.create(run_dir, recursive = TRUE, showWarnings = FALSE)
signature_path <- file.path(run_dir, "signature.txt")
if (file.exists(signature_path)) {
  old <- readLines(signature_path, warn = FALSE)
  if (!identical(old, signature)) stop("Existing results have different code/data/config. ",
    "Set SR_OUTPUT to a new directory.")
} else writeLines(signature, signature_path)
if (cfg$is_sim && file.exists(file.path(run_dir, "final_result.csv")) &&
  file.exists(file.path(run_dir, "selected_fit.rds"))) {
  existing <- tryCatch(readRDS(file.path(run_dir, "selected_fit.rds")), error = function(e) NULL)
  if (!is.null(existing) && identical(existing$source_signature, signature)) {
    cat(cfg$study, family, variant, "| Replication", cfg$rep, "already completed.\n")
    if (!isTRUE(snapshot$config$keep_checkpoints))
      unlink(file.path(run_dir, "checkpoints"), recursive = TRUE)
    quit(save = "no", status = 0L)
  }
}

cat("Running", cfg$study, family, variant, "| Replication", cfg$rep, "\n")
split <- make_simulation_split(cfg)
if (cfg$is_sim && is.null(split$truth)) stop("Simulation truth missing")
meta <- list(config = cfg, task = task, source_signature = signature,
  dgp_calibration = split$dgp_calibration,
  seeds = split$seeds, train_rows = split$train, test_rows = split$test, folds = split$folds,
  R = R.version.string, created = as.character(Sys.time()))
save_checkpoint_atomic(meta, file.path(run_dir, "metadata.rds"))
architecture <- model_basis_candidates(cfg, family, variant)
cat("Candidate architectures:", nrow(architecture), "| Workers:",
  if (family == "SC") 1L else min(nrow(architecture), architecture_worker_count(cfg)), "\n")

fit_architecture_checkpoint <- function(i) {
  arch <- architecture[i,, drop = FALSE]
  file <- file.path(run_dir, "checkpoints", sprintf("arch_%03d.rds", arch$arch_id))
  if (file.exists(file)) {
    old <- tryCatch(readRDS(file), error = function(e) NULL)
    if (is.null(old) || !identical(old$signature, signature))
      stop("Unusable or incompatible checkpoint: ", file)
    if (isTRUE(old$ok) || Sys.getenv("SR_RETRY_FAILED", "0") != "1") return(old)
  }
  start <- Sys.time()
  time0 <- proc.time()[3L]
  z <- tryCatch({
    if (family == "SR") {
      fit <- fit_sr_model(split$dat, split$folds, arch, variant, cfg$sr, truth = split$truth,
        seed = as.integer(split$seeds$folds + 400000L))
      list(cv_mspe = fit$cv_mspe, pred = fit$pred, support = fit$support,
        lambda = fit$lambda, rho = fit$rho, path = fit$path, fitted_model = fit$fitted_model)
    } else if (family == "PLS") {
      cv <- cross_validate_pls_architecture(split$dat, arch, variant, cfg, split$seeds, truth = split$truth)

      fit <- fit_pls_model(split$dat, split$folds, arch, variant, cfg,
        seed = as.integer(split$seeds$pls + 500000L), truth = split$truth)
      c(list(cv_mspe = cv, pred = fit$pred, support = fit$support),
        fit[setdiff(names(fit), c("pred", "support"))])
    } else {
      fit <- fit_sc_model(split$dat, split$folds, variant, cfg, seed = split$seeds$sc, truth = split$truth)
      list(cv_mspe = fit$cv_mspe, pred = fit$pred, support = fit$support, sc_ncomp = fit$ncomp, fitted_model = fit$fitted_model)
    }
  }, error = function(e) list(error = conditionMessage(e)))
  success <- is.null(z$error) && (family == "SC" || (length(z$cv_mspe) == 1L && is.finite(z$cv_mspe)))
  if (!success && is.null(z$error)) z$error <- "Non-finite training CV."
  out <- c(list(ok = success, signature = signature, architecture = as.list(arch),
    started_at = as.character(start), ended_at = as.character(Sys.time()),
    elapsed_sec = unname(proc.time()[3L] - time0)), z)
  if (!success) {
    out$cv_mspe <- Inf
    out$pred <- NULL
  }
  save_checkpoint_atomic(out, file)
  cat("Architecture", arch$label, if (success) "completed" else paste("failed:", out$error),
    paste0("(", round(out$elapsed_sec, 1), " seconds)\n"))
  out
}

work <- seq_len(nrow(architecture))
workers <- if (family == "SC") 1L else min(length(work), architecture_worker_count(cfg))
if (workers > 1L && .Platform$OS.type != "windows") {
  candidates <- parallel::mclapply(work, fit_architecture_checkpoint, mc.cores = workers,
    mc.preschedule = FALSE, mc.set.seed = FALSE)
} else {
  candidates <- lapply(work, fit_architecture_checkpoint)
}
if (any(vapply(candidates, inherits, logical(1L), "try-error"))) {
  stop("Uncaught worker failure; inspect the task log and available memory")
}
rows <- do.call(rbind, lapply(seq_along(candidates), function(i) {
  z <- candidates[[i]]
  data.frame(architecture = architecture$label[i], cv_mspe = z$cv_mspe, ok = isTRUE(z$ok),
    elapsed_sec = z$elapsed_sec, error = if (isTRUE(z$ok)) "" else z$error, stringsAsFactors = FALSE)
}))
valid <- which(vapply(candidates, function(z) isTRUE(z$ok), logical(1L)))
if (!length(valid)) stop("All architectures failed for ", cfg$study, " ", family, " ", variant)
if (length(valid) != nrow(architecture)) {
  stop("Incomplete architecture grid: ", length(valid), "/", nrow(architecture),
    ". Fix failed fits and resubmit with SR_RETRY_FAILED=1")
}
# Selection based on training CV
selected <- if (family == "SC") valid[1L] else valid[which.min(rows$cv_mspe[valid])]
z <- candidates[[selected]]
z$metrics <- prediction_metrics(z$pred, split$dat)
result <- make_fit_record(z, cfg, family, variant, architecture[selected,, drop = FALSE],
  truth = split$truth)
write.csv(result, file.path(run_dir, "final_result.csv"), row.names = FALSE)
save_checkpoint_atomic(list(selected_architecture = architecture[selected,, drop = FALSE],
  metrics = z$metrics, prediction = z$pred, support = z$support,
  n_architectures = nrow(architecture),
  observed = split$dat$Y_test, fitted_model = z$fitted_model,
  rank_validation_curve = z$rank_validation_curve, refit_attempts = z$refit_attempts,
  selector_screen_log = z$selector_screen_log, training_cv = z$cv_mspe, source_signature = signature),
  file.path(run_dir, "selected_fit.rds"))
if (!isTRUE(snapshot$config$keep_checkpoints))
  unlink(file.path(run_dir, "checkpoints"), recursive = TRUE)
print(result, row.names = FALSE)
cat(cfg$study, family, variant, "| Replication", cfg$rep, "completed.\n")
