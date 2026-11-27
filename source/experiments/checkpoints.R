# Atomic checkpoints, scientific source signatures and per-fit result records.
save_checkpoint_atomic <- function(object, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  temp <- tempfile(pattern = ".tmp_", tmpdir = dirname(path))
  on.exit(unlink(temp), add = TRUE)
  saveRDS(object, temp)
  if (!file.rename(temp, path)) stop("Cannot commit checkpoint: ", path)
  invisible(path)
}

scientific_source_signature <- function(cfg, inputs, packages) {
  root <- normalizePath("..", mustWork = TRUE)
  scientific_sources <- sort(list.files(root, pattern = "[.]R$", recursive = TRUE))
  source_paths <- file.path(root, scientific_sources)
  input_paths <- if (length(inputs)) normalizePath(inputs, mustWork = TRUE) else character()
  paths <- c(source_paths, input_paths)
  hashes <- unname(tools::md5sum(paths))
  logical_names <- c(scientific_sources, paste0("input/", basename(input_paths)))
  science <- cfg
  science$parallel <- NULL
  science$workers <- NULL
  science$reserve_main_cpu <- NULL
  science$output_dir <- NULL
  science$sapflow_dir <- NULL
  science$data_dir <- NULL
  versions <- vapply(packages, function(p) as.character(utils::packageVersion(p)), character(1L))
  paste(c("SRFoFR_reviewer_checkpoint_v1",
    paste(logical_names, hashes, sep = "="), R.version.string,
    paste(packages, versions, sep = "="), capture.output(dput(science))), collapse = "|")
}

scientific_input_files <- function(cfg) {
  if (cfg$is_sim) return(file.path(cfg$data_dir, if (cfg$setting == "sim1") "sim1.R" else "sim2.R"))
  if (cfg$study == "ocean") return(character())
  site <- cfg$sapflow$site
  inputs <- file.path(cfg$sapflow_dir, paste0(site, "_", c("env_data", "sapf_data"), ".csv"))
  if (!is.null(cfg$scenario)) inputs <- c(inputs, list.files("../tasks/temporal", full.names = TRUE))
  inputs
}

make_fit_record <- function(z, cfg, family, variant, arch, truth = NULL) {
  fields <- c("MSPE", "RMSPE", "MAE", "R2pred", "MSEE", "realized_test_noise_MSPE")
  met <- stats::setNames(rep(NA_real_, length(fields)), fields)
  if (isTRUE(z$ok)) met[names(z$metrics)] <- z$metrics
  sd <- support_recovery_metrics(z$support, truth, 5L)
  ss <- support_result_labels(z$support, 5L)
  base <- data.frame(study = cfg$study, setting = cfg$setting, Lag = cfg$lag,
    rep = cfg$rep, dgp_seed = if (cfg$is_sim) simulation_task_seeds(cfg)$dgp else NA_integer_,
    method = family, variant = variant, architecture = arch$label[1L],
    L_main = if (family == "SR") as.integer(arch$L_main) else NA_integer_,
    L_int = if (family == "SR") as.integer(arch$L_int) else NA_integer_,
    L_y = if (family == "SR") as.integer(arch$L_y) else NA_integer_,
    K_x = if (family == "PLS") as.integer(arch$K_x) else NA_integer_,
    K_y = if (family == "PLS") as.integer(arch$K_y) else NA_integer_,
    training_criterion = z$cv_mspe, lambda = if (!is.null(z$lambda)) z$lambda else NA_real_,
    rho = if (!is.null(z$rho)) z$rho else NA_real_,
    pls_ncomp = if (!is.null(z$ncomp)) z$ncomp else NA_integer_,
    pls_nominal_best_ncomp = if (!is.null(z$nominal_ncomp)) z$nominal_ncomp else NA_integer_,
    pls_rank_at_boundary = if (!is.null(z$rank_at_boundary)) z$rank_at_boundary else NA,
    pls_nominal_rank_at_boundary = if (!is.null(z$nominal_at_boundary)) z$nominal_at_boundary else NA,
    pls_nominal_refit_ok = if (!is.null(z$nominal_refit_ok)) z$nominal_refit_ok else NA,
    pls_rank_fallback_used = if (!is.null(z$numerical_fallback)) z$numerical_fallback else NA,
    pls_rank_fallback_reason = if (!is.null(z$numerical_admissibility_reason)) z$numerical_admissibility_reason else NA_character_,
    pls_screen_failed_fits = if (!is.null(z$selector_failed_screen_fits)) z$selector_failed_screen_fits else NA_integer_,
    predictor_dim = if (!is.null(z$predictor_dim)) z$predictor_dim else NA_integer_,
    sc_ncomp = if (!is.null(z$sc_ncomp)) z$sc_ncomp else NA_integer_,
    selected_main = unname(ss["selected_main"]),
    selected_interactions = unname(ss["selected_interactions"]), elapsed_sec = z$elapsed_sec,
    ok = isTRUE(z$ok), error = if (isTRUE(z$ok)) "" else z$error, stringsAsFactors = FALSE)
  cbind(base, as.data.frame(as.list(met), stringsAsFactors = FALSE),
    as.data.frame(as.list(sd), stringsAsFactors = FALSE))
}
