# Scientific identities are stored in each result row, not in a separate configuration file.
result_files <- c(simulations = "simulation_results.csv", ocean = "ocean_results.csv",
  sapflow = "sapflow_results.csv", temporal = "sapflow_temporal_results.csv")

read_result_csv <- function(path) {
  if (!file.exists(path)) return(NULL)
  read.csv(path, stringsAsFactors = FALSE, colClasses = c(selected_main = "character",
    selected_interactions = "character"))
}

read_raw_csv <- function(path) {
  read.csv(path, stringsAsFactors = FALSE, colClasses = "character", na.strings = character())
}

read_result_collection <- function(directory) {
  setNames(lapply(result_files, function(name) read_result_csv(file.path(directory, name))),
    names(result_files))
}

# Recover the selected experimental design from the rows for table aggregation.
infer_table_config <- function(records, directory) {
  sim <- records$simulations
  app <- rbind(records$ocean, records$sapflow)
  temporal <- records$temporal
  methods <- unique(c(sim$method, app$method, temporal$method))
  variants <- unique(variant_label(c(sim$variant, app$variant, temporal$variant)))
  scenarios <- unique(c(if (!is.null(records$sapflow)) "random_daily", temporal$scenario))
  if (!length(scenarios)) scenarios <- "random_daily"
  partitions <- if (is.null(temporal)) NULL else
    lapply(split(temporal$split, temporal$scenario), function(x) sort(unique(x)))
  check_run_config(list(methods = methods, variants = variants,
    simulation_settings = unique(as.character(sim$setting)), lags = unique(as.integer(sim$Lag)),
    applications = unique(c(as.character(app$study), as.character(temporal$study))),
    n_replications = if (is.null(sim)) 1L else max(sim$rep),
    n_splits = if (is.null(app)) 1L else max(app$split),
    sapflow_scenarios = scenarios, temporal_partitions = partitions,
    workers = 1L, architecture_workers = 1L, results_dir = directory))
}

validate_result_collection <- function(records, tasks, root) {
  daily <- if ("scenario" %in% names(tasks)) tasks$scenario == "random_daily" else rep(TRUE, nrow(tasks))
  sim_tasks <- tasks[tasks$area == "simulations",, drop = FALSE]
  app_tasks <- tasks[tasks$area == "applications" & daily,, drop = FALSE]
  temporal_tasks <- tasks[!daily,, drop = FALSE]
  validate_area <- function(rows, planned, simulation) {
    if (!nrow(planned) && is.null(rows)) return(NULL)
    if (is.null(rows)) stop("Missing result CSV for selected experiment")
    check_result_coverage(rows, planned, simulation)
  }
  sim <- validate_area(records$simulations, sim_tasks, TRUE)
  ocean <- validate_area(records$ocean, app_tasks[app_tasks$study == "ocean",, drop = FALSE], FALSE)
  sapflow <- validate_area(records$sapflow, app_tasks[app_tasks$study == "sapflow",, drop = FALSE], FALSE)
  temporal <- records$temporal
  if (nrow(temporal_tasks) || !is.null(temporal)) {
    if (is.null(temporal)) stop("Missing temporal results")
    key <- function(scenario, split, method, variant) paste(scenario, split, method, variant, sep = "|")
    actual <- key(temporal$scenario, temporal$split, temporal$method, temporal$variant)
    expected <- key(temporal_tasks$scenario, temporal_tasks$unit, temporal_tasks$method, temporal_tasks$variant)
    stopifnot(nrow(temporal) == nrow(temporal_tasks), !anyNA(actual), !anyDuplicated(actual),
      setequal(actual, expected), all(temporal$ok), all(temporal$study == "sapflow"), all(temporal$n_grid == 48L))
    parts <- read.csv(file.path(root, "tasks", "temporal", "partition_manifest.csv"), stringsAsFactors = FALSE)
    index <- match(paste(temporal$scenario, temporal$split), paste(parts$scenario, parts$split))
    stopifnot(!anyNA(index))
    for (field in c("n_train", "n_test", "n_excluded", "split_seed", "fold_seed", "model_seed"))
      stopifnot(all(temporal[[field]] == parts[[field]][index]))
    stopifnot(all(is.finite(temporal$test_SSE)), all(temporal$test_SSE >= 0),
      all(is.finite(temporal$training_mean_baseline_SSE)), all(temporal$training_mean_baseline_SSE > 0),
      all(temporal$n_test > 0), all(is.finite(temporal$MSPE)), all(is.finite(temporal$R2pred)))
    close <- function(x, y) all(abs(x - y) <= 1e-12 + 1e-12 * pmax(abs(x), abs(y)))
    stopifnot(close(temporal$MSPE, temporal$test_SSE / (48 * temporal$n_test)),
      close(temporal$R2pred, 1 - temporal$test_SSE / temporal$training_mean_baseline_SSE))
    temporal$variant <- variant_label(temporal$variant)
  }
  list(sim = sim, app = rbind(ocean, sapflow), temporal = temporal)
}

# Aggregate supplied and fresh results with the same arithmetic.
reconstruct_tables <- function(directory, root, destination, supplied = FALSE) {
  if (file.exists(destination)) stop("Choose a new table output directory")
  records <- read_result_collection(directory)
  config <- if (supplied) check_run_config(list(methods = c("SR", "SC", "PLS"),
    variants = c("Main", "All", "Select", "True"), simulation_settings = c("sim1", "sim2"),
    lags = c(2L, 4L), applications = c("ocean", "sapflow"), n_replications = 100L,
    n_splits = 100L, sapflow_scenarios = c("random_daily", names(temporal_partition_counts)),
    temporal_partitions = NULL, workers = 1L, architecture_workers = 1L,
    results_dir = destination)) else infer_table_config(records, directory)
  tasks <- plan_tasks(root, config)
  checked <- validate_result_collection(records, tasks, root)
  tables <- aggregate_manuscript_tables(checked$sim, checked$app, config)
  for (name in names(tables)) tables[[name]] <- order_publication_rows(tables[[name]], name)
  if (!is.null(checked$temporal))
    tables[["sapflow_temporal.csv"]] <- aggregate_temporal_table(checked$temporal, config)
  if (supplied) stopifnot(nrow(tasks) == 8670L, length(tables) == 6L,
    nrow(tables[["sapflow_temporal.csv"]]) == 36L)
  dir.create(destination, recursive = TRUE, showWarnings = FALSE)
  for (name in names(tables)) write.csv(tables[[name]], file.path(destination, name), row.names = FALSE)
  if ("sapflow_temporal.csv" %in% names(tables))
    write.csv(temporal_display_table(tables[["sapflow_temporal.csv"]]),
      file.path(destination, "sapflow_temporal_display.csv"), row.names = FALSE)
  invisible(tables)
}

fit_result_folder <- function(output, task) {
  if ("scenario" %in% names(task) && task$scenario != "random_daily")
    return(file.path(output, "temporal", task$scenario, sprintf("split_%03d", task$unit),
      task$method, task$variant))
  prefix <- if (task$area == "simulations") "rep" else "split"
  file.path(output, task$area, task$study, sprintf("%s_%03d", prefix, task$unit),
    task$method, task$variant)
}

# Consolidate only successful fits; workers never append to a shared CSV.
finalise_results <- function(run, directory, save_fits, keep_checkpoints) {
  tasks <- run$tasks
  output <- run$output
  stage <- tempfile("publication_", tmpdir = output)
  dir.create(stage)
  on.exit(unlink(stage, recursive = TRUE), add = TRUE)
  records <- setNames(vector("list", length(result_files)), names(result_files))
  points <- list(ocean = list(), sapflow = list())
  logs <- file(file.path(stage, "run.log"), open = "wt")
  tryCatch({
    for (i in seq_len(nrow(tasks))) {
      task <- tasks[i,, drop = FALSE]
      folder <- fit_result_folder(output, task)
      row <- read_result_csv(file.path(folder, "final_result.csv"))
      signature <- readLines(file.path(folder, "signature.txt"), warn = FALSE)
      fit <- readRDS(file.path(folder, "selected_fit.rds"))
      stopifnot(nrow(row) == 1L, isTRUE(row$ok),
        identical(fit$source_signature, paste(signature, collapse = "\n")),
        any(grepl(run$fingerprint_id, signature, fixed = TRUE)),
        row$study == task$study, row$method == task$method, row$variant == task$variant)
      temporal <- "scenario" %in% names(task) && task$scenario != "random_daily"
      group <- if (temporal) "temporal" else if (task$area == "simulations") "simulations" else task$study
      raw <- read_raw_csv(file.path(folder, "final_result.csv"))
      if (temporal) {
        raw$execution_index <- task$execution_index
        raw$job_index <- task$job_index
        stopifnot(length(fit$n_architectures) == 1L, fit$n_architectures > 0L)
        raw$n_architectures <- fit$n_architectures
      }
      records[[group]][[length(records[[group]]) + 1L]] <- raw
      if (task$area == "applications") {
        point <- read.csv(file.path(folder, "pointwise_test_metrics.csv"), stringsAsFactors = FALSE)
        stopifnot(nrow(point) == ncol(fit$prediction), all(point$study == task$study),
          all(point$split == task$unit), all(point$method == task$method),
          all(point$variant == task$variant), identical(as.integer(point$t_index), seq_len(nrow(point))),
          all(is.finite(point$MSE)), all(point$MSE >= 0))
        raw_point <- read_raw_csv(file.path(folder, "pointwise_test_metrics.csv"))
        if (task$study == "sapflow" && !temporal) raw_point$scenario <- "random_daily"
        if (temporal) stopifnot(all(point$scenario == task$scenario))
        points[[task$study]][[length(points[[task$study]]) + 1L]] <- raw_point
      }
      relative <- substring(folder, nchar(output) + 2L)
      if (save_fits) {
        if (is.null(fit$fitted_model)) stop("Native coefficient object missing: ", folder)
        destination <- file.path(stage, "fits", relative, "selected_fit.rds")
        dir.create(dirname(destination), recursive = TRUE, showWarnings = FALSE)
        if (!file.copy(file.path(folder, "selected_fit.rds"), destination)) stop("Cannot retain fit")
      }
      if (keep_checkpoints) {
        destination <- file.path(stage, "checkpoints", relative)
        dir.create(destination, recursive = TRUE, showWarnings = FALSE)
        files <- list.files(file.path(folder, "checkpoints"), full.names = TRUE)
        if (length(files) != fit$n_architectures || !all(file.copy(files, destination))) stop("Cannot retain checkpoints")
      }
      log <- file.path(output, "logs", sprintf("%s_%05d.log", task$area, task$job_index))
      writeLines(c(paste("---", relative, "---"), readLines(log, warn = FALSE), ""), logs)
    }
  }, finally = close(logs))
  records <- lapply(records, function(rows) if (length(rows)) do.call(rbind, rows) else NULL)
  for (name in names(records)) if (!is.null(records[[name]]))
    write.csv(records[[name]], file.path(stage, result_files[[name]]), row.names = FALSE)
  for (name in names(points)) if (length(points[[name]]))
    write.csv(do.call(rbind, points[[name]]), file.path(stage, paste0(name, "_pointwise.csv")), row.names = FALSE)
  # Check the written result collection before removing any working files.
  validate_result_collection(read_result_collection(stage), tasks, run$root)
  files <- list.files(stage, full.names = TRUE)
  destinations <- file.path(directory, basename(files))
  if (any(file.exists(destinations))) stop("Output already exists; choose a fresh directory")
  committed <- character()
  suspendInterrupts(tryCatch({
    for (i in seq_along(files)) {
      if (!file.rename(files[i], destinations[i])) stop("Cannot publish: ", destinations[i])
      committed <- c(committed, destinations[i])
    }
  }, error = function(e) {
    for (path in committed) file.rename(path, file.path(stage, basename(path)))
    stop(conditionMessage(e))
  }))
  invisible(destinations)
}
