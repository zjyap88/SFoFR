# Independent model fits and temporary restart protection.
run_fingerprint <- function(root, config) {
  # Working files cannot be reused across incompatible source or settings.
  science <- config[c("methods", "simulation_settings", "lags", "applications",
    "n_replications", "n_splits", "variants", "architecture_workers", "save_fits", "keep_checkpoints")]
  if (length(temporal_scenarios(config))) {
    science$sapflow_scenarios <- config$sapflow_scenarios
    science$temporal_partitions <- config$temporal_partitions
  } else if (!"random_daily" %in% config$sapflow_scenarios) {
    science$sapflow_scenarios <- config$sapflow_scenarios
  }
  paths <- sort(list.files(root, pattern = "[.]R$", recursive = TRUE, full.names = TRUE))
  paths <- c(paths, file.path(root, "tasks", c("simulation_jobs.tsv", "application_jobs.tsv")),
    sort(list.files(file.path(root, "figure_support", "inputs"), full.names = TRUE)),
    sort(list.files(file.path(root, "figure_support", "anchors", "fits"), full.names = TRUE)))
  if (length(temporal_scenarios(config)))
    paths <- c(paths, sort(list.files(file.path(root, "tasks", "temporal"), full.names = TRUE)))
  packages <- check_scientific_packages(config)
  versions <- vapply(packages, function(package)
    as.character(utils::packageVersion(package)), character(1L))
  signature <- list(release = "SRFoFR_local_results_v2",
    files = substring(paths, nchar(root) + 2L),
    hashes = unname(tools::md5sum(paths)), config = science,
    R = R.version.string, packages = versions)
  if (anyNA(signature$hashes)) stop("Cannot fingerprint scientific input")
  file <- tempfile()
  on.exit(unlink(file), add = TRUE)
  dput(signature, file = file)
  list(id = unname(tools::md5sum(file)), signature = signature)
}

prepare_run <- function(root, config) {
  fingerprint <- run_fingerprint(root, config)
  parent <- path.expand(config$results_dir)
  dir.create(parent, recursive = TRUE, showWarnings = FALSE)
  parent <- normalizePath(parent, mustWork = TRUE)
  if (parent == root || startsWith(parent, paste0(root, "/")))
    stop("results_dir must be outside the source directory.")
  mode <- if (is_published_config(config)) "published" else "custom"
  output <- file.path(parent, paste0(mode, "-", fingerprint$id))
  dir.create(output, recursive = TRUE, showWarnings = FALSE)
  snapshot_file <- file.path(output, "run_snapshot.rds")
  tasks <- plan_tasks(root, config)
  if (dir.exists(file.path(output, ".initializing")))
    stop("Run initialization is already active or interrupted: ", output)
  if (file.exists(snapshot_file)) {
    snapshot <- readRDS(snapshot_file)
    if (!identical(snapshot$root, root) || !identical(snapshot$output, output))
      stop("Existing snapshot belongs to a different source/result path; use a fresh results_dir")
    if (!identical(snapshot$fingerprint, fingerprint) || !identical(snapshot$tasks, tasks))
      stop("Incompatible run snapshot; use a fresh results_dir")
    if (!file.exists(file.path(output, "task_plan.tsv")))
      stop("Snapshot has no committed plan; inspect initialization before resuming")
    recorded <- read.delim(file.path(output, "task_plan.tsv"), stringsAsFactors = FALSE)
    if (!identical(names(recorded), names(tasks)) ||
        !identical(lapply(recorded, as.character), lapply(tasks, as.character)))
      stop("Committed task plan differs from snapshot")
    return(list(root = root, config = config, tasks = tasks, output = output,
      snapshot_file = snapshot_file))
  }
  lock <- file.path(output, ".initializing")
  if (!dir.create(lock, showWarnings = FALSE))
    stop("Run initialization is already active; retry after it finishes: ", output)
  on.exit(unlink(lock, recursive = TRUE), add = TRUE)
  contents <- setdiff(list.files(output, all.files = TRUE), c(".", "..", ".initializing"))
  if (length(contents)) stop("Refusing an unmarked/nonempty results directory: ", output)
  snapshot <- list(root = root, output = output, config = config, tasks = tasks,
    fingerprint = fingerprint, mode = mode)
  temp <- tempfile(pattern = ".snapshot_", tmpdir = output)
  on.exit(unlink(temp), add = TRUE)
  saveRDS(snapshot, temp)
  plan_temp <- tempfile(pattern = ".plan_", tmpdir = output)
  on.exit(unlink(plan_temp), add = TRUE)
  write.table(tasks, plan_temp, sep = "\t", quote = FALSE, row.names = FALSE)
  if (!file.rename(plan_temp, file.path(output, "task_plan.tsv"))) stop("Cannot commit task plan")
  if (!file.rename(temp, snapshot_file)) stop("Cannot commit run snapshot")
  list(root = root, config = config, tasks = tasks, output = output,
    snapshot_file = snapshot_file)
}

read_run_snapshot <- function(path, root) {
  snapshot <- readRDS(path)
  if (!identical(snapshot$root, root))
    stop("Snapshot belongs to a different source directory; prepare a new run")
  current <- run_fingerprint(root, snapshot$config)
  if (!identical(snapshot$fingerprint, current))
    stop("Source, input, R or package versions changed since this run was prepared")
  snapshot
}

rscript_path <- function() {
  file.path(R.home("bin"), if (.Platform$OS.type == "windows") "Rscript.exe" else "Rscript")
}

run_task_process <- function(task, root, output, snapshot_file) {
  lock_parent <- file.path(output, ".task_locks")
  dir.create(lock_parent, recursive = TRUE, showWarnings = FALSE)
  lock <- file.path(lock_parent, paste(task$area, task$job_index, sep = "_"))
  if (!dir.create(lock, showWarnings = FALSE))
    stop("Task already running, or stale lock after interruption: ", lock)
  on.exit(unlink(lock, recursive = TRUE), add = TRUE)
  if ("scenario" %in% names(task) && task$scenario != "random_daily") {
    writeLines(c(paste0("host=", Sys.info()[["nodename"]]), paste0("pid=", Sys.getpid()),
      paste0("scenario=", task$scenario), paste0("execution_index=", task$execution_index)),
      file.path(lock, "owner.txt"))
  }
  log <- file.path(output, "logs", sprintf("%s_%05d.log", task$area, task$job_index))
  dir.create(dirname(log), recursive = TRUE, showWarnings = FALSE)
  vars <- c(
    SR_OUTPUT = file.path(output, task$area), SR_RUN_SNAPSHOT = snapshot_file,
    SR_EXECUTION_INDEX = as.character(task$execution_index),
    SAPFLOW_DATA_DIR = file.path(root, "figure_support", "inputs"),
    OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1", MKL_NUM_THREADS = "1",
    BLIS_NUM_THREADS = "1", VECLIB_MAXIMUM_THREADS = "1", NUMEXPR_NUM_THREADS = "1")
  environment <- paste0(names(vars), "=", vapply(vars, shQuote, character(1L), USE.NAMES = FALSE))
  previous <- getwd()
  on.exit(setwd(previous), add = TRUE)
  setwd(file.path(root, task$area))
  status <- tryCatch(system2(rscript_path(), "run.R", stdout = log, stderr = log,
    env = environment), error = function(error) {
    writeLines(conditionMessage(error), log)
    1L
  })
  identical(as.integer(status), 0L)
}


fit_progress_label <- function(task) {
  study <- switch(task$study, sim1_L2 = "Simulation 1 | Lag 2", sim1_L4 = "Simulation 1 | Lag 4",
    sim2_L2 = "Simulation 2 | Lag 2", sim2_L4 = "Simulation 2 | Lag 4",
    ocean = "Ocean", sapflow = "Sapflow", task$study)
  if (task$study == "sapflow") {
    scenario <- if ("scenario" %in% names(task)) task$scenario else "random_daily"
    study <- paste0(study, " (", gsub("_", " ", scenario), ")")
  }
  paste(study, paste(task$method, variant_label(task$variant)),
    paste(if (task$area == "simulations") "Replication" else "Split", task$unit), sep = " | ")
}

execute_experiments <- function(root, config, directory) {
  lock <- file.path(directory, ".run_lock")
  if (!dir.create(lock, showWarnings = FALSE))
    stop("Output is in use, or a run was interrupted. See README before removing a stale lock.")
  on.exit(unlink(lock, recursive = TRUE), add = TRUE)
  visible <- setdiff(list.files(directory, all.files = TRUE), c(".", "..", ".work", ".run_lock"))
  if (length(visible)) stop("Choose an empty output directory for a new run")
  existing_work <- list.files(config$results_dir, all.files = TRUE, no.. = TRUE, full.names = TRUE)
  fingerprint <- run_fingerprint(root, config)
  mode <- if (is_published_config(config)) "published" else "custom"
  expected_work <- file.path(config$results_dir, paste0(mode, "-", fingerprint$id))
  if (length(existing_work) && !identical(existing_work, expected_work))
    stop("Unfinished work belongs to another configuration. Choose a new output directory.")
  run <- prepare_run(root, config)
  run$fingerprint_id <- fingerprint$id
  jobs <- run$tasks
  cat("Number of model fits:", nrow(jobs), "\n")
  print(with(jobs, table(if ("scenario" %in% names(jobs))
    ifelse(scenario == "random_daily", study, scenario) else study, method)))
  jobs <- jobs[order(jobs$method != "PLS"),, drop = FALSE]
  tasks <- lapply(seq_len(nrow(jobs)), function(i) jobs[i,, drop = FALSE])
  workers <- min(config$workers, length(tasks))
  cat(sprintf("Fit workers: %d\nArchitecture workers: %d\nOutput directory: %s\n\n",
    workers, config$architecture_workers, directory))
  labels <- vapply(tasks, fit_progress_label, character(1L))
  start_message <- function(i) {
    cat(sprintf("[%d/%d] %s\n", i, length(tasks), labels[i]))
    flush.console()
  }
  end_message <- function(i, ok, seconds) {
    cat(sprintf("[%d/%d] %s (%.1f seconds)\n\n", i, length(tasks),
      if (ok) "Completed" else "Failed", seconds))
    flush.console()
  }
  if (workers == 1L) {
    for (i in seq_along(tasks)) {
      start_message(i)
      start <- Sys.time()
      ok <- run_task_process(tasks[[i]], root, run$output, run$snapshot_file)
      end_message(i, ok, as.numeric(difftime(Sys.time(), start, units = "secs")))
      if (!ok) stop("Model fit failed. Inspect logs in ", file.path(run$output, "logs"))
    }
  } else {
    # Workers write independent logs; the main session reports dispatch and batch completion.
    cluster <- parallel::makePSOCKcluster(workers)
    on.exit(parallel::stopCluster(cluster), add = TRUE, after = FALSE)
    parallel::clusterExport(cluster, "rscript_path", envir = environment(run_task_process))
    batches <- split(seq_along(tasks), ceiling(seq_along(tasks) / workers))
    for (batch in batches) {
      for (i in batch) start_message(i)
      start <- Sys.time()
      ok <- unlist(parallel::parLapplyLB(cluster, tasks[batch], run_task_process,
        root = root, output = run$output, snapshot_file = run$snapshot_file, chunk.size = 1L))
      seconds <- as.numeric(difftime(Sys.time(), start, units = "secs"))
      cat(sprintf("Batch completed: %d/%d successful (%.1f seconds)\n\n", sum(ok), length(batch), seconds))
      flush.console()
      if (!all(ok)) stop("Model fit failed. Inspect logs in ", file.path(run$output, "logs"))
    }
  }
  finalise_results(run, directory, config$save_fits, config$keep_checkpoints)
  unlink(config$results_dir, recursive = TRUE)
  if (dir.exists(config$results_dir)) warning("Results saved; unable to remove temporary working files")
  cat("All", nrow(jobs), "model fits completed.\nResults saved to:", directory, "\n")
  invisible(directory)
}
