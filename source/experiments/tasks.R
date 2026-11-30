# Fixed temporal designs are independent of n_splits and of method selection.
temporal_partition_counts <- c(multiple_weekly = 100L, multiple_monthly = 66L,
  buffered_weekly = 52L, buffered_monthly = 12L)

temporal_scenarios <- function(config) {
  intersect(names(temporal_partition_counts), config$sapflow_scenarios)
}

check_run_config <- function(config) {
  choices <- list(methods = c("SR", "SC", "PLS"),
    simulation_settings = c("sim1", "sim2"),
    lags = c(2L, 4L), applications = c("ocean", "sapflow"))
  for (field in names(choices)) {
    values <- config[[field]]
    if (anyNA(values) || anyDuplicated(values) || !all(values %in% choices[[field]]))
      stop("Invalid or repeated values in config: ", field)
    config[[field]] <- choices[[field]][choices[[field]] %in% values]
  }
  if (is.null(config$sapflow_scenarios)) config$sapflow_scenarios <- "random_daily"
  scenarios <- c("random_daily", names(temporal_partition_counts))
  selected <- config$sapflow_scenarios
  if (!is.character(selected) || anyNA(selected) || anyDuplicated(selected) ||
      !all(selected %in% scenarios)) stop("Invalid sapflow_scenarios")
  config$sapflow_scenarios <- scenarios[scenarios %in% selected]
  if ("sapflow" %in% config$applications && !length(selected)) stop("Select a Sapflow scenario")
  if (!"sapflow" %in% config$applications && length(temporal_scenarios(config)))
    stop("Temporal scenarios require applications containing sapflow")
  subset <- config$temporal_partitions
  if (!is.null(subset)) {
    if (!is.list(subset) || is.null(names(subset)) || anyDuplicated(names(subset)) ||
        !setequal(names(subset), temporal_scenarios(config)))
      stop("temporal_partitions must name every selected temporal scenario")
    for (scenario in names(subset)) {
      units <- subset[[scenario]]
      if (!is.numeric(units) || !length(units) || anyNA(units) ||
          anyDuplicated(units) || !all(units %in% seq_len(temporal_partition_counts[[scenario]])))
        stop("Invalid temporal partition indices: ", scenario)
      subset[[scenario]] <- sort(as.integer(units))
    }
    config$temporal_partitions <- subset[temporal_scenarios(config)]
  }
  if (is.null(config$variants)) config$variants <- c("Main", "All", "Select", "True")
  allowed_variants <- c("Main", "All", "Select", "True")
  if (!is.character(config$variants) || !length(config$variants) || anyNA(config$variants) ||
      anyDuplicated(config$variants) || !all(config$variants %in% allowed_variants))
    stop("Choose Main, All, Select or True in variants")
  config$variants <- allowed_variants[allowed_variants %in% config$variants]
  if (length(config$applications) && !any(config$variants %in% allowed_variants[1:3]))
    stop("Applications require at least one of Main, All or Select; True is simulation-only")
  if (is.null(config$architecture_workers)) config$architecture_workers <- 1L
  if (!length(config$methods)) stop("Select at least one method")
  if (length(config$simulation_settings) && !length(config$lags))
    stop("Select at least one lag for simulations")
  if (!length(config$simulation_settings) && !length(config$applications))
    stop("Select at least one study")
  for (field in c("n_replications", "n_splits", "workers", "architecture_workers")) {
    value <- config[[field]]
    if (!is.numeric(value) || length(value) != 1L || is.na(value) ||
      !is.finite(value) || value < 1 || value > .Machine$integer.max || value != as.integer(value))
    stop(field, " must be a positive integer")
    config[[field]] <- as.integer(value)
  }
  if (config$workers > 1L && config$architecture_workers > 1L)
    stop("Choose only one parallelisation level")
  if (.Platform$OS.type == "windows" && config$architecture_workers > 1L)
    stop("Within-fit parallelisation requires macOS/Linux. Use fit_workers on Windows.")
  if (config$n_replications > 10000L || config$n_splits > 10000L)
    stop("The reserved seed bands support at most 10000 replications/splits")
  if (!is.character(config$results_dir) || length(config$results_dir) != 1L ||
    is.na(config$results_dir) || !nzchar(config$results_dir)) stop("Invalid results_dir")
  config
}

# Dependencies reflect the configured methods and the Ocean data source.
# The complete publication configuration still records all five original packages.
scientific_packages <- function(config) {
  packages <- "fda"
  if ("SC" %in% config$methods || "ocean" %in% config$applications) {
    packages <- c(packages, "FRegSigCom", "RcppEigen")
  }
  if ("PLS" %in% config$methods) packages <- c(packages, "plsdepot", "expm")
  unique(packages)
}

check_scientific_packages <- function(config) {
  packages <- scientific_packages(config)
  missing <- packages[!vapply(packages, requireNamespace, logical(1L), quietly = TRUE)]
  if (length(missing)) stop("Missing required packages: ", paste(missing, collapse = ", "))
  invisible(packages)
}

is_published_config <- function(config) {
  identical(config$methods, c("SR", "SC", "PLS")) &&
    identical(config$variants, c("Main", "All", "Select", "True")) &&
    identical(config$simulation_settings, c("sim1", "sim2")) && identical(config$lags, c(2L, 4L)) &&
    identical(config$applications, c("ocean", "sapflow")) &&
    config$n_replications == 100L && config$n_splits == 100L &&
    identical(config$sapflow_scenarios, "random_daily") && is.null(config$temporal_partitions)
}

plan_area_tasks <- function(root, config, area) {
  simulation <- identical(area, "simulations")
  filename <- if (simulation) "simulation_jobs.tsv" else "application_jobs.tsv"
  unit <- if (simulation) "rep" else "split"
  count <- if (simulation) config$n_replications else config$n_splits
  frozen <- read.delim(file.path(root, "tasks", filename), stringsAsFactors = FALSE)
  cells <- frozen[!duplicated(frozen[c("method", "task_id", "study", "variant")]),, drop = FALSE]
  planned <- frozen[frozen[[unit]] <= min(count, 100L),, drop = FALSE]
  if (count > 100L) {
    # Append units after the frozen block. No original index is reassigned.
    extra <- cells[rep(seq_len(nrow(cells)), times = count - 100L),, drop = FALSE]
    extra[[unit]] <- rep(seq.int(101L, count), each = nrow(cells))
    extra$job_index <- nrow(frozen) +
      (extra[[unit]] - 101L) * nrow(cells) + rep(seq_len(nrow(cells)), count - 100L)
    planned <- rbind(planned, extra)
  }
  studies <- if (simulation)
  unlist(lapply(config$simulation_settings, function(setting)
    paste0(setting, "_L", config$lags)), use.names = FALSE) else config$applications
  planned <- planned[planned$method %in% config$methods & planned$study %in% studies,, drop = FALSE]
  if (!simulation && !"random_daily" %in% config$sapflow_scenarios)
    planned <- planned[planned$study != "sapflow",, drop = FALSE]
  planned$area <- rep(area, nrow(planned))
  planned$unit <- planned[[unit]]
  planned[[unit]] <- NULL
  planned <- planned[, c("area", "job_index", "method", "task_id", "study", "variant", "unit"), drop = FALSE]
  rownames(planned) <- NULL
  planned
}

# One task planner for local execution and exact summary coverage.
# Frozen public manifests determine cell identities and the first 100 task indices.
plan_tasks <- function(root, config) {
  tasks <- rbind(plan_area_tasks(root, config, "simulations"),
    plan_area_tasks(root, config, "applications"))
  # Preserve original indices and order. Temporal IDs occupy a disjoint band.
  if (length(temporal_scenarios(config))) {
    tasks$scenario <- rep("random_daily", nrow(tasks))
    frozen <- read.delim(file.path(root, "tasks", "application_jobs.tsv"), stringsAsFactors = FALSE)
    cells <- frozen[frozen$study == "sapflow" & frozen$split == 1L,, drop = FALSE]
    stopifnot(nrow(cells) == 9L)
    extra <- list()
    offset <- 0L
    for (scenario in names(temporal_partition_counts)) {
      count <- temporal_partition_counts[[scenario]]
      if (scenario %in% temporal_scenarios(config)) {
        units <- if (is.null(config$temporal_partitions)) seq_len(count) else config$temporal_partitions[[scenario]]
        for (unit in units) {
          rows <- data.frame(area = "applications",
            job_index = 1000000L + 9L * (offset + unit - 1L) + seq_len(9L),
            method = cells$method, task_id = cells$task_id, study = "sapflow",
            variant = cells$variant, unit = as.integer(unit), scenario = scenario)
          extra[[length(extra) + 1L]] <- rows[rows$method %in% config$methods,, drop = FALSE]
        }
      }
      offset <- offset + count
    }
    tasks <- rbind(tasks, do.call(rbind, extra))
    rownames(tasks) <- NULL
  }
  variant_names <- c(main = "Main", all = "All", stepwise = "Select",
    selected = "Select", oracle = "True")
  tasks <- tasks[unname(variant_names[tasks$variant]) %in% config$variants,, drop = FALSE]
  rownames(tasks) <- NULL
  if (!nrow(tasks)) stop("No tasks selected")
  tasks$execution_index <- seq_len(nrow(tasks))
  if (anyNA(tasks) || anyDuplicated(paste(tasks$area, tasks$job_index)) ||
    anyDuplicated(task_identity(tasks))) stop("Invalid task plan")
  tasks
}

task_identity <- function(tasks) {
  key <- paste(tasks$area, tasks$study, tasks$method, tasks$variant, tasks$unit, sep = "|")
  if ("scenario" %in% names(tasks)) {
    temporal <- tasks$scenario != "random_daily"
    key[temporal] <- paste(key[temporal], tasks$scenario[temporal], sep = "|")
  }
  key
}

# Extended independent units use disjoint bands, without changing first-100 arithmetic.
# Ten seed positions per unit leave room for the five-fold within-task offsets.
extended_task_seed <- function(study, unit, stream) {
  studies <- c("sim1_L2", "sim1_L4", "sim2_L2", "sim2_L4", "ocean", "sapflow")
  bases <- c(dgp = 300000000, folds = 600000000, pls = 900000000, sc = 1200000000)
  study_index <- match(study, studies)
  if (is.na(study_index) || !stream %in% names(bases) ||
    unit < 101L || unit > 10000L) stop("Invalid extended seed identity")
  as.integer(bases[[stream]] + 20000000 * study_index + 10 * (unit - 101L))
}
