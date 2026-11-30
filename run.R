# Methods and model variants
methods <- c("SR", "SC", "PLS")
variants <- c("Main", "All", "Select", "True")

# Simulations
sim1 <- TRUE
sim2 <- TRUE
lags <- c(2L, 4L)
n_replications <- 100L

# Applications
ocean <- TRUE
sapflow <- TRUE
n_splits <- 100L

# Sapflow sampling schemes
random_daily <- TRUE
multiple_weekly <- TRUE
multiple_monthly <- TRUE
buffered_weekly <- TRUE
buffered_monthly <- TRUE

# NULL uses all frozen partitions; a vector applies to each selected temporal design.
temporal_partitions <- NULL

# Parallel model fits
fit_workers <- 1L

# Parallel candidate architectures within each fit
architecture_workers <- 2L

# Output
results_dir <- "output_full"
save_fits <- FALSE
keep_checkpoints <- FALSE

# Locate the repository when sourced or run with Rscript.
script_file <- NULL
for (frame in sys.frames()) {
  if (!is.null(frame$ofile) && basename(frame$ofile) == "run.R") script_file <- frame$ofile
}
if (is.null(script_file)) {
  script_file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1L])
}
if (is.na(script_file)) stop("Source run.R or use Rscript run.R")
package_root <- dirname(normalizePath(script_file, mustWork = TRUE))
root <- file.path(package_root, "source")
source(file.path(root, "experiments", "labels.R"))
source(file.path(root, "experiments", "tasks.R"))
source(file.path(root, "experiments", "execution.R"))
source(file.path(root, "summarise.R"))
source(file.path(root, "experiments", "results.R"))

results_dir <- path.expand(results_dir)
if (!grepl("^(/|[A-Za-z]:[/\\\\]|\\\\\\\\)", results_dir))
  results_dir <- file.path(package_root, results_dir)
results_dir <- normalizePath(results_dir, mustWork = FALSE)
protected <- c(normalizePath(file.path(package_root, "results")), root, package_root)
if (results_dir %in% protected || any(startsWith(results_dir, paste0(protected[1:2], "/"))))
  stop("Choose an output directory outside the supplied results and source")
dir.create(results_dir, recursive = TRUE, showWarnings = FALSE)
results_dir <- normalizePath(results_dir, mustWork = TRUE)
if (results_dir %in% protected || any(startsWith(results_dir, paste0(protected[1:2], "/"))))
  stop("Choose an output directory outside the supplied results and source")
stopifnot(is.logical(save_fits), length(save_fits) == 1L, !is.na(save_fits),
  is.logical(keep_checkpoints), length(keep_checkpoints) == 1L, !is.na(keep_checkpoints))

# Translate the experiment switches into the existing task configuration.
select_experiments <- function(...) {
  flags <- list(...)
  valid <- vapply(flags, function(x) is.logical(x) && length(x) == 1L && !is.na(x), logical(1L))
  if (!all(valid)) stop("Use TRUE or FALSE for: ", paste(names(flags)[!valid], collapse = ", "))
  names(flags)[vapply(flags, isTRUE, logical(1L))]
}

simulation_settings <- select_experiments(sim1 = sim1, sim2 = sim2)
applications <- select_experiments(ocean = ocean, sapflow = sapflow)
sapflow_scenarios <- if (sapflow) select_experiments(random_daily = random_daily,
  multiple_weekly = multiple_weekly, multiple_monthly = multiple_monthly,
  buffered_weekly = buffered_weekly, buffered_monthly = buffered_monthly) else character(0)
selected_temporal <- intersect(names(temporal_partition_counts), sapflow_scenarios)
partitions <- NULL
if (length(selected_temporal) && !is.null(temporal_partitions)) {
  partitions <- if (is.list(temporal_partitions)) {
    if (is.null(names(temporal_partitions)) || anyDuplicated(names(temporal_partitions)) ||
        !all(selected_temporal %in% names(temporal_partitions)) ||
        !all(names(temporal_partitions) %in% names(temporal_partition_counts)))
      stop("Supply named partition indices for each selected temporal design")
    temporal_partitions[selected_temporal]
  } else {
    setNames(rep(list(temporal_partitions), length(selected_temporal)), selected_temporal)
  }
}

config <- check_run_config(list(methods = methods, variants = variants,
  simulation_settings = simulation_settings, lags = if (length(simulation_settings)) lags else integer(0),
  applications = applications,
  n_replications = if (length(simulation_settings)) n_replications else 1L,
  n_splits = if (ocean || "random_daily" %in% sapflow_scenarios) n_splits else 1L,
  sapflow_scenarios = sapflow_scenarios, temporal_partitions = partitions,
  workers = fit_workers, architecture_workers = architecture_workers,
  results_dir = file.path(results_dir, ".work"), save_fits = save_fits,
  keep_checkpoints = keep_checkpoints))

# Load installed packages.
for (package in scientific_packages(config)) {
  if (!require(package, character.only = TRUE, quietly = TRUE))
    stop("Please install the R package: ", package)
}

execute_experiments(root, config, results_dir)
