#!/usr/bin/env Rscript
# Aggregate individual fit records using the manuscript formulas.
check_result_coverage <- function(results, tasks, simulation = TRUE) {
  unit <- if (simulation) "rep" else "split"
  required <- c("study", "method", "variant", unit, "ok", "MSPE",
    if (simulation) "MSEE" else "R2pred")
  if (!all(required %in% names(results))) stop("Missing required result columns")
  if (nrow(results) != nrow(tasks) || anyNA(results$ok) ||
    !all(as.logical(results$ok))) stop("Missing, failed or unexpected completed fits")
  actual <- paste(results$study, results$method, results$variant, results[[unit]], sep = "|")
  expected <- paste(tasks$study, tasks$method, tasks$variant, tasks$unit, sep = "|")
  if (anyNA(actual) || anyDuplicated(actual) || !setequal(actual, expected))
    stop("Completed fits do not cover the configured scientific task identities exactly")
  for (metric in c("MSPE", if (simulation) "MSEE" else "R2pred")) {
    if (any(!is.finite(as.numeric(results[[metric]])))) stop("Invalid result metric: ", metric)
  }
  results$publication_method <- method_label(results$method)
  results$publication_variant <- variant_label(results$variant)
  results
}

cell_statistics <- function(values, expected_count) {
  values <- as.numeric(values)
  if (length(values) != expected_count || any(!is.finite(values)))
    stop("Incorrect number of finite values in table cell")
  c(mean = mean(values), sd = sd(values), mcse = sd(values) / sqrt(length(values)),
    median = median(values))
}

# Order rows as in the manuscript, independently of the selected subset.
order_publication_rows <- function(table, filename) {
  studies <- c("sim1_L2", "sim1_L4", "sim2_L2", "sim2_L4")
  methods <- c("SR", "SC", "PLS")
  variants <- c("Main", "All", "Select", "True")
  if (filename == "simulation_basis_selection.csv") {
    position <- match(table$study, studies)
    columns <- c("study", "setting", "lag", "modal_pair", "modal_count", "L_main_gt_L_int", "n_rep")
  } else {
    method <- match(table$method, methods)
    variant <- match(table$variant, variants)
    if (filename %in% c("simulation_MSPE.csv", "simulation_MSEE.csv")) {
      study <- match(table$study, studies)
      setting <- (study - 1L) %/% 2L
      lag <- (study - 1L) %% 2L
      position <- setting * 24L + (method - 1L) * 8L + (variant - 1L) * 2L + lag
      metric <- sub("^simulation_", "", sub("[.]csv$", "", filename))
      columns <- c("study", "method", "variant", "model", "n_rep",
        paste0(c("mean_", "sd_", "mcse_"), metric))
    } else if (filename %in% c("ocean.csv", "sapflow.csv")) {
      if (!all(table$study == sub("[.]csv$", "", filename)) || any(!variant %in% 1:3))
        stop("Unknown application table identity")
      position <- (method - 1L) * 3L + variant
      columns <- c("study", "method", "variant", "model", "n_splits", "mspe_scale",
        "mean_mspe_display", "sd_mspe_display", "median_mspe_display", "mean_R2pred")
    } else stop("Unknown table: ", filename)
  }
  if (anyNA(position) || anyDuplicated(position) || !setequal(names(table), columns))
    stop("Publication table schema/identity mismatch: ", filename)
  table[order(position), columns, drop = FALSE]
}

aggregate_manuscript_tables <- function(sim, app, config) {
  tables <- list()
  studies <- unlist(lapply(config$simulation_settings, function(setting)
    paste0(setting, "_L", config$lags)), use.names = FALSE)
  methods <- config$methods
  variants <- config$variants
  if (length(studies)) {
    for (metric in c("MSPE", "MSEE")) {
      rows <- list()
      for (study in studies) for (method in methods) for (variant in variants) {
        cell <- sim[sim$study == study & sim$publication_method == method &
          sim$publication_variant == variant,, drop = FALSE]
        statistics <- cell_statistics(cell[[metric]], config$n_replications)
        row <- data.frame(study = study, method = method, variant = variant,
          model = paste(method, variant), n_rep = config$n_replications,
          mean = statistics[["mean"]], sd = statistics[["sd"]],
          mcse = statistics[["mcse"]])
        names(row)[6:8] <- paste0(c("mean_", "sd_", "mcse_"), metric)
        rows[[length(rows) + 1L]] <- row
      }
      tables[[paste0("simulation_", metric, ".csv")]] <- do.call(rbind, rows)
    }
    if ("SR" %in% methods && "Select" %in% variants) {
      basis <- list()
      for (study in studies) {
        cell <- sim[sim$study == study & sim$method == "SR" & sim$variant == "stepwise",, drop = FALSE]
        if (nrow(cell) != config$n_replications || anyNA(cell$L_main) || anyNA(cell$L_int))
          stop("Invalid SR Select basis data for ", study)
        frequencies <- as.data.frame(table(L_main = as.integer(cell$L_main),
          L_int = as.integer(cell$L_int)))
        frequencies <- frequencies[frequencies$Freq > 0L,, drop = FALSE]
        winner <- order(- frequencies$Freq, as.integer(as.character(frequencies$L_main)),
          as.integer(as.character(frequencies$L_int)))[1L]
        basis[[length(basis) + 1L]] <- data.frame(
          study = study, setting = if (startsWith(study, "sim1")) 1L else 2L,
          lag = as.integer(sub("^.*_L", "", study)),
          modal_pair = paste(frequencies$L_main[winner], frequencies$L_int[winner], sep = ","),
          modal_count = as.integer(frequencies$Freq[winner]),
          L_main_gt_L_int = sum(cell$L_main > cell$L_int), n_rep = config$n_replications)
      }
      tables[["simulation_basis_selection.csv"]] <- do.call(rbind, basis)
    } else message("Skipped simulation_basis_selection.csv: SR Select is excluded")
  } else message("Skipped simulation tables: simulations are excluded")
  daily_applications <- config$applications
  if (!"random_daily" %in% config$sapflow_scenarios) daily_applications <- setdiff(daily_applications, "sapflow")
  for (study in daily_applications) {
    rows <- list()
    for (method in methods) for (variant in intersect(variants, c("Main", "All", "Select"))) {
      cell <- app[app$study == study & app$publication_method == method &
        app$publication_variant == variant,, drop = FALSE]
      statistics <- cell_statistics(cell$MSPE, config$n_splits)
      scale <- if (study == "ocean") 100000 else 1
      rows[[length(rows) + 1L]] <- data.frame(
        study = study, method = method, variant = variant, model = paste(method, variant),
        n_splits = config$n_splits, mspe_scale = scale,
        mean_mspe_display = unname(statistics["mean"] * scale),
        sd_mspe_display = unname(statistics["sd"] * scale),
        median_mspe_display = unname(statistics["median"] * scale),
        mean_R2pred = mean(as.numeric(cell$R2pred)))
    }
    tables[[paste0(study, ".csv")]] <- do.call(rbind, rows)
  }
  if (!length(config$applications)) message("Skipped application tables: applications are excluded")
  tables
}

