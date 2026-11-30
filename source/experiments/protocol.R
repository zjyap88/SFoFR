# Frozen simulation and application protocols (do not change tuning grids).
SR_EXPERIMENT_LAMBDA_GRID <- c(1e-6, 3e-6, 1e-5, 3e-5, 1e-4, 3e-4,
  1e-3, 3e-3, 1e-2, 3e-2, 1e-1, 3e-1, 1, 3, 10, 30, 100)
SR_EXPERIMENT_RHO_GRID <- c(1e-3, 3e-3, 1e-2, 3e-2, 1e-1, 3e-1, 1, 3, 10, 30, 100, 300, 1000, 1e4, 1e5)
make_experiment_config <- function(study, task_id, unit = NULL, run_config = NULL, scenario = "random_daily") {
  stopifnot(study %in% c("ocean", "sapflow", "sim1_L2", "sim1_L4", "sim2_L2", "sim2_L4"))
  is_sim <- grepl("^sim[12]_", study)
  if (is.null(unit)) unit <- 1L
  limit <- if (is.null(run_config)) 100L else if (is_sim)
  run_config$n_replications else run_config$n_splits
  if (scenario != "random_daily") {
    if (study != "sapflow" || !scenario %in% names(temporal_partition_counts))
      stop("Unknown temporal experiment")
    limit <- temporal_partition_counts[[scenario]]
  }
  if (length(unit) != 1L || is.na(unit) || unit < 1L || unit > limit)
    stop("Replication/split is outside the configured task plan")
  # Keep both constructions: each branch yields the published 25-value lambda grid.
  lambda <- sort(unique(c(1e-10, 3e-10, 1e-9, 3e-9, 1e-8,
    3e-8, 1e-7, 3e-7, SR_EXPERIMENT_LAMBDA_GRID)))
  if (is_sim) {
    lambda <- c(1e-10, 3e-10, 1e-9, 3e-9, 1e-8, 3e-8, 1e-7, 3e-7, 1e-6, 3e-6, 1e-5, 3e-5, 1e-4, 3e-4, 1e-3, 3e-3,
      1e-2, 3e-2, 1e-1, 3e-1, 1, 3, 10, 30, 100)
    rho <- c(1e-3, 3e-3, 1e-2, 3e-2, 1e-1, 3e-1, 1, 3, 10, 30, 100, 300, 1000, 1e4, 1e5)
  } else {
    rho <- sort(unique(SR_EXPERIMENT_RHO_GRID))
  }
  bases <- if (is_sim) c(4L, 6L, 8L, 10L, 15L) else c(6L, 10L, 15L, 20L)
  interactions <- if (is_sim) c(4L, 6L, 8L, 10L, 15L) else c(4L, 6L, 8L, 10L, 12L, 14L, 16L, 18L, 20L)
  list(study = study, task_id = task_id, is_sim = is_sim,
    setting = if (is_sim) sub("_L[24]$", "", study) else study,
    lag = if (is_sim) as.integer(sub("^.*_L", "", study)) else NA_integer_,
    rep = if (is_sim) as.integer(unit) else 1L,
    split = if (is_sim) 1L else as.integer(unit),
    output_dir = Sys.getenv("SR_OUTPUT", "../../SRFoFR_reviewer_results"),
    sapflow_dir = Sys.getenv("SAPFLOW_DATA_DIR", "../figure_support/inputs"),
    data_dir = "../simulations", seed_ocean = 20260624L, seed_sapflow = 20260917L,
    sim_seed = 20261101L, train_fraction = 0.80, ocean_train_n = 90L,
    n_train = 100L, n_test = 200L, n_grid = 100L,
    sigma_x2 = 4, sigma_y2 = 4, sim2_target_snr = 0.50, sim2_interaction_main_ratio = 0.50,
    inner_folds = 5L,
    # PLS architecture: 5-fold CV within the training data.
    pls_arch_cv_folds = 5L, pls_components = c(2:10, 12L, 15L, 20L, 25L, 30L, 35L, 40L, 45L), bases = list(
    main = bases, response = bases, interaction = interactions, pls_x = bases, pls_y = bases),
    sr = list(lambda_grid = lambda, rho_grid = rho, max_steps = 60L,
    allow_self = TRUE, min_rel_improve = 1e-6, first_interaction_rho = 1),
    sc = list(s = 40L, int = 20L, t = 40L, upper_comp = 8L, thresh = 0.01),
    sapflow = list(site = "AUS_WOM", year = 2013L, tree = "AUS_WOM_Eru_Js_4", slots = 48L,
    predictor_map = c(SW_in = "sw_in", T_a = "ta", VPD = "vpd", WS = "ws", RH = "rh")),
    parallel = !is.null(run_config$architecture_workers) && run_config$architecture_workers > 1L,
    workers = if (is.null(run_config$architecture_workers)) 1L else run_config$architecture_workers,
    reserve_main_cpu = TRUE)
}

model_basis_candidates <- function(cfg, family, variant) {
  b <- cfg$bases
  if (family == "SC") {
    return(data.frame(arch_id = 1L, label = "SC_40_20_40", stringsAsFactors = FALSE))
  }
  if (family == "PLS") {
    out <- expand.grid(K_x = b$pls_x, K_y = b$pls_y, KEEP.OUT.ATTRS = FALSE)
    out <- out[order(out$K_x, out$K_y),, drop = FALSE]
    out$label <- sprintf("KX%d_KY%d", out$K_x, out$K_y)
  } else if (variant == "main") {
    out <- expand.grid(L_main = b$main, L_y = b$response, KEEP.OUT.ATTRS = FALSE)
    out <- out[order(out$L_main, out$L_y),, drop = FALSE]
    out$L_int <- NA_integer_
    out$label <- sprintf("LM%d_LY%d", out$L_main, out$L_y)
  } else {
    out <- expand.grid(L_main = b$main, L_y = b$response, L_int = b$interaction, KEEP.OUT.ATTRS = FALSE)
    out <- out[out$L_int <= out$L_main,, drop = FALSE]
    out <- out[order(out$L_main, out$L_y, out$L_int),, drop = FALSE]
    out$label <- sprintf("LM%d_LI%d_LY%d", out$L_main, out$L_int, out$L_y)
  }
  rownames(out) <- NULL
  if (!nrow(out)) stop("No eligible architectures for ", family, " / ", variant)
  out$arch_id <- seq_len(nrow(out))
  out[, c("arch_id", setdiff(names(out), "arch_id")), drop = FALSE]
}

architecture_worker_count <- function(cfg) {
  if (!isTRUE(cfg$parallel) || .Platform$OS.type == "windows") return(1L)
  as.integer(cfg$workers)
}
