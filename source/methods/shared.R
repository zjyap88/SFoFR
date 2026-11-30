# Shared data shapes, effect supports, folds and numerical utilities.

options(stringsAsFactors = FALSE)

Sys.setenv(OMP_NUM_THREADS = Sys.getenv("OMP_NUM_THREADS", "1"))
Sys.setenv(OPENBLAS_NUM_THREADS = Sys.getenv("OPENBLAS_NUM_THREADS", "1"))
Sys.setenv(MKL_NUM_THREADS = Sys.getenv("MKL_NUM_THREADS", "1"))
Sys.setenv(VECLIB_MAXIMUM_THREADS = Sys.getenv("VECLIB_MAXIMUM_THREADS", "1"))
Sys.setenv(NUMEXPR_NUM_THREADS = Sys.getenv("NUMEXPR_NUM_THREADS", "1"))

if (!requireNamespace("fda", quietly = TRUE)) {
  stop("Package 'fda' is required by SR/SC/PLS.", call. = FALSE)
}

if (requireNamespace("RhpcBLASctl", quietly = TRUE)) {
  try(RhpcBLASctl::blas_set_num_threads(1), silent = TRUE)
  try(RhpcBLASctl::omp_set_num_threads(1), silent = TRUE)
}

# Function-level defaults used by cache_sr_basis_grid() and related helpers.
# Published experiments supply their settings explicitly from experiments/protocol.R.
SR_DEFAULT_RESOLUTION_MENU <- data.frame(L_main = c(20L, 20L, 20L), L_y = c(20L, 20L, 20L),
  L_int = c(4L, 6L, 8L))
SR_DEFAULT_LAMBDA_GRID <- c(1e-6, 3e-6, 1e-5, 3e-5, 1e-4, 3e-4,
  1e-3, 3e-3, 1e-2, 3e-2, 1e-1, 3e-1, 1, 3, 10, 30, 100)
SR_DEFAULT_RHO_GRID <- c(1e-3, 3e-3, 1e-2, 3e-2, 1e-1, 3e-1,
  1, 3, 10, 30, 100, 300, 1000, 1e4, 1e5)
SR_DEFAULT_DEGREE_X <- 3L
SR_DEFAULT_DEGREE_Y <- 3L
SR_DEFAULT_K_CV <- 5L
SR_DEFAULT_ALLOW_SELF_INTERACTIONS <- TRUE
SR_DEFAULT_NUMERIC_EPS <- 1e-10
# Retained compatibility binding; the experiment protocol supplies its own rho grid.
rho_grid <- SR_DEFAULT_RHO_GRID
SR_FIRST_INTERACTION_SCREEN_RHO <- 1

stop_with_message <- function(...) {
  stop(paste0(...), call. = FALSE)
}

print_if_verbose <- function(verbose, ...) {
  if (isTRUE(verbose)) cat(..., "\n")
}

symmetrize_matrix <- function(A) {
  A <- as.matrix(A)
  (A + t(A)) / 2
}

trapezoid_weights <- function(grid, normalize = FALSE) {
  grid <- as.numeric(grid)
  m <- length(grid)
  if (m < 2L) stop_with_message("grid must contain at least two points.")
  if (any(!is.finite(grid)) || is.unsorted(grid, strictly = TRUE)) {
    stop_with_message("grid must be finite and strictly increasing.")
  }
  dx <- diff(grid)
  w <- numeric(m)
  w[1L] <- dx[1L] / 2
  w[m] <- dx[m - 1L] / 2
  if (m > 2L) w[2L:(m - 1L)] <- (dx[- 1L] + dx[- length(dx)]) / 2
  if (isTRUE(normalize)) w <- w / sum(w)
  w
}

symmetric_matrix_sqrt <- function(G, ridge = 0) {
  G <- symmetrize_matrix(G)
  if (ridge > 0) G <- G + diag(ridge, nrow(G))
  ee <- eigen(G, symmetric = TRUE)
  val <- pmax(ee$values, 0)
  ee$vectors %*% diag(sqrt(val), length(val)) %*% t(ee$vectors)
}

symmetric_matrix_inverse_sqrt <- function(G, ridge = 1e-10) {
  G <- symmetrize_matrix(G)
  ee <- eigen(G, symmetric = TRUE)
  val <- pmax(ee$values, ridge)
  ee$vectors %*% diag(1 / sqrt(val), length(val)) %*% t(ee$vectors)
}

as_double_matrix <- function(x, name = "object") {
  if (is.null(dim(x))) stop_with_message(name, " must be matrix-like.")
  x <- as.matrix(x)
  storage.mode(x) <- "double"
  x
}

as_predictor_array <- function(X) {
  if (is.list(X) && !is.data.frame(X)) {
    p <- length(X)
    if (p == 0L) stop_with_message("X list is empty.")
    mats <- lapply(X, as_double_matrix)
    n <- nrow(mats[[1L]])
    m <- ncol(mats[[1L]])
    for (a in seq_len(p)) {
      if (nrow(mats[[a]]) != n || ncol(mats[[a]]) != m) {
        stop_with_message("All matrices in an X list must have identical dimensions.")
      }
    }
    out <- array(NA_real_, dim = c(n, p, m))
    for (a in seq_len(p)) out[, a,] <- mats[[a]]
    return(out)
  }
  if (length(dim(X)) != 3L) {
    stop_with_message("X must be an n x p x m array or a list of p n x m matrices.")
  }
  out <- as.array(X)
  storage.mode(out) <- "double"
  out
}

check_functional_data_dimensions <- function(X, Y, s_grid, t_grid, label = "data") {
  X <- as_predictor_array(X)
  Y <- as_double_matrix(Y, paste0(label, "$Y"))
  if (dim(X)[1L] != nrow(Y)) stop_with_message(label, ": X and Y sample sizes differ.")
  if (dim(X)[3L] != length(s_grid)) stop_with_message(label, ": X grid length mismatch.")
  if (ncol(Y) != length(t_grid)) stop_with_message(label, ": Y grid length mismatch.")
  if (any(!is.finite(X))) stop_with_message(label, ": X contains non-finite values.")
  if (any(!is.finite(Y))) stop_with_message(label, ": Y contains non-finite values.")
  list(X = X, Y = Y)
}

make_cv_folds <- function(n, K = SR_DEFAULT_K_CV, seed = 1L) {
  n <- as.integer(n)
  K <- min(max(2L, as.integer(K)), n)
  set.seed(seed)
  id <- sample(rep(seq_len(K), length.out = n))
  lapply(seq_len(K), function(k) which(id == k))
}

prepare_functional_data <- function(X_train, Y_train, X_test, Y_test,
  grid = NULL, s_grid = NULL, t_grid = NULL, signal_test = NULL, train_id = NULL, test_id = NULL,
  predictor_names = NULL) {
  X_train <- as_predictor_array(X_train)
  X_test <- as_predictor_array(X_test)
  Y_train <- as_double_matrix(Y_train, "Y_train")
  Y_test <- as_double_matrix(Y_test, "Y_test")

  if (is.null(s_grid)) {
    if (!is.null(grid)) s_grid <- grid
    else s_grid <- seq(0, 1, length.out = dim(X_train)[3L])
  }
  if (is.null(t_grid)) {
    if (!is.null(grid) && length(grid) == ncol(Y_train)) t_grid <- grid
    else t_grid <- seq(0, 1, length.out = ncol(Y_train))
  }

  tr <- check_functional_data_dimensions(X_train, Y_train, s_grid, t_grid, "training data")
  te <- check_functional_data_dimensions(X_test, Y_test, s_grid, t_grid, "test data")

  if (dim(tr$X)[2L] != dim(te$X)[2L]) stop_with_message("Training and test p differ.")
  if (dim(tr$X)[3L] != dim(te$X)[3L]) stop_with_message("Training and test predictor grids differ.")
  if (ncol(tr$Y) != ncol(te$Y)) stop_with_message("Training and test response grids differ.")

  p <- dim(tr$X)[2L]
  if (is.null(predictor_names) || length(predictor_names) != p) {
    predictor_names <- paste0("X", seq_len(p))
  }

  list(X_train = tr$X, Y_train = tr$Y, X_test = te$X, Y_test = te$Y, s_grid = as.numeric(s_grid),
    t_grid = as.numeric(t_grid), grid = as.numeric(s_grid),   # compatibility when s_grid == t_grid
    predictor_names = as.character(predictor_names), signal_test = signal_test, train_id = train_id,
    test_id = test_id)
}

normalize_effect_support <- function(support, p) {
  if (is.null(support)) support <- list(main = integer(0), interaction = NULL)
  main <- suppressWarnings(as.integer(support$main))
  if (is.null(main)) main <- integer(0)
  main <- sort(unique(main[is.finite(main) & main >= 1L & main <= p]))

  interaction <- support$interaction
  if (is.null(interaction)) interaction <- support$bil
  if (is.null(interaction) || length(interaction) == 0L) {
    interaction <- matrix(integer(0), ncol = 2L)
  } else {
    interaction <- matrix(as.integer(interaction), ncol = 2L)
    keep <- interaction[, 1L] >= 1L & interaction[, 1L] <= p &
      interaction[, 2L] >= 1L & interaction[, 2L] <= p
    interaction <- interaction[keep,, drop = FALSE]
    if (nrow(interaction) > 0L) {
      interaction <- t(apply(interaction, 1L, function(z) c(min(z), max(z))))
      interaction <- unique(interaction[order(interaction[, 1L], interaction[, 2L]),, drop = FALSE])
    } else {
      interaction <- matrix(integer(0), ncol = 2L)
    }
  }
  colnames(interaction) <- c("a", "b")
  if (nrow(interaction) > 0L) {
    # Strong heredity: every selected interaction carries both parent main effects.
    main <- sort(unique(c(main, as.integer(interaction))))
  }
  list(main = main, interaction = interaction)
}

make_effect_support <- function(main, interaction = NULL, p) {
  normalize_effect_support(list(main = main, interaction = interaction), p = p)
}

support_block_names <- function(support, p) {
  support <- normalize_effect_support(support, p)
  out <- paste0("MAIN_", support$main)
  if (nrow(support$interaction) > 0L) {
    out <- c(out, paste0("INT_", support$interaction[, 1L], "_", support$interaction[, 2L]))
  }
  out
}

format_effect_support <- function(support, p = max(c(support$main, support$interaction, 1L))) {
  support <- normalize_effect_support(support, p)
  mm <- if (length(support$main) == 0L) "NONE" else paste0("MAIN_", support$main, collapse = "+")
  ii <- if (nrow(support$interaction) == 0L) "NONE" else {
    paste0("INT_", support$interaction[, 1L], "_", support$interaction[, 2L], collapse = "+")
  }
  paste(mm, "|", ii)
}

all_interaction_pairs <- function(p, allow_self = SR_DEFAULT_ALLOW_SELF_INTERACTIONS) {
  out <- matrix(integer(0), ncol = 2L)
  for (a in seq_len(p)) {
    for (b in seq_len(p)) {
      ok <- if (isTRUE(allow_self)) a <= b else a < b
      if (ok) out <- rbind(out, c(a, b))
    }
  }
  storage.mode(out) <- "integer"
  colnames(out) <- c("a", "b")
  out
}

effect_support_key <- function(support, p) {
  format_effect_support(normalize_effect_support(support, p), p)
}

# Each support transition enforces strong heredity.

edit_effect_support <- function(support, action, a, b = NULL, p) {
  support <- normalize_effect_support(support, p)

  if (identical(action, "ADD_MAIN")) {
    a <- as.integer(a)[1L]
    if (!is.finite(a) || a < 1L || a > p) stop_with_message("Invalid main-effect index.")
    return(make_effect_support(c(support$main, a), support$interaction, p))
  }
  if (identical(action, "DROP_MAIN")) {
    a <- as.integer(a)[1L]
    if (!(a %in% support$main)) return(NULL)
    if (nrow(support$interaction) > 0L &&
      any(support$interaction[, 1L] == a | support$interaction[, 2L] == a))
    return(NULL)
    return(make_effect_support(setdiff(support$main, a), support$interaction, p))
  }
  if (identical(action, "ADD_INTERACTION")) {
    pair <- c(min(a, b), max(a, b))
    if (!all(pair %in% support$main)) return(NULL)
    if (nrow(support$interaction) > 0L && any(support$interaction[, 1L] == pair[1L] &
      support$interaction[, 2L] == pair[2L])) return(NULL)
    return(make_effect_support(support$main, rbind(support$interaction, pair), p))
  }
  if (identical(action, "DROP_INTERACTION")) {
    pair <- c(min(a, b), max(a, b))
    if (nrow(support$interaction) == 0L || !any(support$interaction[, 1L] == pair[1L] &
      support$interaction[, 2L] == pair[2L])) return(NULL)
    keep <- !(support$interaction[, 1L] == pair[1L] & support$interaction[, 2L] == pair[2L])
    return(make_effect_support(support$main, support$interaction[keep,, drop = FALSE], p))
  }
  stop_with_message("Unknown support-edit action: ", action)
}

check_basis_menu <- function(menu) {
  menu <- as.data.frame(menu)
  required <- c("L_main", "L_y", "L_int")
  if (!all(required %in% names(menu))) {
    stop_with_message("Resolution menu must contain L_main, L_y, and L_int.")
  }
  menu <- menu[, required, drop = FALSE]
  for (nm in required) menu[[nm]] <- as.integer(menu[[nm]])
  if (any(!is.finite(as.matrix(menu))) || any(as.matrix(menu) < 4L)) {
    stop_with_message("All resolution values must be finite integers >= 4.")
  }
  unique(menu)
}

eligible_interaction_additions <- function(support, p, allow_self = TRUE,
  require_active_parents = TRUE) {
  support <- normalize_effect_support(support, p)
  all_pairs <- all_interaction_pairs(p, allow_self)
  if (isTRUE(require_active_parents) && nrow(all_pairs) > 0L) {
    keep_parent <- apply(all_pairs, 1L, function(z) all(z %in% support$main))
    all_pairs <- all_pairs[keep_parent,, drop = FALSE]
  }
  if (nrow(all_pairs) == 0L || nrow(support$interaction) == 0L) return(all_pairs)
  keep <- apply(all_pairs, 1L, function(z) {
    !any(support$interaction[, 1L] == z[1L] & support$interaction[, 2L] == z[2L])
  })
  all_pairs[keep,, drop = FALSE]
}

predictor_array_to_list <- function(X) {
  X <- as_predictor_array(X)
  lapply(seq_len(dim(X)[2L]), function(a) matrix(X[, a,], nrow = dim(X)[1L]))
}

all_effect_support <- function(p, allow_self = TRUE) {
  make_effect_support(seq_len(p), all_interaction_pairs(p, allow_self = allow_self), p)
}

main_effect_support <- function(p) make_effect_support(seq_len(p), NULL, p)

find_nested_field <- function(x, candidates, depth = 0L, max_depth = 5L) {
  if (depth > max_depth || is.null(x)) return(NULL)
  if (is.list(x)) {
    for (nm in candidates) if (!is.null(x[[nm]])) return(x[[nm]])
    for (z in x) { ans <- find_nested_field(z, candidates, depth + 1L, max_depth)
      if (!is.null(ans)) return(ans) }
  }
  NULL
}

save_native_fit <- function() identical(Sys.getenv("SR_SAVE_FITS", "0"), "1")
