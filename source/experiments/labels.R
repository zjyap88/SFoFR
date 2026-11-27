# Public method and model labels; archived labels are translated at the read boundary.
method_label <- function(method) {
  if (anyNA(method) || !all(method %in% c("SR", "SC", "PLS")))
    stop("Unknown method in results")
  as.character(method)
}

variant_label <- function(variant) {
  labels <- c(main = "Main", all = "All", stepwise = "Select", selected = "Select", oracle = "True")
  result <- unname(labels[as.character(variant)])
  if (anyNA(result)) stop("Unknown model variant")
  result
}

select_method_labels <- c(Observed = "Observed", SR = "SR Select", SC = "SC Select", PLS = "PLS Select")

archived_method_names <- function(method) {
  names <- c(POLAR = "SR", LQ = "SC", BS = "PLS", SR = "SR", SC = "SC", PLS = "PLS")
  result <- unname(names[as.character(method)])
  if (anyNA(result)) stop("Unknown archived method")
  result
}

read_archived_results <- function(path) {
  result <- read.csv(path, stringsAsFactors = FALSE)
  if ("method" %in% names(result)) result$method <- archived_method_names(result$method)
  names(result) <- sub("^bs_", "pls_", sub("^lq_", "sc_", names(result)))
  result
}
