# Pool test-day occurrences rather than averaging partition-level R^2.
aggregate_temporal_table <- function(rows, config) {
  result <- list()
  for (scenario in temporal_scenarios(config)) for (method in config$methods)
    for (variant in intersect(config$variants, c("Main", "All", "Select"))) {
      cell <- rows[rows$scenario == scenario & rows$method == method & rows$variant == variant,, drop = FALSE]
      count <- if (is.null(config$temporal_partitions)) temporal_partition_counts[[scenario]] else
        length(config$temporal_partitions[[scenario]])
      stopifnot(nrow(cell) == count, !anyDuplicated(cell$split))
      numerator <- sum(cell$test_SSE)
      denominator <- sum(cell$training_mean_baseline_SSE)
      result[[length(result) + 1L]] <- data.frame(scenario = scenario, method = method, variant = variant,
        partitions = count, test_day_occurrences = sum(cell$n_test), test_SSE = numerator,
        training_mean_baseline_SSE = denominator, pooled_MSPE = numerator / (48 * sum(cell$n_test)),
        pooled_R2pred = 1 - numerator / denominator, mean_split_MSPE = mean(cell$MSPE),
        mean_split_R2pred = mean(cell$R2pred))
    }
  do.call(rbind, result)
}
