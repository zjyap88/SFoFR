# Display pooled temporal accuracy from the existing summary table.
temporal_display_table <- function(summary) {
  keys <- unique(summary[c("method", "variant")])
  table <- data.frame(procedure = paste(keys$method, keys$variant))
  for (scenario in names(temporal_partition_counts)) {
    cell <- summary[summary$scenario == scenario,, drop = FALSE]
    index <- match(table$procedure, paste(cell$method, cell$variant))
    values <- rep("", nrow(table))
    present <- !is.na(index)
    values[present] <- sprintf("%.2f / %.4f", cell$pooled_MSPE[index[present]],
      cell$pooled_R2pred[index[present]])
    table[[scenario]] <- values
  }
  table
}

