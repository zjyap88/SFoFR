# NULL uses the supplied results; otherwise give the completed run directory.
run_directory <- NULL
output_directory <- "reconstructed_tables"

script_file <- NULL
for (frame in sys.frames()) {
  if (!is.null(frame$ofile) && basename(frame$ofile) == "tables.R") script_file <- frame$ofile
}
if (is.null(script_file)) {
  script_file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1L])
}
if (is.na(script_file)) stop("Source tables.R or use Rscript tables.R")
package_root <- dirname(normalizePath(script_file, mustWork = TRUE))
root <- file.path(package_root, "source")
source(file.path(root, "experiments", "labels.R"))
source(file.path(root, "experiments", "tasks.R"))
source(file.path(root, "summarise.R"))
source(file.path(root, "experiments", "temporal_results.R"))
source(file.path(root, "experiments", "temporal_display.R"))
source(file.path(root, "experiments", "results.R"))

supplied <- is.null(run_directory)
if (supplied) {
  directory <- file.path(package_root, "results")
  destination <- path.expand(output_directory)
  if (!grepl("^(/|[A-Za-z]:[/\\\\]|\\\\\\\\)", destination))
    destination <- file.path(package_root, destination)
} else {
  directory <- path.expand(run_directory)
  if (!grepl("^(/|[A-Za-z]:[/\\\\]|\\\\\\\\)", directory))
    directory <- file.path(package_root, directory)
  directory <- normalizePath(directory, mustWork = TRUE)
  if (dir.exists(file.path(directory, ".work")) || dir.exists(file.path(directory, ".run_lock")))
    stop("Finish the run before generating its tables")
  destination <- file.path(directory, "tables")
}
tables <- reconstruct_tables(directory, root, destination, supplied = supplied)
cat("Tables saved to:", destination, "\n")
