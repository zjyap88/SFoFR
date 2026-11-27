# Render all ten manuscript figures from the supplied plotting inputs.
# This does not fit models or generate figures from newly fitted objects.
output_directory <- "reconstructed_figures"

script_file <- NULL
for (frame in sys.frames()) {
  if (!is.null(frame$ofile) && basename(frame$ofile) == "figures.R") script_file <- frame$ofile
}
if (is.null(script_file)) {
  script_file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1L])
}
if (is.na(script_file)) stop("Source figures.R or use Rscript figures.R")
package_root <- dirname(normalizePath(script_file, mustWork = TRUE))
root <- file.path(package_root, "source")
results_directory <- file.path(package_root, "results")

# Load installed plotting and data packages; never download packages automatically.
for (package in c("fda", "FRegSigCom", "ggplot2", "patchwork")) {
  if (!require(package, character.only = TRUE, quietly = TRUE))
    stop("Please install the R package: ", package)
}
figure_output_dir <- path.expand(output_directory)
if (!grepl("^(/|[A-Za-z]:[/\\\\]|\\\\\\\\)", figure_output_dir))
  figure_output_dir <- file.path(package_root, figure_output_dir)
if (file.exists(figure_output_dir)) stop("Choose a new figure output directory")
dir.create(figure_output_dir, recursive = TRUE, showWarnings = FALSE)
figure_output_dir <- normalizePath(figure_output_dir, mustWork = TRUE)
source(file.path(root, "experiments", "labels.R"))
previous_directory <- getwd()
tryCatch({
  setwd(file.path(root, "figure_support"))
  source("options.R")
  source("comparisons.R")
  source("raw_curves.R")
}, finally = setwd(previous_directory))
expected <- list.files(file.path(root, "figure_support", "figures_final"), pattern = "[.]pdf$")
stopifnot(length(expected) == 10L, all(file.exists(file.path(figure_output_dir, expected))))
cat("Figures saved to:", figure_output_dir, "\n")
