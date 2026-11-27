# Source the method definitions from any working directory, including RStudio.
loader_file <- NULL
for (frame in sys.frames()) {
  if (!is.null(frame$ofile) && basename(frame$ofile) == "load.R") {
    loader_file <- frame$ofile
  }
}
if (is.null(loader_file)) stop("Source methods/load.R using source().")
method_dir <- dirname(normalizePath(loader_file, mustWork = TRUE))
for (method_file in c("shared.R", "geometry.R", "sr.R", "sc.R", "pls.R",
                      "sr_selection.R", "metrics.R")) {
  source(file.path(method_dir, method_file), local = TRUE)
}
rm(loader_file, method_dir, method_file)
