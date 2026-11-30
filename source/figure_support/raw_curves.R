# Raw Ocean and strictly complete sap-flow curves with their sample means.
for (pkg in c('ggplot2', 'patchwork')) {
  if (!requireNamespace(pkg, quietly = TRUE)) stop('Install R package: ', pkg)
}
library(ggplot2)
legend_theme <- theme_classic(base_size = 11) +
  theme(plot.title = element_blank(), plot.subtitle = element_blank(),
  plot.tag = element_text(size = 11, face = 'plain'), plot.tag.position = c(.025, .99),
  plot.margin = margin(8, 10, 8, 10), legend.position = 'bottom', legend.title = element_blank(),
  axis.title = element_text(size = 10), axis.text = element_text(size = 9),
  strip.background = element_blank(), strip.text = element_text(face = 'plain', size = 11))
save_raw_curve_pdf <- function(name, p, width = 12, height = 5) {
  dir.create(figure_output_dir, recursive = TRUE, showWarnings = FALSE)
  ggplot2::ggsave(file.path(figure_output_dir, paste0(name, '.pdf')), plot = p,
    width = width, height = height, units = 'in', device = 'pdf', limitsize = FALSE, useDingbats = FALSE)
}
label_raw_curve_panel <- function(p, letter) p + labs(tag = paste0('(', letter, ')')) + legend_theme

# Raw data overview figures
curves_to_long_data <- function(M, x) {
  M <- as.matrix(M)
  data.frame(id = rep(seq_len(nrow(M)), each = length(x)), x = rep(x, nrow(M)), y = as.vector(t(M)))
}
plot_raw_curve_panel <- function(M, x, xlab, ylab, letter) {
  raw <- curves_to_long_data(M, x)
  avg <- data.frame(x = x, y = colMeans(M))
  p <- ggplot(raw, aes(x = x, y = y, group = id)) +
    geom_line(colour = '#7B7B7B', alpha = .17, linewidth = .20) +
    geom_line(data = avg, aes(x = x, y = y), inherit.aes = FALSE, colour = '#202020', linewidth = .80) +
    labs(x = xlab, y = ylab) + legend_theme
  label_raw_curve_panel(p, letter)
}

if (!requireNamespace('FRegSigCom', quietly = TRUE))
  stop('Install FRegSigCom')
e <- new.env(parent = emptyenv())
data('ocean', package = 'FRegSigCom', envir = e)
o <- e$ocean
if (length(o) < 5 || nrow(o[[1]]) != 116L) stop('Unexpected ocean dataset')
o_labels <- list('Salinity (PSS-78)', expression('Potential density (kg m'^- 3 * ')'),
  expression('Temperature (' * degree * C * ')'),
  expression('Oxygen (' * mu * 'mol kg'^- 1 * ')'),
  expression('Chloropigment (' * mu * 'g L'^- 1 * ')'))
o_panels <- lapply(1:5, function(i) plot_raw_curve_panel(as.matrix(o[[i]]),
  seq(0, 200, length.out = ncol(o[[i]])), 'Depth (m)', o_labels[[i]], letters[i]))
# Local print-size overrides; retain the shared theme for other uses.
o_panels <- lapply(o_panels, function(p) p +
  theme(axis.title = element_text(size = 16), axis.text = element_text(size = 14),
    plot.tag = element_text(size = 16)))
save_raw_curve_pdf('Fig1_ocean_raw_curves', patchwork::wrap_plots(o_panels, ncol = 3), 13.2, 8.6)

# Read raw SAPFLUXNET CSVs
source('../methods/load.R')
source('../experiments/protocol.R')
source('../experiments/data.R')
cfg <- make_experiment_config('sapflow', 12L)
cfg$dataset <- 'sapflow'
cfg$sapflow_dir <- 'inputs'
s <- read_application_data(cfg)
if (nrow(s$Y) != 358L) stop('Expected 358 strictly complete Sapflow days')
sp <- c(list(s$Y), lapply(seq_len(5), function(j) matrix(s$X[, j,], nrow = nrow(s$Y))))
# Two-line labels leave room for full variable names within each raw-curve panel.
s_labels <- list(expression(atop('Sap flux density', '(cm'^3 * ' cm'^- 2 * ' h'^- 1 * ')')),
  expression(atop('Shortwave radiation', '(W m'^- 2 * ')')),
  expression(atop('Air temperature', '(' * degree * C * ')')),
  expression(atop('Vapour pressure deficit', '(kPa)')),
  expression(atop('Wind speed', '(m s'^- 1 * ')')),
  expression(atop('Relative humidity', '(%)')))
sp_panels <- lapply(seq_along(sp), function(i) plot_raw_curve_panel(sp[[i]],
  seq(0, 23.5, length.out = ncol(sp[[i]])), 'Nominal solar time (h)', s_labels[[i]], letters[i]))
sp_panels <- lapply(sp_panels, function(p) p +
  theme(axis.title = element_text(size = 24), axis.text = element_text(size = 18),
    plot.tag = element_text(size = 20)))
save_raw_curve_pdf('Fig6_sapflow_raw_curves', patchwork::wrap_plots(sp_panels, ncol = 3), 13.2, 8.6)
