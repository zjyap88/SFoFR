# Eight comparison, prediction and coefficient figures (Figs 2–5 and 7–10).
if (!requireNamespace('ggplot2', quietly = TRUE)) stop('Install ggplot2')
if (!requireNamespace('patchwork', quietly = TRUE)) stop('Install patchwork')
if (!requireNamespace('grid', quietly = TRUE)) stop('The base R grid package is missing.')
suppressPackageStartupMessages(library(ggplot2))

comparison_figure_dir <- figure_output_dir
dir.create(comparison_figure_dir, recursive = TRUE, showWarnings = FALSE)
stopifnot(file.exists(file.path(results_directory, 'ocean_results.csv')),
  file.exists(file.path(results_directory, 'sapflow_results.csv')),
  file.exists('anchors/fits/ocean_predictions.rds'),
  file.exists('anchors/fits/sapflow_predictions.rds'))

comparison_plot_theme <- function(base_size = 11) {
  theme_classic(base_size = base_size) +
    theme(plot.title = element_blank(), plot.subtitle = element_blank(),
    strip.background = element_blank(), strip.text = element_text(size = 11, hjust = 0),
    plot.tag = element_text(size = 11, face = 'plain'), plot.tag.position = c(.01, .99),
    axis.title = element_text(size = 10), axis.text = element_text(size = 9),
    legend.title = element_blank(), legend.text = element_text(size = 9), plot.margin = margin(8, 8, 8, 8))
}
save_comparison_pdf <- function(name, p, width, height) {
  f <- file.path(comparison_figure_dir, name)
  ggsave(paste0(f, '.pdf'), plot = p, width = width, height = height,
    units = 'in', device = 'pdf', limitsize = FALSE, useDingbats = FALSE)
  message('Saved: ', name)
}

read_prediction_anchor <- function(study, expected_split) {
  anchor_name <- if (study == 'ocean') 'ocean_predictions.rds' else
    'sapflow_predictions.rds'
  path <- file.path('anchors', 'fits', anchor_name)
  z <- readRDS(path)
  names(z$predictions) <- archived_method_names(names(z$predictions))
  if (!is.list(z) || !identical(as.character(z$study), study) ||
    as.integer(z$split) != as.integer(expected_split))
  stop('Wrong publication figure anchor: ', path)
  obs <- as.matrix(z$observed)
  for (m in c('SR', 'SC', 'PLS')) {
    if (is.null(z$predictions[[m]]) || !identical(dim(as.matrix(z$predictions[[m]])), dim(obs)))
      stop('Missing/mismatched three-model predictions for ', study, ': ', m)
  }
  z
}

application_results <- rbind(
  read_archived_results(file.path(results_directory, 'ocean_results.csv')),
  read_archived_results(file.path(results_directory, 'sapflow_results.csv')))
application_results <- subset(application_results, study %in% c('ocean', 'sapflow') &
  method %in% c('SR', 'SC', 'PLS') & ok == TRUE)
if (nrow(application_results) != 1800L) stop('Expected 1800 completed application fits')

# Dataset-specific architecture heatmaps. Discrete levels strictly numeric ascending.
plot_architecture_frequencies <- function(study) {
  d <- application_results[application_results$study == study & application_results$method == 'SR' &
    application_results$variant == 'stepwise',, drop = FALSE]
  if (nrow(d) != 100L) stop('Expected 100 SR Select splits: ', study)
  lm_vals <- c(6L, 10L, 15L, 20L)
  li_vals <- c(4L, 6L, 8L, 10L, 12L, 14L, 16L, 18L, 20L)
  g <- expand.grid(L_main = lm_vals, L_int = li_vals)
  ids <- paste(d$L_main, d$L_int, sep = ':')
  if (any(!ids %in% paste(g$L_main, g$L_int, sep = ':')))
    stop('Unknown archived architecture: ', study)
  g$count <- as.integer(table(factor(ids, levels = paste(g$L_main, g$L_int, sep = ':'))))
  g$eligible <- g$L_int <= g$L_main
  g$x <- factor(g$L_main, levels = lm_vals)
  g$y <- factor(g$L_int, levels = li_vals)
  if (sum(g$count) != 100L || any(g$count[!g$eligible] > 0L)) stop('Architecture frequency error')
  p <- ggplot(g, aes(x = x, y = y)) +
    geom_tile(data = g[!g$eligible,], fill = '#E0E2E5', colour = 'white', linewidth = .35) +
    geom_tile(data = g[g$eligible,], aes(fill = count), colour = 'white', linewidth = .35) +
    geom_text(data = g[g$eligible & g$count >= 5,],
    aes(label = paste0(count, '%'), colour = count >= 45), size = 3, show.legend = FALSE) +
    scale_color_manual(values = c('FALSE' = '#262626', 'TRUE' = 'white'), guide = 'none') +
    scale_fill_gradient(low = '#FFFFFF', high = '#245F91', limits = c(0, 100),
    breaks = c(0, 25, 50, 75, 100), name = 'Frequency (%)') + scale_x_discrete(drop = FALSE) +
    scale_y_discrete(drop = FALSE) +
    coord_fixed(ratio = .82) + labs(x = expression(L[M]), y = expression(L[I])) +
    comparison_plot_theme() + theme(legend.position = 'right',
    legend.title = element_text(size = 9))
  p
}

# Test pointwise RMSE: sqrt of pooled pointwise MSE, not mean splitwise RMSE.
plot_pointwise_rmse <- function(study) {
  pointwise_file <- file.path(results_directory, paste0(study, '_pointwise.csv'))
  if (!file.exists(pointwise_file)) stop('Missing supplied pointwise data: ', pointwise_file)
  d <- read_archived_results(pointwise_file)
  d <- d[d$study == study & ((d$method == 'SR' & d$variant == 'stepwise') |
    (d$method == 'SC' & d$variant == 'stepwise') |
    (d$method == 'PLS' & d$variant == 'selected')),, drop = FALSE]
  if ('scenario' %in% names(d)) d <- d[d$scenario == 'random_daily',, drop = FALSE]
  n_expected <- if (study == 'ocean') 101L else 48L
  keys <- c('method', 'variant', 't_index', 't')
  stopifnot(nrow(d) == 300L * n_expected, all(is.finite(d$MSE)),
    !anyDuplicated(d[c(keys, 'split')]), setequal(d$split, seq_len(100L)))
  counts <- aggregate(d$split, d[keys], length)
  stopifnot(all(counts$x == 100L))
  d <- aggregate(d['MSE'], d[keys], mean)
  if (nrow(d) != 3L * n_expected || length(unique(d$t_index)) != n_expected)
    stop('Pointwise curves incomplete: ', study)
  d$position <- if (study == 'ocean') 200 * d$t else 23.5 * d$t
  d$model <- factor(d$method, levels = c('SR', 'SC', 'PLS'))
  ggplot(d, aes(x = position, y = sqrt(MSE), colour = model, linetype = model)) +
    geom_line(linewidth = .76) + scale_colour_manual(values = METHOD_COLORS[c('SR', 'SC', 'PLS')],
    labels = DISPLAY_SELECT[c('SR', 'SC', 'PLS')], drop = FALSE) +
    scale_linetype_manual(values = METHOD_LINETYPES[c('SR', 'SC', 'PLS')],
    labels = DISPLAY_SELECT[c('SR', 'SC', 'PLS')], drop = FALSE) +
    labs(x = if (study == 'ocean') 'Depth (m)' else 'Nominal solar time (h)',
    y = if (study == 'ocean') 'RMSE (PSS-78 scale)' else expression('RMSE (cm'^3 * ' cm'^- 2 * ' h'^- 1 * ')')) +
    guides(color = guide_legend(nrow = 1), linetype = guide_legend(nrow = 1)) +
    comparison_plot_theme() + theme(legend.position = 'bottom', legend.key.width = grid::unit(25, 'mm'))
}

plot_anchor_predictions <- function(study, anchor, case_ids, case_descriptions) {
  k_cases <- length(case_ids)
  if (k_cases < 2L || k_cases > 4L || length(case_descriptions) != k_cases || anyDuplicated(case_ids))
    stop('Specify 2-4 distinct observed-only cases and matching descriptions')
  if (study == 'sapflow' && k_cases != 4L)
    stop('The unchanged Sapflow figure requires its original four cases')
  ids <- match(as.character(case_ids), as.character(anchor$test_ids))
  if (anyNA(ids)) stop('One or more chosen examples are NOT in the anchor test split: ',
    paste(case_ids[is.na(ids)], collapse = ', '))
  if (length(anchor$x) != ncol(anchor$observed)) stop('Observation grid mismatch')
  letters_k <- paste0('(', letters[seq_len(k_cases)], ')')
  collect <- vector('list', 4L * k_cases)
  k <- 0L
  for (j in seq_along(ids)) {
    for (m in c('Observed', 'SR', 'SC', 'PLS')) {
      k <- k + 1L
      yy <- if (m == 'Observed') anchor$observed[ids[j],] else anchor$predictions[[m]][ids[j],]
      collect[[k]] <- data.frame(panel = letters_k[j], x = as.numeric(anchor$x), y = as.numeric(yy), method = m)
    }
  }
  dat <- do.call(rbind, collect)
  dat$panel <- factor(dat$panel, levels = letters_k)
  dat$method <- factor(dat$method, levels = c('Observed', 'SR', 'SC', 'PLS'))
  p <- ggplot(dat, aes(x = x, y = y, colour = method, linetype = method)) + geom_line(linewidth = .79) +
    facet_wrap( ~ panel, ncol = 2, scales = if (study == 'ocean') 'fixed' else 'free_y') +
    scale_colour_manual(values = METHOD_COLORS, labels = DISPLAY_SELECT, drop = FALSE) +
    scale_linetype_manual(values = METHOD_LINETYPES, labels = DISPLAY_SELECT, drop = FALSE) +
    labs(x = if (study == 'ocean') 'Depth (m)' else 'Nominal solar time (h)',
    y = if (study == 'ocean') 'Salinity (PSS-78)' else
      expression('Sap flux density (cm'^3 * ' cm'^- 2 * ' h'^- 1 * ')')) +
    guides(color = guide_legend(nrow = 1), linetype = guide_legend(nrow = 1)) +
    comparison_plot_theme() + theme(legend.position = 'bottom', legend.key.width = grid::unit(25, 'mm'),
    axis.title = element_text(size = 18), axis.text = element_text(size = 16),
    legend.text = element_text(size = 16),
    strip.text = element_text(size = 16, hjust = 0), strip.background = element_blank())
  list(plot = p)
}

# Coefficient colour bar: exactly three ticks and zero centred.
# Retain the untitled numeric scale; enlarge local title styling without adding a title.
format_colorbar_number <- function(z) {
  if (!is.finite(z)) stop('Non-finite colour-bar break.')
  if (abs(z) < 1e-12) return('0')
  x <- signif(z, 2L)
  format(x, scientific = abs(x) < 0.001 || abs(x) >= 10000, trim = TRUE)
}
plot_coefficient_surface <- function(z, x, y, xlab, ylab, letter, reverse_y = FALSE, domain_max = NULL) {
  z <- as.matrix(z)
  if (!all(dim(z) == c(length(x), length(y))) || any(!is.finite(z)))
    stop('Non-finite or nonconformable coefficient surface (', letter, ')')
  A <- max(abs(z))
  if (A == 0) A <- 1e-10
  df <- data.frame(x = rep(x, times = length(y)), y = rep(y, each = length(x)), value = as.vector(z))
  p <- ggplot(df, aes(x = x, y = y, fill = value)) + geom_raster(interpolate = TRUE) +
    scale_fill_gradient2(low = SIGNED_COLORS['negative'],
    mid = SIGNED_COLORS['zero'], high = SIGNED_COLORS['positive'],
    midpoint = 0, limits = c(- A, A), breaks = c(- A, 0, A),
    labels = vapply(c(- A, 0, A), format_colorbar_number, character(1)), name = NULL,
    guide = guide_colorbar(direction = 'horizontal',
    barwidth = grid::unit(70, 'mm'), barheight = grid::unit(4.5, 'mm'),
    title = NULL, label.position = 'bottom')) + labs(x = xlab, y = ylab, tag = paste0('(', letter, ')')) +
    coord_fixed(ratio = 1, expand = FALSE) + comparison_plot_theme(base_size = 11) +
    theme(legend.position = 'bottom', legend.text = element_text(size = 20),
    legend.title = element_text(size = 22), plot.tag = element_text(size = 20),
    legend.margin = margin(0, 0, 0, 0), legend.box.margin = margin(0, 0, 0, 0), plot.margin = margin(7, 6, 4, 6),
    axis.title = element_text(size = 22), axis.text = element_text(size = 20))

  if (!is.null(domain_max)) {
    ticks <- if (domain_max >= 100) seq(0, domain_max, by = 50) else c(0, 5, 10, 15, 20)
    p <- p + scale_x_continuous(breaks = ticks, expand = expansion(mult = 0))
    if (reverse_y)
      p <- p + scale_y_reverse(breaks = ticks, expand = expansion(mult = 0))
    else
      p <- p + scale_y_continuous(breaks = ticks, expand = expansion(mult = 0))
  } else if (reverse_y) p <- p + scale_y_reverse(expand = expansion(mult = 0))
  p
}

save_seven_coefficient_panels <- function(name, plots, width = 16.8, height = 8.8) {
  if (length(plots) != 7L) stop('Expected exactly seven coefficient panels')
  draw_coefficient_panels <- function() {
    grid::grid.newpage()
    lay <- grid::grid.layout(nrow = 2, ncol = 8, widths = grid::unit(rep(1, 8), 'null'),
      heights = grid::unit(c(1, 1), 'null'))
    grid::pushViewport(grid::viewport(layout = lay))
    on.exit(grid::popViewport(), add = TRUE)
    for (i in seq_len(4L)) {
      print(plots[[i]], newpage = FALSE, vp = grid::viewport(layout.pos.row = 1L,
        layout.pos.col = c(2L * i - 1L, 2L * i)))
    }
    for (i in seq_len(3L)) {
      print(plots[[i + 4L]], newpage = FALSE, vp = grid::viewport(layout.pos.row = 2L,
        layout.pos.col = c(2L * i, 2L * i + 1L)))
    }
  }
  pdf(file.path(comparison_figure_dir, paste0(name, '.pdf')), width = width, height = height, useDingbats = FALSE)
  tryCatch(draw_coefficient_panels(), finally = dev.off())
  message('Saved: ', name)
}

plot_anchor_coefficients <- function(study) {
  root <- file.path('anchors', 'fits')
  coeff_name <- if (study == 'ocean')
  'ocean_coefficients.rds' else
    'sapflow_coefficients.rds'
  cobj <- readRDS(file.path(root, coeff_name))
  if (!isTRUE(cobj$original_predictor_units)) stop('Coefficient scales not original units')
  if (study == 'ocean') {
    mains <- c('MAIN_1', 'MAIN_2')
    ints <- 'INT_2_2'
    if (!all(mains %in% names(cobj$main)) || !all(ints %in% names(cobj$interaction)))
      stop('Ocean anchor missing required effects')
    sx <- 200 * cobj$s_grid
    ty <- 200 * cobj$t_grid
    ix <- 200 * cobj$interaction_grid
    slice <- which.min(abs(ty - 50))
    if (abs(ty[slice] - 50) > 1) stop('Ocean 50 m slice unavailable.')
    plots <- list(plot_coefficient_surface(cobj$main[[mains[1]]], sx, ty, 's (m)', 't (m)', 'a', TRUE, 200),
      plot_coefficient_surface(cobj$main[[mains[2]]], sx, ty, 's (m)', 't (m)', 'b', TRUE, 200),
      plot_coefficient_surface(cobj$interaction[[ints]][,, slice], ix, ix, 'u (m)', 'v (m)', 'c', TRUE, 200))
    p <- patchwork::wrap_plots(plots, ncol = 3)
    save_comparison_pdf('Fig5_ocean_coefficients_split051', p, 16.4, 6.0)
  } else {
    mains <- c('MAIN_1', 'MAIN_2', 'MAIN_3', 'MAIN_5')
    ints <- c('INT_1_2', 'INT_1_3', 'INT_1_5')
    if (!all(mains %in% names(cobj$main)) || !all(ints %in% names(cobj$interaction)))
      stop('Sapflow anchor missing required effects')
    sx <- 23.5 * cobj$s_grid
    ty <- 23.5 * cobj$t_grid
    ix <- 23.5 * cobj$interaction_grid
    slice <- which.min(abs(ty - 14))
    if (abs(ty[slice] - 14) > 0.26) stop('Sapflow nominal 14:00 slice unavailable')
    pmain <- lapply(seq_along(mains), function(i)
      plot_coefficient_surface(cobj$main[[mains[i]]], sx, ty, 's (h)', 't (h)', letters[i], FALSE, 23.5))
    pint <- lapply(seq_along(ints), function(i)
      plot_coefficient_surface(cobj$interaction[[ints[i]]][,, slice], ix, ix,
      'u (h)', 'v (h)', letters[i + 4L], FALSE, 23.5))
    # Seven panels are included at 0.8 linewidth; increase text locally for this figure.
    panels <- lapply(c(pmain, pint), function(p) p +
      theme(axis.title = element_text(size = 26), axis.text = element_text(size = 24),
        legend.title = element_text(size = 26), legend.text = element_text(size = 24),
        plot.tag = element_text(size = 24)))
    save_seven_coefficient_panels('Fig10_sapflow_coefficients_split053', panels)
  }
}

ocean_anchor <- read_prediction_anchor('ocean', OCEAN_ANCHOR_SPLIT)
sapflow_anchor <- read_prediction_anchor('sapflow', SAPFLOW_ANCHOR_SPLIT)
for (study in c('ocean', 'sapflow')) {
  fig_arch <- plot_architecture_frequencies(study)
  if (study == 'ocean') {
    save_comparison_pdf('Fig2_ocean_architecture', fig_arch, 6.5, 5.6)
  } else {
    save_comparison_pdf('Fig7_sapflow_architecture', fig_arch, 6.5, 5.6)
  }
  fig_rmse <- plot_pointwise_rmse(study)
  save_comparison_pdf(if (study == 'ocean') 'Fig3_ocean_pointwise_RMSE'
    else 'Fig8_sapflow_pointwise_RMSE', fig_rmse, 7.4, 4.3)
}

select_ocean_observed_profiles <- function(anchor, max_shape_correlation = 0.92) {
  Y <- as.matrix(anchor$observed)
  n <- nrow(Y)
  m <- ncol(Y)
  if (n < 4L || m < 3L || any(!is.finite(Y)))
    stop('Invalid held-out Ocean curves for observed-only shape selection')
  if (length(anchor$test_ids) != n || length(anchor$x) != m)
    stop('Ocean anchor sample IDs or depth grid disagree with observations')

  means <- rowMeans(Y)
  ranges <- apply(Y, 1L, function(v) diff(range(v)))
  peaks <- anchor$x[max.col(Y, ties.method = 'first')]
  centered <- sweep(Y, 1L, means, '-')
  rms <- sqrt(rowMeans(centered^2))
  shape <- sweep(centered, 1L, pmax(rms, 1e-10), '/')
  shape_distance <- as.matrix(dist(shape)) / sqrt(m)
  shape_corr <- 1 - shape_distance^2 / 2
  shape_corr[shape_corr > 1] <- 1
  shape_corr[shape_corr < - 1] <- - 1
  stopifnot(is.matrix(shape_corr), all(dim(shape_corr) == c(n, n)))
  diag(shape_corr) <- 1

  lowest_mean <- which.min(means)
  typical_mean <- setdiff(order(abs(means - median(means))), lowest_mean)[1L]
  largest_range <- setdiff(order(- ranges), c(lowest_mean, typical_mean))[1L]
  latest_peak <- setdiff(order(- peaks), c(lowest_mean, typical_mean, largest_range))[1L]
  keep <- largest_range

  cutoff <- sqrt(2 * (1 - max_shape_correlation))
  all_candidates <- setdiff(seq_len(n), keep)
  chosen <- integer()
  quality_met <- FALSE
  for (k_cases in c(4L, 3L, 2L)) {
    comb <- combn(all_candidates, k_cases - 1L)
    if (is.null(dim(comb))) comb <- matrix(comb, nrow = k_cases - 1L)
    scores <- vapply(seq_len(ncol(comb)), function(j) {
      idx <- c(keep, comb[, j])
      dd <- shape_distance[idx, idx, drop = FALSE]
      pair <- dd[upper.tri(dd)]
      c(min_distance = min(pair), mean_distance = mean(pair),
        mean_centrality = mean(rowMeans(shape_distance)[idx]))
    }, numeric(3L))
    ranks <- order(- scores['min_distance',],- scores['mean_distance',], scores['mean_centrality',])
    j <- ranks[1L]
    if (scores['min_distance', j] >= cutoff - 1e-10 || k_cases == 2L) {
      chosen <- c(keep, comb[, j])
      quality_met <- scores['min_distance', j] >= cutoff - 1e-10
      break
    }
  }
  if (length(chosen) < 2L || length(chosen) > 4L || !keep %in% chosen)
    stop('Observed-only diversity selection failed its invariants')
  if (length(chosen) != 4L)
    stop('Ocean Fig4 requires four distinct observed-only profiles; ',
    'the original diversity criterion retained fewer. ',
    'reconcile the figure and caption instead of changing selection silently.')

  # Preserve the original distinctive high-range profile in panel (c).
  others <- setdiff(chosen, keep)
  others <- others[order(peaks[others], means[others], as.character(anchor$test_ids[others]))]
  ordered <- if (length(chosen) >= 3L)
  c(others[1:2], keep, if (length(others) == 3L) others[3L]) else c(others, keep)
  stopifnot(length(ordered) == length(chosen), !anyDuplicated(ordered))

  ids <- as.character(anchor$test_ids[ordered])
  descriptions <- sprintf('Observed salinity shape (range %.3f; maximum at %.1f m)',
    ranges[ordered], peaks[ordered])
  if (length(ordered) >= 3L)
    descriptions[3L] <- paste0('Retained high-range observed profile: ', descriptions[3L])
  list(ids = ids, descriptions = descriptions, n_cases = length(ordered))
}
if (is.null(OCEAN_CASE_IDS)) {
  ocean_cases <- select_ocean_observed_profiles(ocean_anchor)
  OCEAN_CASE_IDS <- ocean_cases$ids
  OCEAN_CASE_DESCRIPTIONS <- ocean_cases$descriptions
}
pp_o <- plot_anchor_predictions('ocean', ocean_anchor, OCEAN_CASE_IDS, OCEAN_CASE_DESCRIPTIONS)
pp_s <- plot_anchor_predictions('sapflow', sapflow_anchor, SAPFLOW_CASE_IDS, SAPFLOW_CASE_DESCRIPTIONS)
save_comparison_pdf('Fig4_ocean_predictions_split051', pp_o$plot, 11.7,
  if (length(OCEAN_CASE_IDS) == 2L) 4.5 else 7.1)
save_comparison_pdf('Fig9_sapflow_predictions_split053', pp_s$plot, 11.7, 7.1)
plot_anchor_coefficients('ocean')
plot_anchor_coefficients('sapflow')

message('Eight comparison/prediction/coefficient PDF figures generated.')
