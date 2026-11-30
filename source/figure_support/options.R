# Archived manuscript figure display settings and fixed anchor identifiers.
# Ocean: illustrative fit at the modal architecture (20, 18, 20).
OCEAN_ANCHOR_SPLIT <- 51L
# Sap-flow: median MSPE among fits at the modal architecture (20, 8, 20).
SAPFLOW_ANCHOR_SPLIT <- 53L

# Ocean panels are selected by pairwise distance
OCEAN_CASE_IDS <- NULL
OCEAN_CASE_DESCRIPTIONS <- NULL
SAPFLOW_CASE_IDS <- c('2013-06-18', '2013-04-28', '2013-11-17', '2013-11-27')
SAPFLOW_CASE_DESCRIPTIONS <- c('low-variation day', 'typical-mean-flow day',
  'upper-quartile-mean-flow day', 'high-amplitude day')

# Main text figures: architecture, pointwise accuracy, predictions, coefficients

METHOD_COLORS <- c(Observed = '#202020', SR = '#245F91',
  SC = '#C4773B', PLS = '#45846F')
METHOD_LINETYPES <- c(Observed = 'solid', SR = 'dashed', SC = 'dotdash', PLS = 'dotted')
DISPLAY_SELECT <- select_method_labels

SIGNED_COLORS <- c(negative = '#376E9B', zero = '#F7F6F3', positive = '#C77645')
