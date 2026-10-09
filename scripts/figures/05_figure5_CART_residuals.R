# FIGURE 05 + SUPPLEMENTARY RESIDUAL DIAGNOSTIC ================================
# REPRODUCE APPROVED SPS CART DIAGNOSTIC WITH CANONICAL WY1950-2026 INPUTS
#
# SPS source:
#   2-CART-M3-resid.r
#
# Main Figure 5:
#   residual CART using September PDSI, April-June precipitation, Tmin and Tmax.
#
# Supplementary diagnostic:
#   SWE-expected flow, residual distribution, and residual-predictor relations.
#
# CART thresholds are diagnostic partitions and are deliberately re-estimated
# from the canonical data; old threshold values are not hard-coded.
# =============================================================================

rm(list = ls())
gc()

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(ggpubr)
  library(rpart)
  library(rpart.plot)
  library(broom)
  library(grid)
})

if (!file.exists("scripts/00_setup.R")) {
  stop("Run this script from the UCRBSnowFlow repository root.")
}
source("scripts/00_setup.R")
source(file.path(repo_root, "R", "figure_style.R"))

set.seed(462026)

main_out <- file.path(figure_dir, "main")
supp_out <- file.path(figure_dir, "supplementary")
aud_dir <- file.path(audit_dir, "figures", "Figure5_CART")
for (dd in c(main_out, supp_out, aud_dir)) {
  dir.create(dd, recursive = TRUE, showWarnings = FALSE)
}

dat <- as.data.table(readRDS(analysis_input_file))
dat <- dat[get(YEAR_COL) %in% ANALYSIS_YEARS]
setorderv(dat, YEAR_COL)

required <- c(
  "wyears", "Flow_spg", "SWE_Ap1st",
  "PDSI_sept", "PCPN_spg", "Tmin_spg", "Tmax_spg"
)
missing <- setdiff(required, names(dat))
if (length(missing)) {
  stop("CART input missing columns: ", paste(missing, collapse = ", "))
}
if (any(!is.finite(as.matrix(dat[, ..required])))) {
  stop("CART input contains non-finite required values.")
}

swe_thr <- SWE_CLASSIFICATION_THRESHOLD_MM
flow_thr <- sps_flow_threshold(as.data.frame(dat))

cart_data <- as_tibble(dat) %>%
  mutate(
    year = wyears,
    q = Flow_spg,
    year_type = sps_year_type(
      SWE_Ap1st, Flow_spg,
      swe_median = swe_thr,
      flow_median = flow_thr
    ),
    year_type = factor(
      year_type,
      levels = c("Other", "Paradox Dry", "Paradox Wet")
    )
  ) %>%
  transmute(
    year,
    q,
    year_type,
    `April 1 SWE` = SWE_Ap1st,
    `September PDSI` = PDSI_sept,
    `April-June PCPN` = PCPN_spg,
    `April-June Tmin` = Tmin_spg,
    `April-June Tmax` = Tmax_spg
  )

# -----------------------------------------------------------------------------
# First-order SWE expectation and residual
# -----------------------------------------------------------------------------

lm_M0_swe <- lm(q ~ `April 1 SWE`, data = cart_data)

cart_data <- cart_data %>%
  mutate(
    q_M0_expected = predict(lm_M0_swe, newdata = cart_data),
    q_resid = q - q_M0_expected
  )

year_type_cols <- c(
  "Other" = SPS_OTHER,
  "Paradox Dry" = SPS_PD,
  "Paradox Wet" = SPS_PW
)

# -----------------------------------------------------------------------------
# Supplementary residual diagnostic (approved S4 style)
# -----------------------------------------------------------------------------

legend_style <- theme(
  legend.position = "bottom",
  legend.direction = "horizontal",
  legend.title = element_text(face = "bold"),
  legend.key.width = unit(0.45, "cm"),
  legend.key.height = unit(0.35, "cm"),
  legend.spacing.x = unit(0.08, "cm"),
  legend.box.spacing = unit(0.05, "cm"),
  legend.margin = margin(t = 0, r = 0, b = 0, l = 0)
)

legend_guide <- guides(
  fill = guide_legend(
    nrow = 1,
    byrow = TRUE,
    title.position = "left",
    title.hjust = 0.5
  )
)

diag_theme <- sps_theme(11) +
  theme(
    axis.title.x = element_text(size = 11, face = "bold"),
    axis.title.y = element_text(size = 11, face = "bold")
  )

p_obs_expected <- ggplot(
  cart_data,
  aes(x = q_M0_expected, y = q, fill = year_type)
) +
  geom_abline(
    slope = 1, intercept = 0,
    linetype = "dashed", linewidth = 0.35, color = "black"
  ) +
  geom_point(
    shape = 21, size = 3, alpha = 0.9,
    color = "grey20", stroke = 0.25
  ) +
  scale_fill_manual(values = year_type_cols, name = "Year type") +
  labs(
    x = "SWE-expected April-July flow (MAF)",
    y = "Observed April-July flow (MAF)"
  ) +
  legend_guide +
  diag_theme

p_resid_obs <- ggplot(
  cart_data,
  aes(x = q, y = q_resid, fill = year_type)
) +
  geom_hline(
    yintercept = 0,
    linetype = "dashed", linewidth = 0.35, color = "black"
  ) +
  geom_point(
    shape = 21, size = 3, alpha = 0.9,
    color = "grey20", stroke = 0.25
  ) +
  scale_fill_manual(values = year_type_cols, name = "Year type") +
  labs(
    x = "Observed April-July flow (MAF)",
    y = "M0 residual (MAF)"
  ) +
  legend_guide +
  diag_theme

p_resid_hist <- ggplot(
  cart_data,
  aes(x = q_resid, fill = year_type)
) +
  geom_vline(
    xintercept = 0,
    linetype = "dashed", linewidth = 0.35, color = "black"
  ) +
  geom_histogram(
    bins = 18,
    color = "grey20",
    linewidth = 0.3,
    alpha = 0.85,
    position = "identity"
  ) +
  scale_fill_manual(values = year_type_cols, name = "Year type") +
  labs(
    x = "M0 residual (MAF)",
    y = "Number of years"
  ) +
  legend_guide +
  diag_theme

resid_long <- cart_data %>%
  select(
    year, year_type, q_resid,
    `September PDSI`, `April-June PCPN`, `April-June Tmin`, `April-June Tmax`
  ) %>%
  pivot_longer(
    cols = c(
      `September PDSI`, `April-June PCPN`,
      `April-June Tmin`, `April-June Tmax`
    ),
    names_to = "predictor",
    values_to = "value"
  )

p_resid_predictors <- ggplot() +
  geom_hline(
    yintercept = 0,
    linetype = "dashed", linewidth = 0.35, color = "black"
  ) +
  geom_point(
    data = resid_long,
    aes(x = value, y = q_resid, fill = year_type),
    shape = 21, size = 3, alpha = 0.9,
    color = "grey20", stroke = 0.25
  ) +
  scale_fill_manual(values = year_type_cols, name = "Year type") +
  geom_smooth(
    data = resid_long,
    aes(x = value, y = q_resid),
    method = "lm",
    se = FALSE,
    linewidth = 0.6,
    color = "#67000d"
  ) +
  facet_wrap(~ predictor, scales = "free_x", ncol = 4) +
  labs(x = NULL, y = "M0 residual (MAF)") +
  legend_guide +
  diag_theme

common_legend <- ggpubr::get_legend(
  p_obs_expected + legend_style
)

p_obs_expected_noleg <- p_obs_expected + theme(legend.position = "none")
p_resid_obs_noleg <- p_resid_obs + theme(legend.position = "none")
p_resid_hist_noleg <- p_resid_hist + theme(legend.position = "none")
p_resid_predictors_noleg <- p_resid_predictors + theme(legend.position = "none")

diag_top <- ggpubr::ggarrange(
  p_obs_expected_noleg,
  p_resid_obs_noleg,
  p_resid_hist_noleg,
  ncol = 3,
  align = "h",
  widths = c(1, 1, 1.2),
  labels = c("a)", "b)", "c)"),
  font.label = list(size = 11, face = "bold")
)

diag_panels <- ggpubr::ggarrange(
  diag_top,
  p_resid_predictors_noleg,
  ncol = 1,
  align = "v",
  heights = c(1, 0.9),
  labels = c("", "d)"),
  font.label = list(size = 11, face = "bold")
)

diag_full <- ggpubr::ggarrange(
  diag_panels,
  common_legend,
  ncol = 1,
  heights = c(1, 0.08)
)

diag_file <- file.path(
  supp_out,
  sprintf(
    "FigureS4_M0_residual_diagnostic_%d_%d.png",
    ANALYSIS_START, ANALYSIS_END
  )
)

ggsave(
  filename = diag_file,
  plot = diag_full,
  width = 11,
  height = 6.5,
  units = "in",
  dpi = 600,
  bg = "white"
)

# -----------------------------------------------------------------------------
# CART: exact approved structural settings
# -----------------------------------------------------------------------------

cart_tree <- rpart(
  q_resid ~ `September PDSI` + `April-June PCPN` +
    `April-June Tmin` + `April-June Tmax`,
  data = cart_data,
  method = "anova",
  cost = c(
    `September PDSI` = 1,
    `April-June PCPN` = 1.1,
    `April-June Tmin` = 2,
    `April-June Tmax` = 2
  ),
  control = rpart.control(
    minsplit = 8,
    minbucket = 8,
    cp = 0.0001,
    maxcompete = 4,
    maxdepth = 3,
    maxsurrogate = 5,
    usesurrogate = 2,
    xval = 10
  )
)

cart_tree_plot <- cart_tree

cart_data_lab <- cart_data %>%
  mutate(
    leaf = as.integer(
      row.names(cart_tree_plot$frame)[cart_tree_plot$where]
    )
  )

tree_leaf_ids <- as.integer(row.names(cart_tree_plot$frame))[
  cart_tree_plot$frame$var == "<leaf>"
]

if (length(setdiff(tree_leaf_ids, unique(cart_data_lab$leaf))) ||
    length(setdiff(unique(cart_data_lab$leaf), tree_leaf_ids))) {
  stop("CART leaf assignment failed.")
}

leaf_summary <- cart_data_lab %>%
  group_by(leaf) %>%
  summarise(
    n = n(),
    pct = 100 * n / nrow(cart_data_lab),
    mean_residual = mean(q_resid),
    median_residual = median(q_resid),
    mean_flow = mean(q),
    mean_M0_expected = mean(q_M0_expected),
    mean_swe = mean(`April 1 SWE`),
    mean_pcpn = mean(`April-June PCPN`),
    mean_pdsi = mean(`September PDSI`),
    mean_tmin = mean(`April-June Tmin`),
    mean_tmax = mean(`April-June Tmax`),
    .groups = "drop"
  ) %>%
  arrange(mean_residual)

leaf_counts_wide <- cart_data_lab %>%
  count(leaf, year_type) %>%
  tidyr::pivot_wider(
    names_from = year_type,
    values_from = n,
    values_fill = 0
  )

for (nm in c("Paradox Dry", "Paradox Wet", "Other")) {
  if (!nm %in% names(leaf_counts_wide)) {
    leaf_counts_wide[[nm]] <- 0L
  }
}

leaf_table <- leaf_summary %>%
  left_join(leaf_counts_wide, by = "leaf") %>%
  arrange(mean_residual)

node_labels <- leaf_table %>%
  mutate(
    label = sprintf(
      "ΔQ = %+.2f MAF\nmean Q = %.2f MAF\nn = %d\nPD=%d | PW=%d | O=%d",
      mean_residual,
      mean_flow,
      n,
      `Paradox Dry`,
      `Paradox Wet`,
      Other
    )
  )

node_fun <- function(x, labs, digits, varlen) {
  node_id <- as.integer(row.names(x$frame))
  out <- labs
  is_leaf <- x$frame$var == "<leaf>"

  for (i in which(is_leaf)) {
    this_node <- node_id[i]
    if (this_node %in% node_labels$leaf) {
      out[i] <- node_labels$label[node_labels$leaf == this_node]
    }
  }
  out
}

figure_file <- file.path(
  main_out,
  sprintf(
    "Figure5_CART_M0_residual_%d_%d.png",
    ANALYSIS_START, ANALYSIS_END
  )
)

png(
  filename = figure_file,
  width = 6,
  height = 3,
  units = "in",
  res = 600
)

rpart.plot::rpart.plot(
  cart_tree_plot,
  type = 5,
  extra = 0,
  fallen.leaves = TRUE,
  box.palette = "RdBu",
  shadow.col = "grey",
  branch.lty = 1,
  branch.lwd = 1,
  split.cex = 0.85,
  tweak = 1,
  node.fun = node_fun,
  main = NULL
)

dev.off()

# -----------------------------------------------------------------------------
# Audits
# -----------------------------------------------------------------------------

cp_table <- as.data.frame(cart_tree$cptable)
m0_coef <- broom::tidy(lm_M0_swe)

leaf_years <- cart_data_lab %>%
  select(
    leaf,
    year,
    year_type,
    q,
    q_M0_expected,
    q_resid,
    `April 1 SWE`,
    `April-June PCPN`,
    `September PDSI`,
    `April-June Tmin`,
    `April-June Tmax`
  ) %>%
  arrange(leaf, year)

write.csv(
  m0_coef,
  file.path(aud_dir, "Figure5_M0_linear_coefficients.csv"),
  row.names = FALSE
)
write.csv(
  cp_table,
  file.path(aud_dir, "Figure5_CART_cp_table.csv"),
  row.names = FALSE
)
write.csv(
  leaf_table,
  file.path(aud_dir, "Figure5_CART_leaf_summary.csv"),
  row.names = FALSE
)
write.csv(
  leaf_years,
  file.path(aud_dir, "Figure5_CART_leaf_years.csv"),
  row.names = FALSE
)
write.csv(
  cart_data_lab,
  file.path(aud_dir, "Figure5_residual_diagnostic_dataset.csv"),
  row.names = FALSE
)
saveRDS(
  list(
    lm_M0_swe = lm_M0_swe,
    cart_tree = cart_tree,
    cart_data = cart_data_lab,
    leaf_table = leaf_table
  ),
  file.path(aud_dir, "Figure5_CART_objects.rds")
)

cat("\nFigure 5 and residual diagnostic reproduced successfully.\n")
cat("\nCanonical year-type counts:\n")
print(cart_data %>% count(year_type))
cat("\nCART terminal nodes:\n")
print(leaf_table)
cat("\nMain figure:\n  ", figure_file, "\n", sep = "")
cat("Supplementary diagnostic:\n  ", diag_file, "\n", sep = "")
