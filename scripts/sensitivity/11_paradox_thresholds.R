# SENSITIVITY 11 ===============================================================
# PARADOX-YEAR THRESHOLD SENSITIVITY
#
# Reviewer-response analysis:
#   1) canonical historical thresholds used by the manuscript;
#   2) sample-median split;
#   3) mean split;
#   4) stricter 60/40 percentile definition;
#   5) threshold-independent continuous SWE-flow departures.
#
# The canonical analysis period, threshold sources, paths, and output locations
# are inherited from scripts/00_setup.R and config/analysis_config.R.
# =============================================================================

rm(list = ls())
gc()

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

if (!file.exists("scripts/00_setup.R")) {
  stop("Run this script from within the UCRBSnowFlow repository.")
}
source("scripts/00_setup.R")
source(file.path(repo_root, "R", "figure_style.R"))

metric_out <- file.path(metric_dir, "sensitivity", "11_paradox_thresholds")
figure_out <- file.path(figure_dir, "sensitivity", "11_paradox_thresholds")
audit_out <- file.path(audit_dir, "sensitivity", "11_paradox_thresholds")
for (dd in c(metric_out, figure_out, audit_out)) {
  dir.create(dd, recursive = TRUE, showWarnings = FALSE)
}

dat <- as.data.table(readRDS(analysis_input_file))
dat <- dat[get(YEAR_COL) %in% ANALYSIS_YEARS]
setorderv(dat, YEAR_COL)

required_cols <- c(
  YEAR_COL, TARGET_COL, "SWE_Ap1st", "PDSI_sept",
  "PCPN_spg", "Tmin_spg", "Tmax_spg"
)
missing_cols <- setdiff(required_cols, names(dat))
if (length(missing_cols)) {
  stop("Sensitivity 11 input missing columns: ", paste(missing_cols, collapse = ", "))
}
if (nrow(dat) != N_ANALYSIS_YEARS ||
    !identical(as.integer(dat[[YEAR_COL]]), as.integer(ANALYSIS_YEARS))) {
  stop("Sensitivity 11 input does not match the configured analysis period.")
}
if (any(!is.finite(as.matrix(dat[, ..required_cols])))) {
  stop("Sensitivity 11 input contains non-finite required values.")
}

flow_ref <- dat[
  get(YEAR_COL) >= FLOW_CLASSIFICATION_REFERENCE_START &
    get(YEAR_COL) <= FLOW_CLASSIFICATION_REFERENCE_END
]
expected_ref_n <- FLOW_CLASSIFICATION_REFERENCE_END -
  FLOW_CLASSIFICATION_REFERENCE_START + 1L
if (nrow(flow_ref) != expected_ref_n) {
  stop("Finalized flow reference period is incomplete.")
}

swe <- dat[["SWE_Ap1st"]]
flow <- dat[[TARGET_COL]]
flow_ref_vec <- flow_ref[[TARGET_COL]]

canonical_swe <- SWE_CLASSIFICATION_THRESHOLD_MM
canonical_flow <- sps_flow_threshold(as.data.frame(dat))

thresholds <- data.table(
  definition = c(
    "Canonical historical thresholds",
    "Sample median split",
    "Mean split",
    "60/40 percentiles"
  ),
  swe_low = c(
    canonical_swe,
    stats::median(swe),
    mean(swe),
    as.numeric(stats::quantile(swe, 0.40, type = 7))
  ),
  swe_high = c(
    canonical_swe,
    stats::median(swe),
    mean(swe),
    as.numeric(stats::quantile(swe, 0.60, type = 7))
  ),
  flow_low = c(
    canonical_flow,
    stats::median(flow_ref_vec),
    mean(flow_ref_vec),
    as.numeric(stats::quantile(flow_ref_vec, 0.40, type = 7))
  ),
  flow_high = c(
    canonical_flow,
    stats::median(flow_ref_vec),
    mean(flow_ref_vec),
    as.numeric(stats::quantile(flow_ref_vec, 0.60, type = 7))
  )
)

thresholds[, definition := factor(
  definition,
  levels = c(
    "Canonical historical thresholds",
    "Sample median split",
    "Mean split",
    "60/40 percentiles"
  )
)]

classify <- function(swe, flow, swe_low, swe_high, flow_low, flow_high) {
  data.table::fcase(
    swe >= swe_high & flow >= flow_high, "High SWE-High flow",
    swe >= swe_high & flow <  flow_low,  "Paradox Dry",
    swe <  swe_low  & flow <  flow_low,  "Low SWE-Low flow",
    swe <  swe_low  & flow >= flow_high, "Paradox Wet",
    default = "Intermediate"
  )
}

classified <- rbindlist(lapply(seq_len(nrow(thresholds)), function(i) {
  data.table(
    definition = thresholds$definition[i],
    wyears = dat[[YEAR_COL]],
    SWE_Ap1st = swe,
    Flow_spg = flow,
    year_type = classify(
      swe, flow,
      thresholds$swe_low[i], thresholds$swe_high[i],
      thresholds$flow_low[i], thresholds$flow_high[i]
    )
  )
}))

class_levels <- c(
  "High SWE-High flow", "Paradox Dry", "Low SWE-Low flow",
  "Paradox Wet", "Intermediate"
)
classified[, year_type := factor(year_type, levels = class_levels)]

class_counts <- classified[
  , .(n = .N), by = .(definition, year_type)
][order(definition, year_type)]

get_years <- function(definition_name, class_name) {
  classified[
    as.character(definition) == definition_name &
      as.character(year_type) == class_name,
    wyears
  ]
}

baseline_name <- "Canonical historical thresholds"
comparison_names <- setdiff(as.character(thresholds$definition), baseline_name)
paradox_types <- c("Paradox Dry", "Paradox Wet")

membership_overlap <- rbindlist(lapply(comparison_names, function(defn) {
  rbindlist(lapply(paradox_types, function(type) {
    base <- sort(get_years(baseline_name, type))
    comp <- sort(get_years(defn, type))
    union_years <- union(base, comp)

    data.table(
      definition = defn,
      year_type = type,
      n_baseline = length(base),
      n_comparison = length(comp),
      n_retained = length(intersect(base, comp)),
      n_lost = length(setdiff(base, comp)),
      n_gained = length(setdiff(comp, base)),
      jaccard = if (length(union_years)) {
        length(intersect(base, comp)) / length(union_years)
      } else NA_real_,
      baseline_years = paste(base, collapse = ", "),
      comparison_years = paste(comp, collapse = ", "),
      lost_years = paste(setdiff(base, comp), collapse = ", "),
      gained_years = paste(setdiff(comp, base), collapse = ", ")
    )
  }))
}))

# Standardized hydroclimate contrasts under each threshold definition.
clim <- data.table(
  wyears = dat[[YEAR_COL]],
  `April-June PCPN` = as.numeric(scale(dat$PCPN_spg)),
  `September PDSI` = as.numeric(scale(dat$PDSI_sept)),
  `April-June Tmax` = as.numeric(scale(dat$Tmax_spg)),
  `April-June Tmin` = as.numeric(scale(dat$Tmin_spg))
)

hydro_long <- merge(
  classified[, .(definition, wyears, year_type)],
  melt(
    clim, id.vars = "wyears",
    variable.name = "variable", value.name = "z"
  ),
  by = "wyears",
  allow.cartesian = TRUE
)

hydro_summary <- hydro_long[
  , .(
    n = sum(is.finite(z)),
    mean_z = mean(z, na.rm = TRUE),
    median_z = stats::median(z, na.rm = TRUE),
    q25_z = as.numeric(stats::quantile(z, 0.25, na.rm = TRUE)),
    q75_z = as.numeric(stats::quantile(z, 0.75, na.rm = TRUE))
  ),
  by = .(definition, year_type, variable)
]

paired_contrasts <- rbindlist(lapply(as.character(thresholds$definition), function(defn) {
  x <- hydro_summary[as.character(definition) == defn]
  rbindlist(lapply(unique(x$variable), function(v) {
    z <- x[variable == v]
    val <- function(cls, col) {
      out <- z[as.character(year_type) == cls][[col]]
      if (length(out) == 1L) out else NA_real_
    }
    data.table(
      definition = defn,
      variable = v,
      PD_minus_HH_mean = val("Paradox Dry", "mean_z") -
        val("High SWE-High flow", "mean_z"),
      PD_minus_HH_median = val("Paradox Dry", "median_z") -
        val("High SWE-High flow", "median_z"),
      PW_minus_LL_mean = val("Paradox Wet", "mean_z") -
        val("Low SWE-Low flow", "mean_z"),
      PW_minus_LL_median = val("Paradox Wet", "median_z") -
        val("Low SWE-Low flow", "median_z")
    )
  }))
}))

# Threshold-independent continuous SWE-flow departure.
lm_swe <- stats::lm(Flow_spg ~ SWE_Ap1st, data = dat)
continuous_departures <- copy(dat)
continuous_departures[, expected_flow_maf := as.numeric(stats::predict(lm_swe))]
continuous_departures[, swe_flow_departure_maf := Flow_spg - expected_flow_maf]
continuous_departures[, swe_flow_departure_percent :=
                        100 * swe_flow_departure_maf / expected_flow_maf]
continuous_departures[, canonical_year_type := sps_four_class(
  SWE_Ap1st, Flow_spg,
  swe_median = canonical_swe,
  flow_median = canonical_flow
)]

assoc_map <- c(
  PCPN_spg = "April-June PCPN",
  PDSI_sept = "September PDSI",
  Tmax_spg = "April-June Tmax",
  Tmin_spg = "April-June Tmin"
)

continuous_associations <- rbindlist(lapply(names(assoc_map), function(v) {
  x <- continuous_departures[[v]]
  y <- continuous_departures$swe_flow_departure_maf
  ok <- is.finite(x) & is.finite(y)
  pearson <- stats::cor.test(x[ok], y[ok], method = "pearson")
  spearman <- suppressWarnings(
    stats::cor.test(x[ok], y[ok], method = "spearman", exact = FALSE)
  )
  data.table(
    predictor = assoc_map[[v]],
    n = sum(ok),
    pearson_r = unname(pearson$estimate),
    pearson_p = pearson$p.value,
    spearman_rho = unname(spearman$estimate),
    spearman_p = spearman$p.value
  )
}))

# Outputs.
fwrite(thresholds, file.path(metric_out, "11_threshold_definitions.csv"))
fwrite(class_counts, file.path(metric_out, "11_classification_counts.csv"))
fwrite(classified, file.path(metric_out, "11_year_classification_by_definition.csv"))
fwrite(membership_overlap, file.path(metric_out, "11_paradox_membership_overlap_vs_canonical.csv"))
fwrite(hydro_summary, file.path(metric_out, "11_hydroclimate_summary_by_definition.csv"))
fwrite(paired_contrasts, file.path(metric_out, "11_paired_hydroclimate_contrasts.csv"))
fwrite(
  continuous_departures[, .(
    wyears, Flow_spg, SWE_Ap1st, expected_flow_maf,
    swe_flow_departure_maf, swe_flow_departure_percent,
    canonical_year_type
  )],
  file.path(metric_out, "11_continuous_SWE_flow_departures.csv")
)
fwrite(
  continuous_associations,
  file.path(metric_out, "11_continuous_departure_hydroclimate_associations.csv")
)

# Compact reviewer-response figures.
membership_plot <- copy(classified)
membership_plot[, paradox_status := fifelse(
  as.character(year_type) %in% c("Paradox Dry", "Paradox Wet"),
  as.character(year_type), "Not paradox"
)]
membership_plot[, definition := factor(
  as.character(definition),
  levels = rev(as.character(thresholds$definition))
)]

p_membership <- ggplot(
  membership_plot,
  aes(x = wyears, y = definition, fill = paradox_status)
) +
  geom_tile(color = "white", linewidth = 0.12) +
  scale_fill_manual(
    values = c(
      "Paradox Dry" = SPS_PD,
      "Paradox Wet" = SPS_PW,
      "Not paradox" = "grey92"
    ),
    name = "Classification"
  ) +
  scale_x_continuous(
    breaks = seq(ANALYSIS_START, ANALYSIS_END, 10),
    expand = c(0, 0)
  ) +
  labs(x = "Water year", y = NULL) +
  sps_theme(11) +
  theme(panel.grid = element_blank())

ggsave(
  file.path(figure_out, "11_paradox_membership_threshold_sensitivity.png"),
  p_membership, width = 9.0, height = 2.7, units = "in",
  dpi = 600, bg = "white"
)

contrast_plot <- melt(
  paired_contrasts,
  id.vars = c("definition", "variable"),
  measure.vars = c("PD_minus_HH_mean", "PW_minus_LL_mean"),
  variable.name = "comparison",
  value.name = "mean_z_difference"
)
contrast_plot[, comparison := factor(
  comparison,
  levels = c("PD_minus_HH_mean", "PW_minus_LL_mean"),
  labels = c(
    "Paradox Dry - High SWE-High flow",
    "Paradox Wet - Low SWE-Low flow"
  )
)]

# The 60/40 definition yields no Paradox Dry years in the current record.
# Its PD-minus-HH contrast is therefore undefined by construction; remove those
# non-finite rows explicitly rather than letting ggplot drop them with a warning.
contrast_plot_valid <- contrast_plot[is.finite(mean_z_difference)]

missing_pd_definitions <- unique(
  contrast_plot[
    comparison == "Paradox Dry - High SWE-High flow" &
      !is.finite(mean_z_difference),
    as.character(definition)
  ]
)

pd_note <- if (length(missing_pd_definitions)) {
  paste0(
    paste(missing_pd_definitions, collapse = ", "),
    ": no Paradox Dry years; contrast undefined"
  )
} else {
  NULL
}

p_contrast <- ggplot(
  contrast_plot_valid,
  aes(x = variable, y = mean_z_difference, shape = definition)
) +
  geom_hline(yintercept = 0, linetype = 2, linewidth = 0.3, color = "grey45") +
  geom_point(size = 2.4, position = position_dodge(width = 0.45)) +
  facet_wrap(~comparison, ncol = 1) +
  coord_flip() +
  labs(
    x = NULL,
    y = "Difference in standardized mean anomaly (z)",
    shape = "Definition",
    caption = pd_note
  ) +
  sps_theme(11) +
  theme(
    plot.caption = element_text(
      size = 8.5, hjust = 0, color = "grey30",
      margin = margin(t = 6)
    )
  )

ggsave(
  file.path(figure_out, "11_hydroclimate_contrast_threshold_sensitivity.png"),
  p_contrast, width = 7.2, height = 5.4, units = "in",
  dpi = 600, bg = "white"
)

# Hard QC anchored to the current canonical classification.
canonical_counts <- class_counts[
  as.character(definition) == baseline_name
]
get_count <- function(cls) {
  z <- canonical_counts[as.character(year_type) == cls, n]
  if (length(z) == 1L) z else 0L
}
qc <- data.table(
  check = c(
    "analysis_year_count",
    "canonical_PD_count",
    "canonical_PW_count",
    "canonical_threshold_SWE",
    "canonical_threshold_flow_finite"
  ),
  expected = c(N_ANALYSIS_YEARS, 9, 3, canonical_swe, 1),
  actual = c(
    uniqueN(classified[as.character(definition) == baseline_name, wyears]),
    get_count("Paradox Dry"),
    get_count("Paradox Wet"),
    thresholds[as.character(definition) == baseline_name, swe_low],
    as.integer(is.finite(
      thresholds[as.character(definition) == baseline_name, flow_low]
    ))
  )
)
qc[, pass := abs(expected - actual) < 1e-10]
fwrite(qc, file.path(audit_out, "11_hard_QC.csv"))

settings <- data.table(
  setting = c(
    "analysis_period",
    "canonical_SWE_threshold_mm",
    "canonical_flow_reference_period",
    "canonical_flow_threshold_maf",
    "alternative_SWE_reference",
    "alternative_flow_reference",
    "continuous_departure_model"
  ),
  value = c(
    paste0("WY", ANALYSIS_START, "-", ANALYSIS_END),
    as.character(canonical_swe),
    paste0("WY", FLOW_CLASSIFICATION_REFERENCE_START, "-",
           FLOW_CLASSIFICATION_REFERENCE_END),
    format(canonical_flow, digits = 10),
    "canonical reconstructed April 1 SWE over configured analysis period",
    "finalized April-July flow over configured flow reference period",
    "OLS: April-July flow ~ April 1 SWE over configured analysis period"
  )
)
fwrite(settings, file.path(audit_out, "11_settings.csv"))
writeLines(capture.output(sessionInfo()), file.path(audit_out, "11_sessionInfo.txt"))

if (any(!qc$pass)) {
  print(qc)
  stop("Sensitivity 11 failed hard QC.")
}

cat("\nSensitivity 11 completed successfully.\n")
cat("Canonical thresholds: SWE = ", canonical_swe,
    " mm; flow = ", sprintf("%.6f", canonical_flow), " MAF\n", sep = "")
print(class_counts)
cat("\nMembership overlap relative to canonical thresholds:\n")
print(membership_overlap)
cat("\nContinuous departure associations:\n")
print(continuous_associations)
