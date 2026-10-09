# Shared figure styling =========================================================

SPS_PD <- "#CC7722"
SPS_PW <- "#2C7FB8"
SPS_OTHER <- "#d9d9d9"
SPS_OBS <- "#ffff99"
SPS_SWE <- "#a50026"
SPS_FLOW_MEDIAN <- "#08306B"

SPS_RUN_COLORS <- c(
  "M0" = "#0072B2",
  "M1" = "#E69F00",
  "M2" = "#009E73",
  "M3" = "#CC79A7"
)

sps_theme <- function(base_size = 13) {
  ggplot2::theme_bw(base_size = base_size) +
    ggplot2::theme(
      axis.text.x = ggplot2::element_text(
        size = base_size - 1, vjust = 0.5, hjust = 0.5, color = "black"
      ),
      axis.text.y = ggplot2::element_text(
        size = base_size - 1, color = "black"
      ),
      axis.title = ggplot2::element_text(size = base_size, face = "bold"),
      axis.title.x = ggplot2::element_text(size = base_size + 1, face = "bold"),
      axis.title.y = ggplot2::element_text(size = base_size + 1, face = "bold"),
      plot.title = ggplot2::element_text(
        size = base_size, hjust = 0.5, face = "bold"
      ),
      text = ggplot2::element_text(size = base_size),
      axis.text.y.right = ggplot2::element_text(
        angle = 270, hjust = 0.5, vjust = 0.5, size = base_size
      ),
      axis.title.y.right = ggplot2::element_text(
        angle = 270, hjust = 0.5, vjust = 0.5, size = base_size + 1
      ),
      axis.ticks = ggplot2::element_line(linewidth = 0.2),
      strip.text = ggplot2::element_text(size = base_size, face = "bold"),
      strip.background = ggplot2::element_blank(),
      panel.spacing.x = grid::unit(1, "lines"),
      legend.position = "bottom",
      legend.key.size = grid::unit(0.8, "cm"),
      legend.key.height = grid::unit(0.5, "cm"),
      legend.key.width = grid::unit(0.5, "cm"),
      legend.background = ggplot2::element_blank(),
      legend.title = ggplot2::element_text(
        size = 0.8 * base_size, face = "bold", vjust = 0.8, hjust = 0.5
      ),
      legend.text = ggplot2::element_text(size = 0.8 * base_size),
      panel.border = ggplot2::element_rect(
        color = "black", fill = NA, linewidth = 0.3
      ),
      panel.grid.minor.x = ggplot2::element_line(
        color = "#bdbdbd", linetype = "dashed", linewidth = 0.1
      ),
      panel.grid.minor.y = ggplot2::element_line(
        color = "#bdbdbd", linetype = "dashed", linewidth = 0.1
      ),
      panel.grid.major.x = ggplot2::element_line(
        color = "#969696", linetype = "dashed", linewidth = 0.1
      ),
      panel.grid.major.y = ggplot2::element_line(
        color = "#969696", linetype = "dashed", linewidth = 0.1
      )
    )
}

sps_year_type <- function(swe, flow, swe_median, flow_median) {
  dplyr::case_when(
    swe >= swe_median & flow < flow_median ~ "Paradox Dry",
    swe < swe_median & flow >= flow_median ~ "Paradox Wet",
    TRUE ~ "Other"
  )
}

sps_four_class <- function(swe, flow, swe_median, flow_median) {
  dplyr::case_when(
    swe >= swe_median & flow >= flow_median ~ "High SWE-High flow",
    swe >= swe_median & flow < flow_median ~ "Paradox Dry",
    swe < swe_median & flow < flow_median ~ "Low SWE-Low flow",
    swe < swe_median & flow >= flow_median ~ "Paradox Wet",
    TRUE ~ NA_character_
  )
}


sps_flow_threshold <- function(dat,
                               year_col = "wyears",
                               flow_col = "Flow_spg") {
  if (!all(c(year_col, flow_col) %in% names(dat))) {
    stop("Flow-threshold input is missing required year/flow columns.")
  }

  ref <- dat[
    dat[[year_col]] >= FLOW_CLASSIFICATION_REFERENCE_START &
      dat[[year_col]] <= FLOW_CLASSIFICATION_REFERENCE_END,
    ,
    drop = FALSE
  ]

  expected_n <- FLOW_CLASSIFICATION_REFERENCE_END -
    FLOW_CLASSIFICATION_REFERENCE_START + 1L

  if (nrow(ref) != expected_n) {
    stop(
      "Flow classification reference period is incomplete: expected ",
      expected_n, " years, found ", nrow(ref), "."
    )
  }

  y <- as.numeric(ref[[flow_col]])
  if (any(!is.finite(y))) {
    stop("Flow classification reference contains non-finite values.")
  }

  stats::median(y)
}
