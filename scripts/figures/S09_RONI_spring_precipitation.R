# SUPPLEMENTARY FIGURE S9 =======================================================
# RONI_FMA AND APRIL-JUNE PRECIPITATION
#
# Reproduces the approved SPS scatterplot:
#   S3_scatter_PCPNspg_RONI_FMA.png
#
# SPS source:
#   Nature_S3.r
# =============================================================================

rm(list = ls())
gc()

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(tidyr)
  library(readxl)
  library(stringr)
  library(ggplot2)
  library(broom)
})

if (!file.exists("scripts/00_setup.R")) {
  stop("Run this script from the UCRBSnowFlow repository root.")
}
source("scripts/00_setup.R")

project_root <- dirname(dirname(repo_root))

roni_file <- Sys.getenv(
  "UCRBSNOWFLOW_RONI_FILE",
  unset = file.path(
    project_root,
    "R Data",
    "Teleconnections",
    "roni.xlsx"
  )
)

if (!file.exists(roni_file)) {
  stop(
    "RONI input not found: ", roni_file,
    "\nSet UCRBSNOWFLOW_RONI_FILE to the workbook used by SPS/Nature_S3.r."
  )
}

supp_out <- file.path(figure_dir, "supplementary")
aud_out <- file.path(audit_dir, "figures", "FigureS9")
dir.create(supp_out, recursive = TRUE, showWarnings = FALSE)
dir.create(aud_out, recursive = TRUE, showWarnings = FALSE)

spring_data <- as.data.table(readRDS(analysis_input_file))[
  get(YEAR_COL) %in% ANALYSIS_YEARS,
  .(
    wyears = get(YEAR_COL),
    Flow_spg,
    SWE_Ap1st,
    PCPN_spg
  )
]

season_order <- c(
  "DJF", "JFM", "FMA", "MAM", "AMJ", "MJJ",
  "JJA", "JAS", "ASO", "SON", "OND", "NDJ"
)

roni <- read_xlsx(roni_file) %>%
  rename_with(~ str_trim(.x)) %>%
  pivot_longer(-Year, names_to = "season", values_to = "roni") %>%
  mutate(
    Year = as.numeric(Year),
    roni = as.numeric(roni),
    season = factor(season, levels = season_order)
  ) %>%
  drop_na(Year, roni)

roni_wide <- roni %>%
  transmute(
    wyears = Year,
    season = as.character(season),
    roni = roni
  ) %>%
  pivot_wider(
    names_from = season,
    values_from = roni,
    names_prefix = "RONI_"
  )

df <- as_tibble(spring_data) %>%
  left_join(roni_wide, by = "wyears") %>%
  drop_na(PCPN_spg, RONI_FMA)

if (nrow(df) < 10) {
  stop("Too few overlapping RONI_FMA / April-June precipitation years.")
}

fit <- lm(PCPN_spg ~ RONI_FMA, data = df)
fit_tidy <- broom::tidy(fit, conf.int = TRUE)
fit_glance <- broom::glance(fit)

pearson <- cor.test(
  df$PCPN_spg,
  df$RONI_FMA,
  method = "pearson"
)

spearman <- cor.test(
  df$PCPN_spg,
  df$RONI_FMA,
  method = "spearman",
  exact = FALSE
)

df_cv <- df %>%
  mutate(pred_pcpn_roni = NA_real_)

for (i in seq_len(nrow(df_cv))) {
  fit_i <- lm(PCPN_spg ~ RONI_FMA, data = df_cv[-i, ])
  df_cv$pred_pcpn_roni[i] <- predict(
    fit_i,
    newdata = df_cv[i, ]
  )
}

cv_summary <- df_cv %>%
  summarise(
    n = n(),
    r = cor(PCPN_spg, pred_pcpn_roni, use = "complete.obs"),
    R2 = r^2,
    RMSE = sqrt(mean((PCPN_spg - pred_pcpn_roni)^2)),
    MAE = mean(abs(PCPN_spg - pred_pcpn_roni)),
    Bias = mean(pred_pcpn_roni - PCPN_spg)
  )

label_text <- paste0(
  "ρ = ", sprintf("%.2f", unname(pearson$estimate)),
  "\nR² = ", sprintf("%.2f", fit_glance$r.squared),
  "\np = ", format.pval(pearson$p.value, digits = 2, eps = 0.001)
)

text_size <- 11

custom_theme <- theme_bw(base_size = text_size) +
  theme(
    axis.text.x = element_text(size = 0.85 * text_size, color = "black"),
    axis.text.y = element_text(size = 0.85 * text_size, color = "black"),
    axis.title = element_text(size = text_size, face = "bold"),
    plot.title = element_text(size = text_size, hjust = 0.5, face = "bold"),
    strip.text = element_text(size = 0.9 * text_size, face = "bold"),
    strip.background = element_blank(),
    panel.border = element_rect(color = "black", fill = NA, linewidth = 0.4),
    panel.grid.minor = element_line(
      color = "#d9d9d9", linetype = "dashed", linewidth = 0.15
    ),
    panel.grid.major = element_line(
      color = "#bdbdbd", linetype = "dashed", linewidth = 0.2
    ),
    legend.position = "bottom",
    legend.background = element_blank()
  )

p <- ggplot(df, aes(x = RONI_FMA, y = PCPN_spg)) +
  geom_point(
    shape = 21,
    size = 2.4,
    alpha = 0.85,
    color = "#a50026",
    fill = "#fdae61",
    stroke = 0.25
  ) +
  geom_smooth(
    method = "lm",
    se = TRUE,
    linewidth = 0.7,
    color = "#313695",
    fill = "grey80",
    alpha = 0.35
  ) +
  annotate(
    "text",
    x = -Inf,
    y = Inf,
    label = label_text,
    hjust = -0.1,
    vjust = 1.15,
    size = 4
  ) +
  labs(
    x = "RONI FMA index",
    y = "April-June precipitation (mm)"
  ) +
  custom_theme

figure_file <- file.path(
  supp_out,
  sprintf("FigureS9_RONI_FMA_April_June_PCPN_%d_%d.png", min(df$wyears), max(df$wyears))
)

ggsave(
  filename = figure_file,
  plot = p,
  width = 4.4,
  height = 3.8,
  units = "in",
  dpi = 600,
  bg = "white"
)

fwrite(
  as.data.table(fit_tidy),
  file.path(aud_out, "FigureS9_lm_coefficients.csv")
)
fwrite(
  as.data.table(fit_glance),
  file.path(aud_out, "FigureS9_lm_summary.csv")
)
fwrite(
  data.table(
    n = nrow(df),
    pearson_r = unname(pearson$estimate),
    pearson_p = pearson$p.value,
    spearman_rho = unname(spearman$estimate),
    spearman_p = spearman$p.value
  ),
  file.path(aud_out, "FigureS9_correlation_summary.csv")
)
fwrite(
  as.data.table(cv_summary),
  file.path(aud_out, "FigureS9_LOOCV_skill.csv")
)

cat("\nFigure S9 reproduced successfully.\n")
cat("Overlap years: ", min(df$wyears), "-", max(df$wyears), " (n=", nrow(df), ")\n", sep = "")
cat("Figure:\n  ", figure_file, "\n", sep = "")
