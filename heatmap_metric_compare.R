# rm(list = ls())
# 
# setwd("~/")
# source("lab_paths.R")
# 
# setwd(local.path)
# setwd("pollenGeolocation")

library(dplyr)
library(tidyr)
library(ggplot2)
library(viridis)

# ============================================================
# Helper: summarize nested-CV fold metrics + OOF geodesic error
# ============================================================

summarize_nested_cv <- function(fold_file, oof_file, type_label) {
  
  # -----------------------------
  # Fold-level regression metrics
  # -----------------------------
  
  fold_df <- read.csv(fold_file) %>%
    rename_with(tolower)
  
  fold_summary <- fold_df %>%
    group_by(model) %>%
    summarise(
      r2 = mean(r2, na.rm = TRUE),
      rmse = mean(rmse, na.rm = TRUE),
      mae = mean(mae, na.rm = TRUE),
      .groups = "drop"
    )
  
  # -----------------------------
  # OOF geodesic error metrics
  # -----------------------------
  
  oof_df <- read.csv(oof_file) %>%
    rename_with(tolower) %>%
    mutate(
      valid_geodesic = case_when(
        valid_geodesic %in% c(TRUE, "True", "TRUE", "true", "1", 1) ~ TRUE,
        valid_geodesic %in% c(FALSE, "False", "FALSE", "false", "0", 0) ~ FALSE,
        TRUE ~ NA
      )
    ) %>%
    filter(valid_geodesic)
  
  geo_summary <- oof_df %>%
    group_by(model) %>%
    summarise(
      mean_geodesic_km = mean(geodesic_km, na.rm = TRUE),
      median_geodesic_km = median(geodesic_km, na.rm = TRUE),
      sd_geodesic_km = sd(geodesic_km, na.rm = TRUE),
      .groups = "drop"
    )
  
  fold_summary %>%
    left_join(geo_summary, by = "model") %>%
    mutate(Type = type_label)
}

# ============================================================
# Load and summarize raw + taxonomic nested-CV results
# ============================================================

df_raw <- summarize_nested_cv(
  fold_file = "raw_fold_metrics.csv",
  oof_file = "raw_oof_predictions.csv",
  type_label = "Raw"
)

df_tax <- summarize_nested_cv(
  fold_file = "tax_fold_metrics.csv",
  oof_file = "tax_oof_predictions.csv",
  type_label = "Taxonomic"
)

# ============================================================
# Combine, normalize, and reshape for heatmap
# ============================================================

df_combined <- bind_rows(df_raw, df_tax) %>%
  pivot_longer(
    cols = c(
      r2,
      rmse,
      mae,
      mean_geodesic_km,
      median_geodesic_km,
      sd_geodesic_km
    ),
    names_to = "Metric",
    values_to = "Value"
  ) %>%
  group_by(Metric) %>%
  mutate(
    value_norm_raw = (Value - min(Value, na.rm = TRUE)) /
      (max(Value, na.rm = TRUE) - min(Value, na.rm = TRUE)),
    value_norm = case_when(
      Metric == "r2" ~ value_norm_raw,
      TRUE ~ 1 - value_norm_raw
    )
  ) %>%
  ungroup() %>%
  mutate(
    Metric = case_match(
      Metric,
      "r2" ~ "R²",
      "rmse" ~ "RMSE",
      "mae" ~ "MAE",
      "mean_geodesic_km" ~ "Mean geodesic error",
      "median_geodesic_km" ~ "Median geodesic error",
      "sd_geodesic_km" ~ "SD geodesic error"
    ),
    Metric = factor(
      Metric,
      levels = c(
        "R²",
        "RMSE",
        "MAE",
        "Mean geodesic error",
        "Median geodesic error",
        "SD geodesic error"
      )
    )
  )

# ============================================================
# Heatmap
# ============================================================

df_combined <- df_combined %>%
  mutate(
    text_color = ifelse(value_norm > 0.5, "black", "white")
  )

heatmap <- ggplot(
  df_combined,
  aes(x = Metric, y = model, fill = value_norm)
) +
  geom_tile(color = "white", linewidth = 0.5) +
  facet_wrap(~ Type) +
  scale_fill_viridis(
    option = "B",
    name = "Normalized\nperformance",
    limits = c(0, 1)
  ) +
  geom_text(
    aes(
      label = round(Value, 2),
      color = text_color
    ),
    size = 3.5,
    fontface = "bold",
    show.legend = FALSE
  ) +
  scale_color_identity() +
  labs(
    x = "Metric",
    y = "Model"
  ) +
  theme_minimal(base_size = 12) +
  theme(
    panel.grid = element_blank(),
    strip.text = element_text(face = "bold"),
    axis.text.x = element_text(angle = 45, hjust = 1),
    axis.text = element_text(color = "black"),
    plot.title = element_text(face = "bold")
  )

heatmap

pdf(
  "metric_heatmap_comparison_nested_cv.pdf",
  width = 13,
  height = 8
)

plot(heatmap)

dev.off()
