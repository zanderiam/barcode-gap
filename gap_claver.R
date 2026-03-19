#!/usr/bin/env Rscript

## REQUIRED LIBRARIES

library(tidyverse)
library(ggpubr)
library(forcats)
library(gridExtra)

# Get all *_pairs.dist files
dist_files <- list.files(pattern = "\\.dist$")

# Categories to include
comparison_levels <- c("SP", "GE", "FA", "OR", "CL")

# Process each file
for(file in dist_files){

  barcode <- sub("_pairs\\.dist$", "", file)

  # ---------------------------------------------------------
  # LOAD + CLEAN STRUCTURE (minimal, non-destructive fix)
  # ---------------------------------------------------------

  df_raw <- read.delim(
    file,
    header = FALSE,
    stringsAsFactors = FALSE,
    fill = TRUE,
    quote = "",
    comment.char = ""
  )

  # Keep only rows with at least 6 non-empty fields
  df <- df_raw[rowSums(df_raw != "") >= 6, 1:6, drop = FALSE]

  colnames(df) <- c("Comparison", "Taxonomy_sp1", "sp1",
                    "Taxonomy_sp2", "sp2", "Similarity")

  # Convert Similarity to numeric
  df$Similarity <- suppressWarnings(as.numeric(df$Similarity))

  # Remove only rows that failed conversion
  bad_rows <- which(is.na(df$Similarity))

  if (length(bad_rows) > 0) {
    cat("⚠️ Removed", length(bad_rows), "invalid rows in", file, "\n")
    df <- df[-bad_rows, ]
  }

  # Now safe to invert similarity
  df$Similarity <- 1 - df$Similarity

  # ---------------------------------------------------------
  # Continue as usual (your original script)
  # ---------------------------------------------------------

  # Keep only relevant categories
  df <- df[df$Comparison %in% comparison_levels, ]

  # Remove NA and <20% similarity
  df <- df[!is.na(df$Similarity) & df$Similarity >= 0.20, ]

  # ---------------------------------------------------------
  # REMOVE OUTLIERS PER CATEGORY (for threshold calculation)
  # ---------------------------------------------------------

  df_clean <- df %>% group_by(Comparison) %>% group_modify(~{
    vals <- .x$Similarity
    stats <- boxplot.stats(vals, coef = 1.5)
    non_outliers <- vals[vals >= min(stats$stats) & vals <= max(stats$stats)]
    tibble(Similarity = non_outliers)
  }) %>% ungroup()

  # Extract SP non-outliers
  sp_vals <- df_clean %>% filter(Comparison == "SP") %>% pull(Similarity)
  if(length(sp_vals) == 0) next

  # ---------------------------------------------------------
  # LEVEL CALCULATION
  # ---------------------------------------------------------

  # Level 1 lower bound
  V1 <- min(sp_vals)

  # Global minimum across all categories (including outliers, but >= 0.25)
  raw_min <- min(df$Similarity)   # df includes outliers
  V5 <- max(0.25, raw_min)

  gap <- V1 - V5

  V2 <- V1 - gap * 1/4
  V3 <- V1 - gap * 2/4
  V4 <- V1 - gap * 3/4

  ranges <- data.frame(V1, V2, V3, V4, V5)

  # ---------------------------------------------------------
  # BOXPLOT (outliers shown but not used for thresholds)
  # ---------------------------------------------------------

  p1 <- df %>%
    mutate(Comparison = fct_relevel(Comparison, comparison_levels)) %>%
    ggplot(aes(x = Comparison, y = Similarity)) +
    geom_hline(aes(yintercept = V1), linetype = "dashed") +
    geom_hline(aes(yintercept = V2)) +
    geom_hline(aes(yintercept = V3)) +
    geom_hline(aes(yintercept = V4)) +
    geom_hline(aes(yintercept = V5)) +
    geom_boxplot(
      color = "blue",
      fill = "blue",
      alpha = 0.2,
      notch = FALSE,
      outlier.colour = "red",
      outlier.shape = 1,
      outlier.size = 0.5
    ) +
    theme_minimal() +
    ggtitle(paste("Similarity Boxplot -", barcode))

  ggsave(paste0(barcode, "_boxplot_similarity_levels.png"),
         plot = p1, width = 10, height = 6, dpi = 300)

  # ---------------------------------------------------------
  # HEATMAP (classification uses ALL values, including outliers)
  # ---------------------------------------------------------

  df_heat <- df %>%
    mutate(Level = case_when(
      Similarity >= V1 ~ "Level 1",
      Similarity >= V2 ~ "Level 2",
      Similarity >= V3 ~ "Level 3",
      Similarity >= V4 ~ "Level 4",
      TRUE             ~ "Level 5"
    ))

  data2 <- df_heat %>%
    count(Comparison, Level) %>%
    group_by(Comparison) %>%
    mutate(Percent = n / sum(n) * 100) %>%
    ungroup()

  # Ensure all combinations exist
  data2 <- complete(data2,
                    Comparison = comparison_levels,
                    Level = paste0("Level ", 1:5),
                    fill = list(Percent = NA))

  data2$Comparison <- fct_relevel(data2$Comparison, comparison_levels)
  data2$Level <- fct_relevel(data2$Level, paste0("Level ", 5:1))

  p2 <- ggplot(data2, aes(x = Comparison, y = Level, fill = Percent)) +
    geom_tile(color = "white", size = 0.1) +
    geom_text(aes(label = ifelse(is.na(Percent), "", sprintf("%.1f%%", Percent)))) +
    scale_fill_gradient(low = "gray95", high = "cornflowerblue", na.value = "white") +
    labs(title = barcode, fill = "Percentage") +
    theme_minimal()

  ggsave(paste0(barcode, "_heatmap_similarity_levels_percentages.png"),
         plot = p2, width = 10, height = 6, dpi = 300)
}
