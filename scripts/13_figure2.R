# Create the final two-panel Figure 2.

library(tidyverse)

project_root <-
  "InsertYourFilePathHere"

# Palette

COL_G   <- "#D98EA4"
COL_B   <- "#5F8FB8"
COL_MSG <- "#8A6FA8"

# Build OBSERVED-ONLY dataset

analysis_obs <- bind_rows(
  add_label(CR_B,     "CR Bottlenose SSG"),
  add_label(P_B,      "Panama Bottlenose SSG"),
  add_label(CR_G,     "CR Guiana SSG"),
  add_label(R_G,      "Brazil Guiana SSG"),
  add_label(true_mix, "CR Natural MSG")
) %>%
  select(analysis_group, all_of(reduced_features)) %>%
  mutate(across(all_of(reduced_features), ~ as.numeric(as.character(.)))) %>%
  filter(if_all(all_of(reduced_features), ~ !is.na(.)))

# Same preprocessing framework, derived from observed data only

X_obs <- analysis_obs %>%
  select(all_of(reduced_features)) %>%
  mutate(across(all_of(bad_vars), winsorize))

nzv_obs <- caret::nearZeroVar(X_obs, saveMetrics = TRUE)
drop_obs <- rownames(nzv_obs)[nzv_obs$nzv]

X_obs2 <- X_obs[, !colnames(X_obs) %in% drop_obs, drop = FALSE]

# PCA

pca_obs <- prcomp(
  X_obs2,
  center = TRUE,
  scale. = TRUE
)

scores_obs <- as.data.frame(pca_obs$x[, 1:2])
scores_obs$analysis_group <- analysis_obs$analysis_group

eig_obs <- pca_obs$sdev^2
pct_var_obs <- eig_obs / sum(eig_obs) * 100

# Revised loadings for Results text
loadings_obs <- as.data.frame(pca_obs$rotation) %>%
  rownames_to_column("feature")

# Reader-facing group labels

scores_obs <- scores_obs %>%
  mutate(
    display_group = recode(
      analysis_group,
      "CR Bottlenose SSG"     = "Bottlenose — Costa Rica",
      "Panama Bottlenose SSG" = "Bottlenose — Panama",
      "CR Guiana SSG"         = "Guiana — Costa Rica",
      "Brazil Guiana SSG"     = "Guiana — Brazil",
      "CR Natural MSG"        = "Natural MSG"
    ),
    display_group = factor(
      display_group,
      levels = c(
        "Guiana — Costa Rica",
        "Guiana — Brazil",
        "Bottlenose — Costa Rica",
        "Bottlenose — Panama",
        "Natural MSG"
      )
    )
  )

# Plotting-only subsample
#
# The PCA, ellipses, and centroids still use ALL whistles.
# Only the raw dots are subsampled so the figure is readable.

set.seed(123)

N_PLOT_PER_GROUP <- 250

scores_plot <- scores_obs %>%
  group_by(display_group) %>%
  slice_sample(n = min(N_PLOT_PER_GROUP, n())) %>%
  ungroup()

# Centroids from ALL observed whistles
centroids_obs <- scores_obs %>%
  group_by(display_group) %>%
  summarise(
    PC1 = mean(PC1),
    PC2 = mean(PC2),
    .groups = "drop"
  )

# Plotting-only zoom
#
# Keep the central 98% of score values visible so a few extreme whistles do
# not flatten the biologically relevant overlap/separation.
# This does NOT alter PCA fitting, ellipses, centroids, or statistics.

x_lim <- quantile(
  scores_obs$PC1,
  probs = c(0.01, 0.99),
  na.rm = TRUE
)

y_lim <- quantile(
  scores_obs$PC2,
  probs = c(0.01, 0.99),
  na.rm = TRUE
)

# Figure 2

p2 <- ggplot() +

  # Raw whistles: stratified display subsample only
  geom_point(
    data = scores_plot,
    aes(
      x = PC1,
      y = PC2,
      color = display_group,
      shape = display_group
    ),
    alpha = 0.24,
    size = 0.85,
    stroke = 0.55
  ) +

  # 95% ellipses calculated from ALL whistles
  stat_ellipse(
    data = scores_obs,
    aes(
      x = PC1,
      y = PC2,
      color = display_group,
      linetype = display_group,
      group = display_group
    ),
    level = 0.95,
    linewidth = 1.0,
    show.legend = TRUE
  ) +

  # Group centroids from ALL whistles
  geom_point(
    data = centroids_obs,
    aes(
      x = PC1,
      y = PC2,
      color = display_group,
      shape = display_group
    ),
    size = 3.2,
    stroke = 1.0,
    show.legend = FALSE
  ) +

  scale_color_manual(
    values = c(
      "Guiana — Costa Rica"     = COL_G,
      "Guiana — Brazil"         = COL_G,
      "Bottlenose — Costa Rica" = COL_B,
      "Bottlenose — Panama"     = COL_B,
      "Natural MSG"             = COL_MSG
    )
  ) +

  scale_shape_manual(
    values = c(
      "Guiana — Costa Rica"     = 16,
      "Guiana — Brazil"         = 1,
      "Bottlenose — Costa Rica" = 17,
      "Bottlenose — Panama"     = 2,
      "Natural MSG"             = 15
    )
  ) +

  scale_linetype_manual(
    values = c(
      "Guiana — Costa Rica"     = "solid",
      "Guiana — Brazil"         = "dashed",
      "Bottlenose — Costa Rica" = "solid",
      "Bottlenose — Panama"     = "dashed",
      "Natural MSG"             = "dotdash"
    )
  ) +

  coord_cartesian(
    xlim = x_lim,
    ylim = y_lim,
    expand = TRUE
  ) +

  labs(
    x = sprintf("PC1 (%.1f%%)", pct_var_obs[1]),
    y = sprintf("PC2 (%.1f%%)", pct_var_obs[2]),
    color = NULL,
    shape = NULL,
    linetype = NULL
  ) +

  guides(
    color = guide_legend(
      ncol = 2,
      byrow = TRUE,
      override.aes = list(alpha = 1)
    ),
    shape = guide_legend(
      ncol = 2,
      byrow = TRUE,
      override.aes = list(alpha = 1)
    ),
    linetype = guide_legend(
      ncol = 2,
      byrow = TRUE,
      override.aes = list(alpha = 1)
    )
  )  +

  theme_classic(base_size = 11) +

  theme(
    legend.position = "bottom",
    legend.title = element_blank(),
    legend.key.width = unit(1.5, "cm"),
    axis.title = element_text(size = 12),
    axis.text = element_text(size = 10),
    plot.margin = margin(8, 10, 8, 8)
  )

# FIGURE 2 — FINAL TWO-PANEL VERSION
#
# Run this AFTER the revised observed-only PCA code has created object `p2`.
#
# A. Observed acoustic structure (your PCA plot)
# B. Hill diversity in sympatric vs. allopatric SSGs
#
# Saves one 300-dpi JPG only.

library(tidyverse)
library(patchwork)

COL_G <- "#D98EA4"
COL_B <- "#5F8FB8"

# Panel B data
# Coverage-standardized subset Hill-diversity estimates already reported in
# the manuscript. These values are unchanged by the new MSG-null analyses.

q1_div <- tribble(

  ~species,      ~population,      ~order_q, ~diversity,

  "Bottlenose",  "Allopatric",      0,        167.09,
  "Bottlenose",  "Sympatric",       0,        180.82,
  "Bottlenose",  "Allopatric",      1,         87.15,
  "Bottlenose",  "Sympatric",       1,        140.91,
  "Bottlenose",  "Allopatric",      2,         35.76,
  "Bottlenose",  "Sympatric",       2,        102.12,

  "Guiana",      "Allopatric",      0,        122.15,
  "Guiana",      "Sympatric",       0,        177.60,
  "Guiana",      "Allopatric",      1,         92.87,
  "Guiana",      "Sympatric",       1,        139.84,
  "Guiana",      "Allopatric",      2,         67.34,
  "Guiana",      "Sympatric",       2,        104.12

) %>%

  mutate(

    species = factor(
      species,
      levels = c(
        "Bottlenose",
        "Guiana"
      )
    ),

    population = factor(
      population,
      levels = c(
        "Allopatric",
        "Sympatric"
      )
    ),

    hill_metric = factor(
      order_q,
      levels = c(0, 1, 2),
      labels = c(
        "q = 0",
        "q = 1",
        "q = 2"
      )
    )
  )


# Panel B
#
# Within each Hill order, paired points show the allopatric -> sympatric change.
# Species retain the same blue/pink coding used throughout the manuscript.

p2b <- ggplot(
  q1_div,
  aes(
    x = population,
    y = diversity,
    group = interaction(
      species,
      hill_metric
    ),
    color = species,
    shape = species
  )
) +

  geom_line(
    linewidth = 0.8,
    alpha = 0.75
  ) +

  geom_point(
    size = 2.7,
    stroke = 0.8
  ) +

  facet_wrap(
    ~ hill_metric,
    ncol = 1,
    scales = "free_y"
  ) +

  scale_color_manual(
    values = c(
      "Bottlenose" = COL_B,
      "Guiana" = COL_G
    )
  ) +

  scale_shape_manual(
    values = c(
      "Bottlenose" = 17,
      "Guiana" = 16
    )
  ) +

  labs(
    title = "B",
    x = NULL,
    y = "Hill diversity",
    color = NULL,
    shape = NULL
  ) +

  theme_classic(base_size = 10) +

  theme(
    legend.position = "bottom",
    strip.background = element_blank(),
    strip.text = element_text(
      face = "bold",
      size = 9.5
    ),
    axis.text.x = element_text(
      angle = 20,
      hjust = 1
    ),
    plot.title = element_text(
      face = "bold",
      size = 11.5
    ),
    plot.margin = margin(8, 8, 8, 8)
  )


# Add panel-A label to existing PCA without changing the PCA itself

p2a <- p2 +
  labs(
    title = "A"
  ) +
  theme(
    plot.title = element_text(
      face = "bold",
      size = 11.5,
      hjust = 0
    )
  )


# Combine
#
# `wrap_elements()` prevents the long right-panel labels from forcing odd
# alignment/spacing in the PCA panel.

fig2_final <- wrap_elements(p2a) +
  wrap_elements(p2b) +
  plot_layout(
    widths = c(1.75, 0.9)
  )


# Save — 300 dpi JPG only

fig_dir <- file.path(project_root, "results", "manuscript_figures")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

out_file <- file.path(
  fig_dir,
  "Figure2_observed_structure_and_SSG_diversity.jpg"
)

ggsave(
  filename = out_file,
  plot = fig2_final,
  width = 7.6,
  height = 5.1,
  units = "in",
  dpi = 300,
  device = "jpeg",
  bg = "white"
)
