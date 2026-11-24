# Run the PCA, PERMANOVA, PERMDISP, and targeted pairwise comparisons.

library(dplyr)
library(readr)
library(janitor)
library(ggplot2)
library(vegan)
library(caret)
library(ggrepel)

project_root <-
  "InsertYourFilePathHere"

data_dir <- file.path(project_root, "data")

out_dir <- file.path(
  project_root,
  "results",
  "permanova_permdisp_pca"
)

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# 0) Load + clean
df <- read.csv(file.path(data_dir, "random_forest_parameters.csv")) %>%
  clean_names()

non_feature_cols <- c("species", "site", "group")
feature_cols <- setdiff(names(df), non_feature_cols)

# Force all features numeric
df[feature_cols] <- lapply(df[feature_cols], function(x) as.numeric(as.character(x)))

# 1) Define reduced_features (same logic as your RF pipeline)
#     (If you already have reduced_features in memory, you can comment this whole block out)
ssg_all <- df %>%
  filter(!is.na(species), species %in% c("B", "G"), site %in% c("C", "P", "R")) %>%
  droplevels()

# Drop zero-variance features in SSG pool
zero_var_cols <- feature_cols[sapply(ssg_all[, feature_cols], function(x) sd(x, na.rm = TRUE) == 0)]
feature_cols2 <- setdiff(feature_cols, zero_var_cols)

# Remove highly correlated features (>= 0.9)
cor_matrix <- cor(ssg_all[, feature_cols2], use = "complete.obs")
high_cor <- findCorrelation(cor_matrix, cutoff = 0.9, names = TRUE)
reduced_features <- setdiff(feature_cols2, high_cor)

# 2) Helper: winsorize (cap extremes)
winsorize <- function(x, probs = c(0.01, 0.99)) {
  qs <- quantile(x, probs = probs, na.rm = TRUE)
  x[x < qs[1]] <- qs[1]
  x[x > qs[2]] <- qs[2]
  x
}

# 3) Helper: build artificial mixes
#    NOTE: using replacement for stability (recommended)
make_mix <- function(df_source, n_total, frac_G = 0.5, seed = 123) {
  stopifnot(frac_G >= 0 && frac_G <= 1)
  set.seed(seed)

  n_G <- round(n_total * frac_G)
  n_B <- n_total - n_G

  G_pool <- df_source %>% filter(species == "G")
  B_pool <- df_source %>% filter(species == "B")

  samp_G <- G_pool %>% slice_sample(n = n_G, replace = TRUE)
  samp_B <- B_pool %>% slice_sample(n = n_B, replace = TRUE)

  bind_rows(samp_G, samp_B)
}

add_label <- function(dat, label) {
  dat %>% mutate(analysis_group = label)
}

# 4) Build base groups + mixes
true_mix <- df %>% filter(site == "C", is.na(species), group == "mixed_species")
n_true <- nrow(true_mix)
# Costa Rica SSG pools
CR_B <- df %>% filter(site == "C", species == "B", group == "bottlenose_gandoca")
CR_G <- df %>% filter(site == "C", species == "G", group == "guiana_gandoca")
CR_pool <- bind_rows(CR_B, CR_G)

# Allopatric pools
P_B <- df %>% filter(site == "P", species == "B", group == "bottlenose_panama")
R_G <- df %>% filter(site == "R", species == "G", group == "guiana_brazil")
PR_pool <- bind_rows(P_B, R_G)

# Artificial mixes sized to true mix
artif1_C_50  <- make_mix(CR_pool, n_total = n_true, frac_G = 0.5, seed = 1)
artif2_C_80G <- make_mix(CR_pool, n_total = n_true, frac_G = 0.8, seed = 2)
artif3_C_80B <- make_mix(CR_pool, n_total = n_true, frac_G = 0.2, seed = 3)
artif4_PR_50 <- make_mix(PR_pool, n_total = n_true, frac_G = 0.5, seed = 4)

# Combine into analysis dataframe
analysis_df <- bind_rows(
  add_label(CR_B, "CR Bottlenose SSG"),
  add_label(CR_G, "CR Guiana SSG"),
  add_label(true_mix, "CR True Mix"),
  add_label(artif1_C_50, "CR Artificial 50/50"),
  add_label(artif2_C_80G, "CR Artificial 80% G"),
  add_label(artif3_C_80B, "CR Artificial 80% B"),
  add_label(P_B, "Panama Bottlenose SSG"),
  add_label(R_G, "Brazil Guiana SSG"),
  add_label(artif4_PR_50, "Allopatric Artificial 50/50")
) %>%
  select(analysis_group, all_of(reduced_features)) %>%
  mutate(across(all_of(reduced_features), ~ as.numeric(as.character(.)))) %>%
  # drop rows with any missing features
  filter(if_all(all_of(reduced_features), ~ !is.na(.)))

# 5) Robust feature handling for PCA + distance analyses
#    Targeted winsorization based on your PCA diagnostics
bad_vars <- c(
  "vibrato_amplitude_start",
  "vibrato_amplitude_mean",
  "vibrato_amplitude_end",
  "vibrato_asymmetry_minimum",
  "vibrato_asymmetry_start",
  "vibrato_asymmetry_mean",
  "vibrato_asymmetry_end",
  "vibrato_asymmetry_maximum",
  "frequency_bandwidth_mean",
  "frequency_bandwidth_end",
  "frequency_bandwidth_minimum"
)
bad_vars <- intersect(bad_vars, reduced_features)


##### INSERT NEW BLOCK HERE #####
library(tidyverse)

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
  group_modify(
    ~ slice_sample(
      .x,
      n = min(N_PLOT_PER_GROUP, nrow(.x))
    )
  ) %>%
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

x_keep <- quantile(
  scores_obs$PC1,
  probs = c(0.01, 0.99),
  na.rm = TRUE
)

y_keep <- quantile(
  scores_obs$PC2,
  probs = c(0.01, 0.99),
  na.rm = TRUE
)

scores_plot <- scores_plot %>%
  filter(
    PC1 >= x_keep[1],
    PC1 <= x_keep[2],
    PC2 >= y_keep[1],
    PC2 <= y_keep[2]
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

  labs(
    x = sprintf("PC1 (%.1f%%)", pct_var_obs[1]),
    y = sprintf("PC2 (%.1f%%)", pct_var_obs[2]),
    color = NULL,
    shape = NULL,
    linetype = NULL
  ) +

  guides(
    color = guide_legend(nrow = 2, byrow = TRUE),
    shape = guide_legend(nrow = 2, byrow = TRUE),
    linetype = guide_legend(nrow = 2, byrow = TRUE)
  ) +

  theme_classic(base_size = 11) +

  theme(
    legend.position = "bottom",
    legend.title = element_blank(),
    legend.key.width = unit(1.5, "cm"),
    axis.title = element_text(size = 12),
    axis.text = element_text(size = 10),
    plot.margin = margin(8, 10, 8, 8)
  )

X <- analysis_df %>% select(all_of(reduced_features))

# Apply winsorization only to targeted variables (leave the rest untouched)
X_fixed <- X %>%
  mutate(across(all_of(bad_vars), winsorize))

# Remove near-zero-variance columns (prevents prcomp scale error)
nzv <- caret::nearZeroVar(X_fixed, saveMetrics = TRUE)
drop_cols <- rownames(nzv)[nzv$nzv]
if (length(drop_cols) > 0) {
}
X_fixed2 <- X_fixed[, !colnames(X_fixed) %in% drop_cols, drop = FALSE]
features_used <- colnames(X_fixed2)

# 6) PCA
pca_fixed <- prcomp(X_fixed2, center = TRUE, scale. = TRUE)
scores_fixed <- as.data.frame(pca_fixed$x[, 1:2])
scores_fixed$analysis_group <- analysis_df$analysis_group

pca <- prcomp(X_fixed2, center = TRUE, scale. = TRUE)

# Eigenvalues and % variance explained
eig <- pca$sdev^2
pct_var <- eig / sum(eig) * 100

# Table for first 10 PCs
var_table <- data.frame(
  PC = paste0("PC", seq_along(pct_var)),
  percent_variance = pct_var,
  cumulative_percent = cumsum(pct_var)
)

ggplot(var_table[1:15, ], aes(x = PC, y = percent_variance)) +
  geom_col() +
  labs(title = "Scree plot: % variance explained",
       x = "Principal Component", y = "% Variance explained") +
  theme_minimal()

loadings <- as.data.frame(pca$rotation)
loadings$feature <- rownames(loadings)

top_PC1 <- loadings %>%
  arrange(desc(abs(PC1))) %>%
  select(feature, PC1) %>%
  head(15)

top_PC2 <- loadings %>%
  arrange(desc(abs(PC2))) %>%
  select(feature, PC2) %>%
  head(15)

# PC1 bar plot
ggplot(top_PC1, aes(x = reorder(feature, PC1), y = PC1)) +
  geom_col() +
  coord_flip() +
  labs(title = "Top variables contributing to PC1",
       x = NULL, y = "Loading") +
  theme_minimal()

# PC2 bar plot
ggplot(top_PC2, aes(x = reorder(feature, PC2), y = PC2)) +
  geom_col() +
  coord_flip() +
  labs(title = "Top variables contributing to PC2",
       x = NULL, y = "Loading") +
  theme_minimal()

pc1_contrib <- loadings %>%
  mutate(contrib = PC1^2) %>%
  arrange(desc(contrib)) %>%
  select(feature, PC1, contrib) %>%
  head(15)

pc2_contrib <- loadings %>%
  mutate(contrib = PC2^2) %>%
  arrange(desc(contrib)) %>%
  select(feature, PC2, contrib) %>%
  head(15)

pc1_contrib
pc2_contrib


# Basic PCA plot
p_pca_all <- ggplot(scores_fixed, aes(PC1, PC2, color = analysis_group)) +
  geom_point(alpha = 0.18, size = 1) +
  labs(title = "PCA of acoustic features (winsorized + NZV removed)",
       subtitle = "Points = whistles; colored by group",
       x = "PC1", y = "PC2") +
  theme_minimal()
# Costa Rica-only PCA (recommended)
CR_groups <- c("CR Bottlenose SSG", "CR Guiana SSG", "CR True Mix",
               "CR Artificial 50/50", "CR Artificial 80% G", "CR Artificial 80% B")
scores_CR <- scores_fixed %>% filter(analysis_group %in% CR_groups)

# Centroids for labeling
centroids_CR <- scores_CR %>%
  group_by(analysis_group) %>%
  summarise(PC1 = mean(PC1), PC2 = mean(PC2), .groups = "drop")


p_pca_CR <- ggplot(scores_CR, aes(PC1, PC2, color = analysis_group)) +
  geom_point(alpha = 0.18, size = 1) +
  stat_ellipse(level = 0.95) +
  geom_point(data = centroids_CR, size = 3) +
  ggrepel::geom_text_repel(data = centroids_CR, aes(label = analysis_group),
                           size = 3, show.legend = FALSE, max.overlaps = Inf) +
  labs(title = "Costa Rica-only PCA (winsorized + NZV removed)",
       x = "PC1", y = "PC2") +
  theme_minimal()
# 7) Distance matrix for PERMANOVA/PERMDISP
#    Use Euclidean distance on scaled features (after winsorize + NZV drop)
X_scaled <- scale(X_fixed2)
dist_all <- dist(X_scaled, method = "euclidean")

# PERMANOVA (all groups)
set.seed(123)
perm_all <- adonis2(dist_all ~ analysis_group, data = analysis_df, permutations = 999)
# PERMDISP (all groups)
bd_all <- betadisper(dist_all, analysis_df$analysis_group)
# 8) Costa Rica-only PERMANOVA/PERMDISP (recommended primary test)
analysis_CR <- analysis_df %>% filter(analysis_group %in% CR_groups)
X_CR <- X_fixed2[analysis_df$analysis_group %in% CR_groups, , drop = FALSE]
dist_CR <- dist(scale(X_CR), method = "euclidean")

set.seed(123)
perm_CR <- adonis2(dist_CR ~ analysis_group, data = analysis_CR, permutations = 999)
bd_CR <- betadisper(dist_CR, analysis_CR$analysis_group)
# 9) Allopatric-only PERMANOVA/PERMDISP (optional)
PR_groups <- c("Panama Bottlenose SSG", "Brazil Guiana SSG", "Allopatric Artificial 50/50")
analysis_PR <- analysis_df %>% filter(analysis_group %in% PR_groups)
X_PR <- X_fixed2[analysis_df$analysis_group %in% PR_groups, , drop = FALSE]
dist_PR <- dist(scale(X_PR), method = "euclidean")

set.seed(123)
perm_PR <- adonis2(dist_PR ~ analysis_group, data = analysis_PR, permutations = 999)
bd_PR <- betadisper(dist_PR, analysis_PR$analysis_group)
# 10) (Optional) Scree plot / variance explained
var_expl <- (pca_fixed$sdev^2) / sum(pca_fixed$sdev^2)
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

pca_loadings <- bind_rows(
  top_PC1 %>%
    transmute(component = "PC1", feature, loading = PC1),
  top_PC2 %>%
    transmute(component = "PC2", feature, loading = PC2)
)

permanova_omnibus <- bind_rows(
  as.data.frame(perm_all) %>%
    tibble::rownames_to_column("term") %>%
    mutate(analysis = "all_groups", .before = 1),
  as.data.frame(perm_CR) %>%
    tibble::rownames_to_column("term") %>%
    mutate(analysis = "Costa_Rica_only", .before = 1),
  as.data.frame(perm_PR) %>%
    tibble::rownames_to_column("term") %>%
    mutate(analysis = "allopatric_only", .before = 1)
)

permdisp_omnibus <- bind_rows(
  as.data.frame(permutest(bd_all, permutations = 999)$tab) %>%
    tibble::rownames_to_column("term") %>%
    mutate(analysis = "all_groups", .before = 1),
  as.data.frame(permutest(bd_CR, permutations = 999)$tab) %>%
    tibble::rownames_to_column("term") %>%
    mutate(analysis = "Costa_Rica_only", .before = 1),
  as.data.frame(permutest(bd_PR, permutations = 999)$tab) %>%
    tibble::rownames_to_column("term") %>%
    mutate(analysis = "allopatric_only", .before = 1)
)

write_csv(
  var_table,
  file.path(out_dir, "01_PCA_variance_explained.csv")
)

write_csv(
  pca_loadings,
  file.path(out_dir, "02_PCA_top_loadings.csv")
)

write_csv(
  permanova_omnibus,
  file.path(out_dir, "03_PERMANOVA_omnibus.csv")
)

write_csv(
  permdisp_omnibus,
  file.path(out_dir, "04_PERMDISP_omnibus.csv")
)


# Pairwise PERMANOVA + PERMDISP (key contrasts) + centroid-distance summaries
# Drop-in block for the END of your script (after you have X_fixed2 + analysis_df)
# Saves CSVs automatically

library(dplyr)
library(vegan)
library(caret)

# OUTPUT FOLDER (same style as before)
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# Safety checks / objects needed
# You should already have:
# - analysis_df with column: analysis_group
# - X_fixed2 matrix/dataframe with rows aligned to analysis_df
stopifnot(exists("analysis_df"))
stopifnot(exists("X_fixed2"))
stopifnot(nrow(analysis_df) == nrow(X_fixed2))

# We'll use this scaled Euclidean distance matrix for all tests
dist_all <- dist(scale(X_fixed2), method = "euclidean")

# 1) Helper functions

# --- Pairwise PERMANOVA for a set of group-pairs
run_pairwise_adonis <- function(dist_obj, groups_vec, pairs, nperm = 999, seed = 123) {
  results <- list()
  for (i in seq_len(nrow(pairs))) {
    g1 <- pairs[i, 1]
    g2 <- pairs[i, 2]

    idx <- groups_vec %in% c(g1, g2)
    d_sub <- as.dist(as.matrix(dist_obj)[idx, idx])
    meta_sub <- data.frame(group = factor(groups_vec[idx]))

    set.seed(seed)
    ad <- adonis2(d_sub ~ group, data = meta_sub, permutations = nperm)

    results[[i]] <- data.frame(
      group1 = g1,
      group2 = g2,
      Df = ad$Df[1],
      SumOfSqs = ad$SumOfSqs[1],
      R2 = ad$R2[1],
      F = ad$F[1],
      p = ad$`Pr(>F)`[1],
      n1 = sum(groups_vec == g1),
      n2 = sum(groups_vec == g2)
    )
  }
  bind_rows(results)
}

# --- Pairwise PERMDISP (betadisper + permutest) for same set of pairs
run_pairwise_permdisp <- function(dist_obj, groups_vec, pairs, nperm = 999, seed = 123) {
  results <- list()
  for (i in seq_len(nrow(pairs))) {
    g1 <- pairs[i, 1]
    g2 <- pairs[i, 2]

    idx <- groups_vec %in% c(g1, g2)
    d_sub <- as.dist(as.matrix(dist_obj)[idx, idx])
    grp <- factor(groups_vec[idx])

    bd <- betadisper(d_sub, grp)

    set.seed(seed)
    pt <- permutest(bd, permutations = nperm)

    # permutest table rows: Groups, Residuals
    tab <- pt$tab
    results[[i]] <- data.frame(
      group1 = g1,
      group2 = g2,
      F = tab[1, "F"],
      p = tab[1, "Pr(>F)"],
      n1 = sum(groups_vec == g1),
      n2 = sum(groups_vec == g2)
    )
  }
  bind_rows(results)
}

# --- Save CSV
save_csv <- function(x, name) {
  write_csv(
    as.data.frame(x),
    file.path(out_dir, paste0(name, ".csv"))
  )
}

# --- Holm-adjust p-values within a table
adjust_pvals <- function(df, p_col = "p") {
  df %>%
    mutate(p_holm = p.adjust(.data[[p_col]], method = "holm"))
}

# 2) Define the groups and contrasts you care about

groups <- analysis_df$analysis_group

# ---- A) SSG sympatric vs allopatric (your goal #1)
# Bottlenose: CR vs Panama
# Guiana: CR vs Brazil
pairs_SSG_geo <- data.frame(
  g1 = c("CR Bottlenose SSG", "CR Guiana SSG"),
  g2 = c("Panama Bottlenose SSG", "Brazil Guiana SSG")
)

# ---- B) True Mix vs Artificial mixes (your goal #2 + #2a)
pairs_MSG_true_vs_artif <- data.frame(
  g1 = rep("CR True Mix", 3),
  g2 = c("CR Artificial 50/50", "CR Artificial 80% G", "CR Artificial 80% B")
)

# ---- C) True Mix vs SSGs (interpretation: shift toward one or between)
pairs_MSG_true_vs_SSG <- data.frame(
  g1 = rep("CR True Mix", 2),
  g2 = c("CR Bottlenose SSG", "CR Guiana SSG")
)

# ---- D) Artificial mixes among themselves (do ratios behave as expected?)
pairs_artif_ratios <- data.frame(
  g1 = c("CR Artificial 50/50", "CR Artificial 50/50", "CR Artificial 80% G"),
  g2 = c("CR Artificial 80% G", "CR Artificial 80% B", "CR Artificial 80% B")
)

# ---- E) Optional: allopatric artificial vs SSGs (your goal #2b)
pairs_allopatric <- data.frame(
  g1 = rep("Allopatric Artificial 50/50", 2),
  g2 = c("Panama Bottlenose SSG", "Brazil Guiana SSG")
)

# Bundle for convenience
contrast_sets <- list(
  SSG_geo = pairs_SSG_geo,
  True_vs_Artificial = pairs_MSG_true_vs_artif,
  True_vs_SSG = pairs_MSG_true_vs_SSG,
  Artificial_Ratios = pairs_artif_ratios,
  Allopatric_Artificial_vs_SSG = pairs_allopatric
)

# 3) Run pairwise PERMANOVA + PERMDISP for each contrast-set

pairwise_results <- list()
permdisp_results <- list()

for (nm in names(contrast_sets)) {
  pairs <- contrast_sets[[nm]]
  colnames(pairs) <- c("g1", "g2")

  # PERMANOVA pairwise
  pw_ad <- run_pairwise_adonis(dist_all, groups, pairs, nperm = 999, seed = 123) %>%
    adjust_pvals("p") %>%
    mutate(contrast_set = nm)

  # PERMDISP pairwise
  pw_bd <- run_pairwise_permdisp(dist_all, groups, pairs, nperm = 999, seed = 123) %>%
    adjust_pvals("p") %>%
    mutate(contrast_set = nm)

  pairwise_results[[nm]] <- pw_ad
  permdisp_results[[nm]] <- pw_bd
}

pairwise_adonis_all <- bind_rows(pairwise_results)
pairwise_permdisp_all <- bind_rows(permdisp_results)

# Save them
save_csv(pairwise_adonis_all, "05_PAIRWISE_PERMANOVA_key_contrasts")
save_csv(pairwise_permdisp_all, "06_PAIRWISE_PERMDISP_key_contrasts")
