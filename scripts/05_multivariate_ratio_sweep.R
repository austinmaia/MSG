# Evaluate multivariate natural-to-additive separation across the mixture continuum.

library(tidyverse)
library(janitor)
library(caret)
library(vegan)
library(ggplot2)


# PATHS

project_root <-
  "InsertYourFilePathHere"

common_file <- file.path(
  project_root,
  "results",
  "ratio_sweep_common",
  "COMMON_ratio_sweep_manifest.rds"
)

feature_file <- file.path(
  project_root,
  "data",
  "random_forest_parameters.csv"
)

out_dir <- file.path(
  project_root,
  "results",
  "multivariate_ratio_sweep"
)

dir.create(
  out_dir,
  recursive = TRUE,
  showWarnings = FALSE
)


# BIOLOGICAL REFERENCE RATIOS

ref_pooled <- 57.52635747682624
ref_equal  <- 58.54060928932243
ref_median <- 60.35140424987509

ref_low  <- min(ref_pooled, ref_equal, ref_median)
ref_high <- max(ref_pooled, ref_equal, ref_median)


# LOAD COMMON SAMPLING SCHEDULE

if (!file.exists(common_file)) {
  stop("Cannot find common ratio-sweep file:\n", common_file)
}

common <- readRDS(common_file)

ratio_lookup <- common$ratio_lookup
draw_size    <- common$config$draw_size
n_reps       <- common$config$n_reps
base_seed    <- common$config$base_seed


# LOAD LUSCINIA FEATURE TABLE

df_raw <- read.csv(
  feature_file,
  check.names = FALSE,
  stringsAsFactors = FALSE
)

df <- df_raw %>%
  clean_names() %>%
  mutate(
    analysis_row_id = row_number()
  )

required_meta <- c(
  "site",
  "species",
  "group"
)

missing_meta <- setdiff(
  required_meta,
  names(df)
)

if (length(missing_meta) > 0) {
  stop(
    "Missing metadata column(s): ",
    paste(missing_meta, collapse = ", ")
  )
}


# DEFINE ACOUSTIC FEATURE COLUMNS

non_feature_cols <- c(
  "site",
  "species",
  "group",
  "analysis_row_id"
)

feature_cols <- setdiff(
  names(df),
  non_feature_cols
)


# FORCE FEATURES NUMERIC + HANDLE INVALID VALUES
#
# random_forest_parameters.csv contains a very small number of spreadsheet
# error strings (e.g. #NUM!). These become NA here.
#
# Rows with any unusable acoustic feature are removed BEFORE sampling so every
# Monte Carlo draw retains exactly n = draw_size observations.

df[feature_cols] <- lapply(
  df[feature_cols],
  function(x) {
    suppressWarnings(
      as.numeric(
        as.character(x)
      )
    )
  }
)

bad_rows <- df %>%
  filter(
    if_any(
      all_of(feature_cols),
      ~ !is.finite(.x)
    )
  ) %>%
  select(
    analysis_row_id,
    site,
    species,
    group
  )

df <- df %>%
  filter(
    if_all(
      all_of(feature_cols),
      is.finite
    )
  )


# DEFINE ANALYSIS POOLS

true_pool <- df %>%
  filter(
    site == "C",
    is.na(species),
    group == "mixed_species"
  )

G_pool <- df %>%
  filter(
    site == "C",
    species == "G",
    group == "guiana_gandoca"
  )

B_pool <- df %>%
  filter(
    site == "C",
    species == "B",
    group == "bottlenose_gandoca"
  )


pool_sizes <- tibble(
  pool = c(
    "True MSG",
    "Guiana SSG",
    "Bottlenose SSG"
  ),
  n_available = c(
    nrow(true_pool),
    nrow(G_pool),
    nrow(B_pool)
  ),
  required_draw_size = draw_size,
  sufficient = n_available >= draw_size
)

if (any(!pool_sizes$sufficient)) {
  stop(
    "At least one multivariate source pool is smaller than the common draw size."
  )
}


# FEATURE FILTERING
#
# Same general logic as the existing PCA/RF workflow:
#
#   define predictor set from labeled SSGs
#   remove zero-variance features
#   remove highly correlated features at |r| >= 0.90
#
# Feature selection is performed ONCE, not separately at every mixture ratio.

ssg_all <- df %>%
  filter(
    !is.na(species),
    species %in% c("B", "G"),
    site %in% c("C", "P", "R")
  )


has_variation <- sapply(

  ssg_all[
    ,
    feature_cols,
    drop = FALSE
  ],

  function(x) {
    length(unique(x)) > 1 &&
      is.finite(sd(x)) &&
      sd(x) > 0
  }
)

feature_cols2 <- feature_cols[
  has_variation
]


cor_matrix <- cor(
  ssg_all[
    ,
    feature_cols2,
    drop = FALSE
  ],
  use = "complete.obs"
)

cor_matrix[
  !is.finite(cor_matrix)
] <- 0

diag(cor_matrix) <- 1


high_cor <- caret::findCorrelation(
  cor_matrix,
  cutoff = 0.90,
  names = TRUE
)

reduced_features <- setdiff(
  feature_cols2,
  high_cor
)


# FIXED WINSORIZATION
#
# The prior multivariate workflow targeted these variables for winsorization.
# Limits are estimated ONCE from all usable Costa Rica source whistles and
# then held fixed throughout the sweep.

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

bad_vars <- intersect(
  bad_vars,
  reduced_features
)


source_df <- bind_rows(
  true_pool,
  G_pool,
  B_pool
)


winsor_limits <- map(
  bad_vars,
  function(v) {
    quantile(
      source_df[[v]],
      probs = c(0.01, 0.99),
      na.rm = TRUE,
      names = FALSE
    )
  }
)

names(winsor_limits) <- bad_vars


apply_fixed_winsor <- function(dat) {

  x <- dat %>%
    select(
      all_of(reduced_features)
    )

  for (v in bad_vars) {

    lim <- winsor_limits[[v]]

    x[[v]][x[[v]] < lim[1]] <- lim[1]
    x[[v]][x[[v]] > lim[2]] <- lim[2]
  }

  x
}


X_source <- apply_fixed_winsor(
  source_df
)


# NEAR-ZERO VARIANCE + FIXED SCALING

nzv <- caret::nearZeroVar(
  X_source,
  saveMetrics = TRUE
)

drop_nzv <- rownames(nzv)[
  nzv$nzv
]

features_used <- setdiff(
  names(X_source),
  drop_nzv
)


X_unscaled <- as.matrix(
  X_source[
    ,
    features_used,
    drop = FALSE
  ]
)


scale_center <- colMeans(
  X_unscaled
)

scale_sd <- apply(
  X_unscaled,
  2,
  sd
)


bad_sd <- (
  !is.finite(scale_sd) |
    scale_sd == 0
)

if (any(bad_sd)) {

  features_used <- features_used[
    !bad_sd
  ]

  X_unscaled <- X_unscaled[
    ,
    features_used,
    drop = FALSE
  ]

  scale_center <- colMeans(
    X_unscaled
  )

  scale_sd <- apply(
    X_unscaled,
    2,
    sd
  )
}


X_scaled <- sweep(
  X_unscaled,
  2,
  scale_center,
  "-"
)

X_scaled <- sweep(
  X_scaled,
  2,
  scale_sd,
  "/"
)


rownames(X_scaled) <- source_df$analysis_row_id



# FULL SSG CENTROIDS

G_all <- X_scaled[
  as.character(G_pool$analysis_row_id),
  ,
  drop = FALSE
]

B_all <- X_scaled[
  as.character(B_pool$analysis_row_id),
  ,
  drop = FALSE
]

centroid_G <- colMeans(G_all)
centroid_B <- colMeans(B_all)

SSG_centroid_distance <- sqrt(
  sum(
    (
      centroid_G -
        centroid_B
    )^2
  )
)


# HELPER FUNCTIONS


# Euclidean PERMANOVA R² / pseudo-F

euclidean_permanova <- function(X1, X2) {

  n1 <- nrow(X1)
  n2 <- nrow(X2)

  c1 <- colMeans(X1)
  c2 <- colMeans(X2)

  grand <- (
    n1 * c1 +
      n2 * c2
  ) /
    (
      n1 +
        n2
    )

  ss_between <-
    n1 * sum((c1 - grand)^2) +
    n2 * sum((c2 - grand)^2)

  ss_within <-
    sum(
      rowSums(
        sweep(
          X1,
          2,
          c1,
          "-"
        )^2
      )
    ) +
    sum(
      rowSums(
        sweep(
          X2,
          2,
          c2,
          "-"
        )^2
      )
    )

  ss_total <- ss_between + ss_within

  R2 <- ss_between / ss_total

  pseudo_F <-
    ss_between /
    (
      ss_within /
        (
          n1 +
            n2 -
            2
        )
    )

  c(
    R2 = R2,
    pseudo_F = pseudo_F
  )
}


# Distances to own centroid

distance_to_centroid <- function(X) {

  c0 <- colMeans(X)

  sqrt(
    rowSums(
      sweep(
        X,
        2,
        c0,
        "-"
      )^2
    )
  )
}


# ANOVA F on distances to centroids = centroid-based PERMDISP effect statistic

dispersion_F <- function(d1, d2) {

  n1 <- length(d1)
  n2 <- length(d2)

  m1 <- mean(d1)
  m2 <- mean(d2)

  grand <- mean(
    c(
      d1,
      d2
    )
  )

  ss_between <-
    n1 * (m1 - grand)^2 +
    n2 * (m2 - grand)^2

  ss_within <-
    sum((d1 - m1)^2) +
    sum((d2 - m2)^2)

  ss_between /
    (
      ss_within /
        (
          n1 +
            n2 -
            2
        )
    )
}


# RUN THE COMMON SAMPLING SCHEDULE
#
# This recreates the SAME RANDOMIZATION LOGIC used by the common generator:
#
#   set.seed(base_seed + replicate)
#   randomize G pool once
#   randomize B pool once
#   randomize true MSG pool once
#
# Adjacent ratios therefore use nested subsets of the same randomized G/B
# orders within a replicate.

result_list <- vector(
  "list",
  n_reps
)



for (rep_i in seq_len(n_reps)) {

  set.seed(
    base_seed +
      rep_i
  )

  # Order intentionally matches the common generator.
  G_order <- sample(
    G_pool$analysis_row_id,
    size = nrow(G_pool),
    replace = FALSE
  )

  B_order <- sample(
    B_pool$analysis_row_id,
    size = nrow(B_pool),
    replace = FALSE
  )

  true_order <- sample(
    true_pool$analysis_row_id,
    size = nrow(true_pool),
    replace = FALSE
  )

  true_ids <- true_order[
    seq_len(draw_size)
  ]

  X_true <- X_scaled[
    as.character(true_ids),
    ,
    drop = FALSE
  ]

  true_centroid <- colMeans(
    X_true
  )

  d_true <- distance_to_centroid(
    X_true
  )

  true_dispersion <- mean(
    d_true
  )


  ratio_results_rep <- vector(
    "list",
    nrow(ratio_lookup)
  )


  for (j in seq_len(nrow(ratio_lookup))) {

    rr <- ratio_lookup[j, ]

    n_G <- rr$n_guiana
    n_B <- rr$n_bottlenose


    G_ids <- if (n_G > 0) {
      G_order[
        seq_len(n_G)
      ]
    } else {
      integer(0)
    }


    B_ids <- if (n_B > 0) {
      B_order[
        seq_len(n_B)
      ]
    } else {
      integer(0)
    }


    art_ids <- c(
      G_ids,
      B_ids
    )


    X_art <- X_scaled[
      as.character(art_ids),
      ,
      drop = FALSE
    ]


    art_centroid <- colMeans(
      X_art
    )


    # Centroid distance

    centroid_distance <- sqrt(
      sum(
        (
          true_centroid -
            art_centroid
        )^2
      )
    )


    centroid_distance_normalized <-
      centroid_distance /
      SSG_centroid_distance


    # PERMANOVA

    perm <- euclidean_permanova(
      X_true,
      X_art
    )


    # Dispersion

    d_art <- distance_to_centroid(
      X_art
    )

    art_dispersion <- mean(
      d_art
    )

    dispersion_difference <-
      art_dispersion -
      true_dispersion

    abs_dispersion_difference <-
      abs(
        dispersion_difference
      )

    dispersion_ratio <-
      art_dispersion /
      true_dispersion

    permdisp_F <- dispersion_F(
      d_true,
      d_art
    )


    ratio_results_rep[[j]] <- tibble(

      replicate =
        rep_i,

      requested_guiana_percent =
        rr$requested_guiana_percent,

      realized_guiana_percent =
        rr$realized_guiana_percent,

      realized_bottlenose_percent =
        rr$realized_bottlenose_percent,

      n_total =
        draw_size,

      n_guiana =
        n_G,

      n_bottlenose =
        n_B,

      centroid_distance =
        centroid_distance,

      centroid_distance_normalized =
        centroid_distance_normalized,

      permanova_R2 =
        unname(
          perm["R2"]
        ),

      permanova_pseudo_F =
        unname(
          perm["pseudo_F"]
        ),

      true_dispersion =
        true_dispersion,

      artificial_dispersion =
        art_dispersion,

      dispersion_difference =
        dispersion_difference,

      abs_dispersion_difference =
        abs_dispersion_difference,

      dispersion_ratio =
        dispersion_ratio,

      permdisp_centroid_F =
        permdisp_F
    )
  }


  result_list[[rep_i]] <- bind_rows(
    ratio_results_rep
  )


  if (
    rep_i == 1 ||
    rep_i %% 10 == 0 ||
    rep_i == n_reps
  ) {
  }
}


ratio_results <- bind_rows(
  result_list
)



# SUMMARIZE ACROSS REPLICATES

q025 <- function(x) {
  quantile(
    x,
    0.025,
    na.rm = TRUE
  )
}

q975 <- function(x) {
  quantile(
    x,
    0.975,
    na.rm = TRUE
  )
}


ratio_summary <- ratio_results %>%

  group_by(
    requested_guiana_percent,
    realized_guiana_percent,
    realized_bottlenose_percent,
    n_guiana,
    n_bottlenose
  ) %>%

  summarise(

    n_reps =
      n(),


    # centroid distance
    centroid_distance_median =
      median(centroid_distance),

    centroid_distance_mean =
      mean(centroid_distance),

    centroid_distance_lo =
      q025(centroid_distance),

    centroid_distance_hi =
      q975(centroid_distance),


    normalized_centroid_distance_median =
      median(centroid_distance_normalized),

    normalized_centroid_distance_lo =
      q025(centroid_distance_normalized),

    normalized_centroid_distance_hi =
      q975(centroid_distance_normalized),


    # PERMANOVA
    permanova_R2_median =
      median(permanova_R2),

    permanova_R2_mean =
      mean(permanova_R2),

    permanova_R2_lo =
      q025(permanova_R2),

    permanova_R2_hi =
      q975(permanova_R2),


    permanova_F_median =
      median(permanova_pseudo_F),

    permanova_F_lo =
      q025(permanova_pseudo_F),

    permanova_F_hi =
      q975(permanova_pseudo_F),


    # dispersion
    true_dispersion_median =
      median(true_dispersion),

    artificial_dispersion_median =
      median(artificial_dispersion),

    dispersion_difference_median =
      median(dispersion_difference),

    dispersion_difference_lo =
      q025(dispersion_difference),

    dispersion_difference_hi =
      q975(dispersion_difference),


    abs_dispersion_difference_median =
      median(abs_dispersion_difference),

    abs_dispersion_difference_lo =
      q025(abs_dispersion_difference),

    abs_dispersion_difference_hi =
      q975(abs_dispersion_difference),


    dispersion_ratio_median =
      median(dispersion_ratio),

    dispersion_ratio_lo =
      q025(dispersion_ratio),

    dispersion_ratio_hi =
      q975(dispersion_ratio),


    permdisp_F_median =
      median(permdisp_centroid_F),

    permdisp_F_lo =
      q025(permdisp_centroid_F),

    permdisp_F_hi =
      q975(permdisp_centroid_F),

    .groups = "drop"
  )


write_csv(
  ratio_summary,
  file.path(
    out_dir,
    "04_multivariate_ratio_sweep_summary.csv"
  )
)


# BEST-FITTING RATIOS

best_centroid <- ratio_summary %>%
  slice_min(
    centroid_distance_median,
    n = 1,
    with_ties = FALSE
  )


best_R2 <- ratio_summary %>%
  slice_min(
    permanova_R2_median,
    n = 1,
    with_ties = FALSE
  )


best_dispersion <- ratio_summary %>%
  slice_min(
    abs_dispersion_difference_median,
    n = 1,
    with_ties = FALSE
  )


best_permdisp <- ratio_summary %>%
  slice_min(
    permdisp_F_median,
    n = 1,
    with_ties = FALSE
  )


best_fit <- bind_rows(

  best_centroid %>%
    transmute(
      statistic =
        "True-artificial centroid distance",
      requested_guiana_percent,
      realized_guiana_percent,
      realized_bottlenose_percent,
      value =
        centroid_distance_median
    ),

  best_R2 %>%
    transmute(
      statistic =
        "PERMANOVA R2",
      requested_guiana_percent,
      realized_guiana_percent,
      realized_bottlenose_percent,
      value =
        permanova_R2_median
    ),

  best_dispersion %>%
    transmute(
      statistic =
        "Absolute dispersion difference",
      requested_guiana_percent,
      realized_guiana_percent,
      realized_bottlenose_percent,
      value =
        abs_dispersion_difference_median
    ),

  best_permdisp %>%
    transmute(
      statistic =
        "PERMDISP centroid F",
      requested_guiana_percent,
      realized_guiana_percent,
      realized_bottlenose_percent,
      value =
        permdisp_F_median
    )
)


write_csv(
  best_fit,
  file.path(
    out_dir,
    "05_best_fitting_multivariate_ratios.csv"
  )
)


# KEY RATIOS

key_targets <- c(
  0,
  20,
  50,
  ref_pooled,
  ref_equal,
  ref_median,
  80,
  100
)


key_summary <- ratio_summary %>%
  filter(
    requested_guiana_percent %in%
      key_targets
  ) %>%
  arrange(
    requested_guiana_percent
  )


write_csv(
  key_summary,
  file.path(
    out_dir,
    "06_key_multivariate_ratios.csv"
  )
)

