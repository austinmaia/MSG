# Run encounter-specific multivariate additive-null sensitivity analyses.

library(tidyverse)
library(janitor)
library(caret)


# INPUTS / PATHS


project_root <-
  "InsertYourFilePathHere"

data_dir <- file.path(project_root, "data")

parameter_file <- file.path(data_dir, "random_forest_parameters.csv")

metadata_file <- file.path(data_dir, "random_forest_all.csv")

crosswalk_file <- file.path(data_dir, "RF_recording_to_encounter_crosswalk.csv")

composition_file <- file.path(
  project_root,
  "results",
  "rf_encounter_null",
  "00_empirical_MSG_encounter_compositions.csv"
)

out_dir <- file.path(
  project_root,
  "results",
  "multivariate_encounter_null"
)

dir.create(
  out_dir,
  recursive = TRUE,
  showWarnings = FALSE
)


# SETTINGS

n_reps <- 1000L
base_seed <- 20260904L

cor_cutoff <- 0.90


null_scenarios <- tibble(
  null_scenario = c(
    "equal_composition",
    "pooled_rate",
    "median_rate"
  ),
  proportion_column = c(
    "expected_guiana_prop_equal_rate",
    "expected_guiana_prop_pooled",
    "expected_guiana_prop_median"
  )
)


# LOAD + VALIDATE ROW-ALIGNED FEATURE/METADATA FILES

params_raw <- read.csv(
  parameter_file,
  check.names = FALSE,
  stringsAsFactors = FALSE
)

meta_raw <- read.csv(
  metadata_file,
  check.names = FALSE,
  stringsAsFactors = FALSE
)


if (nrow(params_raw) != nrow(meta_raw)) {
  stop(
    "Parameter and metadata files have different row counts: ",
    nrow(params_raw),
    " vs ",
    nrow(meta_raw)
  )
}


required_param <- c("site", "species", "group")
required_meta <- c("Individual name", "Song name")


if (!all(required_param %in% names(params_raw))) {
  stop("Parameter file is missing site/species/group.")
}

if (!all(required_meta %in% names(meta_raw))) {
  stop("Metadata file is missing Individual name and/or Song name.")
}


alignment_vars <- intersect(
  c(
    "Peak frequency Mean",
    "Mean frequency Mean",
    "Wiener entropy Mean",
    "Frequency bandwidth Mean",
    "Fundamental frequency change Mean"
  ),
  intersect(
    names(params_raw),
    names(meta_raw)
  )
)


alignment_report <- map_dfr(
  alignment_vars,
  function(v) {

    a <- suppressWarnings(
      as.numeric(
        as.character(params_raw[[v]])
      )
    )

    b <- suppressWarnings(
      as.numeric(
        as.character(meta_raw[[v]])
      )
    )

    ok <- (
      is.na(a) & is.na(b)
    ) |
      (
        is.finite(a) &
          is.finite(b) &
          abs(a - b) <= 1e-4
      )

    tibble(
      variable = v,
      n_rows = length(a),
      n_matching = sum(ok),
      prop_matching = mean(ok)
    )
  }
)



if (
  nrow(alignment_report) > 0 &&
  any(alignment_report$prop_matching < 0.999)
) {
  stop(
    "The two input tables do not appear to share row order."
  )
}


# BUILD ANALYSIS TABLE

params <- params_raw %>%
  janitor::clean_names()


df <- params %>%
  mutate(
    analysis_row_id = row_number(),
    individual_name =
      as.character(meta_raw[["Individual name"]]),
    song_name =
      as.character(meta_raw[["Song name"]])
  )


feature_cols <- setdiff(
  names(params),
  c("site", "species", "group")
)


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


# RECORDING / ENCOUNTER MAPPING

extract_recording_id <- function(song_name, individual_name) {

  s <- as.character(song_name)
  g <- as.character(individual_name)

  if (g == "sotalia_only") {

    out <- str_match(
      s,
      regex("^sg\\.(.+?)\\.sel\\.", ignore_case = TRUE)
    )[, 2]

  } else if (g == "tursiops_only") {

    out <- str_match(
      s,
      regex("^tt\\.(.+?)\\.sel\\.", ignore_case = TRUE)
    )[, 2]

  } else if (g == "mixed_species") {

    out <- str_match(
      s,
      regex("^(?:msg\\.)?(.+?)\\.sel\\.", ignore_case = TRUE)
    )[, 2]

  } else {

    out <- NA_character_
  }

  out
}


df <- df %>%
  mutate(
    analysis_context = case_when(
      individual_name == "sotalia_only" ~ "sg",
      individual_name == "tursiops_only" ~ "tt",
      individual_name == "mixed_species" ~ "msg",
      TRUE ~ NA_character_
    ),
    recording_id =
      map2_chr(
        song_name,
        individual_name,
        extract_recording_id
      )
  )


crosswalk <- read_csv(
  crosswalk_file,
  show_col_types = FALSE
)


crosswalk_use <- crosswalk %>%
  select(
    analysis_context,
    recording_id,
    encounter_id,
    day_id
  ) %>%
  distinct()


df <- df %>%
  left_join(
    crosswalk_use,
    by = c(
      "analysis_context",
      "recording_id"
    )
  )


composition <- read_csv(
  composition_file,
  show_col_types = FALSE
) %>%
  mutate(
    encounter_id = as.character(encounter_id),
    date = as.Date(date),
    group_number = as.integer(group_number)
  )


required_composition <- c(
  "encounter_id",
  "date",
  "group_number",
  "guiana_best",
  "bottlenose_best",
  "expected_guiana_prop_equal_rate",
  "expected_guiana_prop_pooled",
  "expected_guiana_prop_median"
)


if (!all(required_composition %in% names(composition))) {
  stop(
    "Composition file is missing one or more required columns."
  )
}


# Fallback for automatically named 240303_0082:
# database field "81, 82" corresponds to the 2024-03-06 g14 encounter.
# This modifies grouping metadata only; no acoustic row is removed or merged.
if (
  any(
    df$analysis_context == "msg" &
      df$recording_id == "240303_0082" &
      is.na(df$encounter_id)
  )
) {

  candidate <- composition %>%
    filter(
      date == as.Date("2024-03-06"),
      group_number == 14
    )

  if (nrow(candidate) == 1) {

    idx <- which(
      df$analysis_context == "msg" &
        df$recording_id == "240303_0082" &
        is.na(df$encounter_id)
    )

    df$encounter_id[idx] <- candidate$encounter_id
    df$day_id[idx] <- "2024-03-06"
  }
}


# MULTIVARIATE FEATURE FILTERING
#
# Mirrors the previous multivariate ratio-sweep logic:
# - zero-variation/correlation filtering based on labeled SSGs across sites
# - fixed winsorization from the Costa Rica source dataset
# - source rows with non-finite retained values removed before scaling
# - near-zero-variance removal
# - one fixed center/scale transformation

ssg_all <- df %>%
  filter(
    !is.na(species),
    species %in% c("B", "G"),
    site %in% c("C", "P", "R")
  )


has_variation <- sapply(
  ssg_all[, feature_cols, drop = FALSE],
  function(x) {

    vals <- x[is.finite(x)]

    length(unique(vals)) > 1
  }
)


feature_cols2 <- feature_cols[has_variation]


cor_matrix <- cor(
  ssg_all[, feature_cols2, drop = FALSE],
  use = "pairwise.complete.obs"
)

cor_matrix[!is.finite(cor_matrix)] <- 0
diag(cor_matrix) <- 1


high_cor <- caret::findCorrelation(
  cor_matrix,
  cutoff = cor_cutoff,
  names = TRUE
)


reduced_features <- setdiff(
  feature_cols2,
  high_cor
)


source_df <- df %>%
  filter(
    site == "C",
    (
      species %in% c("B", "G") |
        (
          is.na(species) &
            group == "mixed_species"
        )
    )
  ) %>%
  mutate(
    source_group = case_when(
      species == "G" ~ "G_SSG",
      species == "B" ~ "B_SSG",
      is.na(species) &
        group == "mixed_species" ~ "TRUE_MSG",
      TRUE ~ NA_character_
    )
  )


bad_vars <- intersect(
  c(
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
  ),
  reduced_features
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


for (v in bad_vars) {

  lim <- winsor_limits[[v]]

  source_df[[v]][
    source_df[[v]] < lim[1]
  ] <- lim[1]

  source_df[[v]][
    source_df[[v]] > lim[2]
  ] <- lim[2]
}


nonfinite_row <- apply(
  source_df[, reduced_features, drop = FALSE],
  1,
  function(z) any(!is.finite(z))
)


removed_rows <- source_df %>%
  filter(nonfinite_row) %>%
  select(
    analysis_row_id,
    site,
    species,
    group,
    song_name,
    recording_id,
    encounter_id
  )



source_df <- source_df %>%
  filter(!nonfinite_row)


X_winsor <- source_df[, reduced_features, drop = FALSE]


nzv <- caret::nearZeroVar(
  X_winsor,
  saveMetrics = TRUE
)


drop_nzv <- rownames(nzv)[nzv$nzv]


features_used <- setdiff(
  reduced_features,
  drop_nzv
)


X_unscaled <- as.matrix(
  X_winsor[, features_used, drop = FALSE]
)


scale_center <- colMeans(X_unscaled)
scale_sd <- apply(X_unscaled, 2, sd)


good_sd <- is.finite(scale_sd) & scale_sd > 0

features_used <- features_used[good_sd]
scale_center <- scale_center[features_used]
scale_sd <- scale_sd[features_used]

X_unscaled <- X_unscaled[, features_used, drop = FALSE]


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


source_df$mv_row_id <- seq_len(nrow(source_df))
rownames(X_scaled) <- as.character(source_df$mv_row_id)



pool_summary <- source_df %>%
  count(
    source_group,
    name = "n_available"
  )




# SOURCE MATRICES + SSG AXIS

G_rows <- source_df %>%
  filter(source_group == "G_SSG")

B_rows <- source_df %>%
  filter(source_group == "B_SSG")

MSG_rows <- source_df %>%
  filter(source_group == "TRUE_MSG")


G_X <- X_scaled[
  as.character(G_rows$mv_row_id),
  ,
  drop = FALSE
]

B_X <- X_scaled[
  as.character(B_rows$mv_row_id),
  ,
  drop = FALSE
]


centroid_G <- colMeans(G_X)
centroid_B <- colMeans(B_X)


ssg_vector <- centroid_G - centroid_B

SSG_centroid_distance <- sqrt(
  sum(ssg_vector^2)
)

ssg_unit <- ssg_vector / SSG_centroid_distance


axis_position <- function(X) {

  cX <- colMeans(X)

  sum(
    (cX - centroid_B) *
      ssg_unit
  ) /
    SSG_centroid_distance
}


# METRIC HELPERS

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
        sweep(X1, 2, c1, "-")^2
      )
    ) +
    sum(
      rowSums(
        sweep(X2, 2, c2, "-")^2
      )
    )


  ss_total <- ss_between + ss_within

  R2 <- ss_between / ss_total

  pseudo_F <- (
    ss_between / 1
  ) /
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


distance_to_centroid <- function(X) {

  cent <- colMeans(X)

  sqrt(
    rowSums(
      sweep(X, 2, cent, "-")^2
    )
  )
}


dispersion_F <- function(d1, d2) {

  n1 <- length(d1)
  n2 <- length(d2)

  m1 <- mean(d1)
  m2 <- mean(d2)

  grand <- (
    sum(d1) +
      sum(d2)
  ) /
    (
      n1 +
        n2
    )


  ss_between <-
    n1 * (m1 - grand)^2 +
    n2 * (m2 - grand)^2


  ss_within <-
    sum((d1 - m1)^2) +
    sum((d2 - m2)^2)


  (
    ss_between / 1
  ) /
    (
      ss_within /
        (
          n1 +
            n2 -
            2
        )
    )
}


pair_metrics <- function(X1, X2) {

  c1 <- colMeans(X1)
  c2 <- colMeans(X2)

  centroid_distance <- sqrt(
    sum(
      (c1 - c2)^2
    )
  )


  perm <- euclidean_permanova(
    X1,
    X2
  )


  d1 <- distance_to_centroid(X1)
  d2 <- distance_to_centroid(X2)


  tibble(
    centroid_distance = centroid_distance,
    normalized_centroid_distance =
      centroid_distance /
        SSG_centroid_distance,
    permanova_R2 =
      unname(perm[["R2"]]),
    permanova_F =
      unname(perm[["pseudo_F"]]),
    dispersion_1 =
      mean(d1),
    dispersion_2 =
      mean(d2),
    dispersion_difference =
      mean(d2) -
        mean(d1),
    abs_dispersion_difference =
      abs(
        mean(d2) -
          mean(d1)
      ),
    permdisp_F =
      dispersion_F(
        d1,
        d2
      )
  )
}


q025 <- function(x) {
  as.numeric(
    quantile(
      x,
      0.025,
      na.rm = TRUE
    )
  )
}


q975 <- function(x) {
  as.numeric(
    quantile(
      x,
      0.975,
      na.rm = TRUE
    )
  )
}


# MATCH TRUE MSG ROWS TO EMPIRICAL ENCOUNTERS

true_msg <- MSG_rows %>%
  filter(
    !is.na(encounter_id)
  ) %>%
  inner_join(
    composition,
    by = "encounter_id"
  )


unmatched_msg <- MSG_rows %>%
  filter(
    is.na(encounter_id) |
      !(encounter_id %in% composition$encounter_id)
  )



if (nrow(unmatched_msg) > 0) {

  stop(
    nrow(unmatched_msg),
    " usable true-MSG multivariate rows are not linked to one of the ",
    "empirical composition encounters. Inspect QC output."
  )
}


true_counts <- true_msg %>%
  count(
    encounter_id,
    name = "n_true_MV"
  ) %>%
  left_join(
    composition,
    by = "encounter_id"
  ) %>%
  arrange(
    date,
    group_number
  )




# EMPIRICAL ENCOUNTER NULL

all_results <- list()


for (scenario_i in seq_len(nrow(null_scenarios))) {

  scenario <- null_scenarios[scenario_i, ]
  scenario_name <- scenario$null_scenario
  p_col <- scenario$proportion_column


  for (rep_i in seq_len(n_reps)) {

    rep_encounters <- list()


    for (e_i in seq_len(nrow(true_counts))) {

      ee <- true_counts[e_i, ]

      encounter_id_i <- ee$encounter_id
      n_true <- ee$n_true_MV
      p_G_null <- ee[[p_col]]

      n_G <- as.integer(
        round(
          n_true *
            p_G_null
        )
      )

      n_B <- n_true - n_G


      if (
        2 * n_G > nrow(G_X) ||
        2 * n_B > nrow(B_X)
      ) {
        stop(
          "Encounter ",
          encounter_id_i,
          " needs more than two non-overlapping artificial samples can ",
          "support from the SSG source pool."
        )
      }


      set.seed(
        base_seed +
          scenario_i * 10000000L +
          rep_i * 1000L +
          e_i
      )


      # Two non-overlapping artificial samples for this encounter.
      G_order <- sample(
        seq_len(nrow(G_X)),
        size = 2 * n_G,
        replace = FALSE
      )

      B_order <- sample(
        seq_len(nrow(B_X)),
        size = 2 * n_B,
        replace = FALSE
      )


      G_A <- if (n_G > 0) {
        G_X[G_order[seq_len(n_G)], , drop = FALSE]
      } else {
        G_X[integer(0), , drop = FALSE]
      }

      G_B <- if (n_G > 0) {
        G_X[G_order[n_G + seq_len(n_G)], , drop = FALSE]
      } else {
        G_X[integer(0), , drop = FALSE]
      }


      B_A <- if (n_B > 0) {
        B_X[B_order[seq_len(n_B)], , drop = FALSE]
      } else {
        B_X[integer(0), , drop = FALSE]
      }

      B_B <- if (n_B > 0) {
        B_X[B_order[n_B + seq_len(n_B)], , drop = FALSE]
      } else {
        B_X[integer(0), , drop = FALSE]
      }


      X_A <- rbind(
        G_A,
        B_A
      )

      X_B <- rbind(
        G_B,
        B_B
      )


      true_ids <- true_msg %>%
        filter(
          encounter_id == encounter_id_i
        ) %>%
        pull(
          mv_row_id
        )


      X_true <- X_scaled[
        as.character(true_ids),
        ,
        drop = FALSE
      ]


      observed_metrics <- pair_metrics(
        X_true,
        X_A
      )


      null_metrics <- pair_metrics(
        X_A,
        X_B
      )


      rep_encounters[[e_i]] <- tibble(
        null_scenario = scenario_name,
        replicate = rep_i,
        encounter_id = encounter_id_i,
        date = ee$date,
        group_number = ee$group_number,
        guiana_best = ee$guiana_best,
        bottlenose_best = ee$bottlenose_best,
        null_guiana_proportion = p_G_null,
        n_true = n_true,
        n_G_artificial = n_G,
        n_B_artificial = n_B,

        true_axis_position =
          axis_position(X_true),

        artificial_A_axis_position =
          axis_position(X_A),

        MSG_minus_artificial_axis_position =
          axis_position(X_true) -
            axis_position(X_A),

        observed_centroid_distance =
          observed_metrics$centroid_distance,

        null_centroid_distance =
          null_metrics$centroid_distance,

        excess_centroid_distance =
          observed_metrics$centroid_distance -
            null_metrics$centroid_distance,

        observed_normalized_centroid_distance =
          observed_metrics$normalized_centroid_distance,

        null_normalized_centroid_distance =
          null_metrics$normalized_centroid_distance,

        excess_normalized_centroid_distance =
          observed_metrics$normalized_centroid_distance -
            null_metrics$normalized_centroid_distance,

        observed_permanova_R2 =
          observed_metrics$permanova_R2,

        null_permanova_R2 =
          null_metrics$permanova_R2,

        excess_permanova_R2 =
          observed_metrics$permanova_R2 -
            null_metrics$permanova_R2,

        observed_permanova_F =
          observed_metrics$permanova_F,

        null_permanova_F =
          null_metrics$permanova_F,

        observed_abs_dispersion_difference =
          observed_metrics$abs_dispersion_difference,

        null_abs_dispersion_difference =
          null_metrics$abs_dispersion_difference,

        excess_abs_dispersion_difference =
          observed_metrics$abs_dispersion_difference -
            null_metrics$abs_dispersion_difference,

        observed_permdisp_F =
          observed_metrics$permdisp_F,

        null_permdisp_F =
          null_metrics$permdisp_F
      )
    }


    all_results[[length(all_results) + 1]] <-
      bind_rows(rep_encounters)


    if (
      rep_i == 1 ||
      rep_i %% 100 == 0 ||
      rep_i == n_reps
    ) {
    }
  }
}


all <- bind_rows(all_results)



# PER-ENCOUNTER SUMMARIES

per_encounter <- all %>%
  group_by(
    null_scenario,
    encounter_id,
    date,
    group_number,
    guiana_best,
    bottlenose_best,
    null_guiana_proportion,
    n_true,
    n_G_artificial,
    n_B_artificial
  ) %>%
  summarise(
    observed_centroid_distance_median =
      median(observed_centroid_distance),

    observed_centroid_distance_lo =
      q025(observed_centroid_distance),

    observed_centroid_distance_hi =
      q975(observed_centroid_distance),

    null_centroid_distance_median =
      median(null_centroid_distance),

    excess_centroid_distance_median =
      median(excess_centroid_distance),

    excess_centroid_distance_lo =
      q025(excess_centroid_distance),

    excess_centroid_distance_hi =
      q975(excess_centroid_distance),

    observed_permanova_R2_median =
      median(observed_permanova_R2),

    null_permanova_R2_median =
      median(null_permanova_R2),

    excess_permanova_R2_median =
      median(excess_permanova_R2),

    excess_permanova_R2_lo =
      q025(excess_permanova_R2),

    excess_permanova_R2_hi =
      q975(excess_permanova_R2),

    MSG_minus_artificial_axis_position_median =
      median(MSG_minus_artificial_axis_position),

    MSG_minus_artificial_axis_position_lo =
      q025(MSG_minus_artificial_axis_position),

    MSG_minus_artificial_axis_position_hi =
      q975(MSG_minus_artificial_axis_position),

    excess_abs_dispersion_difference_median =
      median(excess_abs_dispersion_difference),

    excess_abs_dispersion_difference_lo =
      q025(excess_abs_dispersion_difference),

    excess_abs_dispersion_difference_hi =
      q975(excess_abs_dispersion_difference),

    prop_reps_excess_centroid_positive =
      mean(excess_centroid_distance > 0),

    prop_reps_excess_R2_positive =
      mean(excess_permanova_R2 > 0),

    .groups = "drop"
  )


write_csv(
  per_encounter,
  file.path(
    out_dir,
    "07_multivariate_empirical_null_per_encounter.csv"
  )
)


# AGGREGATE ACROSS ENCOUNTERS

aggregate_rep <- all %>%
  group_by(
    null_scenario,
    replicate
  ) %>%
  summarise(
    n_encounters =
      n_distinct(encounter_id),

    total_true_whistles =
      sum(n_true),

    encounter_mean_excess_centroid_distance =
      mean(excess_centroid_distance),

    encounter_mean_excess_R2 =
      mean(excess_permanova_R2),

    encounter_mean_axis_shift =
      mean(MSG_minus_artificial_axis_position),

    encounter_mean_excess_dispersion =
      mean(excess_abs_dispersion_difference),

    weighted_mean_excess_centroid_distance =
      weighted.mean(
        excess_centroid_distance,
        w = n_true
      ),

    weighted_mean_excess_R2 =
      weighted.mean(
        excess_permanova_R2,
        w = n_true
      ),

    weighted_mean_axis_shift =
      weighted.mean(
        MSG_minus_artificial_axis_position,
        w = n_true
      ),

    weighted_mean_excess_dispersion =
      weighted.mean(
        excess_abs_dispersion_difference,
        w = n_true
      ),

    prop_encounters_excess_centroid_positive =
      mean(excess_centroid_distance > 0),

    prop_encounters_excess_R2_positive =
      mean(excess_permanova_R2 > 0),

    prop_encounters_G_shift =
      mean(MSG_minus_artificial_axis_position > 0),

    .groups = "drop"
  )


aggregate_summary <- aggregate_rep %>%
  group_by(
    null_scenario
  ) %>%
  summarise(
    n_reps = n(),
    n_encounters = median(n_encounters),

    encounter_mean_excess_centroid_distance_median =
      median(encounter_mean_excess_centroid_distance),

    encounter_mean_excess_centroid_distance_lo =
      q025(encounter_mean_excess_centroid_distance),

    encounter_mean_excess_centroid_distance_hi =
      q975(encounter_mean_excess_centroid_distance),

    encounter_mean_excess_R2_median =
      median(encounter_mean_excess_R2),

    encounter_mean_excess_R2_lo =
      q025(encounter_mean_excess_R2),

    encounter_mean_excess_R2_hi =
      q975(encounter_mean_excess_R2),

    encounter_mean_axis_shift_median =
      median(encounter_mean_axis_shift),

    encounter_mean_axis_shift_lo =
      q025(encounter_mean_axis_shift),

    encounter_mean_axis_shift_hi =
      q975(encounter_mean_axis_shift),

    weighted_mean_excess_centroid_distance_median =
      median(weighted_mean_excess_centroid_distance),

    weighted_mean_excess_centroid_distance_lo =
      q025(weighted_mean_excess_centroid_distance),

    weighted_mean_excess_centroid_distance_hi =
      q975(weighted_mean_excess_centroid_distance),

    weighted_mean_excess_R2_median =
      median(weighted_mean_excess_R2),

    weighted_mean_excess_R2_lo =
      q025(weighted_mean_excess_R2),

    weighted_mean_excess_R2_hi =
      q975(weighted_mean_excess_R2),

    weighted_mean_axis_shift_median =
      median(weighted_mean_axis_shift),

    weighted_mean_axis_shift_lo =
      q025(weighted_mean_axis_shift),

    weighted_mean_axis_shift_hi =
      q975(weighted_mean_axis_shift),

    median_prop_encounters_excess_centroid_positive =
      median(prop_encounters_excess_centroid_positive),

    median_prop_encounters_excess_R2_positive =
      median(prop_encounters_excess_R2_positive),

    median_prop_encounters_G_shift =
      median(prop_encounters_G_shift),

    .groups = "drop"
  )



write_csv(
  aggregate_summary,
  file.path(
    out_dir,
    "09_multivariate_empirical_null_aggregate_summary.csv"
  )
)
