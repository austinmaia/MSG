# Run targeted permutation tests at the equal-calling and best-fitting ratios.

library(tidyverse)
library(janitor)
library(caret)
library(vegan)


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
  "multivariate_targeted_permutation_tests"
)

dir.create(
  out_dir,
  recursive = TRUE,
  showWarnings = FALSE
)


# SETTINGS

n_permutations <- 999L

# Requested target ratios.
target_ratios <- tibble(
  target = c(
    "Biological equal-calling expectation",
    "Best-fitting multivariate location"
  ),
  requested_guiana_percent = c(
    58.54060928932243,
    68
  )
)


# LOAD COMMON SAMPLING SCHEDULE

if (!file.exists(common_file)) {
  stop(
    "Cannot find common ratio-sweep file:\n",
    common_file
  )
}

common <- readRDS(common_file)

ratio_lookup <- common$ratio_lookup
draw_size    <- common$config$draw_size
n_reps       <- common$config$n_reps
base_seed    <- common$config$base_seed


# Match requested targets to the actual ratio rows used by the common sweep.
target_lookup <- map_dfr(
  seq_len(
    nrow(
      target_ratios
    )
  ),
  function(i) {

    tr <- target_ratios[
      i,
    ]

    rr <- ratio_lookup %>%
      slice_min(
        abs(
          requested_guiana_percent -
            tr$requested_guiana_percent
        ),
        n = 1,
        with_ties = FALSE
      )

    tibble(
      target =
        tr$target,

      requested_guiana_percent =
        rr$requested_guiana_percent,

      realized_guiana_percent =
        rr$realized_guiana_percent,

      realized_bottlenose_percent =
        rr$realized_bottlenose_percent,

      n_guiana =
        rr$n_guiana,

      n_bottlenose =
        rr$n_bottlenose
    )
  }
)



# LOAD FEATURE TABLE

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
    paste(
      missing_meta,
      collapse = ", "
    )
  )
}


# DEFINE / CLEAN ACOUSTIC FEATURES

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


# Remove rows containing any missing/non-finite acoustic variable BEFORE
# sampling, exactly as in the multivariate sweep.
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


# DEFINE MULTIVARIATE SOURCE POOLS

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
  draw_size = draw_size,
  sufficient = n_available >= draw_size
)



if (any(!pool_sizes$sufficient)) {
  stop(
    "At least one source pool is smaller than the common draw size."
  )
}


# FEATURE FILTERING
#
# Same preprocessing used in multivariate_ratio_sweep_from_schedule.R.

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
    length(
      unique(x)
    ) > 1 &&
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
      probs = c(
        0.01,
        0.99
      ),
      na.rm = TRUE,
      names = FALSE
    )
  }
)


names(winsor_limits) <- bad_vars


apply_fixed_winsor <- function(dat) {

  x <- dat %>%
    select(
      all_of(
        reduced_features
      )
    )

  for (v in bad_vars) {

    lim <- winsor_limits[[v]]

    x[[v]][
      x[[v]] < lim[1]
    ] <- lim[1]

    x[[v]][
      x[[v]] > lim[2]
    ] <- lim[2]
  }

  x
}


X_source <- apply_fixed_winsor(
  source_df
)


# NZV FILTERING + FIXED SCALING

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


rownames(X_scaled) <-
  source_df$analysis_row_id


# RUN TARGETED PERMUTATION TESTS
#
# Each replicate reconstructs the same nested sampling logic used in the full
# sweep. Only the two target ratios are tested.

results <- vector(
  "list",
  n_reps *
    nrow(target_lookup)
)


counter <- 1



for (rep_i in seq_len(n_reps)) {

  # Reproduce SAME multivariate randomization logic used in the full sweep.

  set.seed(
    base_seed +
      rep_i
  )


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
    seq_len(
      draw_size
    )
  ]


  X_true <- X_scaled[
    as.character(
      true_ids
    ),
    ,
    drop = FALSE
  ]


  # Test each target ratio.

  for (target_i in seq_len(nrow(target_lookup))) {

    tr <- target_lookup[
      target_i,
    ]


    G_ids <- if (tr$n_guiana > 0) {

      G_order[
        seq_len(
          tr$n_guiana
        )
      ]

    } else {

      integer(0)
    }


    B_ids <- if (tr$n_bottlenose > 0) {

      B_order[
        seq_len(
          tr$n_bottlenose
        )
      ]

    } else {

      integer(0)
    }


    X_art <- X_scaled[
      as.character(
        c(
          G_ids,
          B_ids
        )
      ),
      ,
      drop = FALSE
    ]


    X_pair <- rbind(
      X_true,
      X_art
    )


    comparison_group <- factor(
      c(
        rep(
          "True_MSG",
          nrow(X_true)
        ),
        rep(
          "Artificial_MSG",
          nrow(X_art)
        )
      ),
      levels = c(
        "True_MSG",
        "Artificial_MSG"
      )
    )


    d_pair <- dist(
      X_pair,
      method = "euclidean"
    )


    # PERMANOVA
    #
    # Use a separate deterministic permutation seed for each
    # replicate x target combination.

    permutation_seed <-
      900000L +
      rep_i * 100L +
      target_i


    set.seed(
      permutation_seed
    )


    perm <- vegan::adonis2(
      d_pair ~ comparison_group,
      permutations = n_permutations
    )


    permanova_F <-
      perm$F[1]

    permanova_R2 <-
      perm$R2[1]

    permanova_p <-
      perm$`Pr(>F)`[1]


    # PERMDISP

    bd <- vegan::betadisper(
      d_pair,
      comparison_group,
      type = "centroid"
    )


    bd_anova <- anova(
      bd
    )


    set.seed(
      permutation_seed +
        50000L
    )


    bd_perm <- vegan::permutest(
      bd,
      permutations = n_permutations
    )


    permdisp_F <-
      bd_anova$`F value`[1]


    # vegan versions can expose the permutation p-value in slightly
    # different places. Extract defensively.
    permdisp_p <- NA_real_


    if (!is.null(bd_perm$tab)) {

      p_candidates <- c(
        "Pr(>F)",
        "Pr(>F) "
      )

      found_p <- intersect(
        p_candidates,
        colnames(
          bd_perm$tab
        )
      )

      if (length(found_p) > 0) {

        permdisp_p <-
          bd_perm$tab[
            1,
            found_p[1]
          ]

      } else {

        # Usually the last column is the permutation p-value.
        permdisp_p <-
          bd_perm$tab[
            1,
            ncol(
              bd_perm$tab
            )
          ]
      }
    }


    # Mean dispersion values for interpretation

    bd_dist <- tibble(
      group =
        comparison_group,
      distance =
        bd$distances
    )


    dispersion_means <- bd_dist %>%
      group_by(
        group
      ) %>%
      summarise(
        mean_distance =
          mean(
            distance
          ),
        .groups = "drop"
      )


    true_dispersion <-
      dispersion_means %>%
      filter(
        group == "True_MSG"
      ) %>%
      pull(
        mean_distance
      )


    artificial_dispersion <-
      dispersion_means %>%
      filter(
        group == "Artificial_MSG"
      ) %>%
      pull(
        mean_distance
      )


    results[[counter]] <- tibble(

      target =
        tr$target,

      replicate =
        rep_i,

      requested_guiana_percent =
        tr$requested_guiana_percent,

      realized_guiana_percent =
        tr$realized_guiana_percent,

      realized_bottlenose_percent =
        tr$realized_bottlenose_percent,

      n_guiana =
        tr$n_guiana,

      n_bottlenose =
        tr$n_bottlenose,

      n_permutations =
        n_permutations,


      permanova_R2 =
        permanova_R2,

      permanova_F =
        permanova_F,

      permanova_p =
        permanova_p,


      true_dispersion =
        true_dispersion,

      artificial_dispersion =
        artificial_dispersion,

      dispersion_difference =
        artificial_dispersion -
        true_dispersion,

      permdisp_F =
        permdisp_F,

      permdisp_p =
        permdisp_p
    )


    counter <- counter + 1
  }


  if (
    rep_i == 1 ||
    rep_i %% 10 == 0 ||
    rep_i == n_reps
  ) {

  }
}


targeted_results <- bind_rows(
  results
)



# SUMMARIZE TARGETED TESTS

summary_results <- targeted_results %>%

  group_by(
    target,
    requested_guiana_percent,
    realized_guiana_percent,
    realized_bottlenose_percent,
    n_guiana,
    n_bottlenose
  ) %>%

  summarise(

    n_replicates =
      n(),


    # PERMANOVA

    permanova_R2_median =
      median(
        permanova_R2,
        na.rm = TRUE
      ),

    permanova_R2_lo =
      quantile(
        permanova_R2,
        0.025,
        na.rm = TRUE
      ),

    permanova_R2_hi =
      quantile(
        permanova_R2,
        0.975,
        na.rm = TRUE
      ),


    permanova_F_median =
      median(
        permanova_F,
        na.rm = TRUE
      ),


    permanova_p_median =
      median(
        permanova_p,
        na.rm = TRUE
      ),

    permanova_p_min =
      min(
        permanova_p,
        na.rm = TRUE
      ),

    permanova_p_max =
      max(
        permanova_p,
        na.rm = TRUE
      ),

    permanova_prop_p_lt_0_05 =
      mean(
        permanova_p < 0.05,
        na.rm = TRUE
      ),


    # PERMDISP

    true_dispersion_median =
      median(
        true_dispersion,
        na.rm = TRUE
      ),

    artificial_dispersion_median =
      median(
        artificial_dispersion,
        na.rm = TRUE
      ),

    dispersion_difference_median =
      median(
        dispersion_difference,
        na.rm = TRUE
      ),


    permdisp_F_median =
      median(
        permdisp_F,
        na.rm = TRUE
      ),


    permdisp_p_median =
      median(
        permdisp_p,
        na.rm = TRUE
      ),

    permdisp_p_min =
      min(
        permdisp_p,
        na.rm = TRUE
      ),

    permdisp_p_max =
      max(
        permdisp_p,
        na.rm = TRUE
      ),

    permdisp_prop_p_lt_0_05 =
      mean(
        permdisp_p < 0.05,
        na.rm = TRUE
      ),

    .groups = "drop"
  )


write_csv(
  summary_results,
  file.path(
    out_dir,
    "05_targeted_permutation_tests_summary.csv"
  )
)

