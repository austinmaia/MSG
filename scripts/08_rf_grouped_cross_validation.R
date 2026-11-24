# Fit the balanced Random Forest classifier with encounter- and day-level grouped validation.

library(tidyverse)
library(janitor)
library(randomForest)
library(caret)


# SETTINGS


project_root <-
  "InsertYourFilePathHere"

data_dir <- file.path(project_root, "data")

parameter_file <- file.path(data_dir, "random_forest_parameters.csv")

metadata_file <- file.path(data_dir, "random_forest_all.csv")

crosswalk_file <- file.path(data_dir, "RF_recording_to_encounter_crosswalk.csv")

out_dir <- file.path(
  project_root,
  "results",
  "rf_grouped_cv_BALANCED"
)

dir.create(
  out_dir,
  recursive = TRUE,
  showWarnings = FALSE
)


# RF model settings
ntree <- 500L
mtry_fixed <- 9L
cor_cutoff <- 0.90

# Repeat each held-out fold across several balanced forests.
n_rf_seeds_per_fold <- 10L
rf_seed_base <- 20260920L

# Ambiguity window used in the existing manuscript.
ambig_lo <- 0.40
ambig_hi <- 0.60


# LOAD FILES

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

crosswalk <- read_csv(
  crosswalk_file,
  show_col_types = FALSE
)


# VERIFY ROW ALIGNMENT

if (nrow(params_raw) != nrow(meta_raw)) {
  stop(
    "Parameter and metadata files differ in row count:\n",
    "  parameter file = ", nrow(params_raw), "\n",
    "  metadata file  = ", nrow(meta_raw)
  )
}


required_meta_cols <- c(
  "Individual name",
  "Song name"
)

missing_meta <- setdiff(
  required_meta_cols,
  names(meta_raw)
)

if (length(missing_meta) > 0) {
  stop(
    "random_forest_all.csv is missing: ",
    paste(missing_meta, collapse = ", ")
  )
}


required_param_cols <- c(
  "site",
  "species",
  "group"
)

missing_param <- setdiff(
  required_param_cols,
  names(params_raw)
)

if (length(missing_param) > 0) {
  stop(
    "random_forest_parameters.csv is missing: ",
    paste(missing_param, collapse = ", ")
  )
}


# Check several shared variables to ensure row order matches.
alignment_checks <- intersect(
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
  alignment_checks,
  function(v) {

    a <- suppressWarnings(
      as.numeric(
        as.character(
          params_raw[[v]]
        )
      )
    )

    b <- suppressWarnings(
      as.numeric(
        as.character(
          meta_raw[[v]]
        )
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
    "The two RF files do not appear to share row order."
  )
}


# BUILD ANALYSIS TABLE

df <- params_raw %>%
  mutate(
    rf_row_id = row_number(),

    individual_name =
      as.character(
        meta_raw[["Individual name"]]
      ),

    song_name =
      as.character(
        meta_raw[["Song name"]]
      )
  )


feature_cols <- setdiff(
  names(params_raw),
  c(
    "site",
    "species",
    "group"
  )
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


# EXTRACT RECORDING IDs

extract_recording_id <- function(
  song_name,
  individual_name
) {

  s <- as.character(song_name)
  g <- as.character(individual_name)


  if (g == "sotalia_only") {

    out <- str_match(
      s,
      regex(
        "^sg\\.(.+?)\\.sel\\.",
        ignore_case = TRUE
      )
    )[, 2]

  } else if (g == "tursiops_only") {

    out <- str_match(
      s,
      regex(
        "^tt\\.(.+?)\\.sel\\.",
        ignore_case = TRUE
      )
    )[, 2]

  } else if (g == "mixed_species") {

    out <- str_match(
      s,
      regex(
        "^(?:msg\\.)?(.+?)\\.sel\\.",
        ignore_case = TRUE
      )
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


# ATTACH ENCOUNTER / DAY METADATA

crosswalk_use <- crosswalk %>%
  select(
    analysis_context,
    recording_id,
    date,
    group_number,
    encounter_id,
    day_id,
    mapping_method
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


# PRIMARY COSTA RICA DATASETS

ssg <- df %>%
  filter(
    site == "C",
    species %in% c(
      "B",
      "G"
    )
  ) %>%
  mutate(
    species =
      factor(
        species,
        levels = c(
          "B",
          "G"
        )
      )
  )


true_msg <- df %>%
  filter(
    site == "C",
    is.na(species),
    group == "mixed_species"
  )


# Ensure every training/test SSG row is assigned to both grouping schemes.
if (any(is.na(ssg$encounter_id))) {

  stop(
    "Some SSG rows lack encounter IDs."
  )
}


if (any(is.na(ssg$day_id))) {

  stop(
    "Some SSG rows lack day IDs."
  )
}


source_summary <- tibble(

  dataset = c(
    "Costa Rica Guiana SSG",
    "Costa Rica bottlenose SSG",
    "True Costa Rica MSG"
  ),

  n_rows = c(
    sum(ssg$species == "G"),
    sum(ssg$species == "B"),
    nrow(true_msg)
  ),

  n_recordings = c(
    n_distinct(
      ssg$recording_id[
        ssg$species == "G"
      ]
    ),
    n_distinct(
      ssg$recording_id[
        ssg$species == "B"
      ]
    ),
    n_distinct(
      true_msg$recording_id
    )
  )
)



# HELPERS

binary_entropy <- function(p) {

  eps <- 1e-15

  pp <- pmin(
    1 - eps,
    pmax(
      eps,
      p
    )
  )

  -(
    pp * log(pp) +
      (1 - pp) *
        log(1 - pp)
  )
}


auc_rank <- function(
  truth,
  p_g
) {

  y <- as.character(truth)

  pos <- which(
    y == "G"
  )

  neg <- which(
    y == "B"
  )

  if (
    length(pos) == 0 ||
    length(neg) == 0
  ) {
    return(
      NA_real_
    )
  }


  r <- rank(
    p_g,
    ties.method = "average"
  )


  (
    sum(r[pos]) -
      length(pos) *
        (
          length(pos) + 1
        ) /
        2
  ) /
    (
      length(pos) *
        length(neg)
    )
}


classification_metrics <- function(
  pred_df
) {

  pred_df <- pred_df %>%
    filter(
      is.finite(p_G)
    ) %>%
    mutate(

      truth =
        factor(
          truth,
          levels = c(
            "B",
            "G"
          )
        ),

      predicted_class =
        factor(
          if_else(
            p_G >= 0.5,
            "G",
            "B"
          ),
          levels = c(
            "B",
            "G"
          )
        ),

      y =
        as.numeric(
          truth == "G"
        )
    )


  tp <- sum(
    pred_df$truth == "G" &
      pred_df$predicted_class == "G"
  )

  fn <- sum(
    pred_df$truth == "G" &
      pred_df$predicted_class == "B"
  )

  tn <- sum(
    pred_df$truth == "B" &
      pred_df$predicted_class == "B"
  )

  fp <- sum(
    pred_df$truth == "B" &
      pred_df$predicted_class == "G"
  )


  sensitivity_g <-
    tp /
      (
        tp +
          fn
      )

  specificity_b <-
    tn /
      (
        tn +
          fp
      )


  tibble(

    n =
      nrow(
        pred_df
      ),

    accuracy =
      mean(
        pred_df$truth ==
          pred_df$predicted_class
      ),

    sensitivity_G =
      sensitivity_g,

    specificity_B =
      specificity_b,

    balanced_accuracy =
      mean(
        c(
          sensitivity_g,
          specificity_b
        ),
        na.rm = TRUE
      ),

    auc =
      auc_rank(
        pred_df$truth,
        pred_df$p_G
      ),

    brier =
      mean(
        (
          pred_df$p_G -
            pred_df$y
        )^2
      ),

    TP = tp,
    FN = fn,
    TN = tn,
    FP = fp
  )
}


probability_summary <- function(
  p,
  label
) {

  tibble(

    source =
      label,

    n =
      length(p),

    mean_p_G =
      mean(
        p,
        na.rm = TRUE
      ),

    sd_p_G =
      sd(
        p,
        na.rm = TRUE
      ),

    median_p_G =
      median(
        p,
        na.rm = TRUE
      ),

    prop_ambiguous =
      mean(
        p > ambig_lo &
          p < ambig_hi,
        na.rm = TRUE
      ),

    mean_entropy =
      mean(
        binary_entropy(
          p
        ),
        na.rm = TRUE
      )
  )
}


# TRAINING-FOLD PREPROCESSING

select_fold_features <- function(
  train_data
) {

  # A. Remove zero / non-variable predictors in TRAINING data only.

  keep_var <- map_lgl(
    train_data[
      ,
      feature_cols,
      drop = FALSE
    ],
    function(x) {

      xx <- x[
        is.finite(x)
      ]

      length(
        unique(xx)
      ) > 1 &&
        is.finite(
          sd(xx)
        ) &&
        sd(xx) > 0
    }
  )


  features1 <-
    feature_cols[
      keep_var
    ]


  if (
    length(
      features1
    ) < 1
  ) {
    stop(
      "No usable features remain in this training fold."
    )
  }


  # B. Training-median fill for correlation filtering.

  x1 <- train_data[
    ,
    features1,
    drop = FALSE
  ]


  med <- map_dbl(
    x1,
    function(x) {

      m <- median(
        x[
          is.finite(x)
        ],
        na.rm = TRUE
      )

      if (
        !is.finite(m)
      ) {
        m <- 0
      }

      m
    }
  )


  for (
    v in names(
      x1
    )
  ) {

    bad <- !is.finite(
      x1[[v]]
    )

    if (
      any(bad)
    ) {
      x1[[v]][bad] <-
        med[[v]]
    }
  }


  # C. Training-only correlation filter.

  if (
    length(
      features1
    ) == 1
  ) {
    return(
      features1
    )
  }


  cor_matrix <- cor(
    x1,
    use = "pairwise.complete.obs"
  )


  bad_cor_vars <- names(
    which(
      apply(
        cor_matrix,
        2,
        function(z) {

          any(
            !is.finite(z)
          )
        }
      )
    )
  )


  features2 <- setdiff(
    features1,
    bad_cor_vars
  )


  if (
    length(
      features2
    ) <= 1
  ) {
    return(
      features2
    )
  }


  cor_matrix2 <- cor(
    x1[
      ,
      features2,
      drop = FALSE
    ]
  )


  high_cor <- caret::findCorrelation(
    cor_matrix2,
    cutoff = cor_cutoff,
    names = TRUE,
    exact = TRUE
  )


  setdiff(
    features2,
    high_cor
  )
}


impute_fold_data <- function(
  train_x,
  test_x,
  msg_x
) {

  medians <- map_dbl(
    train_x,
    function(x) {

      m <- median(
        x[
          is.finite(x)
        ],
        na.rm = TRUE
      )

      if (
        !is.finite(m)
      ) {
        m <- 0
      }

      m
    }
  )

  names(
    medians
  ) <-
    names(
      train_x
    )


  fill_one <- function(x) {

    for (
      v in names(
        x
      )
    ) {

      bad <- !is.finite(
        x[[v]]
      )

      if (
        any(bad)
      ) {

        x[[v]][bad] <-
          medians[[v]]
      }
    }

    x
  }


  list(
    train =
      fill_one(
        train_x
      ),

    test =
      fill_one(
        test_x
      ),

    msg =
      fill_one(
        msg_x
      )
  )
}


# BALANCED GROUPED-CV FUNCTION

run_balanced_grouped_cv <- function(
  group_col,
  scheme_label
) {


  units <- sort(
    unique(
      as.character(
        ssg[[group_col]]
      )
    )
  )


  oof_seed_list <-
    list()

  msg_seed_list <-
    list()

  importance_seed_list <-
    list()

  fold_summary_list <-
    list()


  for (
    i in seq_along(
      units
    )
  ) {

    held_unit <-
      units[[i]]


    test_idx <-
      as.character(
        ssg[[group_col]]
      ) ==
      held_unit


    train_dat <-
      ssg[
        !test_idx,
        ,
        drop = FALSE
      ]

    test_dat <-
      ssg[
        test_idx,
        ,
        drop = FALSE
      ]


    # Must retain both classes in training.
    train_class_counts <- table(
      train_dat$species
    )

    if (
      any(
        train_class_counts == 0
      )
    ) {
      stop(
        "A training fold lost one species: ",
        scheme_label,
        " / ",
        held_unit
      )
    }


    # Feature selection is done once per held-out fold using TRAINING data only.

    selected_features <-
      select_fold_features(
        train_dat
      )


    train_x <-
      train_dat[
        ,
        selected_features,
        drop = FALSE
      ]

    test_x <-
      test_dat[
        ,
        selected_features,
        drop = FALSE
      ]

    msg_x <-
      true_msg[
        ,
        selected_features,
        drop = FALSE
      ]


    imp <-
      impute_fold_data(
        train_x,
        test_x,
        msg_x
      )


    train_y <- factor(
      train_dat$species,
      levels = c(
        "B",
        "G"
      )
    )


    # BALANCED bootstrap sample per tree.
    #
    # Every tree receives the same number of B and G training whistles.
    # Use the smaller TRAINING class size for both species.

    n_per_class <-
      min(
        table(
          train_y
        )
      )


    sampsize_balanced <- c(
      B =
        as.integer(
          n_per_class
        ),

      G =
        as.integer(
          n_per_class
        )
    )


    # Repeat RF across independent seeds.

    for (
      seed_i in seq_len(
        n_rf_seeds_per_fold
      )
    ) {


      current_seed <-
        rf_seed_base +
        if_else(
          scheme_label ==
            "encounter",
          0L,
          1000000L
        ) +
        i *
          1000L +
        seed_i


      set.seed(
        current_seed
      )


      rf <- randomForest(
        x =
          imp$train,

        y =
          train_y,

        ntree =
          ntree,

        mtry =
          min(
            mtry_fixed,
            length(
              selected_features
            )
          ),

        replace =
          TRUE,

        sampsize =
          sampsize_balanced,

        importance =
          TRUE
      )


      p_test <-
        predict(
          rf,
          newdata =
            imp$test,
          type =
            "prob"
        )[
          ,
          "G"
        ]


      p_msg <-
        predict(
          rf,
          newdata =
            imp$msg,
          type =
            "prob"
        )[
          ,
          "G"
        ]


      oof_seed_list[[length(oof_seed_list) + 1]] <- tibble(

        scheme =
          scheme_label,

        held_unit =
          held_unit,

        fold_index =
          i,

        rf_seed_index =
          seed_i,

        rf_seed =
          current_seed,

        rf_row_id =
          test_dat$rf_row_id,

        truth =
          as.character(
            test_dat$species
          ),

        song_name =
          test_dat$song_name,

        recording_id =
          test_dat$recording_id,

        encounter_id =
          test_dat$encounter_id,

        day_id =
          test_dat$day_id,

        p_G =
          as.numeric(
            p_test
          )
      )


      msg_seed_list[[length(msg_seed_list) + 1]] <- tibble(

        scheme =
          scheme_label,

        held_unit =
          held_unit,

        fold_index =
          i,

        rf_seed_index =
          seed_i,

        rf_seed =
          current_seed,

        rf_row_id =
          true_msg$rf_row_id,

        song_name =
          true_msg$song_name,

        recording_id =
          true_msg$recording_id,

        p_G =
          as.numeric(
            p_msg
          )
      )


      vi <- randomForest::importance(
        rf,
        type = 2
      )


      importance_seed_list[[length(importance_seed_list) + 1]] <- tibble(

        scheme =
          scheme_label,

        held_unit =
          held_unit,

        fold_index =
          i,

        rf_seed_index =
          seed_i,

        feature =
          rownames(
            vi
          ),

        mean_decrease_gini =
          as.numeric(
            vi[
              ,
              "MeanDecreaseGini"
            ]
          )
      ) %>%

        arrange(
          desc(
            mean_decrease_gini
          )
        ) %>%

        mutate(
          importance_rank =
            row_number(),

          top10 =
            importance_rank <= 10
        )
    }


    fold_summary_list[[i]] <- tibble(

      scheme =
        scheme_label,

      held_unit =
        held_unit,

      n_train =
        nrow(
          train_dat
        ),

      n_test =
        nrow(
          test_dat
        ),

      held_species =
        paste(
          sort(
            unique(
              as.character(
                test_dat$species
              )
            )
          ),
          collapse = ";"
        ),

      train_B =
        sum(
          train_dat$species == "B"
        ),

      train_G =
        sum(
          train_dat$species == "G"
        ),

      balanced_sampsize_per_class =
        as.integer(
          n_per_class
        ),

      n_features_retained =
        length(
          selected_features
        ),

      mtry =
        min(
          mtry_fixed,
          length(
            selected_features
          )
        ),

      n_rf_seeds =
        n_rf_seeds_per_fold
    )


    if (
      i == 1 ||
      i %% 10 == 0 ||
      i ==
        length(
          units
        )
    ) {

    }
  }


  # A. OOF SSG PROBABILITIES

  oof_seed <- bind_rows(
    oof_seed_list
  )


  oof_avg <- oof_seed %>%

    group_by(
      rf_row_id,
      truth,
      song_name,
      recording_id,
      encounter_id,
      day_id
    ) %>%

    summarise(

      # Compute seed-to-seed variability BEFORE replacing p_G with its mean.
      seed_sd =
        sd(
          p_G,
          na.rm = TRUE
        ),

      n_seed_predictions =
        sum(
          is.finite(
            p_G
          )
        ),

      p_G =
        mean(
          p_G,
          na.rm = TRUE
        ),

      .groups =
        "drop"
    )


  # Each SSG row should have exactly one averaged OOF prediction.
  if (
    nrow(
      oof_avg
    ) !=
      nrow(
        ssg
      ) ||
    n_distinct(
      oof_avg$rf_row_id
    ) !=
      nrow(
        ssg
      )
  ) {

    stop(
      "OOF averaging failed: expected one prediction per SSG row."
    )
  }


  # B. TRUE MSG ENSEMBLE PROBABILITIES

  msg_seed <- bind_rows(
    msg_seed_list
  )


  msg_ensemble <- msg_seed %>%

    group_by(
      rf_row_id,
      song_name,
      recording_id
    ) %>%

    summarise(

      # Compute model-to-model variability BEFORE replacing p_G with its mean.
      model_sd =
        sd(
          p_G,
          na.rm = TRUE
        ),

      n_model_predictions =
        sum(
          is.finite(
            p_G
          )
        ),

      p_G =
        mean(
          p_G,
          na.rm = TRUE
        ),

      .groups =
        "drop"
    )


  # C. PERFORMANCE + BASELINE UNCERTAINTY

  metrics <-
    classification_metrics(
      oof_avg
    ) %>%
    mutate(
      scheme =
        scheme_label,
      .before = 1
    )


  probability_baseline <- bind_rows(

    probability_summary(
      oof_avg$p_G[
        oof_avg$truth == "B"
      ],
      "Bottlenose SSG (balanced OOF)"
    ),

    probability_summary(
      oof_avg$p_G[
        oof_avg$truth == "G"
      ],
      "Guiana SSG (balanced OOF)"
    ),

    probability_summary(
      msg_ensemble$p_G,
      "True MSG (balanced fold ensemble)"
    )
  ) %>%

    mutate(
      scheme =
        scheme_label,
      .before = 1
    )


  # D. PER-HELD-UNIT PERFORMANCE

  # scheme_label is one scalar; encounter_id/day_id are row-length vectors.
  # Use ordinary if/else outside mutate() to avoid dplyr size recycling errors.
  if (scheme_label == "encounter") {

    unit_data <- oof_avg %>%
      mutate(
        held_unit =
          as.character(
            encounter_id
          )
      )

  } else {

    unit_data <- oof_avg %>%
      mutate(
        held_unit =
          as.character(
            day_id
          )
      )
  }


  # Per-held-unit metrics are descriptive only. They should never abort the
  # main balanced-CV analysis if one held unit contains only one class.
  unit_metrics <- tryCatch(

    unit_data %>%
      group_by(
        held_unit
      ) %>%
      group_modify(
        ~ classification_metrics(
          .x
        )
      ) %>%
      ungroup() %>%
      mutate(
        scheme =
          scheme_label,
        .before = 1
      ),

    error = function(e) {

      warning(
        "Could not calculate per-held-unit metrics for ",
        scheme_label,
        ": ",
        conditionMessage(e)
      )

      tibble(
        scheme = character(),
        held_unit = character()
      )
    }
  )


  # E. FEATURE STABILITY ACROSS FOLDS + RF SEEDS

  importance_all <- bind_rows(
    importance_seed_list
  )


  n_models <-
    n_distinct(
      paste(
        importance_all$held_unit,
        importance_all$rf_seed_index,
        sep = "::"
      )
    )


  feature_stability <- importance_all %>%

    group_by(
      feature
    ) %>%

    summarise(

      n_models_retained =
        n(),

      proportion_models_retained =
        n() /
          n_models,

      median_importance_rank =
        median(
          importance_rank,
          na.rm = TRUE
        ),

      mean_importance_rank =
        mean(
          importance_rank,
          na.rm = TRUE
        ),

      proportion_top10 =
        mean(
          top10,
          na.rm = TRUE
        ),

      median_mean_decrease_gini =
        median(
          mean_decrease_gini,
          na.rm = TRUE
        ),

      .groups =
        "drop"
    ) %>%

    arrange(
      desc(
        proportion_top10
      ),
      median_importance_rank
    )


  # F. MODEL-STABILITY SUMMARIES

  stability <- tibble(

    scheme =
      scheme_label,

    n_SSG_rows =
      nrow(
        oof_avg
      ),

    median_OOF_seed_sd =
      median(
        oof_avg$seed_sd,
        na.rm = TRUE
      ),

    p95_OOF_seed_sd =
      quantile(
        oof_avg$seed_sd,
        0.95,
        na.rm = TRUE
      ),

    n_true_MSG_rows =
      nrow(
        msg_ensemble
      ),

    median_MSG_model_sd =
      median(
        msg_ensemble$model_sd,
        na.rm = TRUE
      ),

    p95_MSG_model_sd =
      quantile(
        msg_ensemble$model_sd,
        0.95,
        na.rm = TRUE
      )
  )


  list(
    oof_seed =
      oof_seed,

    oof =
      oof_avg,

    msg_seed =
      msg_seed,

    msg =
      msg_ensemble,

    metrics =
      metrics,

    probability_baseline =
      probability_baseline,

    unit_metrics =
      unit_metrics,

    folds =
      bind_rows(
        fold_summary_list
      ),

    importance_all =
      importance_all,

    feature_stability =
      feature_stability,

    stability =
      stability
  )
}


# RUN PRIMARY + SENSITIVITY CV

balanced_encounter <- run_balanced_grouped_cv(
  group_col =
    "encounter_id",

  scheme_label =
    "encounter"
)


balanced_day <- run_balanced_grouped_cv(
  group_col =
    "day_id",

  scheme_label =
    "day"
)


# SAVE BALANCED-CV OUTPUTS

save_balanced_cv <- function(
  obj,
  prefix
) {

  write_csv(
    obj$oof,
    file.path(
      out_dir,
      paste0(
        prefix,
        "_OOF_SSG_probabilities_AVERAGED.csv"
      )
    )
  )

  write_csv(
    obj$msg,
    file.path(
      out_dir,
      paste0(
        prefix,
        "_true_MSG_probabilities_ENSEMBLE.csv"
      )
    )
  )

}


save_balanced_cv(
  balanced_encounter,
  "02_ENCOUNTER"
)

save_balanced_cv(
  balanced_day,
  "03_DAY"
)


combined_metrics <- bind_rows(
  balanced_encounter$metrics,
  balanced_day$metrics
)

write_csv(
  combined_metrics,
  file.path(
    out_dir,
    "04_BALANCED_grouped_CV_metrics_BOTH.csv"
  )
)


combined_baselines <- bind_rows(
  balanced_encounter$probability_baseline,
  balanced_day$probability_baseline
)

write_csv(
  combined_baselines,
  file.path(
    out_dir,
    "05_BALANCED_probability_baselines_BOTH.csv"
  )
)


combined_stability <- bind_rows(
  balanced_encounter$stability,
  balanced_day$stability
)

write_csv(
  combined_stability,
  file.path(
    out_dir,
    "06_BALANCED_model_stability_BOTH.csv"
  )
)
