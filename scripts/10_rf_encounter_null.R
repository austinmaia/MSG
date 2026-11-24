# Run encounter-specific Random Forest additive-null sensitivity analyses.

library(tidyverse)


# PATHS

project_root <-
  "InsertYourFilePathHere"

rf_dir <- file.path(
  project_root,
  "results",
  "rf_grouped_cv_BALANCED"
)

encounter_composition_file <- file.path(
  project_root,
  "results",
  "reviewer_sighting_counts",
  "20_MSG_expected_additive_ratios_by_sighting.csv"
)


crosswalk_file <- file.path(
  project_root,
  "data",
  "RF_recording_to_encounter_crosswalk.csv"
)


enc_oof_file <-
  file.path(
    rf_dir,
    "02_ENCOUNTER_OOF_SSG_probabilities_AVERAGED.csv"
  )

enc_msg_file <-
  file.path(
    rf_dir,
    "02_ENCOUNTER_true_MSG_probabilities_ENSEMBLE.csv"
  )

day_oof_file <-
  file.path(
    rf_dir,
    "03_DAY_OOF_SSG_probabilities_AVERAGED.csv"
  )

day_msg_file <-
  file.path(
    rf_dir,
    "03_DAY_true_MSG_probabilities_ENSEMBLE.csv"
  )


out_dir <- file.path(
  project_root,
  "results",
  "rf_encounter_null"
)

dir.create(
  out_dir,
  recursive = TRUE,
  showWarnings = FALSE
)


# SETTINGS

n_reps <- 1000L
base_seed <- 20260903L

ambig_lo <- 0.40
ambig_hi <- 0.60


# Three versions of the encounter null:
#
# equal_composition:
#   observed G/(G+B), i.e. equal per-capita whistle output
#
# pooled_rate:
#   encounter composition adjusted by pooled SSG whistle output
#
# median_rate:
#   encounter composition adjusted by median encounter-level SSG output
#
# The first is the primary "empirical encounter-composition" null.
# The other two are rate-assumption sensitivities.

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


ks_D_stat <- function(
  x,
  y
) {

  z <- sort(
    unique(
      c(
        x,
        y
      )
    )
  )

  max(
    abs(
      ecdf(x)(z) -
        ecdf(y)(z)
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


make_encounter_id <- function(
  date,
  group_number
) {

  paste0(
    as.character(
      as.Date(
        date
      )
    ),
    "_g",
    as.integer(
      group_number
    )
  )
}


# Extract the trailing recorder number so an automatically mis-dated recording
# name such as 240303_0082 can still be linked to a database field containing
# "81, 82". This is grouping metadata only; NO RF rows are removed or merged.
recording_number_token <- function(x) {

  x <- as.character(x)

  out <- str_extract(
    x,
    "(?<=_)[0-9]+$"
  )

  # T-style names are handled through the existing crosswalk.
  out
}


# LOAD ENCOUNTER COMPOSITION TABLE

encounter_raw <- read_csv(
  encounter_composition_file,
  show_col_types = FALSE
)


required_encounter_cols <- c(
  "date",
  "group_number",
  "guiana_best",
  "bottlenose_best",
  "expected_guiana_prop_equal_rate",
  "expected_guiana_prop_pooled",
  "expected_guiana_prop_median"
)


missing_cols <- setdiff(
  required_encounter_cols,
  names(
    encounter_raw
  )
)


if (
  length(
    missing_cols
  ) > 0
) {

  stop(
    "Encounter composition file is missing: ",
    paste(
      missing_cols,
      collapse = ", "
    )
  )
}


encounter_tbl <- encounter_raw %>%

  mutate(

    date =
      as.Date(
        date
      ),

    group_number =
      as.integer(
        group_number
      ),

    encounter_id =
      make_encounter_id(
        date,
        group_number
      )
  ) %>%

  select(
    encounter_id,
    date,
    group_number,
    guiana_best,
    bottlenose_best,
    n_whistles,
    acoustic_recording,
    acoustic_files,
    all_of(
      null_scenarios$proportion_column
    )
  ) %>%

  distinct()


if (
  anyDuplicated(
    encounter_tbl$encounter_id
  ) > 0
) {

  stop(
    "Encounter composition table contains duplicate encounter_id values."
  )
}


write_csv(
  encounter_tbl,
  file.path(
    out_dir,
    "00_empirical_MSG_encounter_compositions.csv"
  )
)



# LOAD RF CROSSWALK

crosswalk <- read_csv(
  crosswalk_file,
  show_col_types = FALSE
)


required_crosswalk_cols <- c(
  "analysis_context",
  "recording_id",
  "encounter_id"
)


missing_crosswalk <- setdiff(
  required_crosswalk_cols,
  names(
    crosswalk
  )
)


if (
  length(
    missing_crosswalk
  ) > 0
) {

  stop(
    "Crosswalk is missing: ",
    paste(
      missing_crosswalk,
      collapse = ", "
    )
  )
}


msg_crosswalk <- crosswalk %>%

  filter(
    analysis_context == "msg"
  ) %>%

  select(
    recording_id,
    encounter_id
  ) %>%

  distinct()


# FUNCTION TO ATTACH MSG ENCOUNTERS

attach_msg_encounters <- function(
  msg
) {

  out <- msg %>%

    left_join(
      msg_crosswalk,
      by =
        "recording_id"
    )


  # Fallback for a small number of automatically named recordings where the
  # date portion of the filename is inconsistent but the recorder number
  # appears explicitly in the sighting database's Acoustic Recording field.
  #
  # This changes GROUPING METADATA ONLY. Rows are not deduplicated.

  missing_idx <- which(
    is.na(
      out$encounter_id
    )
  )


  if (
    length(
      missing_idx
    ) > 0
  ) {

    for (
      ii in missing_idx
    ) {

      token <-
        recording_number_token(
          out$recording_id[
            ii
          ]
        )


      if (
        is.na(
          token
        ) ||
        token == ""
      ) {
        next
      }


      # Convert e.g. "0082" to "82".
      token_num <-
        suppressWarnings(
          as.integer(
            token
          )
        )


      if (
        !is.finite(
          token_num
        )
      ) {
        next
      }


      # Match whole numeric tokens inside acoustic_recording.
      pattern <-
        paste0(
          "(^|[^0-9])0*",
          token_num,
          "([^0-9]|$)"
        )


      candidates <- encounter_tbl %>%

        filter(
          !is.na(
            acoustic_recording
          ),
          str_detect(
            as.character(
              acoustic_recording
            ),
            regex(
              pattern,
              ignore_case = TRUE
            )
          )
        )


      if (
        nrow(
          candidates
        ) == 1
      ) {

        out$encounter_id[
          ii
        ] <-
          candidates$encounter_id[
            1
          ]
      }
    }
  }


  out
}


# EMPIRICAL ENCOUNTER-NULL FUNCTION

run_empirical_null <- function(
  oof_file,
  msg_file,
  scheme_label,
  seed_offset = 0L
) {


  oof <- read_csv(
    oof_file,
    show_col_types = FALSE
  ) %>%

    filter(
      is.finite(
        p_G
      )
    )


  msg <- read_csv(
    msg_file,
    show_col_types = FALSE
  ) %>%

    filter(
      is.finite(
        p_G
      )
    ) %>%

    attach_msg_encounters()


  # QC encounter matching

  unmatched_msg <- msg %>%

    filter(
      is.na(
        encounter_id
      )
    )



  if (
    nrow(
      unmatched_msg
    ) > 0
  ) {

    stop(
      nrow(
        unmatched_msg
      ),
      " true MSG RF rows could not be assigned to an encounter. ",
      "Inspect the QC file before proceeding."
    )
  }


  # Retain only encounters represented in BOTH the RF true-MSG rows and the
  # empirical composition table.
  msg <- msg %>%

    inner_join(
      encounter_tbl,
      by =
        "encounter_id"
    )


  G_pool <- oof %>%

    filter(
      truth == "G"
    ) %>%

    arrange(
      rf_row_id
    )


  B_pool <- oof %>%

    filter(
      truth == "B"
    ) %>%

    arrange(
      rf_row_id
    )


  true_encounter_counts <- msg %>%

    count(
      encounter_id,
      name =
        "n_true_RF"
    ) %>%

    left_join(
      encounter_tbl,
      by =
        "encounter_id"
    ) %>%

    arrange(
      date,
      group_number
    )




  all_reps <- list()


  for (
    scenario_i in seq_len(
      nrow(
        null_scenarios
      )
    )
  ) {

    scenario <-
      null_scenarios[
        scenario_i,
      ]


    scenario_name <-
      scenario$null_scenario


    p_col <-
      scenario$proportion_column


    for (
      rep_i in seq_len(
        n_reps
      )
    ) {

      rep_encounters <- list()


      for (
        e_i in seq_len(
          nrow(
            true_encounter_counts
          )
        )
      ) {

        ee <-
          true_encounter_counts[
            e_i,
          ]


        encounter_id_i <-
          ee$encounter_id


        n_true <-
          ee$n_true_RF


        p_G_null <-
          ee[[p_col]]


        if (
          !is.finite(
            p_G_null
          ) ||
          p_G_null < 0 ||
          p_G_null > 1
        ) {

          stop(
            "Invalid encounter-specific Guiana proportion for ",
            encounter_id_i,
            " / ",
            scenario_name
          )
        }


        n_G <-
          as.integer(
            round(
              n_true *
                p_G_null
            )
          )


        n_B <-
          n_true -
          n_G


        if (
          n_G > nrow(
            G_pool
          ) ||
          n_B > nrow(
            B_pool
          )
        ) {

          stop(
            "Encounter ",
            encounter_id_i,
            " requires n_G=",
            n_G,
            ", n_B=",
            n_B,
            " but the OOF source pool is too small."
          )
        }


        # Deterministic independent seed for encounter x scenario x replicate.
        set.seed(
          base_seed +
            seed_offset +
            scenario_i *
              10000000L +
            rep_i *
              1000L +
            e_i
        )


        # WITHOUT replacement WITHIN each artificial encounter.
        #
        # The same source whistle may appear in artificial counterparts for
        # different MSG encounters because each encounter is an independent
        # counterfactual draw from the SSG reference population.
        G_p <- if (
          n_G > 0
        ) {

          sample(
            G_pool$p_G,
            size =
              n_G,
            replace =
              FALSE
          )

        } else {

          numeric(
            0
          )
        }


        B_p <- if (
          n_B > 0
        ) {

          sample(
            B_pool$p_G,
            size =
              n_B,
            replace =
              FALSE
          )

        } else {

          numeric(
            0
          )
        }


        artificial_p <- c(
          G_p,
          B_p
        )


        true_p <- msg %>%

          filter(
            encounter_id ==
              encounter_id_i
          ) %>%

          pull(
            p_G
          )


        true_ambiguity <-
          mean(
            true_p >
              ambig_lo &
              true_p <
                ambig_hi
          )


        artificial_ambiguity <-
          mean(
            artificial_p >
              ambig_lo &
              artificial_p <
                ambig_hi
          )


        true_entropy <-
          mean(
            binary_entropy(
              true_p
            )
          )


        artificial_entropy <-
          mean(
            binary_entropy(
              artificial_p
            )
          )


        rep_encounters[[e_i]] <- tibble(

          scheme =
            scheme_label,

          null_scenario =
            scenario_name,

          replicate =
            rep_i,

          encounter_id =
            encounter_id_i,

          date =
            ee$date,

          group_number =
            ee$group_number,

          guiana_best =
            ee$guiana_best,

          bottlenose_best =
            ee$bottlenose_best,

          null_guiana_proportion =
            p_G_null,

          n_true =
            n_true,

          n_G_artificial =
            n_G,

          n_B_artificial =
            n_B,

          ks_D =
            ks_D_stat(
              true_p,
              artificial_p
            ),

          true_mean_p_G =
            mean(
              true_p
            ),

          artificial_mean_p_G =
            mean(
              artificial_p
            ),

          MSG_minus_artificial_mean_p_G =
            mean(
              true_p
            ) -
              mean(
                artificial_p
              ),

          true_ambiguity =
            true_ambiguity,

          artificial_ambiguity =
            artificial_ambiguity,

          # POSITIVE = natural MSG more ambiguous than its null.
          excess_MSG_ambiguity =
            true_ambiguity -
              artificial_ambiguity,

          true_entropy =
            true_entropy,

          artificial_entropy =
            artificial_entropy,

          # POSITIVE = natural MSG more uncertain/intermediate than its null.
          excess_MSG_entropy =
            true_entropy -
              artificial_entropy
        )
      }


      all_reps[[length(all_reps) + 1]] <-
        bind_rows(
          rep_encounters
        )

      if (
        rep_i == 1 ||
        rep_i %% 100 == 0 ||
        rep_i == n_reps
      ) {
      }
    }


  }


  per_encounter_all <- bind_rows(
    all_reps
  )


  # A. SUMMARIZE EACH EMPIRICAL MSG ENCOUNTER

  per_encounter_summary <- per_encounter_all %>%

    group_by(
      scheme,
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

      ks_D_median =
        median(
          ks_D
        ),

      ks_D_lo =
        q025(
          ks_D
        ),

      ks_D_hi =
        q975(
          ks_D
        ),

      MSG_minus_artificial_mean_p_G_median =
        median(
          MSG_minus_artificial_mean_p_G
        ),

      MSG_minus_artificial_mean_p_G_lo =
        q025(
          MSG_minus_artificial_mean_p_G
        ),

      MSG_minus_artificial_mean_p_G_hi =
        q975(
          MSG_minus_artificial_mean_p_G
        ),

      excess_MSG_ambiguity_median =
        median(
          excess_MSG_ambiguity
        ),

      excess_MSG_ambiguity_lo =
        q025(
          excess_MSG_ambiguity
        ),

      excess_MSG_ambiguity_hi =
        q975(
          excess_MSG_ambiguity
        ),

      excess_MSG_entropy_median =
        median(
          excess_MSG_entropy
        ),

      excess_MSG_entropy_lo =
        q025(
          excess_MSG_entropy
        ),

      excess_MSG_entropy_hi =
        q975(
          excess_MSG_entropy
        ),

      .groups =
        "drop"
    )


  # B. AGGREGATE ACROSS ENCOUNTERS WITHIN EACH MONTE CARLO REPLICATE

  aggregate_rep <- per_encounter_all %>%

    group_by(
      scheme,
      null_scenario,
      replicate
    ) %>%

    summarise(

      n_encounters =
        n_distinct(
          encounter_id
        ),

      total_true_whistles =
        sum(
          n_true
        ),

      # Equal encounter weighting:
      encounter_mean_ks_D =
        mean(
          ks_D
        ),

      encounter_mean_delta_p_G =
        mean(
          MSG_minus_artificial_mean_p_G
        ),

      encounter_mean_excess_ambiguity =
        mean(
          excess_MSG_ambiguity
        ),

      encounter_mean_excess_entropy =
        mean(
          excess_MSG_entropy
        ),

      # Whistle-count weighting:
      weighted_mean_ks_D =
        weighted.mean(
          ks_D,
          w =
            n_true
        ),

      weighted_mean_delta_p_G =
        weighted.mean(
          MSG_minus_artificial_mean_p_G,
          w =
            n_true
        ),

      weighted_mean_excess_ambiguity =
        weighted.mean(
          excess_MSG_ambiguity,
          w =
            n_true
        ),

      weighted_mean_excess_entropy =
        weighted.mean(
          excess_MSG_entropy,
          w =
            n_true
        ),

      # Directional encounter counts:
      prop_encounters_positive_ambiguity =
        mean(
          excess_MSG_ambiguity >
            0
        ),

      prop_encounters_positive_entropy =
        mean(
          excess_MSG_entropy >
            0
        ),

      prop_encounters_G_shift =
        mean(
          MSG_minus_artificial_mean_p_G >
            0
        ),

      .groups =
        "drop"
    )


  aggregate_summary <- aggregate_rep %>%

    group_by(
      scheme,
      null_scenario
    ) %>%

    summarise(

      n_reps =
        n(),

      n_encounters =
        median(
          n_encounters
        ),

      encounter_mean_ks_D_median =
        median(
          encounter_mean_ks_D
        ),

      encounter_mean_ks_D_lo =
        q025(
          encounter_mean_ks_D
        ),

      encounter_mean_ks_D_hi =
        q975(
          encounter_mean_ks_D
        ),

      encounter_mean_delta_p_G_median =
        median(
          encounter_mean_delta_p_G
        ),

      encounter_mean_delta_p_G_lo =
        q025(
          encounter_mean_delta_p_G
        ),

      encounter_mean_delta_p_G_hi =
        q975(
          encounter_mean_delta_p_G
        ),

      encounter_mean_excess_ambiguity_median =
        median(
          encounter_mean_excess_ambiguity
        ),

      encounter_mean_excess_ambiguity_lo =
        q025(
          encounter_mean_excess_ambiguity
        ),

      encounter_mean_excess_ambiguity_hi =
        q975(
          encounter_mean_excess_ambiguity
        ),

      encounter_mean_excess_entropy_median =
        median(
          encounter_mean_excess_entropy
        ),

      encounter_mean_excess_entropy_lo =
        q025(
          encounter_mean_excess_entropy
        ),

      encounter_mean_excess_entropy_hi =
        q975(
          encounter_mean_excess_entropy
        ),

      weighted_mean_ks_D_median =
        median(
          weighted_mean_ks_D
        ),

      weighted_mean_ks_D_lo =
        q025(
          weighted_mean_ks_D
        ),

      weighted_mean_ks_D_hi =
        q975(
          weighted_mean_ks_D
        ),

      weighted_mean_delta_p_G_median =
        median(
          weighted_mean_delta_p_G
        ),

      weighted_mean_delta_p_G_lo =
        q025(
          weighted_mean_delta_p_G
        ),

      weighted_mean_delta_p_G_hi =
        q975(
          weighted_mean_delta_p_G
        ),

      weighted_mean_excess_ambiguity_median =
        median(
          weighted_mean_excess_ambiguity
        ),

      weighted_mean_excess_ambiguity_lo =
        q025(
          weighted_mean_excess_ambiguity
        ),

      weighted_mean_excess_ambiguity_hi =
        q975(
          weighted_mean_excess_ambiguity
        ),

      weighted_mean_excess_entropy_median =
        median(
          weighted_mean_excess_entropy
        ),

      weighted_mean_excess_entropy_lo =
        q025(
          weighted_mean_excess_entropy
        ),

      weighted_mean_excess_entropy_hi =
        q975(
          weighted_mean_excess_entropy
        ),

      median_prop_encounters_positive_ambiguity =
        median(
          prop_encounters_positive_ambiguity
        ),

      median_prop_encounters_positive_entropy =
        median(
          prop_encounters_positive_entropy
        ),

      median_prop_encounters_G_shift =
        median(
          prop_encounters_G_shift
        ),

      .groups =
        "drop"
    )


  list(
    per_encounter_all =
      per_encounter_all,

    per_encounter_summary =
      per_encounter_summary,

    aggregate_rep =
      aggregate_rep,

    aggregate_summary =
      aggregate_summary
  )
}


# RUN ENCOUNTER-HOLDOUT + DAY-HOLDOUT RF PROBABILITIES

enc_result <- run_empirical_null(
  enc_oof_file,
  enc_msg_file,
  "encounter",
  seed_offset =
    0L
)


day_result <- run_empirical_null(
  day_oof_file,
  day_msg_file,
  "day",
  seed_offset =
    5000000L
)


# SAVE OUTPUTS

write_csv(
  enc_result$per_encounter_summary,
  file.path(
    out_dir,
    "03_ENCOUNTER_per_encounter_summary.csv"
  )
)


write_csv(
  day_result$per_encounter_summary,
  file.path(
    out_dir,
    "07_DAY_per_encounter_summary.csv"
  )
)


both_aggregate <- bind_rows(
  enc_result$aggregate_summary,
  day_result$aggregate_summary
)

write_csv(
  both_aggregate,
  file.path(
    out_dir,
    "10_EMPIRICAL_encounter_null_summary_BOTH.csv"
  )
)

