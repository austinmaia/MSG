# Run encounter-specific Hill-diversity additive-null sensitivity analyses.

library(tidyverse)
library(data.table)
library(janitor)
library(iNEXT)


# INPUTS / PATHS

project_root <-
  "InsertYourFilePathHere"

data_dir <- file.path(project_root, "data")

artwarp_file <- file.path(data_dir, "msg_full_it_167.csv")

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
  "diversity_encounter_null"
)

dir.create(
  out_dir,
  recursive = TRUE,
  showWarnings = FALSE
)


# SETTINGS

n_reps <- 1000L

# Coverage-standardized analysis is slower. 500 repetitions are ample for the
# sensitivity interval while the fixed-N empirical analysis uses all 1000.
coverage_reps <- 500L

base_seed <- 20260905L

target_coverage <- 0.842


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

empirical_hill <- function(categories) {

  counts <- as.numeric(
    table(categories)
  )

  p <- counts / sum(counts)

  c(
    q0 = length(counts),
    q1 = exp(
      -sum(
        p * log(p)
      )
    ),
    q2 = 1 / sum(p^2)
  )
}


make_abundance <- function(categories) {

  as.numeric(
    sort(
      table(categories),
      decreasing = TRUE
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


extract_msg_recording_id <- function(name) {

  str_match(
    as.character(name),
    regex(
      "^msg\\.(.+?)\\.sel\\.",
      ignore_case = TRUE
    )
  )[, 2]
}


hill_metric_name <- function(q) {

  case_when(
    q == 0 ~ "q = 0: Richness",
    q == 1 ~ "q = 1: Shannon",
    q == 2 ~ "q = 2: Simpson"
  )
}


# LOAD ARTWARP TABLE

art <- data.table::fread(
  artwarp_file,
  data.table = FALSE
) %>%
  janitor::clean_names()


required_art <- c(
  "name",
  "group",
  "category"
)


if (!all(required_art %in% names(art))) {
  stop(
    "ARTwarp file is missing name/group/category."
  )
}


art <- art %>%
  transmute(
    name = as.character(name),
    group =
      str_to_lower(
        as.character(group)
      ),
    category =
      as.character(category)
  ) %>%
  filter(
    !is.na(name),
    name != "",
    !is.na(category),
    category != ""
  ) %>%
  mutate(
    artwarp_row_id = row_number()
  )


duplicate_names <- art %>%
  count(
    name,
    name = "n_rows"
  ) %>%
  filter(
    n_rows > 1
  )



if (nrow(duplicate_names) > 0) {
  stop(
    "Duplicate ARTwarp whistle names found in msg_full_it_167.csv."
  )
}


G_pool <- art %>%
  filter(group == "sg")

B_pool <- art %>%
  filter(group == "tt")

true_pool <- art %>%
  filter(group == "msg") %>%
  mutate(
    recording_id =
      map_chr(
        name,
        extract_msg_recording_id
      )
  )


# ATTACH TRUE MSG ARTWARP ROWS TO ENCOUNTERS

crosswalk <- read_csv(
  crosswalk_file,
  show_col_types = FALSE
)


msg_crosswalk <- crosswalk %>%
  filter(
    analysis_context == "msg"
  ) %>%
  select(
    recording_id,
    encounter_id
  ) %>%
  distinct()


true_pool <- true_pool %>%
  left_join(
    msg_crosswalk,
    by = "recording_id"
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


required_comp <- c(
  "encounter_id",
  "date",
  "group_number",
  "guiana_best",
  "bottlenose_best",
  "expected_guiana_prop_equal_rate",
  "expected_guiana_prop_pooled",
  "expected_guiana_prop_median"
)


if (!all(required_comp %in% names(composition))) {
  stop(
    "Composition file is missing one or more required columns."
  )
}


# Same filename-metadata fallback used in the RF reconstruction.
idx_0082 <- which(
  true_pool$recording_id == "240303_0082" &
    is.na(true_pool$encounter_id)
)


if (length(idx_0082) > 0) {

  candidate <- composition %>%
    filter(
      date == as.Date("2024-03-06"),
      group_number == 14
    )

  if (nrow(candidate) == 1) {
    true_pool$encounter_id[idx_0082] <-
      candidate$encounter_id
  }
}


unmatched_true <- true_pool %>%
  filter(
    is.na(encounter_id) |
      !(encounter_id %in% composition$encounter_id)
  )



if (nrow(unmatched_true) > 0) {
  stop(
    nrow(unmatched_true),
    " true MSG ARTwarp rows could not be matched to an empirical encounter."
  )
}


true_pool <- true_pool %>%
  inner_join(
    composition,
    by = "encounter_id"
  )


encounter_counts <- true_pool %>%
  count(
    encounter_id,
    name = "n_true_ARTwarp"
  ) %>%
  left_join(
    composition,
    by = "encounter_id"
  ) %>%
  arrange(
    date,
    group_number
  )



pool_summary <- tibble(
  source_pool = c(
    "Guiana SSG ARTwarp",
    "Bottlenose SSG ARTwarp",
    "Matched true MSG ARTwarp"
  ),
  n_available = c(
    nrow(G_pool),
    nrow(B_pool),
    nrow(true_pool)
  )
)




# PRECOMPUTE TRUE ENCOUNTER + POOLED HILL NUMBERS

true_encounter_hill <- map_dfr(
  seq_len(nrow(encounter_counts)),
  function(i) {

    ee <- encounter_counts[i, ]

    cats <- true_pool %>%
      filter(
        encounter_id == ee$encounter_id
      ) %>%
      pull(category)

    h <- empirical_hill(cats)

    tibble(
      encounter_id = ee$encounter_id,
      order_q = c(0, 1, 2),
      true_qd =
        as.numeric(
          h[c("q0", "q1", "q2")]
        )
    )
  }
)


true_pooled_categories <- true_pool$category

true_pooled_emp <- empirical_hill(
  true_pooled_categories
)


# MONTE CARLO EMPIRICAL NULL

per_encounter_results <- list()
pooled_empirical_results <- list()
coverage_results <- list()
coverage_failures <- list()


for (scenario_i in seq_len(nrow(null_scenarios))) {

  scenario <- null_scenarios[scenario_i, ]
  scenario_name <- scenario$null_scenario
  p_col <- scenario$proportion_column


  counts_scenario <- encounter_counts %>%
    mutate(
      null_guiana_proportion =
        .data[[p_col]],

      n_G =
        as.integer(
          round(
            n_true_ARTwarp *
              null_guiana_proportion
          )
        ),

      n_B =
        n_true_ARTwarp -
          n_G
    )


  total_G <- sum(counts_scenario$n_G)
  total_B <- sum(counts_scenario$n_B)


  if (
    total_G > nrow(G_pool) ||
    total_B > nrow(B_pool)
  ) {
    stop(
      "Scenario ",
      scenario_name,
      " requires more unique SSG ARTwarp rows than available. ",
      "G: ",
      total_G,
      "/",
      nrow(G_pool),
      "; B: ",
      total_B,
      "/",
      nrow(B_pool)
    )
  }


  for (rep_i in seq_len(n_reps)) {

    set.seed(
      base_seed +
        scenario_i * 10000000L +
        rep_i
    )


    # Within each artificial dataset, every SSG whistle is used at most once
    # across ALL encounter counterparts in that replicate.
    G_A_ids <- sample(
      G_pool$artwarp_row_id,
      size = total_G,
      replace = FALSE
    )

    B_A_ids <- sample(
      B_pool$artwarp_row_id,
      size = total_B,
      replace = FALSE
    )

    # Independent second additive realization. A and B may overlap with one
    # another, but each is internally without replacement.
    G_B_ids <- sample(
      G_pool$artwarp_row_id,
      size = total_G,
      replace = FALSE
    )

    B_B_ids <- sample(
      B_pool$artwarp_row_id,
      size = total_B,
      replace = FALSE
    )


    g_start <- 1L
    b_start <- 1L

    A_all_categories <- character(0)
    B_all_categories <- character(0)

    rep_encounters <- list()


    for (e_i in seq_len(nrow(counts_scenario))) {

      ee <- counts_scenario[e_i, ]

      n_G <- ee$n_G
      n_B <- ee$n_B


      G_A_enc <- if (n_G > 0) {

        ids <- G_A_ids[
          g_start:
            (
              g_start +
                n_G -
                1L
            )
        ]

        G_pool %>%
          filter(
            artwarp_row_id %in% ids
          ) %>%
          arrange(
            match(
              artwarp_row_id,
              ids
            )
          ) %>%
          pull(category)

      } else {

        character(0)
      }


      G_B_enc <- if (n_G > 0) {

        ids <- G_B_ids[
          g_start:
            (
              g_start +
                n_G -
                1L
            )
        ]

        G_pool %>%
          filter(
            artwarp_row_id %in% ids
          ) %>%
          arrange(
            match(
              artwarp_row_id,
              ids
            )
          ) %>%
          pull(category)

      } else {

        character(0)
      }


      B_A_enc <- if (n_B > 0) {

        ids <- B_A_ids[
          b_start:
            (
              b_start +
                n_B -
                1L
            )
        ]

        B_pool %>%
          filter(
            artwarp_row_id %in% ids
          ) %>%
          arrange(
            match(
              artwarp_row_id,
              ids
            )
          ) %>%
          pull(category)

      } else {

        character(0)
      }


      B_B_enc <- if (n_B > 0) {

        ids <- B_B_ids[
          b_start:
            (
              b_start +
                n_B -
                1L
            )
        ]

        B_pool %>%
          filter(
            artwarp_row_id %in% ids
          ) %>%
          arrange(
            match(
              artwarp_row_id,
              ids
            )
          ) %>%
          pull(category)

      } else {

        character(0)
      }


      if (n_G > 0) {
        g_start <- g_start + n_G
      }

      if (n_B > 0) {
        b_start <- b_start + n_B
      }


      A_categories <- c(
        G_A_enc,
        B_A_enc
      )

      B_categories <- c(
        G_B_enc,
        B_B_enc
      )


      true_categories <- true_pool %>%
        filter(
          encounter_id == ee$encounter_id
        ) %>%
        pull(category)


      h_true <- empirical_hill(
        true_categories
      )

      h_A <- empirical_hill(
        A_categories
      )

      h_B <- empirical_hill(
        B_categories
      )


      rep_encounters[[e_i]] <- tibble(
        null_scenario = scenario_name,
        replicate = rep_i,
        encounter_id = ee$encounter_id,
        date = ee$date,
        group_number = ee$group_number,
        guiana_best = ee$guiana_best,
        bottlenose_best = ee$bottlenose_best,
        null_guiana_proportion =
          ee$null_guiana_proportion,
        n_true =
          ee$n_true_ARTwarp,
        n_G_artificial = n_G,
        n_B_artificial = n_B,
        order_q = c(0, 1, 2),

        true_qd =
          as.numeric(
            h_true[
              c(
                "q0",
                "q1",
                "q2"
              )
            ]
          ),

        artificial_A_qd =
          as.numeric(
            h_A[
              c(
                "q0",
                "q1",
                "q2"
              )
            ]
          ),

        artificial_B_qd =
          as.numeric(
            h_B[
              c(
                "q0",
                "q1",
                "q2"
              )
            ]
          )
      ) %>%
        mutate(
          hill_metric =
            hill_metric_name(order_q),

          MSG_minus_artificial_qd =
            true_qd -
              artificial_A_qd,

          observed_abs_diversity_difference =
            abs(
              true_qd -
                artificial_A_qd
            ),

          null_abs_diversity_difference =
            abs(
              artificial_A_qd -
                artificial_B_qd
            ),

          # POSITIVE = natural MSG departs more than additive sampling alone.
          excess_abs_diversity_difference =
            observed_abs_diversity_difference -
              null_abs_diversity_difference
        )


      A_all_categories <- c(
        A_all_categories,
        A_categories
      )

      B_all_categories <- c(
        B_all_categories,
        B_categories
      )
    }


    per_encounter_results[[length(per_encounter_results) + 1]] <-
      bind_rows(
        rep_encounters
      )


    # POOLED FIXED-N HILL NUMBERS

    h_A_all <- empirical_hill(
      A_all_categories
    )

    h_B_all <- empirical_hill(
      B_all_categories
    )


    pooled_empirical_results[[length(pooled_empirical_results) + 1]] <-
      tibble(
      null_scenario = scenario_name,
      replicate = rep_i,
      order_q = c(0, 1, 2),

      true_qd =
        as.numeric(
          true_pooled_emp[
            c(
              "q0",
              "q1",
              "q2"
            )
          ]
        ),

      artificial_A_qd =
        as.numeric(
          h_A_all[
            c(
              "q0",
              "q1",
              "q2"
            )
          ]
        ),

      artificial_B_qd =
        as.numeric(
          h_B_all[
            c(
              "q0",
              "q1",
              "q2"
            )
          ]
        )
    ) %>%
      mutate(
        hill_metric =
          hill_metric_name(order_q),

        MSG_minus_artificial_qd =
          true_qd -
            artificial_A_qd,

        observed_abs_diversity_difference =
          abs(
            true_qd -
              artificial_A_qd
          ),

        null_abs_diversity_difference =
          abs(
            artificial_A_qd -
              artificial_B_qd
          ),

        excess_abs_diversity_difference =
          observed_abs_diversity_difference -
            null_abs_diversity_difference
      )


    # POOLED 84.2% COVERAGE-STANDARDIZED HILL NUMBERS

    if (rep_i <= coverage_reps) {

      abundance_list <- list(
        TRUE_MSG =
          make_abundance(
            true_pooled_categories
          ),

        ARTIFICIAL_A =
          make_abundance(
            A_all_categories
          ),

        ARTIFICIAL_B =
          make_abundance(
            B_all_categories
          )
      )


      est <- tryCatch(

        iNEXT::estimateD(
          abundance_list,
          q = c(0, 1, 2),
          datatype = "abundance",
          base = "coverage",
          level = target_coverage,
          conf = 0.95
        ),

        error = function(e) {

          coverage_failures[[length(coverage_failures) + 1]] <<-
            tibble(
            null_scenario = scenario_name,
            replicate = rep_i,
            error = conditionMessage(e)
          )

          NULL
        }
      )


      if (!is.null(est)) {

        est_tbl <- as_tibble(est)
        names(est_tbl) <-
          janitor::make_clean_names(
            names(est_tbl)
          )


        if (
          "q_d" %in% names(est_tbl) &&
          !"qd" %in% names(est_tbl)
        ) {
          est_tbl <- est_tbl %>%
            rename(qd = q_d)
        }


        if (
          all(
            c(
              "assemblage",
              "order_q",
              "qd"
            ) %in%
              names(est_tbl)
          )
        ) {

          wide <- est_tbl %>%
            select(
              assemblage,
              order_q,
              qd
            ) %>%
            pivot_wider(
              names_from = assemblage,
              values_from = qd
            )


          coverage_results[[length(coverage_results) + 1]] <-
            wide %>%
            transmute(
              null_scenario = scenario_name,
              replicate = rep_i,
              order_q,
              hill_metric =
                hill_metric_name(order_q),

              true_qd =
                TRUE_MSG,

              artificial_A_qd =
                ARTIFICIAL_A,

              artificial_B_qd =
                ARTIFICIAL_B,

              MSG_minus_artificial_qd =
                TRUE_MSG -
                  ARTIFICIAL_A,

              observed_abs_diversity_difference =
                abs(
                  TRUE_MSG -
                    ARTIFICIAL_A
                ),

              null_abs_diversity_difference =
                abs(
                  ARTIFICIAL_A -
                    ARTIFICIAL_B
                ),

              excess_abs_diversity_difference =
                abs(
                  TRUE_MSG -
                    ARTIFICIAL_A
                ) -
                  abs(
                    ARTIFICIAL_A -
                      ARTIFICIAL_B
                  )
            )
        }
      }
    }


    if (
      rep_i == 1 ||
      rep_i %% 100 == 0 ||
      rep_i == n_reps
    ) {

    }
  }
}


# COMBINE + SAVE RAW RESULTS

per_encounter_all <- bind_rows(
  per_encounter_results
)

pooled_empirical_all <- bind_rows(
  pooled_empirical_results
)

coverage_all <- bind_rows(
  coverage_results
)





if (length(coverage_failures) > 0) {

}


# SUMMARIES

per_encounter_summary <- per_encounter_all %>%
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
    n_B_artificial,
    order_q,
    hill_metric
  ) %>%
  summarise(
    true_qd =
      first(true_qd),

    artificial_qd_median =
      median(artificial_A_qd),

    artificial_qd_lo =
      q025(artificial_A_qd),

    artificial_qd_hi =
      q975(artificial_A_qd),

    MSG_minus_artificial_qd_median =
      median(MSG_minus_artificial_qd),

    MSG_minus_artificial_qd_lo =
      q025(MSG_minus_artificial_qd),

    MSG_minus_artificial_qd_hi =
      q975(MSG_minus_artificial_qd),

    excess_abs_diversity_difference_median =
      median(excess_abs_diversity_difference),

    excess_abs_diversity_difference_lo =
      q025(excess_abs_diversity_difference),

    excess_abs_diversity_difference_hi =
      q975(excess_abs_diversity_difference),

    prop_reps_excess_positive =
      mean(
        excess_abs_diversity_difference > 0
      ),

    .groups = "drop"
  )


summarize_pooled <- function(dat, analysis_label) {

  dat %>%
    group_by(
      null_scenario,
      order_q,
      hill_metric
    ) %>%
    summarise(
      analysis = analysis_label,
      n_reps = n(),

      true_qd =
        median(true_qd),

      artificial_qd_median =
        median(artificial_A_qd),

      artificial_qd_lo =
        q025(artificial_A_qd),

      artificial_qd_hi =
        q975(artificial_A_qd),

      MSG_minus_artificial_qd_median =
        median(MSG_minus_artificial_qd),

      MSG_minus_artificial_qd_lo =
        q025(MSG_minus_artificial_qd),

      MSG_minus_artificial_qd_hi =
        q975(MSG_minus_artificial_qd),

      excess_abs_diversity_difference_median =
        median(
          excess_abs_diversity_difference
        ),

      excess_abs_diversity_difference_lo =
        q025(
          excess_abs_diversity_difference
        ),

      excess_abs_diversity_difference_hi =
        q975(
          excess_abs_diversity_difference
        ),

      prop_reps_excess_positive =
        mean(
          excess_abs_diversity_difference > 0
        ),

      .groups = "drop"
    ) %>%
    relocate(
      analysis
    )
}


pooled_fixed_summary <- summarize_pooled(
  pooled_empirical_all,
  "Fixed-N empirical"
)


pooled_coverage_summary <- if (
  nrow(coverage_all) > 0
) {

  summarize_pooled(
    coverage_all,
    "84.2% coverage-standardized"
  )

} else {

  tibble()
}


pooled_summary_both <- bind_rows(
  pooled_fixed_summary,
  pooled_coverage_summary
)


write_csv(
  per_encounter_summary,
  file.path(
    out_dir,
    "07_diversity_empirical_per_encounter_summary.csv"
  )
)




write_csv(
  pooled_summary_both,
  file.path(
    out_dir,
    "10_diversity_empirical_POOLED_summary_BOTH.csv"
  )
)
