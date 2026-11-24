# Evaluate Random Forest probability distributions across the additive-mixture continuum.

library(tidyverse)

# Paths

project_root <-
  "InsertYourFilePathHere"

rf_dir <- file.path(
  project_root,
  "results",
  "rf_grouped_cv_BALANCED"
)

common_file <- file.path(
  project_root,
  "results",
  "ratio_sweep_common",
  "COMMON_ratio_sweep_manifest.rds"
)

enc_oof_file <-
  file.path(rf_dir, "02_ENCOUNTER_OOF_SSG_probabilities_AVERAGED.csv")

enc_msg_file <-
  file.path(rf_dir, "02_ENCOUNTER_true_MSG_probabilities_ENSEMBLE.csv")

day_oof_file <-
  file.path(rf_dir, "03_DAY_OOF_SSG_probabilities_AVERAGED.csv")

day_msg_file <-
  file.path(rf_dir, "03_DAY_true_MSG_probabilities_ENSEMBLE.csv")

out_dir <- file.path(
  project_root,
  "results",
  "rf_ratio_sweep"
)

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)


# Settings

ambig_lo <- 0.40
ambig_hi <- 0.60

ref_pooled <- 57.52635747682624
ref_equal  <- 58.54060928932243
ref_median <- 60.35140424987509

ref_low <- min(ref_pooled, ref_equal, ref_median)
ref_high <- max(ref_pooled, ref_equal, ref_median)


# Common sampling design

common <- readRDS(common_file)

ratio_lookup <- common$ratio_lookup
draw_size <- common$config$draw_size
n_reps <- common$config$n_reps
base_seed <- common$config$base_seed



# Helpers

binary_entropy <- function(p) {
  eps <- 1e-15
  pp <- pmin(1 - eps, pmax(eps, p))
  -(pp * log(pp) + (1 - pp) * log(1 - pp))
}


ks_D_stat <- function(x, y) {
  z <- sort(unique(c(x, y)))
  max(abs(ecdf(x)(z) - ecdf(y)(z)))
}


q025 <- function(x) {
  as.numeric(quantile(x, 0.025, na.rm = TRUE))
}


q975 <- function(x) {
  as.numeric(quantile(x, 0.975, na.rm = TRUE))
}


# Sweep

run_sweep <- function(oof_file, msg_file, scheme_label, seed_offset = 0L) {

  oof <- read_csv(oof_file, show_col_types = FALSE) %>%
    arrange(rf_row_id)

  msg <- read_csv(msg_file, show_col_types = FALSE) %>%
    arrange(rf_row_id)

  G_pool <- oof %>% filter(truth == "G")
  B_pool <- oof %>% filter(truth == "B")

  if (min(nrow(G_pool), nrow(B_pool), nrow(msg)) < draw_size) {
    stop(
      "At least one ", scheme_label,
      " probability pool is smaller than draw_size = ", draw_size
    )
  }

  rep_list <- vector("list", n_reps)

  for (rep_i in seq_len(n_reps)) {

    set.seed(base_seed + seed_offset + rep_i)

    # Same nested, no-replacement design used by the other ratio sweeps.
    G_order <- sample(seq_len(nrow(G_pool)), replace = FALSE)
    B_order <- sample(seq_len(nrow(B_pool)), replace = FALSE)
    M_order <- sample(seq_len(nrow(msg)), replace = FALSE)

    true_p <- msg$p_G[M_order[seq_len(draw_size)]]

    true_ambiguity <-
      mean(true_p > ambig_lo & true_p < ambig_hi)

    true_entropy <-
      mean(binary_entropy(true_p))

    true_mean_p_G <-
      mean(true_p)

    ratio_list <- vector("list", nrow(ratio_lookup))

    for (j in seq_len(nrow(ratio_lookup))) {

      rr <- ratio_lookup[j, ]

      n_G <- rr$n_guiana
      n_B <- rr$n_bottlenose

      G_p <- if (n_G > 0) {
        G_pool$p_G[G_order[seq_len(n_G)]]
      } else {
        numeric(0)
      }

      B_p <- if (n_B > 0) {
        B_pool$p_G[B_order[seq_len(n_B)]]
      } else {
        numeric(0)
      }

      artificial_p <- c(G_p, B_p)

      if (length(artificial_p) != draw_size) {
        stop(
          "Artificial draw-size mismatch in ",
          scheme_label, ", replicate ", rep_i, ", ratio row ", j
        )
      }

      artificial_ambiguity <-
        mean(artificial_p > ambig_lo & artificial_p < ambig_hi)

      artificial_entropy <-
        mean(binary_entropy(artificial_p))

      artificial_mean_p_G <-
        mean(artificial_p)

      ratio_list[[j]] <- tibble(
        scheme = scheme_label,
        replicate = rep_i,
        requested_guiana_percent = rr$requested_guiana_percent,
        realized_guiana_percent = rr$realized_guiana_percent,
        realized_bottlenose_percent = rr$realized_bottlenose_percent,
        n_guiana = n_G,
        n_bottlenose = n_B,
        n_total = draw_size,

        ks_D = ks_D_stat(true_p, artificial_p),

        true_mean_p_G = true_mean_p_G,
        artificial_mean_p_G = artificial_mean_p_G,
        MSG_minus_artificial_mean_p_G =
          true_mean_p_G - artificial_mean_p_G,

        true_ambiguity = true_ambiguity,
        artificial_ambiguity = artificial_ambiguity,

        # POSITIVE = natural MSG more ambiguous than additive null.
        excess_MSG_ambiguity =
          true_ambiguity - artificial_ambiguity,

        true_entropy = true_entropy,
        artificial_entropy = artificial_entropy,

        # POSITIVE = natural MSG more uncertain/intermediate than additive null.
        excess_MSG_entropy =
          true_entropy - artificial_entropy
      )
    }

    rep_list[[rep_i]] <- bind_rows(ratio_list)

    if (rep_i == 1 || rep_i %% 10 == 0 || rep_i == n_reps) {
    }
  }

  all_results <- bind_rows(rep_list)

  summary <- all_results %>%
    group_by(
      scheme,
      requested_guiana_percent,
      realized_guiana_percent,
      realized_bottlenose_percent,
      n_guiana,
      n_bottlenose,
      n_total
    ) %>%
    summarise(
      n_reps = n(),

      ks_D_median = median(ks_D),
      ks_D_lo = q025(ks_D),
      ks_D_hi = q975(ks_D),

      MSG_minus_artificial_mean_p_G_median =
        median(MSG_minus_artificial_mean_p_G),
      MSG_minus_artificial_mean_p_G_lo =
        q025(MSG_minus_artificial_mean_p_G),
      MSG_minus_artificial_mean_p_G_hi =
        q975(MSG_minus_artificial_mean_p_G),

      excess_MSG_ambiguity_median =
        median(excess_MSG_ambiguity),
      excess_MSG_ambiguity_lo =
        q025(excess_MSG_ambiguity),
      excess_MSG_ambiguity_hi =
        q975(excess_MSG_ambiguity),

      excess_MSG_entropy_median =
        median(excess_MSG_entropy),
      excess_MSG_entropy_lo =
        q025(excess_MSG_entropy),
      excess_MSG_entropy_hi =
        q975(excess_MSG_entropy),

      .groups = "drop"
    )

  best_ks <- summary %>%
    slice_min(order_by = ks_D_median, n = 1, with_ties = FALSE) %>%
    mutate(metric = "Minimum KS D", .before = 1)

  ambiguity_zero <- summary %>%
    slice_min(
      order_by = abs(excess_MSG_ambiguity_median),
      n = 1,
      with_ties = FALSE
    ) %>%
    mutate(metric = "Ambiguity closest to zero", .before = 1)

  entropy_zero <- summary %>%
    slice_min(
      order_by = abs(excess_MSG_entropy_median),
      n = 1,
      with_ties = FALSE
    ) %>%
    mutate(metric = "Entropy closest to zero", .before = 1)

  best <- bind_rows(best_ks, ambiguity_zero, entropy_zero)

  nearest_reference <- function(target, label) {
    summary %>%
      mutate(distance_to_target = abs(requested_guiana_percent - target)) %>%
      slice_min(
        order_by = distance_to_target,
        n = 1,
        with_ties = FALSE
      ) %>%
      select(-distance_to_target) %>%
      mutate(
        reference = label,
        target_guiana_percent = target,
        .before = 1
      )
  }

  references <- bind_rows(
    nearest_reference(ref_pooled, "Pooled-rate adjusted"),
    nearest_reference(ref_equal, "Equal per-capita calling"),
    nearest_reference(ref_median, "Median-rate adjusted"),
    nearest_reference(50, "50/50"),
    nearest_reference(65, "65% Guiana descriptive composition"),
    nearest_reference(80, "80% Guiana"),
    nearest_reference(20, "80% bottlenose")
  )

  list(
    all = all_results,
    summary = summary,
    best = best,
    references = references
  )
}


# Run encounter + day

enc <- run_sweep(
  enc_oof_file,
  enc_msg_file,
  "encounter",
  seed_offset = 0L
)

day <- run_sweep(
  day_oof_file,
  day_msg_file,
  "day",
  seed_offset = 500000L
)


# Save tables

write_csv(
  enc$summary,
  file.path(out_dir, "02_ENCOUNTER_BALANCED_ratio_sweep_summary.csv")
)

write_csv(
  enc$references,
  file.path(out_dir, "04_ENCOUNTER_BALANCED_reference_ratios.csv")
)

write_csv(
  day$summary,
  file.path(out_dir, "06_DAY_BALANCED_ratio_sweep_summary.csv")
)

