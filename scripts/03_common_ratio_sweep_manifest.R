# Create the shared Monte Carlo sampling manifest used by the ratio-sweep analyses.

library(tidyverse)
library(fs)


# USER SETTINGS

project_root <-
  "InsertYourFilePathHere"

contour_root <- file.path(project_root, "data", "contours")

# Output directory for the SINGLE shared sampling manifest.
out_dir <- file.path(
  project_root,
  "results",
  "ratio_sweep_common"
)

dir.create(
  out_dir,
  recursive = TRUE,
  showWarnings = FALSE
)


# Ratio grid

ratio_step <- 1

ratio_grid <- seq(
  0,
  100,
  by = ratio_step
)

# Optional biologically informed reference ratios. These are included in the
# manifest even if they fall between the regular grid points.
#
# Current estimates from group composition / SSG-rate sensitivity:
#   pooled SSG-rate adjusted = 57.53% Guiana
#   equal per-capita calling = 58.54% Guiana
#   median SSG-rate adjusted = 60.35% Guiana
#
# Because an integer number of whistles must be sampled, realized ratios may
# differ very slightly from these requested percentages.
reference_ratios <- c(
  57.52635747682624,
  58.54060928932243,
  60.35140424987509
)

include_reference_ratios <- TRUE

if (include_reference_ratios) {
  ratio_grid <- sort(
    unique(
      c(
        ratio_grid,
        reference_ratios
      )
    )
  )
}


# Monte Carlo repetitions

n_reps <- 100L
base_seed <- 20260902L


# Draw size
#
# Recommended: leave as NULL.
#
# The script will automatically use:
#
#   min(n_Guiana_SSG, n_bottlenose_SSG, n_true_MSG)
#
# This is the largest common sample size that permits ALL ratios, including
# 0% and 100%, while retaining sampling WITHOUT replacement.
#
# If you later decide to force a smaller common sample size (e.g. 200), set:
#
#   draw_size_override <- 200L
#
# Do not change this separately in downstream analyses.

draw_size_override <- NULL


# Optional expanded CSV
#
# The compact RDS is the main object downstream scripts should use.
# An expanded CSV can contain millions of rows, so leave FALSE unless needed.



# INDEX SOURCE CONTOURS

ctr_files <- list.files(
  contour_root,
  pattern = "\\.ctr$",
  recursive = FALSE,
  full.names = TRUE,
  ignore.case = TRUE
)

if (length(ctr_files) == 0) {
  stop(
    "No .ctr files found directly inside contour_root: ",
    contour_root
  )
}

source_index <- tibble(
  file_path = ctr_files,
  file_name = basename(ctr_files),
  whistle_id = basename(ctr_files)
) %>%
  mutate(
    source_group = case_when(
      str_detect(file_name, regex("^sg\\.",  ignore_case = TRUE)) ~ "G_SSG",
      str_detect(file_name, regex("^tt\\.",  ignore_case = TRUE)) ~ "B_SSG",
      str_detect(file_name, regex("^msg\\.", ignore_case = TRUE)) ~ "TRUE_MSG",
      TRUE ~ "OTHER"
    )
  )


# BUILD THE THREE SOURCE POOLS

G_pool <- source_index %>%
  filter(source_group == "G_SSG") %>%
  arrange(whistle_id)

B_pool <- source_index %>%
  filter(source_group == "B_SSG") %>%
  arrange(whistle_id)

MSG_pool <- source_index %>%
  filter(source_group == "TRUE_MSG") %>%
  arrange(whistle_id)

pool_summary <- tibble(
  pool = c(
    "Guiana SSG",
    "Bottlenose SSG",
    "True MSG"
  ),
  source_group = c(
    "G_SSG",
    "B_SSG",
    "TRUE_MSG"
  ),
  n_available = c(
    nrow(G_pool),
    nrow(B_pool),
    nrow(MSG_pool)
  )
)

if (any(pool_summary$n_available == 0)) {
  stop(
    "At least one required source pool is empty. Check filename prefixes."
  )
}


# CHOOSE ONE COMMON DRAW SIZE

max_common_draw <- min(
  nrow(G_pool),
  nrow(B_pool),
  nrow(MSG_pool)
)

if (is.null(draw_size_override)) {
  draw_size <- max_common_draw
} else {
  draw_size <- as.integer(draw_size_override)
}

if (!is.finite(draw_size) || draw_size < 1) {
  stop("draw_size must be a positive integer.")
}

if (draw_size > max_common_draw) {
  stop(
    paste0(
      "Requested draw size = ", draw_size,
      " but the largest possible common no-replacement draw is ",
      max_common_draw, "."
    )
  )
}


# RATIO TABLE: REQUESTED VS REALIZED COUNTS
#
# Counts must be integers. We therefore calculate n_G first and set n_B as the
# remainder, guaranteeing exactly draw_size whistles in every artificial draw.

ratio_lookup <- tibble(
  requested_guiana_percent = ratio_grid
) %>%
  mutate(
    n_guiana = as.integer(
      round(
        draw_size * requested_guiana_percent / 100
      )
    ),
    n_bottlenose = draw_size - n_guiana,
    realized_guiana_fraction = n_guiana / draw_size,
    realized_guiana_percent = 100 * realized_guiana_fraction,
    realized_bottlenose_percent = 100 - realized_guiana_percent,
    ratio_label = sprintf(
      "G%05.2f_B%05.2f",
      realized_guiana_percent,
      realized_bottlenose_percent
    )
  ) %>%
  distinct(
    n_guiana,
    n_bottlenose,
    .keep_all = TRUE
  ) %>%
  arrange(n_guiana)


# HELPER: RANDOMLY ORDER A POOL ONCE PER REPLICATE
#
# Using one permutation per species within each replicate means adjacent
# mixture ratios are nested. Example: the 60% Guiana draw contains the first
# n_G whistles from the same Guiana ordering used for the 59% and 61% draws.
#
# This substantially reduces random jaggedness in ratio-response curves.

permute_pool <- function(pool_tbl) {
  pool_tbl[
    sample.int(
      nrow(pool_tbl),
      size = nrow(pool_tbl),
      replace = FALSE
    ),
    ,
    drop = FALSE
  ]
}


# GENERATE COMMON DRAW MANIFEST
#
# One row = one replicate x one ratio.
#
# List columns hold the EXACT whistle IDs/files selected for:
#   - true MSG
#   - artificial Guiana component
#   - artificial bottlenose component
#   - combined artificial MSG
#
# All downstream analyses should read this RDS and use these IDs directly.

all_draws <- vector(
  "list",
  length = n_reps
)

for (rep_i in seq_len(n_reps)) {

  set.seed(base_seed + rep_i)

  # One random ordering per source pool for this replicate.
  G_order <- permute_pool(G_pool)
  B_order <- permute_pool(B_pool)
  MSG_order <- permute_pool(MSG_pool)

  # The SAME true-MSG subset is the comparison target for every ratio within
  # this replicate.
  true_draw <- MSG_order %>%
    slice_head(n = draw_size)

  rep_draws <- vector(
    "list",
    length = nrow(ratio_lookup)
  )

  for (j in seq_len(nrow(ratio_lookup))) {

    rr <- ratio_lookup[j, ]

    n_G <- rr$n_guiana
    n_B <- rr$n_bottlenose

    G_draw <- if (n_G > 0) {
      G_order %>% slice_head(n = n_G)
    } else {
      G_order[0, , drop = FALSE]
    }

    B_draw <- if (n_B > 0) {
      B_order %>% slice_head(n = n_B)
    } else {
      B_order[0, , drop = FALSE]
    }

    artificial_draw <- bind_rows(
      G_draw %>% mutate(artificial_source_species = "Guiana"),
      B_draw %>% mutate(artificial_source_species = "Bottlenose")
    )

    draw_id <- sprintf(
      "rep%03d_%s",
      rep_i,
      rr$ratio_label
    )

    rep_draws[[j]] <- tibble(
      draw_id = draw_id,
      replicate = rep_i,
      requested_guiana_percent = rr$requested_guiana_percent,
      realized_guiana_percent = rr$realized_guiana_percent,
      realized_bottlenose_percent = rr$realized_bottlenose_percent,
      n_total = draw_size,
      n_guiana = n_G,
      n_bottlenose = n_B,

      true_msg_ids = list(true_draw$whistle_id),
      true_msg_files = list(true_draw$file_path),

      artificial_guiana_ids = list(G_draw$whistle_id),
      artificial_guiana_files = list(G_draw$file_path),

      artificial_bottlenose_ids = list(B_draw$whistle_id),
      artificial_bottlenose_files = list(B_draw$file_path),

      artificial_ids = list(artificial_draw$whistle_id),
      artificial_files = list(artificial_draw$file_path),
      artificial_source_species = list(
        artificial_draw$artificial_source_species
      )
    )
  }

  all_draws[[rep_i]] <- bind_rows(rep_draws)

  if (rep_i %% 10 == 0 || rep_i == 1 || rep_i == n_reps) {
  }
}

ratio_draws <- bind_rows(all_draws)


# VALIDATE THE MANIFEST

validation <- ratio_draws %>%
  transmute(
    draw_id,
    replicate,
    requested_guiana_percent,
    realized_guiana_percent,
    n_total,
    n_guiana,
    n_bottlenose,

    true_n = map_int(true_msg_ids, length),
    artificial_n = map_int(artificial_ids, length),
    artificial_G_n = map_int(artificial_guiana_ids, length),
    artificial_B_n = map_int(artificial_bottlenose_ids, length),

    true_unique_n = map_int(true_msg_ids, ~ n_distinct(.x)),
    artificial_unique_n = map_int(artificial_ids, ~ n_distinct(.x)),

    true_ok =
      true_n == n_total &
      true_unique_n == n_total,

    artificial_ok =
      artificial_n == n_total &
      artificial_G_n == n_guiana &
      artificial_B_n == n_bottlenose &
      artificial_unique_n == n_total
  )

bad_validation <- validation %>%
  filter(!true_ok | !artificial_ok)

if (nrow(bad_validation) > 0) {
  stop(
    "Sampling manifest failed validation: ",
    nrow(bad_validation),
    " invalid draws."
  )
}


# CHECK THAT TRUE MSG IS IDENTICAL ACROSS RATIOS WITHIN REPLICATE

true_consistency <- ratio_draws %>%
  group_by(replicate) %>%
  summarise(
    n_distinct_true_draws = n_distinct(
      map_chr(
        true_msg_ids,
        ~ paste(sort(.x), collapse = "|")
      )
    ),
    .groups = "drop"
  )

if (any(true_consistency$n_distinct_true_draws != 1)) {
  stop(
    "True MSG draw changed across ratios within at least one replicate."
  )
}


# SAVE COMPACT MASTER OBJECT
#
# THIS is the file all downstream analyses should read.

master_object <- list(

  config = list(
    contour_root = contour_root,
    created = as.character(Sys.time()),
    ratio_step = ratio_step,
    n_reps = n_reps,
    base_seed = base_seed,
    draw_size = draw_size,
    sampling_with_replacement = FALSE,
    nested_ratios_within_replicate = TRUE,
    same_true_MSG_draw_across_ratios_within_replicate = TRUE
  ),

  source_index = source_index,
  pool_summary = pool_summary,
  ratio_lookup = ratio_lookup,
  draws = ratio_draws
)

saveRDS(
  master_object,
  file.path(out_dir, "COMMON_ratio_sweep_manifest.rds")
)

