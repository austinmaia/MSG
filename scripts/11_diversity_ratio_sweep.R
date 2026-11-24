# Evaluate fixed-sample and coverage-standardized Hill diversity across the mixture continuum.

library(tidyverse)
library(data.table)
library(janitor)
library(iNEXT)


# PATHS

project_root <-
  "InsertYourFilePathHere"

common_file <- file.path(
  project_root,
  "results",
  "ratio_sweep_common",
  "COMMON_ratio_sweep_manifest.rds"
)

artwarp_file <- file.path(
  project_root,
  "data",
  "msg_full_it_167.csv"
)

out_dir <- file.path(
  project_root,
  "results",
  "diversity_ratio_sweep"
)

dir.create(
  out_dir,
  recursive = TRUE,
  showWarnings = FALSE
)


# SETTINGS

target_coverage <- 0.842

ref_pooled <- 57.52635747682624
ref_equal  <- 58.54060928932243
ref_median <- 60.35140424987509

ref_low  <- min(ref_pooled, ref_equal, ref_median)
ref_high <- max(ref_pooled, ref_equal, ref_median)

multivariate_optimum <- 68


# LOAD COMMON DESIGN

common <- readRDS(common_file)

n_reps <- common$config$n_reps
base_seed <- common$config$base_seed

# Keep the exact requested ratio grid from the common generator.
requested_ratios <- common$ratio_lookup %>%
  pull(requested_guiana_percent) %>%
  unique() %>%
  sort()


# LOAD ARTWARP TABLE

art <- data.table::fread(
  artwarp_file,
  data.table = FALSE
) %>%
  janitor::clean_names()


required_cols <- c(
  "name",
  "group",
  "category"
)

missing_cols <- setdiff(
  required_cols,
  names(art)
)

if (length(missing_cols) > 0) {
  stop(
    "Missing required ARTwarp columns: ",
    paste(missing_cols, collapse = ", ")
  )
}


art <- art %>%
  transmute(
    name = as.character(name),
    group = str_to_lower(as.character(group)),
    category = as.character(category)
  ) %>%
  filter(
    !is.na(name),
    name != "",
    !is.na(category),
    category != ""
  ) %>%
  arrange(
    group,
    name
  ) %>%
  mutate(
    artwarp_row_id = row_number()
  )


duplicate_names <- art %>%
  count(name, name = "n_rows") %>%
  filter(n_rows > 1)

if (nrow(duplicate_names) > 0) {
  stop(
    "Duplicate whistle names found in msg_full_it_167.csv."
  )
}


unexpected_groups <- setdiff(
  unique(art$group),
  c("sg", "tt", "msg")
)

if (length(unexpected_groups) > 0) {
  stop(
    "Unexpected ARTwarp Group values: ",
    paste(unexpected_groups, collapse = ", ")
  )
}


# REAL SOURCE POOLS

G_pool <- art %>%
  filter(group == "sg")

B_pool <- art %>%
  filter(group == "tt")

true_pool <- art %>%
  filter(group == "msg")


pool_summary <- tibble(
  source_pool = c(
    "Guiana SSG",
    "Bottlenose SSG",
    "True MSG"
  ),
  n_available = c(
    nrow(G_pool),
    nrow(B_pool),
    nrow(true_pool)
  )
)


# Largest sample that permits 0% and 100% endpoints WITHOUT replacement.
draw_size <- min(
  nrow(G_pool),
  nrow(B_pool),
  nrow(true_pool)
)


pool_summary <- pool_summary %>%
  mutate(
    final_draw_size = draw_size,
    sufficient = n_available >= draw_size
  )




# REBUILD COMMON RATIO LOOKUP FOR DIVERSITY N
#
# Same REQUESTED ratios as the common generator; integer counts are recalculated
# for the ARTwarp-specific draw size.

ratio_lookup <- tibble(
  requested_guiana_percent = requested_ratios
) %>%
  mutate(
    n_guiana = as.integer(
      round(
        draw_size *
          requested_guiana_percent /
          100
      )
    ),
    n_guiana = pmin(
      draw_size,
      pmax(0L, n_guiana)
    ),
    n_bottlenose = draw_size - n_guiana,
    realized_guiana_percent =
      100 * n_guiana / draw_size,
    realized_bottlenose_percent =
      100 - realized_guiana_percent
  ) %>%
  arrange(
    requested_guiana_percent
  )



# HELPERS

make_abundance <- function(categories) {

  as.numeric(
    sort(
      table(categories),
      decreasing = TRUE
    )
  )
}


empirical_hill <- function(categories) {

  counts <- as.numeric(
    table(categories)
  )

  p <- counts / sum(counts)

  c(
    q0 = length(counts),
    q1 = exp(-sum(p * log(p))),
    q2 = 1 / sum(p^2)
  )
}


hill_long <- function(h, prefix) {

  tibble(
    order_q = c(0, 1, 2),
    !!paste0(prefix, "_qd") := as.numeric(
      h[c("q0", "q1", "q2")]
    )
  )
}


# RUN MONTE CARLO SWEEP

coverage_results <- vector(
  "list",
  n_reps
)

empirical_results <- vector(
  "list",
  n_reps
)

failed_reps <- list()



for (rep_i in seq_len(n_reps)) {

  # Same logical ordering as other ratio sweeps:
  # Guiana pool, bottlenose pool, true MSG pool.
  set.seed(
    base_seed + rep_i
  )


  G_order <- sample(
    G_pool$artwarp_row_id,
    size = nrow(G_pool),
    replace = FALSE
  )

  B_order <- sample(
    B_pool$artwarp_row_id,
    size = nrow(B_pool),
    replace = FALSE
  )

  true_order <- sample(
    true_pool$artwarp_row_id,
    size = nrow(true_pool),
    replace = FALSE
  )


  true_ids <- true_order[
    seq_len(draw_size)
  ]


  true_categories <- true_pool %>%
    filter(
      artwarp_row_id %in% true_ids
    ) %>%
    arrange(
      match(
        artwarp_row_id,
        true_ids
      )
    ) %>%
    pull(category)


  if (length(true_categories) != draw_size) {
    stop(
      "True MSG draw-size error in replicate ",
      rep_i
    )
  }


  artificial_categories <- vector(
    "list",
    nrow(ratio_lookup)
  )


  for (j in seq_len(nrow(ratio_lookup))) {

    rr <- ratio_lookup[j, ]

    n_G <- rr$n_guiana
    n_B <- rr$n_bottlenose


    G_ids <- if (n_G > 0) {
      G_order[seq_len(n_G)]
    } else {
      integer(0)
    }


    B_ids <- if (n_B > 0) {
      B_order[seq_len(n_B)]
    } else {
      integer(0)
    }


    G_cats <- if (length(G_ids) > 0) {
      G_pool %>%
        filter(
          artwarp_row_id %in% G_ids
        ) %>%
        arrange(
          match(
            artwarp_row_id,
            G_ids
          )
        ) %>%
        pull(category)
    } else {
      character(0)
    }


    B_cats <- if (length(B_ids) > 0) {
      B_pool %>%
        filter(
          artwarp_row_id %in% B_ids
        ) %>%
        arrange(
          match(
            artwarp_row_id,
            B_ids
          )
        ) %>%
        pull(category)
    } else {
      character(0)
    }


    artificial_categories[[j]] <- c(
      G_cats,
      B_cats
    )
  }


  if (
    any(
      map_int(
        artificial_categories,
        length
      ) != draw_size
    )
  ) {
    stop(
      "Artificial draw-size error in replicate ",
      rep_i
    )
  }


  # A. FIXED-N EMPIRICAL HILL NUMBERS

  true_emp <- empirical_hill(
    true_categories
  )


  emp_rep <- map_dfr(
    seq_along(
      artificial_categories
    ),
    function(j) {

      art_emp <- empirical_hill(
        artificial_categories[[j]]
      )

      rr <- ratio_lookup[j, ]

      tibble(
        replicate = rep_i,
        ratio_index = j,
        requested_guiana_percent =
          rr$requested_guiana_percent,
        realized_guiana_percent =
          rr$realized_guiana_percent,
        realized_bottlenose_percent =
          rr$realized_bottlenose_percent,
        n_guiana =
          rr$n_guiana,
        n_bottlenose =
          rr$n_bottlenose,
        order_q =
          c(0, 1, 2),
        true_qd =
          as.numeric(
            true_emp[c("q0", "q1", "q2")]
          ),
        artificial_qd =
          as.numeric(
            art_emp[c("q0", "q1", "q2")]
          )
      ) %>%
        mutate(
          diversity_difference =
            artificial_qd -
            true_qd,
          abs_diversity_difference =
            abs(
              diversity_difference
            ),
          artificial_true_ratio =
            artificial_qd /
            true_qd,
          hill_metric =
            case_when(
              order_q == 0 ~
                "q = 0: Richness",
              order_q == 1 ~
                "q = 1: Shannon",
              order_q == 2 ~
                "q = 2: Simpson"
            )
        )
    }
  )


  empirical_results[[rep_i]] <- emp_rep


  # B. COVERAGE-STANDARDIZED HILL NUMBERS

  artificial_names <- sprintf(
    "ART_%03d",
    seq_len(
      nrow(ratio_lookup)
    )
  )


  abundance_list <- c(
    setNames(
      list(
        make_abundance(
          true_categories
        )
      ),
      "TRUE_MSG"
    ),
    setNames(
      map(
        artificial_categories,
        make_abundance
      ),
      artificial_names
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

      failed_reps[[length(failed_reps) + 1]] <<-
        tibble(
          replicate = rep_i,
          error = conditionMessage(e)
        )

      NULL
    }
  )


  if (!is.null(est)) {

    est_tbl <- as_tibble(est)

    names(est_tbl) <- janitor::make_clean_names(
      names(est_tbl)
    )


    if (
      "q_d" %in% names(est_tbl) &&
      !"qd" %in% names(est_tbl)
    ) {
      est_tbl <- est_tbl %>%
        rename(
          qd = q_d
        )
    }


    if (
      "q_d_lcl" %in% names(est_tbl) &&
      !"qd_lcl" %in% names(est_tbl)
    ) {
      est_tbl <- est_tbl %>%
        rename(
          qd_lcl = q_d_lcl
        )
    }


    if (
      "q_d_ucl" %in% names(est_tbl) &&
      !"qd_ucl" %in% names(est_tbl)
    ) {
      est_tbl <- est_tbl %>%
        rename(
          qd_ucl = q_d_ucl
        )
    }


    required_est_cols <- c(
      "assemblage",
      "order_q",
      "qd",
      "m",
      "method",
      "sc"
    )


    if (
      !all(
        required_est_cols %in%
          names(est_tbl)
      )
    ) {
      stop(
        "Unexpected iNEXT output columns: ",
        paste(
          names(est_tbl),
          collapse = ", "
        )
      )
    }


    true_est <- est_tbl %>%
      filter(
        assemblage == "TRUE_MSG"
      ) %>%
      select(
        order_q,
        true_qd = qd,
        true_m = m,
        true_method = method,
        true_sc = sc
      )


    art_est <- est_tbl %>%
      filter(
        str_detect(
          assemblage,
          "^ART_"
        )
      ) %>%
      mutate(
        ratio_index =
          as.integer(
            str_remove(
              assemblage,
              "^ART_"
            )
          )
      ) %>%
      left_join(
        ratio_lookup %>%
          mutate(
            ratio_index =
              row_number()
          ),
        by = "ratio_index"
      ) %>%
      left_join(
        true_est,
        by = "order_q"
      ) %>%
      mutate(
        replicate = rep_i,
        artificial_qd = qd,
        artificial_m = m,
        artificial_method = method,
        extrapolation_factor =
          artificial_m /
          draw_size,
        true_extrapolation_factor =
          true_m /
          draw_size,
        diversity_difference =
          artificial_qd -
          true_qd,
        abs_diversity_difference =
          abs(
            diversity_difference
          ),
        artificial_true_ratio =
          artificial_qd /
          true_qd,
        hill_metric =
          case_when(
            order_q == 0 ~
              "q = 0: Richness",
            order_q == 1 ~
              "q = 1: Shannon",
            order_q == 2 ~
              "q = 2: Simpson"
          )
      )


    coverage_results[[rep_i]] <- art_est
  }


  if (
    rep_i == 1 ||
    rep_i %% 10 == 0 ||
    rep_i == n_reps
  ) {
  }
}


# COMBINE RAW RESULTS

empirical_all <- bind_rows(
  empirical_results
)

coverage_all <- bind_rows(
  coverage_results
)




if (length(failed_reps) > 0) {
} else {
}


# SUMMARY HELPER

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


summarize_sweep <- function(dat) {

  dat %>%
    group_by(
      requested_guiana_percent,
      realized_guiana_percent,
      realized_bottlenose_percent,
      n_guiana,
      n_bottlenose,
      order_q,
      hill_metric
    ) %>%
    summarise(
      n_successful_reps =
        n(),
      true_qd_median =
        median(
          true_qd,
          na.rm = TRUE
        ),
      artificial_qd_median =
        median(
          artificial_qd,
          na.rm = TRUE
        ),
      artificial_qd_lo =
        q025(
          artificial_qd
        ),
      artificial_qd_hi =
        q975(
          artificial_qd
        ),
      difference_median =
        median(
          diversity_difference,
          na.rm = TRUE
        ),
      difference_lo =
        q025(
          diversity_difference
        ),
      difference_hi =
        q975(
          diversity_difference
        ),
      abs_difference_median =
        median(
          abs_diversity_difference,
          na.rm = TRUE
        ),
      artificial_true_ratio_median =
        median(
          artificial_true_ratio,
          na.rm = TRUE
        ),
      prop_artificial_above_true =
        mean(
          diversity_difference > 0,
          na.rm = TRUE
        ),
      prop_artificial_below_true =
        mean(
          diversity_difference < 0,
          na.rm = TRUE
        ),
      .groups = "drop"
    )
}


empirical_summary <- summarize_sweep(
  empirical_all
)

coverage_summary <- summarize_sweep(
  coverage_all
)


write_csv(
  empirical_summary,
  file.path(
    out_dir,
    "05_EMPIRICAL_fixedN_ratio_sweep_summary.csv"
  )
)


write_csv(
  coverage_summary,
  file.path(
    out_dir,
    "06_COVERAGE842_ratio_sweep_summary.csv"
  )
)


# COVERAGE EXTRAPOLATION QC

coverage_qc <- coverage_all %>%
  group_by(
    requested_guiana_percent,
    realized_guiana_percent,
    order_q
  ) %>%
  summarise(
    artificial_m_median =
      median(
        artificial_m,
        na.rm = TRUE
      ),
    artificial_extrapolation_factor_median =
      median(
        extrapolation_factor,
        na.rm = TRUE
      ),
    artificial_extrapolation_factor_lo =
      q025(
        extrapolation_factor
      ),
    artificial_extrapolation_factor_hi =
      q975(
        extrapolation_factor
      ),
    true_extrapolation_factor_median =
      median(
        true_extrapolation_factor,
        na.rm = TRUE
      ),
    prop_artificial_extrapolation =
      mean(
        artificial_method ==
          "Extrapolation",
        na.rm = TRUE
      ),
    .groups = "drop"
  )



# BEST FITS

best_empirical <- empirical_summary %>%
  group_by(
    order_q,
    hill_metric
  ) %>%
  slice_min(
    abs_difference_median,
    n = 1,
    with_ties = FALSE
  ) %>%
  ungroup() %>%
  mutate(
    analysis =
      "Fixed-N empirical Hill"
  )


best_coverage <- coverage_summary %>%
  group_by(
    order_q,
    hill_metric
  ) %>%
  slice_min(
    abs_difference_median,
    n = 1,
    with_ties = FALSE
  ) %>%
  ungroup() %>%
  mutate(
    analysis =
      "84.2% coverage-standardized Hill"
  )


best_both <- bind_rows(
  best_empirical,
  best_coverage
) %>%
  select(
    analysis,
    hill_metric,
    order_q,
    requested_guiana_percent,
    realized_guiana_percent,
    realized_bottlenose_percent,
    true_qd_median,
    artificial_qd_median,
    difference_median,
    difference_lo,
    difference_hi,
    abs_difference_median
  )


write_csv(
  best_both,
  file.path(
    out_dir,
    "08_best_fitting_diversity_ratios_BOTH.csv"
  )
)


# BIOLOGICAL REFERENCE TABLES

bio_targets <- c(
  ref_pooled,
  ref_equal,
  ref_median
)


bio_empirical <- empirical_summary %>%
  filter(
    requested_guiana_percent %in%
      bio_targets
  ) %>%
  mutate(
    analysis =
      "Fixed-N empirical Hill"
  )


bio_coverage <- coverage_summary %>%
  filter(
    requested_guiana_percent %in%
      bio_targets
  ) %>%
  mutate(
    analysis =
      "84.2% coverage-standardized Hill"
  )


bio_both <- bind_rows(
  bio_empirical,
  bio_coverage
)


write_csv(
  bio_both,
  file.path(
    out_dir,
    "09_biological_reference_diversity_BOTH.csv"
  )
)
