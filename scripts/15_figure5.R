# Create the final two-panel Figure 5.

library(tidyverse)
library(data.table)
library(janitor)
library(iNEXT)
library(patchwork)
library(grid)


# PATHS + PAPER PALETTE

project_root <-
  "InsertYourFilePathHere"

FIG_DIR <- file.path(
  ROOT,
  "results",
  "manuscript_figures"
)

dir.create(
  FIG_DIR,
  recursive = TRUE,
  showWarnings = FALSE
)

# Existing manuscript palette
COL_G      <- "#FD9BB5"   # Guiana
COL_B      <- "#8ABFE1"   # Bottlenose
COL_MSG    <- "#A497C8"   # Natural MSG
COL_ACCENT <- "#9E0087"   # Additive expectation / reference
COL_PALE   <- "#DCDBEA"

TARGET_COVERAGE <- 0.842

# Equal per-capita calling reference
REF_EQUAL <- 58.54060928932243


# HELPERS

theme_msg <- function(base_size = 10.5) {

  theme_classic(base_size = base_size) +

    theme(
      axis.title = element_text(
        size = base_size + 0.8,
        margin = margin(t = 7, r = 7, b = 7, l = 7)
      ),

      axis.text = element_text(
        size = base_size
      ),

      axis.line = element_line(
        linewidth = 0.55
      ),

      axis.ticks = element_line(
        linewidth = 0.45
      ),

      strip.background = element_blank(),

      strip.text = element_text(
        face = "bold",
        size = base_size
      ),

      plot.title = element_text(
        face = "bold",
        size = base_size + 2.5,
        hjust = 0,
        margin = margin(b = 4)
      ),

      plot.margin = margin(
        t = 8,
        r = 10,
        b = 10,
        l = 10
      )
    )
}


find_output <- function(filename) {

  hits <- list.files(
    ROOT,
    recursive = TRUE,
    full.names = TRUE,
    include.dirs = FALSE
  )

  hits <- hits[
    basename(hits) == filename
  ]

  if (length(hits) == 0) {

    stop(
      "\nCould not find:\n  ",
      filename,
      "\nunder:\n  ",
      ROOT,
      "\n"
    )
  }

  if (length(hits) > 1) {

    info <- file.info(hits)

    hit <- hits[
      which.max(info$mtime)
    ]

    return(hit)
  }

  hits[[1]]
}


make_abundance <- function(categories) {

  as.numeric(
    sort(
      table(categories),
      decreasing = TRUE
    )
  )
}


# LOAD ARTWARP TABLE
#
# fread() is used instead of read_csv() because this very wide ARTwarp export
# can generate harmless readr parsing warnings.

ARTWARP_FILE <- file.path(
  ROOT,
  "data",
  "msg_full_it_167.csv"
)


art <- data.table::fread(
  ARTWARP_FILE,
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
    paste(
      missing_cols,
      collapse = ", "
    )
  )
}


# Keep every valid ARTwarp row.
# Repeated names/recordings are intentionally retained.
art <- art %>%

  transmute(
    name =
      as.character(name),

    group =
      str_to_lower(
        str_trim(
          as.character(group)
        )
      ),

    category =
      as.character(category)
  ) %>%

  filter(
    !is.na(group),
    group != "",
    !is.na(category),
    category != ""
  )



# MAP OBSERVED COSTA RICA GROUPS DIRECTLY FROM `group`
#
# sg  = Guiana SSG
# tt  = Bottlenose SSG
# msg = Natural MSG

unexpected_groups <- setdiff(
  unique(art$group),
  c(
    "sg",
    "tt",
    "msg"
  )
)


if (length(unexpected_groups) > 0) {

  warning(
    "Unexpected group values found and excluded from Panel A: ",
    paste(
      unexpected_groups,
      collapse = ", "
    )
  )
}


art_obs <- art %>%

  filter(
    group %in%
      c(
        "sg",
        "tt",
        "msg"
      )
  ) %>%

  mutate(
    source_group =
      recode(
        group,
        "tt"  = "Bottlenose SSG",
        "msg" = "Natural MSG",
        "sg"  = "Guiana SSG"
      ),

    source_group =
      factor(
        source_group,
        levels = c(
          "Bottlenose SSG",
          "Natural MSG",
          "Guiana SSG"
        )
      )
  )


pool_sizes <- art_obs %>%

  count(
    source_group,
    name = "n_whistles"
  )




if (
  nrow(pool_sizes) != 3 ||
  any(pool_sizes$n_whistles == 0)
) {

  stop(
    "One or more observed Costa Rica ARTwarp pools are empty."
  )
}


# BUILD ABUNDANCE VECTORS

abundance_list <- list(

  "Bottlenose SSG" =
    make_abundance(
      art_obs$category[
        art_obs$source_group ==
          "Bottlenose SSG"
      ]
    ),

  "Natural MSG" =
    make_abundance(
      art_obs$category[
        art_obs$source_group ==
          "Natural MSG"
      ]
    ),

  "Guiana SSG" =
    make_abundance(
      art_obs$category[
        art_obs$source_group ==
          "Guiana SSG"
      ]
    )
)



# RUN iNEXT

set.seed(
  123
)


inext_obs <- iNEXT::iNEXT(
  abundance_list,
  q = c(
    0,
    1,
    2
  ),
  datatype = "abundance",
  nboot = 100,
  conf = 0.95
)


# PANEL A — COVERAGE-BASED iNEXT CURVES
#
# We plot the iNEXT output manually rather than using ggiNEXT() directly.
# This preserves the familiar iNEXT rarefaction/extrapolation curves but gives
# us complete control over the legend, so color + shape appear ONCE in a single
# clean assemblage legend.
#
# Expected iNEXT columns after clean_names():
#   assemblage, order_q, method, q_d, q_d_lcl, q_d_ucl, sc

curve_dat <- as_tibble(
  inext_obs$iNextEst$coverage_based
) %>%
  janitor::clean_names()



required_curve_cols <- c(
  "assemblage",
  "order_q",
  "method",
  "q_d",
  "sc"
)


missing_curve_cols <- setdiff(
  required_curve_cols,
  names(curve_dat)
)


if (length(missing_curve_cols) > 0) {

  stop(
    "Unexpected iNEXT curve output. Missing: ",
    paste(
      missing_curve_cols,
      collapse = ", "
    )
  )
}


# Confidence-interval columns are present in standard iNEXT output.
has_ci <- all(
  c(
    "q_d_lcl",
    "q_d_ucl"
  ) %in%
    names(curve_dat)
)


curve_dat <- curve_dat %>%

  mutate(
    Assemblage =
      factor(
        assemblage,
        levels = c(
          "Bottlenose SSG",
          "Natural MSG",
          "Guiana SSG"
        )
      ),

    Method =
      factor(
        method,
        levels = c(
          "Rarefaction",
          "Extrapolation",
          "Observed"
        )
      ),

    Order.q =
      factor(
        order_q,
        levels = c(
          0,
          1,
          2
        ),
        labels = c(
          "q = 0",
          "q = 1",
          "q = 2"
        )
      )
  )


# Lines/ribbons exclude the single observed point.
curve_lines <- curve_dat %>%

  filter(
    Method %in%
      c(
        "Rarefaction",
        "Extrapolation"
      )
  )


observed_points <- curve_dat %>%

  filter(
    Method ==
      "Observed"
  )


# Species/context-specific shapes used consistently in the single legend.
SHAPE_B   <- 16   # circle
SHAPE_MSG <- 15   # square
SHAPE_G   <- 17   # triangle


p5a <- ggplot(
  curve_lines,
  aes(
    x = sc,
    y = q_d,
    group = interaction(
      Assemblage,
      Method
    )
  )
)


# Confidence ribbon, if available.
if (has_ci) {

  p5a <- p5a +

    geom_ribbon(
      aes(
        ymin = q_d_lcl,
        ymax = q_d_ucl,
        fill = Assemblage,
        group = interaction(
          Assemblage,
          Method
        )
      ),
      alpha = 0.14,
      color = NA,
      show.legend = FALSE
    )
}


p5a <- p5a +

  geom_line(
    aes(
      color = Assemblage,
      linetype = Method
    ),
    linewidth = 1.05,
    alpha = 0.95
  ) +

  geom_point(
    data = observed_points,
    aes(
      x = sc,
      y = q_d,
      color = Assemblage,
      shape = Assemblage
    ),
    inherit.aes = FALSE,
    size = 3.3,
    stroke = 0.85
  ) +

  # 84.2% coverage standardization used in the manuscript.
  geom_vline(
    xintercept = TARGET_COVERAGE,
    linetype = "dashed",
    linewidth = 0.6,
    color = COL_ACCENT
  ) +

  facet_wrap(
    ~ Order.q,
    nrow = 1,
    scales = "free_y"
  ) +

  scale_color_manual(
    values = c(
      "Bottlenose SSG" = COL_B,
      "Natural MSG" = COL_MSG,
      "Guiana SSG" = COL_G
    ),
    breaks = c(
      "Bottlenose SSG",
      "Natural MSG",
      "Guiana SSG"
    ),
    name = NULL
  ) +

  scale_fill_manual(
    values = c(
      "Bottlenose SSG" = COL_B,
      "Natural MSG" = COL_MSG,
      "Guiana SSG" = COL_G
    ),
    guide = "none"
  ) +

  scale_shape_manual(
    values = c(
      "Bottlenose SSG" = SHAPE_B,
      "Natural MSG" = SHAPE_MSG,
      "Guiana SSG" = SHAPE_G
    ),
    breaks = c(
      "Bottlenose SSG",
      "Natural MSG",
      "Guiana SSG"
    ),
    name = NULL
  ) +

  scale_linetype_manual(
    values = c(
      "Rarefaction" = "solid",
      "Extrapolation" = "dashed"
    ),
    guide = "none"
  ) +

  labs(
    title = "A",
    x = "Sample coverage",
    y = "Hill diversity"
  ) +

  # Keep ONE legend only. The color guide is overridden to show both
  # the paper color and the corresponding group shape.
  guides(
    color = guide_legend(
      nrow = 1,
      byrow = TRUE,
      override.aes = list(
        shape = c(
          SHAPE_B,
          SHAPE_MSG,
          SHAPE_G
        ),
        linetype = c(
          "solid",
          "solid",
          "solid"
        ),
        linewidth = 1.05,
        size = 3.2,
        alpha = 1
      )
    ),
    shape = "none"
  ) +

  theme_msg(
    10
  ) +

  theme(
    legend.position = "bottom",

    legend.text = element_text(
      size = 9
    ),

    legend.key.width = unit(
      1.05,
      "cm"
    ),

    legend.spacing.x = unit(
      0.18,
      "cm"
    ),

    legend.margin = margin(
      t = 2,
      r = 0,
      b = 0,
      l = 0
    )
  )


# PANEL B — NATURAL MSG VS ADDITIVE EXPECTATION DIVERSITY PROFILE

div_ref_all <- read_csv(
  find_output(
    "09_biological_reference_diversity_BOTH.csv"
  ),
  show_col_types = FALSE
)


div_ref <- div_ref_all %>%

  filter(
    analysis ==
      "84.2% coverage-standardized Hill",

    abs(
      requested_guiana_percent -
        REF_EQUAL
    ) <
      1e-6
  ) %>%

  mutate(
    order_q =
      as.numeric(
        order_q
      )
  ) %>%

  arrange(
    order_q
  )


if (nrow(div_ref) != 3) {

  stop(
    "Expected exactly three Hill-order rows at the equal-calling reference."
  )
}


profile_dat <- bind_rows(

  div_ref %>%

    transmute(
      order_q,
      source =
        "Natural MSG",
      estimate =
        true_qd_median,
      lo =
        true_qd_median,
      hi =
        true_qd_median
    ),

  div_ref %>%

    transmute(
      order_q,
      source =
        "Additive expectation",
      estimate =
        artificial_qd_median,
      lo =
        artificial_qd_lo,
      hi =
        artificial_qd_hi
    )

) %>%

  mutate(
    source =
      factor(
        source,
        levels = c(
          "Natural MSG",
          "Additive expectation"
        )
      )
  )


p5b <- ggplot(
  profile_dat,
  aes(
    x = order_q,
    y = estimate,
    color = source,
    shape = source,
    group = source
  )
) +

  geom_line(
    linewidth = 1.2,
    alpha = 0.90
  ) +

  geom_errorbar(
    data =
      profile_dat %>%
      filter(
        source ==
          "Additive expectation"
      ),
    aes(
      ymin = lo,
      ymax = hi
    ),
    width = 0.07,
    linewidth = 0.85,
    color = COL_ACCENT
  ) +

  geom_point(
    size = 4.1,
    stroke = 0.9
  ) +

  scale_color_manual(
    values = c(
      "Natural MSG" = COL_MSG,
      "Additive expectation" = COL_ACCENT
    )
  ) +

  scale_shape_manual(
    values = c(
      "Natural MSG" = 16,
      "Additive expectation" = 18
    )
  ) +

  scale_x_continuous(
    breaks = c(
      0,
      1,
      2
    ),
    labels = c(
      "q = 0\nRichness",
      "q = 1\nShannon",
      "q = 2\nSimpson"
    ),
    limits = c(
      -0.12,
      2.12
    )
  ) +

  labs(
    title = "B",
    x = NULL,
    y = "Hill diversity",
    color = NULL,
    shape = NULL
  ) +

  theme_msg(
    10.5
  ) +

  theme(
    legend.position = "bottom",

    legend.text = element_text(
      size = 9.2
    ),

    legend.key.width = unit(
      0.9,
      "cm"
    ),

    legend.margin = margin(
      t = 3,
      r = 0,
      b = 0,
      l = 0
    ),

    axis.text.x = element_text(
      lineheight = 0.92,
      margin = margin(
        t = 5
      )
    )
  )


# COMBINE

fig5 <- wrap_elements(
  p5a
) /
  wrap_elements(
    p5b
  ) +

  plot_layout(
    heights = c(
      1.18,
      0.82
    )
  )



# SAVE — 300 dpi JPG ONLY

out_file <- file.path(
  FIG_DIR,
  "Figure5_iNEXT_and_diversity_profile.jpg"
)


ggsave(
  filename = out_file,
  plot = fig5,
  width = 7.2,
  height = 6.9,
  units = "in",
  dpi = 300,
  device = "jpeg",
  bg = "white"
)
