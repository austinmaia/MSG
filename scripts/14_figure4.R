# Create the final two-panel Figure 4.

library(tidyverse)
library(patchwork)
library(scales)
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
COL_G       <- "#FD9BB5"   # Guiana / Costa Rica pink
COL_B       <- "#8ABFE1"   # Bottlenose / Costa Rica blue
COL_MSG     <- "#A497C8"   # Natural MSG lavender
COL_ACCENT  <- "#9E0087"   # Existing magenta accent
COL_PALE    <- "#DCDBEA"   # Pale lavender
COL_LINK    <- "#B6B4D4"   # Light connector
COL_DARK    <- "#4C405D"   # Dark purple-grey outline

# Composition-informed reference range
REF_LO    <- 57.52635747682624
REF_EQUAL <- 58.54060928932243
REF_HI    <- 60.35140424987509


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


save_jpg <- function(plot, filename, width, height) {

  out_file <- file.path(
    FIG_DIR,
    filename
  )

  ggsave(
    filename = out_file,
    plot = plot,
    width = width,
    height = height,
    units = "in",
    dpi = 300,
    device = "jpeg",
    bg = "white"
  )

}


# FIGURE 4


# FIGURE 4A — MULTIVARIATE ADDITIVE-MIXTURE SWEEP

mv_sweep <- read_csv(
  find_output(
    "04_multivariate_ratio_sweep_summary.csv"
  ),
  show_col_types = FALSE
) %>%

  arrange(
    requested_guiana_percent
  )


# Build short segments so the line itself grades
# bottlenose blue -> MSG lavender -> Guiana pink.
mv_segments <- mv_sweep %>%

  transmute(
    x = requested_guiana_percent,
    y = centroid_distance_median,

    xend = lead(
      requested_guiana_percent
    ),

    yend = lead(
      centroid_distance_median
    ),

    ratio_mid = (
      requested_guiana_percent +
        lead(requested_guiana_percent)
    ) / 2
  ) %>%

  filter(
    !is.na(xend)
  )


best_mv <- mv_sweep %>%

  slice_min(
    centroid_distance_median,
    n = 1,
    with_ties = FALSE
  )


p4a <- ggplot(
  mv_sweep,
  aes(
    x = requested_guiana_percent,
    y = centroid_distance_median
  )
) +

  # Zero = exact additive reconstruction
  geom_hline(
    yintercept = 0,
    linewidth = 0.55,
    color = "grey35"
  ) +

  # Composition-informed reference range
  annotate(
    "rect",
    xmin = REF_LO,
    xmax = REF_HI,
    ymin = -Inf,
    ymax = Inf,
    fill = COL_PALE,
    alpha = 0.60
  ) +

  # Equal per-capita calling reference
  geom_vline(
    xintercept = REF_EQUAL,
    linetype = "dashed",
    linewidth = 0.60,
    color = COL_ACCENT
  ) +

  # Monte Carlo uncertainty
  geom_ribbon(
    aes(
      ymin = centroid_distance_lo,
      ymax = centroid_distance_hi
    ),
    fill = COL_MSG,
    alpha = 0.18,
    color = NA
  ) +

  # Composition-gradient curve
  geom_segment(
    data = mv_segments,
    aes(
      x = x,
      y = y,
      xend = xend,
      yend = yend,
      color = ratio_mid
    ),
    inherit.aes = FALSE,
    linewidth = 1.15,
    lineend = "round"
  ) +

  scale_color_gradientn(
    colors = c(
      COL_B,
      COL_MSG,
      COL_G
    ),
    values = scales::rescale(
      c(0, 50, 100)
    ),
    limits = c(0, 100),
    guide = "none"
  ) +

  # Best-fitting ratio retained as an unlabeled landmark
  geom_point(
    data = best_mv,
    aes(
      x = requested_guiana_percent,
      y = centroid_distance_median
    ),
    inherit.aes = FALSE,
    shape = 21,
    fill = "white",
    color = COL_ACCENT,
    stroke = 1.1,
    size = 3.0
  ) +

  scale_x_continuous(
    limits = c(0, 100),
    breaks = seq(0, 100, 20),
    expand = c(0, 0)
  ) +

  scale_y_continuous(
    limits = c(
      0,
      max(
        mv_sweep$centroid_distance_hi,
        na.rm = TRUE
      ) * 1.03
    ),
    expand = expansion(
      mult = c(0, 0.03)
    )
  ) +

  labs(
    title = "A",
    x = "Guiana contribution to artificial MSG (%)",
    y = "Natural–artificial centroid distance"
  ) +

  theme_msg(
    10.5
  ) +

  theme(
    legend.position = "none"
  )


# FIGURE 4B — RANDOM FOREST SPECIES-ASSOCIATED ACOUSTIC POSITION

rf_oof <- read_csv(
  find_output(
    "02_ENCOUNTER_OOF_SSG_probabilities_AVERAGED.csv"
  ),
  show_col_types = FALSE
)


rf_msg <- read_csv(
  find_output(
    "02_ENCOUNTER_true_MSG_probabilities_ENSEMBLE.csv"
  ),
  show_col_types = FALSE
)


rf_ref <- read_csv(
  find_output(
    "04_ENCOUNTER_BALANCED_reference_ratios.csv"
  ),
  show_col_types = FALSE
) %>%

  filter(
    reference ==
      "Equal per-capita calling"
  )


natural_msg_mean <- mean(
  rf_msg$p_G,
  na.rm = TRUE
)


# Stored delta = natural - artificial
# therefore artificial = natural - delta
additive_mean <-
  natural_msg_mean -
  rf_ref$MSG_minus_artificial_mean_p_G_median


additive_lo <-
  natural_msg_mean -
  rf_ref$MSG_minus_artificial_mean_p_G_hi


additive_hi <-
  natural_msg_mean -
  rf_ref$MSG_minus_artificial_mean_p_G_lo


rf_distribution <- bind_rows(

  rf_oof %>%

    transmute(
      source = if_else(
        truth == "G",
        "Guiana\nSSG",
        "Bottlenose\nSSG"
      ),
      p_G
    ),

  rf_msg %>%

    transmute(
      source = "Natural\nMSG",
      p_G
    )

) %>%

  mutate(
    source = factor(
      source,
      levels = c(
        "Bottlenose\nSSG",
        "Natural\nMSG",
        "Guiana\nSSG"
      )
    )
  )


additive_marker <- tibble(
  source = factor(
    "Natural\nMSG",
    levels = levels(
      rf_distribution$source
    )
  ),

  estimate = additive_mean,
  lo = additive_lo,
  hi = additive_hi
)


p4b <- ggplot(
  rf_distribution,
  aes(
    x = source,
    y = p_G,
    fill = source
  )
) +

  geom_violin(
    trim = TRUE,
    scale = "width",
    alpha = 0.88,
    linewidth = 0.60,
    color = COL_DARK
  ) +

  geom_boxplot(
    width = 0.12,
    outlier.shape = NA,
    fill = "white",
    alpha = 0.92,
    linewidth = 0.50
  ) +

  # Additive expectation on Natural MSG distribution
  geom_errorbar(
    data = additive_marker,
    aes(
      x = source,
      ymin = lo,
      ymax = hi
    ),
    inherit.aes = FALSE,
    width = 0.12,
    linewidth = 0.9,
    color = COL_ACCENT
  ) +

  geom_point(
    data = additive_marker,
    aes(
      x = source,
      y = estimate
    ),
    inherit.aes = FALSE,
    shape = 18,
    size = 4.2,
    color = COL_ACCENT
  ) +

  scale_fill_manual(
    values = c(
      "Bottlenose\nSSG" = COL_B,
      "Natural\nMSG" = COL_MSG,
      "Guiana\nSSG" = COL_G
    )
  ) +

  scale_y_continuous(
    limits = c(0, 1),
    breaks = seq(0, 1, 0.2),
    expand = expansion(
      mult = c(0.01, 0.02)
    )
  ) +

  labs(
    title = "B",
    x = NULL,
    y = "Predicted Guiana probability, P(G)"
  ) +

  theme_msg(
    10.5
  ) +

  theme(
    legend.position = "none",

    axis.text.x = element_text(
      size = 10.2,
      lineheight = 0.92,
      margin = margin(t = 5)
    )
  )


# Combine Figure 4
#
# Side-by-side now that diversity has moved to Figure 5.
# Panel A gets more width because the full ratio continuum needs room.

fig4 <- wrap_elements(
  p4a
) +
  wrap_elements(
    p4b
  ) +

  plot_layout(
    widths = c(
      1.55,
      0.95
    )
  )



save_jpg(
  fig4,
  "Figure4_acoustic_structure_additive_expectation.jpg",
  width = 7.2,
  height = 4.35
)
