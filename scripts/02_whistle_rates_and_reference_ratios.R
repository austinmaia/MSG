# Calculate recording-effort-standardized whistle rates and MSG reference ratios.

library(tidyverse)
library(lubridate)


# PATHS

project_root <-
  "InsertYourFilePathHere"

output_dir <- file.path(
  project_root,
  "results",
  "reviewer_sighting_counts"
)


# From the contour -> sighting reconstruction
sighting_counts_file <-
  file.path(
    output_dir,
    "07_analysis_whistle_counts_by_sighting.csv"
  )


# From the WAV-index script
wav_index_file <-
  file.path(
    output_dir,
    "WAV_recording_index_with_durations.csv"
  )


# From the earlier database-collapse step
database_file <-
  file.path(
    output_dir,
    "09_database_sightings_collapsed.csv"
  )


# Check files exist
needed_files <- c(
  sighting_counts_file,
  wav_index_file,
  database_file
)

missing_files <- needed_files[
  !file.exists(needed_files)
]

if (length(missing_files) > 0) {

  stop(
    paste0(
      "Missing required file(s):\n",
      paste(
        missing_files,
        collapse = "\n"
      )
    )
  )
}


# READ INPUTS

sightings <- read_csv(
  sighting_counts_file,
  show_col_types = FALSE
) %>%

  mutate(
    date = as.Date(date)
  )


wav <- read_csv(
  wav_index_file,
  show_col_types = FALSE
)


db <- read_csv(
  database_file,
  show_col_types = FALSE
) %>%

  mutate(
    date = as.Date(date)
  )


# CLEAN WAV INDEX
#
# The initial WAV-index parser worked well for filenames like:
#
#   240229_0052.wav
#
# but many older 2023 files are named:
#
#   T0000005.wav
#
# and therefore did not get a date from the filename itself.
#
# Here we recover date from the DIRECTORY PATH instead.
#
# We also construct an acoustic_id matching the contour/sighting table.


# Extract Manzanillo recording date from directory path

date_from_path <- function(path) {

  pieces <- str_split(
    path,
    "[/\\\\]"
  )[[1]]


  # Format: YYYY-MM-DD
  # e.g. 2023-03-03

  hit1 <- pieces[
    str_detect(
      pieces,
      "^20\\d{2}-\\d{1,2}-\\d{1,2}$"
    )
  ]

  if (length(hit1) > 0) {

    return(
      suppressWarnings(
        ymd(
          hit1[1],
          quiet = TRUE
        )
      )
    )
  }


  # Format: DD-MM-YYYY
  # e.g. 8-10-2024

  hit2 <- pieces[
    str_detect(
      pieces,
      "^\\d{1,2}-\\d{1,2}-20\\d{2}$"
    )
  ]

  if (length(hit2) > 0) {

    return(
      suppressWarnings(
        dmy(
          hit2[1],
          quiet = TRUE
        )
      )
    )
  }


  as.Date(NA)
}


# Parse the acoustic-file ID

get_acoustic_id <- function(wav_name) {

  stem <-
    tools::file_path_sans_ext(
      basename(
        wav_name
      )
    )


  # Standard 2024 format
  #
  # 240303_0058.wav
  if (
    str_detect(
      stem,
      "^\\d{6}_\\d+$"
    )
  ) {

    return(stem)
  }


  # Older T-file format
  #
  # T0000005.wav
  # T0000005_note001.wav
  #
  # Both become:
  #
  # T0000005

  m <- str_match(
    stem,
    regex(
      "^(T\\d+)(?:_note\\d+)?$",
      ignore_case = TRUE
    )
  )

  if (!is.na(m[1, 2])) {

    return(
      str_to_upper(
        m[1, 2]
      )
    )
  }


  NA_character_
}


wav_clean <- wav %>%

  mutate(

    path_date =
      map_vec(
        wav_path,
        date_from_path,
        .ptype = as.Date(NA)
      ),

    acoustic_id =
      map_chr(
        wav_name,
        get_acoustic_id
      ),

    is_note_copy =
      str_detect(
        wav_stem,
        regex(
          "_note",
          ignore_case = TRUE
        )
      ),

    # Restrict this exercise to the three actual Manzanillo datasets
    manzanillo_dataset =
      case_when(

        str_detect(
          wav_path,
          "/manzanillo_2023/"
        ) ~
          "2023",

        str_detect(
          wav_path,
          "/Manzanillo 2024/"
        ) ~
          "2024_March",

        str_detect(
          wav_path,
          "/Manzanillo_Oct2024/"
        ) ~
          "2024_October",

        TRUE ~
          NA_character_
      )
  ) %>%

  filter(
    !is.na(manzanillo_dataset),
    !is.na(path_date),
    !is.na(acoustic_id),
    !is.na(duration_min)
  )


# EXPAND SIGHTING ACOUSTIC-FILE LISTS
#
# A sighting can contain:
#
#   240303_0058; 240303_0059; 240303_0060
#
# Convert those to one row per source recording.

sighting_audio_files <- sightings %>%

  separate_rows(
    acoustic_files,
    sep = ";"
  ) %>%

  mutate(

    acoustic_id =
      str_trim(
        acoustic_files
      )

  ) %>%

  select(
    analysis_context,
    date,
    group_number,
    n_whistles,
    acoustic_id
  )


# MATCH REQUIRED RECORDINGS TO WAV FILES

wav_matches_raw <- sighting_audio_files %>%

  left_join(

    wav_clean,

    by = c(
      "date" = "path_date",
      "acoustic_id"
    )
  )


# HANDLE MULTICHANNEL / DUPLICATE WAV COPIES
#
# Some older T-recordings occur as:
#
#   ch1/T0000005.wav
#   ch2/T0000005.wav
#   ch3/T0000005.wav
#   ch4/T0000005.wav
#
# These channels were recorded simultaneously.
#
# Therefore they represent ONE period of recording effort, not four.
#
# We reduce each date + acoustic ID to one duration.
#
#
# IMPORTANT QC:
# If duplicate copies have noticeably different durations, we flag them.

wav_duration_by_file <- wav_matches_raw %>%

  filter(
    !is.na(wav_path)
  ) %>%

  group_by(
    analysis_context,
    date,
    group_number,
    acoustic_id
  ) %>%

  summarise(

    n_wav_matches =
      n(),

    min_duration_min =
      min(
        duration_min,
        na.rm = TRUE
      ),

    max_duration_min =
      max(
        duration_min,
        na.rm = TRUE
      ),

    duration_range_sec =
      (
        max_duration_min -
          min_duration_min
      ) * 60,

    # Median is robust to duplicated channels and note copies.
    recording_duration_min =
      median(
        duration_min,
        na.rm = TRUE
      ),

    wav_paths =
      paste(
        wav_path,
        collapse = "; "
      ),

    .groups = "drop"
  )


# Flag duplicated copies with >1 second duration disagreement
wav_duration_qc <- wav_duration_by_file %>%

  filter(
    n_wav_matches > 1,
    duration_range_sec > 1
  )



# CHECK FOR REQUIRED RECORDINGS WITH NO WAV

missing_audio <- sighting_audio_files %>%

  anti_join(

    wav_duration_by_file,

    by = c(
      "analysis_context",
      "date",
      "group_number",
      "acoustic_id"
    )
  )



# SUM RECORDING EFFORT WITHIN EACH SIGHTING
#
# Multiple sequential source WAVs within the same sighting are summed.
#
# Example:
#
#   T0000006 = 47 min
#   T0000007 = 3.58 min
#
# gives ~50.58 min total recording effort.

sighting_effort <- wav_duration_by_file %>%

  group_by(
    analysis_context,
    date,
    group_number
  ) %>%

  summarise(

    n_audio_files_matched =
      n(),

    recording_duration_min =
      sum(
        recording_duration_min,
        na.rm = TRUE
      ),

    acoustic_files_with_duration =
      paste(
        acoustic_id,
        collapse = "; "
      ),

    .groups = "drop"
  )



# JOIN WHISTLES + RECORDING EFFORT

sighting_data <- sightings %>%

  left_join(

    sighting_effort,

    by = c(
      "analysis_context",
      "date",
      "group_number"
    )
  )


# JOIN GROUP-SIZE DATABASE
#
# Database occasionally contains duplicate Date + Group number records
# because Boat 1 and Boat 2 both used the same sighting number.
#
# Matching hierarchy:
#
#   Keep only database rows matching the acoustic context:
#        sg  -> Sotalia SSG
#        tt  -> Tursiops SSG
#        msg -> MSG
#
#   If exactly one matching row exists, use it.
#
#   If multiple matching rows exist, preferentially use BOAT 2.
#
# This retains the duplicated 2023 MSG sightings instead of dropping them.

database_candidates <- sighting_data %>%

  left_join(
    db,
    by = c(
      "date",
      "group_number"
    )
  ) %>%

  mutate(

    correct_database_type =
      case_when(

        analysis_context == "sg" ~
          group_type == "SSG" &
          species_overall == "Sotalia guianensis",

        analysis_context == "tt" ~
          group_type == "SSG" &
          species_overall == "Tursiops truncatus",

        analysis_context == "msg" ~
          group_type == "MSG",

        TRUE ~
          FALSE
      )
  ) %>%

  group_by(
    analysis_context,
    date,
    group_number
  ) %>%

  mutate(

    n_correct_database_records =
      sum(
        correct_database_type,
        na.rm = TRUE
      ),

    boat2_available =
      any(
        correct_database_type &
          boat == 2,
        na.rm = TRUE
      ),

    selected_database_row =
      case_when(

        # If there is only one biologically correct row, use it
        n_correct_database_records == 1 &
          correct_database_type ~
          TRUE,

        # If duplicates remain and Boat 2 is available, use Boat 2
        n_correct_database_records > 1 &
          boat2_available &
          correct_database_type &
          boat == 2 ~
          TRUE,

        TRUE ~
          FALSE
      )
  ) %>%

  ungroup()


# CREATE ANALYSIS DATASET

analysis_data <- database_candidates %>%

  filter(
    selected_database_row
  ) %>%

  distinct(
    analysis_context,
    date,
    group_number,
    .keep_all = TRUE
  )


# QC ANYTHING STILL UNRESOLVED

database_qc <- database_candidates %>%

  group_by(
    analysis_context,
    date,
    group_number
  ) %>%

  filter(
    !any(
      selected_database_row
    )
  ) %>%

  ungroup()


# CALCULATE BASIC RECORDING-STANDARDIZED OUTPUT
#
# Be slightly careful about terminology here.
#
# If the entire source WAV corresponds to the analyzed behavioral period,
# this can be called a whistle rate.
#
# If not, it is safer in the paper to call it:
#
#     "recording-effort-standardized whistle output"
#
# or:
#
#     "whistle yield per dolphin-minute"

analysis_data <- analysis_data %>%

  mutate(

    # Total group-level output
    whistles_per_min =
      n_whistles /
      recording_duration_min,


    # Number of dolphins represented
    n_dolphins_best =
      case_when(

        analysis_context == "sg" ~
          guiana_best,

        analysis_context == "tt" ~
          bottlenose_best,

        analysis_context == "msg" ~
          total_best,

        TRUE ~
          NA_real_
      ),


    dolphin_minutes =
      n_dolphins_best *
      recording_duration_min,


    whistles_per_dolphin_min =
      n_whistles /
      dolphin_minutes
  )


write_csv(

  analysis_data,

  file.path(
    output_dir,
    "17_sighting_whistles_group_sizes_and_effort.csv"
  )
)


# SSG ENCOUNTER-LEVEL RATES

ssg_rates <- analysis_data %>%

  filter(
    analysis_context %in%
      c(
        "sg",
        "tt"
      ),
    !is.na(recording_duration_min),
    recording_duration_min > 0,
    !is.na(n_dolphins_best),
    n_dolphins_best > 0
  ) %>%

  mutate(

    species =
      case_when(

        analysis_context == "sg" ~
          "Guiana dolphin",

        analysis_context == "tt" ~
          "Bottlenose dolphin"
      )
  )



# SUMMARIZE SSG CALLING RATES
#
# We calculate TWO useful estimates:
#
# POOLED:
#
#       total whistles / total dolphin-minutes
#
#    This is a natural estimate of expected output per dolphin-minute.
#
#
# MEDIAN ENCOUNTER RATE:
#
#       median(W_i / dolphin_minutes_i)
#
#    This prevents a few long/high-effort encounters from dominating.
#
#
# We'll carry BOTH through the MSG analysis as a sensitivity check.

ssg_summary <- ssg_rates %>%

  group_by(
    analysis_context,
    species
  ) %>%

  summarise(

    n_encounters =
      n(),

    total_whistles =
      sum(
        n_whistles
      ),

    total_recording_min =
      sum(
        recording_duration_min
      ),

    total_dolphin_minutes =
      sum(
        dolphin_minutes
      ),


    pooled_rate =
      total_whistles /
      total_dolphin_minutes,


    mean_encounter_rate =
      mean(
        whistles_per_dolphin_min
      ),


    median_encounter_rate =
      median(
        whistles_per_dolphin_min
      ),


    sd_encounter_rate =
      sd(
        whistles_per_dolphin_min
      ),


    min_encounter_rate =
      min(
        whistles_per_dolphin_min
      ),


    max_encounter_rate =
      max(
        whistles_per_dolphin_min
      ),

    .groups = "drop"
  )


write_csv(

  ssg_summary,

  file.path(
    output_dir,
    "19_SSG_whistle_rate_summary.csv"
  )
)



# EXTRACT SPECIES-SPECIFIC BASELINE RATES

r_guiana_pooled <-
  ssg_summary %>%
  filter(
    analysis_context == "sg"
  ) %>%
  pull(
    pooled_rate
  )


r_tt_pooled <-
  ssg_summary %>%
  filter(
    analysis_context == "tt"
  ) %>%
  pull(
    pooled_rate
  )


r_guiana_median <-
  ssg_summary %>%
  filter(
    analysis_context == "sg"
  ) %>%
  pull(
    median_encounter_rate
  )


r_tt_median <-
  ssg_summary %>%
  filter(
    analysis_context == "tt"
  ) %>%
  pull(
    median_encounter_rate
  )


# MSG EXPECTATIONS
#
# NO MSG whistle is assigned to a species.
#
# We simply ask:
#
# Given:
#
#   G_i = number of Guiana dolphins
#   T_i = number of bottlenose dolphins
#
# what species mixture WOULD be expected under various additive assumptions?

msg_expectations <- analysis_data %>%

  filter(
    analysis_context == "msg",
    !is.na(guiana_best),
    !is.na(bottlenose_best),
    !is.na(total_best),
    total_best > 0
  ) %>%

  mutate(

    # A. Equal per-capita calling
    #
    # This is the reviewer's simplest assumption.

    expected_guiana_prop_equal_rate =
      guiana_best /
      total_best,

    expected_tt_prop_equal_rate =
      bottlenose_best /
      total_best,


    # B. SSG-rate adjusted: pooled estimate

    expected_guiana_output_pooled =
      guiana_best *
      r_guiana_pooled,

    expected_tt_output_pooled =
      bottlenose_best *
      r_tt_pooled,


    expected_guiana_prop_pooled =
      expected_guiana_output_pooled /
      (
        expected_guiana_output_pooled +
          expected_tt_output_pooled
      ),

    expected_tt_prop_pooled =
      1 -
      expected_guiana_prop_pooled,


    # C. SSG-rate adjusted: median encounter estimate

    expected_guiana_output_median =
      guiana_best *
      r_guiana_median,

    expected_tt_output_median =
      bottlenose_best *
      r_tt_median,


    expected_guiana_prop_median =
      expected_guiana_output_median /
      (
        expected_guiana_output_median +
          expected_tt_output_median
      ),

    expected_tt_prop_median =
      1 -
      expected_guiana_prop_median,


    # D. Expected TOTAL whistles/minute under additive SSG-rate model
    #
    # This does NOT partition observed MSG whistles.

    expected_total_whistles_per_min_pooled =
      expected_guiana_output_pooled +
      expected_tt_output_pooled,


    expected_total_whistles_per_min_median =
      expected_guiana_output_median +
      expected_tt_output_median,


    # Observed MSG total output, species unknown
    observed_msg_whistles_per_min =
      n_whistles /
      recording_duration_min,


    # Ratio of observed total output to additive prediction
    observed_expected_ratio_pooled =
      observed_msg_whistles_per_min /
      expected_total_whistles_per_min_pooled,


    observed_expected_ratio_median =
      observed_msg_whistles_per_min /
      expected_total_whistles_per_min_median
  )


write_csv(

  msg_expectations,

  file.path(
    output_dir,
    "20_MSG_expected_additive_ratios_by_sighting.csv"
  )
)


# SUMMARIZE MSG EXPECTED RATIOS
#
# Since individual MSGs have different species composition, there isn't
# necessarily ONE biologically correct additive ratio.
#
# We therefore report the distribution across encounters.
#
# We also calculate a whistle-effort-weighted mean because encounters
# contributed different numbers of whistles to the repertoire dataset.

msg_ratio_summary <- msg_expectations %>%

  summarise(

    n_msg_encounters =
      n(),


    # Equal calling assumption

    mean_guiana_prop_equal_rate =
      mean(
        expected_guiana_prop_equal_rate
      ),

    median_guiana_prop_equal_rate =
      median(
        expected_guiana_prop_equal_rate
      ),

    min_guiana_prop_equal_rate =
      min(
        expected_guiana_prop_equal_rate
      ),

    max_guiana_prop_equal_rate =
      max(
        expected_guiana_prop_equal_rate
      ),


    whistle_weighted_guiana_prop_equal_rate =
      weighted.mean(
        expected_guiana_prop_equal_rate,
        w = n_whistles
      ),


    # Pooled SSG rate adjustment

    mean_guiana_prop_pooled =
      mean(
        expected_guiana_prop_pooled
      ),

    median_guiana_prop_pooled =
      median(
        expected_guiana_prop_pooled
      ),

    min_guiana_prop_pooled =
      min(
        expected_guiana_prop_pooled
      ),

    max_guiana_prop_pooled =
      max(
        expected_guiana_prop_pooled
      ),


    whistle_weighted_guiana_prop_pooled =
      weighted.mean(
        expected_guiana_prop_pooled,
        w = n_whistles
      ),


    # Median-SSG-rate adjustment

    mean_guiana_prop_median =
      mean(
        expected_guiana_prop_median
      ),

    median_guiana_prop_median =
      median(
        expected_guiana_prop_median
      ),

    min_guiana_prop_median =
      min(
        expected_guiana_prop_median
      ),

    max_guiana_prop_median =
      max(
        expected_guiana_prop_median
      ),


    whistle_weighted_guiana_prop_median =
      weighted.mean(
        expected_guiana_prop_median,
        w = n_whistles
      )
  )




# QUICK SENSITIVITY TABLE
#
# This is the table we'll eventually use to decide what vertical reference
# lines to put on the full 0-100% artificial-mixture sweep.

reference_ratios <- tibble(

  assumption = c(

    "Equal per-capita calling: whistle-weighted MSG composition",

    "SSG pooled rate adjustment: whistle-weighted",

    "SSG median encounter rate adjustment: whistle-weighted"
  ),

  expected_guiana_fraction = c(

    msg_ratio_summary$
      whistle_weighted_guiana_prop_equal_rate,

    msg_ratio_summary$
      whistle_weighted_guiana_prop_pooled,

    msg_ratio_summary$
      whistle_weighted_guiana_prop_median
  )

) %>%

  mutate(

    expected_guiana_percent =
      expected_guiana_fraction *
      100,

    expected_bottlenose_percent =
      100 -
      expected_guiana_percent
  )


write_csv(

  reference_ratios,

  file.path(
    output_dir,
    "22_additive_ratio_reference_points.csv"
  )
)












# Generate publication-ready tables for the Proceedings B revision:
#
#   Table 1:
#       Main-text summary of Costa Rica group composition and acoustic samples
#
#   Table SxA:
#       Encounter-level MSG composition and whistle sampling
#
#   Table SxB:
#       SSG recording-effort-standardized whistle output
#
#   Optional full supplementary table:
#       All reconstructed Costa Rica encounters
#
#
# Observed MSG whistles are NEVER assigned to species.
#
# Expected Guiana/bottlenose proportions are additive NULL EXPECTATIONS based
# on group composition and/or SSG-derived baseline whistle output.


# PACKAGES

library(tidyverse)


# PATHS

# Latest sighting-level file after Boat 2 fix
sighting_file <-
  file.path(
    output_dir,
    "17_sighting_whistles_group_sizes_and_effort.csv"
  )


# Latest SSG rate summary
ssg_summary_file <-
  file.path(
    output_dir,
    "19_SSG_whistle_rate_summary.csv"
  )


# Latest MSG additive-expectation table
msg_expectation_file <-
  file.path(
    output_dir,
    "20_MSG_expected_additive_ratios_by_sighting.csv"
  )


# Latest overall ratio reference table
reference_file <-
  file.path(
    output_dir,
    "22_additive_ratio_reference_points.csv"
  )


publication_dir <- output_dir


# CHECK INPUT FILES

input_files <- c(
  sighting_file,
  ssg_summary_file,
  msg_expectation_file,
  reference_file
)


missing_files <-
  input_files[
    !file.exists(input_files)
  ]


if (length(missing_files) > 0) {

  stop(
    paste0(
      "Missing input file(s):\n\n",
      paste(
        missing_files,
        collapse = "\n"
      ),
      ""
    )
  )
}


# READ INPUTS

sightings <-
  read_csv(
    sighting_file,
    show_col_types = FALSE
  ) %>%

  mutate(
    date = as.Date(date)
  )


ssg_summary <-
  read_csv(
    ssg_summary_file,
    show_col_types = FALSE
  )


msg_expectations <-
  read_csv(
    msg_expectation_file,
    show_col_types = FALSE
  ) %>%

  mutate(
    date = as.Date(date)
  )


reference_ratios <-
  read_csv(
    reference_file,
    show_col_types = FALSE
  )


# HELPER FUNCTIONS

fmt_num <- function(x,
                    digits = 2) {

  ifelse(
    is.na(x),
    NA_character_,
    formatC(
      x,
      format = "f",
      digits = digits
    )
  )
}


fmt_prop <- function(x,
                     digits = 2) {

  ifelse(
    is.na(x),
    NA_character_,
    formatC(
      x,
      format = "f",
      digits = digits
    )
  )
}


fmt_percent <- function(x,
                        digits = 1) {

  ifelse(
    is.na(x),
    NA_character_,
    paste0(
      formatC(
        100 * x,
        format = "f",
        digits = digits
      ),
      "%"
    )
  )
}


# MAIN-TEXT TABLE 1
#
# These values deliberately reproduce the FULL MANUSCRIPT dataset.
#
# They are not recalculated from the partial encounter reconstruction.
#
# Current manuscript values:
#
#   MSG Guiana:
#       mean group size 16.50 ± 9.05
#       range 3–30
#       mean proportion 0.65
#       range 0.50–0.85
#
#   MSG bottlenose:
#       8.42 ± 5.48
#       range 2–16
#       mean proportion 0.35
#       range 0.15–0.50
#
#   Guiana SSG:
#       23 groups
#       1784 whistles
#       8.63 ± 5.18
#       range 2–30
#
#   Bottlenose SSG:
#       19 groups
#       1403 whistles
#       8.05 ± 3.71
#       range 2–15
#
#   MSG:
#       12 groups
#       2007 total whistles
#
# IMPORTANT:
# MSG whistles cannot be assigned to either species.

table1 <- tribble(

  ~`Group type`,
  ~Species,
  ~`No. groups`,
  ~`Total whistles`,
  ~`Mean group size ± SD`,
  ~`Group size range`,
  ~`Mean proportion in MSG`,
  ~`Proportion range`,

  "MSG",
  "Guiana dolphin",
  12,
  "2,007*",
  "16.50 ± 9.05",
  "3–30",
  "0.65",
  "0.50–0.85",

  "MSG",
  "Bottlenose dolphin",
  12,
  "—*",
  "8.42 ± 5.48",
  "2–16",
  "0.35",
  "0.15–0.50",

  "SSG",
  "Guiana dolphin",
  23,
  "1,784",
  "8.63 ± 5.18",
  "2–30",
  "—",
  "—",

  "SSG",
  "Bottlenose dolphin",
  19,
  "1,403",
  "8.05 ± 3.71",
  "2–15",
  "—",
  "—"
)


write_csv(

  table1,

  file.path(
    publication_dir,
    "Table_1_revised.csv"
  )
)


# TABLE SxA: ENCOUNTER-LEVEL MSG COMPOSITION
#
# This is the most direct response to the reviewer.
#
# It includes:
#
#   - date
#   - group
#   - Boat
#   - species composition
#   - total group size
#   - proportions
#   - number of whistles extracted
#   - recording effort
#   - total whistle output per dolphin-minute
#
# PLUS:
#
#   - equal-call-rate additive expectation
#   - SSG-rate-adjusted additive expectation
#
# Again:
# These expected proportions do NOT assign observed MSG whistles to species.


table_SxA <- msg_expectations %>%

  arrange(
    date,
    group_number
  ) %>%

  transmute(

    Date =
      format(
        date,
        "%d %b %Y"
      ),

    Group =
      group_number,

    Boat =
      boat,

    `Guiana dolphins (n)` =
      as.integer(
        guiana_best
      ),

    `Bottlenose dolphins (n)` =
      as.integer(
        bottlenose_best
      ),

    `Total group size` =
      as.integer(
        total_best
      ),

    `Guiana proportion` =
      fmt_prop(
        guiana_prop_best,
        2
      ),

    `Bottlenose proportion` =
      fmt_prop(
        bottlenose_prop_best,
        2
      ),

    `Whistles extracted` =
      as.integer(
        n_whistles
      ),

    `Recording effort (min)` =
      fmt_num(
        recording_duration_min,
        2
      ),

    `Whistles/dolphin/min` =
      fmt_num(
        whistles_per_dolphin_min,
        3
      ),

    `Expected Guiana contribution: equal rates` =
      fmt_percent(
        expected_guiana_prop_equal_rate,
        1
      ),

    `Expected Guiana contribution: pooled SSG rates` =
      fmt_percent(
        expected_guiana_prop_pooled,
        1
      ),

    `Expected Guiana contribution: median SSG rates` =
      fmt_percent(
        expected_guiana_prop_median,
        1
      )
  )



# SIMPLER VERSION OF TABLE SxA
#
# This is probably the version I would actually put in the supplement.
#
# The detailed expected-ratio columns above are useful for our records and
# reviewer response, but this version is less visually overwhelming.

table_SxA_simple <- msg_expectations %>%

  arrange(
    date,
    group_number
  ) %>%

  transmute(

    Date =
      format(
        date,
        "%d %b %Y"
      ),

    Group =
      group_number,

    Boat =
      boat,

    `Guiana dolphins (n)` =
      as.integer(
        guiana_best
      ),

    `Bottlenose dolphins (n)` =
      as.integer(
        bottlenose_best
      ),

    `Total group size` =
      as.integer(
        total_best
      ),

    `Guiana proportion` =
      fmt_prop(
        guiana_prop_best,
        2
      ),

    `Bottlenose proportion` =
      fmt_prop(
        bottlenose_prop_best,
        2
      ),

    `Whistles extracted` =
      as.integer(
        n_whistles
      ),

    `Recording effort (min)` =
      fmt_num(
        recording_duration_min,
        2
      )
  )


write_csv(

  table_SxA_simple,

  file.path(
    publication_dir,
    "Table_SxA_MSG_encounters_SIMPLE.csv"
  )
)


# TABLE SxB: SSG WHISTLE OUTPUT

table_SxB <- ssg_summary %>%

  mutate(

    species_order =
      case_when(

        species ==
          "Guiana dolphin" ~
          1,

        species ==
          "Bottlenose dolphin" ~
          2,

        TRUE ~
          99
      )
  ) %>%

  arrange(
    species_order
  ) %>%

  transmute(

    Species =
      species,

    `Encounters with rate estimate` =
      as.integer(
        n_encounters
      ),

    `Whistles extracted` =
      as.integer(
        total_whistles
      ),

    `Recording effort (min)` =
      fmt_num(
        total_recording_min,
        1
      ),

    `Dolphin-minutes` =
      fmt_num(
        total_dolphin_minutes,
        1
      ),

    `Pooled whistles/dolphin/min` =
      fmt_num(
        pooled_rate,
        3
      ),

    `Mean encounter rate` =
      fmt_num(
        mean_encounter_rate,
        3
      ),

    `Median encounter rate` =
      fmt_num(
        median_encounter_rate,
        3
      ),

    `SD encounter rate` =
      fmt_num(
        sd_encounter_rate,
        3
      )
  )


write_csv(

  table_SxB,

  file.path(
    publication_dir,
    "Table_SxB_SSG_whistle_output.csv"
  )
)


# OPTIONAL: ALL RECONSTRUCTED ENCOUNTERS
#
# This is a backup table.
#
# It includes every encounter successfully mapped in the archived contour
# reconstruction, including SSGs and MSGs.
#
# IMPORTANT:
# This should NOT be described as the complete manuscript encounter list
# unless/until it reproduces the manuscript's 12 MSG / 23 Guiana SSG /
# 19 bottlenose SSG groups exactly.

all_encounters <- sightings %>%

  mutate(

    `Group type` =
      case_when(

        analysis_context ==
          "msg" ~
          "MSG",

        analysis_context ==
          "sg" ~
          "Guiana SSG",

        analysis_context ==
          "tt" ~
          "Bottlenose SSG",

        TRUE ~
          analysis_context
      )
  ) %>%

  arrange(
    `Group type`,
    date,
    group_number
  ) %>%

  transmute(

    Date =
      format(
        date,
        "%d %b %Y"
      ),

    Group =
      group_number,

    `Group type`,

    Boat =
      boat,

    `Guiana dolphins (n)` =
      ifelse(
        is.na(guiana_best),
        NA,
        as.integer(
          guiana_best
        )
      ),

    `Bottlenose dolphins (n)` =
      ifelse(
        is.na(bottlenose_best),
        NA,
        as.integer(
          bottlenose_best
        )
      ),

    `Total group size` =
      ifelse(
        is.na(total_best),
        NA,
        as.integer(
          total_best
        )
      ),

    `Guiana proportion` =
      fmt_prop(
        guiana_prop_best,
        2
      ),

    `Bottlenose proportion` =
      fmt_prop(
        bottlenose_prop_best,
        2
      ),

    `Whistles extracted` =
      as.integer(
        n_whistles
      ),

    `Recording effort (min)` =
      fmt_num(
        recording_duration_min,
        2
      ),

    `Whistles/dolphin/min` =
      fmt_num(
        whistles_per_dolphin_min,
        3
      )
  )


write_csv(

  all_encounters,

  file.path(
    publication_dir,
    "Table_Sx_all_reconstructed_encounters.csv"
  )
)


# ADDITIVE REFERENCE SUMMARY FOR REVIEWER RESPONSE

table_reference <- reference_ratios %>%

  transmute(

    Assumption =
      assumption,

    `Expected Guiana contribution` =
      paste0(
        round(
          expected_guiana_percent,
          1
        ),
        "%"
      ),

    `Expected bottlenose contribution` =
      paste0(
        round(
          expected_bottlenose_percent,
          1
        ),
        "%"
      )
  )


write_csv(

  table_reference,

  file.path(
    publication_dir,
    "Table_additive_reference_summary.csv"
  )
)


