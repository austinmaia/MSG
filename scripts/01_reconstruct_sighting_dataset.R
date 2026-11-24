# Reconstruct the Costa Rica encounter-level whistle dataset and recording index.

library(tidyverse)
library(readxl)
library(lubridate)


# PATHS

project_root <-
  "InsertYourFilePathHere"

data_dir <- file.path(project_root, "data")

selection_root <- data_dir

contour_root <- file.path(data_dir, "contours")

sighting_db <- file.path(
  data_dir,
  "general_database_Manzanillo_oct2024.xlsx"
)

output_dir <- file.path(
  project_root,
  "results",
  "reviewer_sighting_counts"
)

dir.create(
  output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)


# MANUSCRIPT QC TARGETS

manuscript_targets <- tribble(

  ~analysis_context, ~expected_groups, ~expected_whistles,

  "sg",              23L,              1784L,
  "tt",              19L,              1403L,
  "msg",             12L,              2007L
)


# HELPERS

get_date_from_path <- function(path) {

  pieces <- str_split(
    path,
    "[/\\\\]"
  )[[1]]

  hit <- pieces[
    str_detect(
      pieces,
      "^\\d{1,2}[-_.]\\d{1,2}[-_.]\\d{2,4}$"
    )
  ]

  if (length(hit) == 0) {
    return(as.Date(NA))
  }

  hit <- str_replace_all(
    hit[1],
    "[_.]",
    "-"
  )

  suppressWarnings(
    as.Date(
      mdy(
        hit,
        quiet = TRUE
      )
    )
  )
}


get_sighting_from_path <- function(path) {

  m <- str_match(
    path,
    regex(
      "sighting[ _-]*0*([0-9]+)",
      ignore_case = TRUE
    )
  )

  if (is.na(m[1, 2])) {
    return(NA_integer_)
  }

  as.integer(
    m[1, 2]
  )
}


get_folder_context <- function(path,
                               root) {

  rel <- substring(
    path,
    nchar(root) + 1
  )

  rel <- str_remove(
    rel,
    "^[/\\\\]+"
  )

  pieces <- str_split(
    rel,
    "[/\\\\]"
  )[[1]]

  pieces <- str_to_lower(pieces)

  case_when(
    "msg" %in% pieces ~ "msg",
    "sg_ssg" %in% pieces ~ "sg_ssg",
    "tt_ssg" %in% pieces ~ "tt_ssg",
    TRUE ~ NA_character_
  )
}


parse_mixed_date <- function(x) {

  if (inherits(x, "Date")) {
    return(x)
  }

  if (inherits(x, "POSIXt")) {
    return(as.Date(x))
  }

  xc <- str_trim(
    as.character(x)
  )

  out <- rep(
    as.Date(NA),
    length(xc)
  )


  z <- suppressWarnings(
    ymd(
      xc,
      quiet = TRUE
    )
  )

  use <- is.na(out) &
    !is.na(z)

  out[use] <- as.Date(
    z[use]
  )


  z <- suppressWarnings(
    dmy(
      xc,
      quiet = TRUE
    )
  )

  use <- is.na(out) &
    !is.na(z)

  out[use] <- as.Date(
    z[use]
  )


  z <- suppressWarnings(
    mdy(
      xc,
      quiet = TRUE
    )
  )

  use <- is.na(out) &
    !is.na(z)

  out[use] <- as.Date(
    z[use]
  )


  num <- suppressWarnings(
    as.numeric(xc)
  )

  use <- is.na(out) &
    !is.na(num) &
    num > 20000

  out[use] <- as.Date(
    num[use],
    origin = "1899-12-30"
  )

  out
}


first_non_na_chr <- function(x) {

  x <- as.character(x)

  good <- !is.na(x) &
    str_trim(x) != ""

  if (!any(good)) {
    return(NA_character_)
  }

  x[
    which(good)[1]
  ]
}


canonical_species <- function(x) {

  x <- str_to_lower(
    str_trim(
      coalesce(
        as.character(x),
        ""
      )
    )
  )

  case_when(

    str_detect(
      x,
      "sotalia|guianensis"
    ) ~
      "Sotalia guianensis",

    str_detect(
      x,
      "tursiops|truncatus"
    ) ~
      "Tursiops truncatus",

    TRUE ~
      NA_character_
  )
}


canonical_group_type <- function(x) {

  x <- str_to_lower(
    str_trim(
      coalesce(
        as.character(x),
        ""
      )
    )
  )

  case_when(

    str_detect(
      x,
      "mixed|msg"
    ) ~
      "MSG",

    str_detect(
      x,
      "single|ssg"
    ) ~
      "SSG",

    TRUE ~
      NA_character_
  )
}


species_value <- function(values,
                          species_vector,
                          target) {

  values <- suppressWarnings(
    as.numeric(values)
  )

  keep <-
    species_vector == target &
    !is.na(values)

  y <- values[keep]

  if (length(y) == 0) {
    return(NA_real_)
  }

  y[[1]]
}


# INDEX THE CONTOURS_UPDATE DATASET

ctr_files <- list.files(

  contour_root,

  pattern = "\\.ctr$",

  recursive = TRUE,

  full.names = TRUE,

  ignore.case = TRUE
)



# Expected format:
#
# sg.T00000014.sel.02.1.ctr
# tt.T00000014.sel.02.1.ctr
# msg.T00000014.sel.02.1.ctr
#
# Acoustic filename is everything between first "." and ".sel."

ctr_parsed <- str_match(

  basename(ctr_files),

  regex(
    "^([^.]+)\\.(.+?)\\.sel\\.([0-9]+)(?:\\.[^.]+)*\\.ctr$",
    ignore_case = TRUE
  )
)


contours <- tibble(

  contour_file =
    ctr_files,

  contour_name =
    basename(
      ctr_files
    ),

  analysis_context =
    str_to_lower(
      ctr_parsed[, 2]
    ),

  acoustic_id =
    ctr_parsed[, 3],

  selection_number =
    suppressWarnings(
      as.integer(
        ctr_parsed[, 4]
      )
    )

) %>%

  mutate(

    parse_ok =
      analysis_context %in%
      c(
        "sg",
        "tt",
        "msg"
      ) &
      !is.na(acoustic_id) &
      !is.na(selection_number),

    whistle_id =
      paste(
        analysis_context,
        acoustic_id,
        selection_number,
        sep = "::"
      )
  )





# CHECK RAW CONTOUR TOTALS BY DATASET

contour_totals <- contours %>%

  filter(
    parse_ok
  ) %>%

  group_by(
    analysis_context
  ) %>%

  summarise(

    n_ctr_files =
      n(),

    n_unique_whistles =
      n_distinct(
        whistle_id
      ),

    .groups = "drop"
  ) %>%

  full_join(
    manuscript_targets,
    by = "analysis_context"
  ) %>%

  mutate(

    difference_from_manuscript =
      n_unique_whistles -
      expected_whistles
  )




# FIND ALL RELEVANT RAVEN SELECTION TABLES

selection_files <- list.files(

  selection_root,

  pattern =
    "\\.selections\\.txt$",

  recursive = TRUE,

  full.names = TRUE,

  ignore.case = TRUE
)


selection_index <- tibble(

  selection_table =
    selection_files

) %>%

  mutate(

    date =
      map_vec(
        selection_table,
        get_date_from_path,
        .ptype =
          as.Date(NA)
      ),

    group_number =
      map_int(
        selection_table,
        get_sighting_from_path
      ),

    folder_context =
      map_chr(
        selection_table,
        ~ get_folder_context(
          .x,
          selection_root
        )
      ),

    acoustic_id =
      basename(
        selection_table
      ),

    acoustic_id =
      str_remove(
        acoustic_id,
        regex(
          "\\.Table\\.[0-9]+\\.selections\\.txt$",
          ignore_case = TRUE
        )
      ),

    acoustic_id =
      str_remove(
        acoustic_id,
        regex(
          "\\.selections\\.txt$",
          ignore_case = TRUE
        )
      )
  ) %>%

  filter(

    folder_context %in%
      c(
        "msg",
        "sg_ssg",
        "tt_ssg"
      ),

    !is.na(date),

    !is.na(group_number)
  ) %>%

  mutate(

    analysis_context =
      case_when(

        folder_context ==
          "msg" ~
          "msg",

        folder_context ==
          "sg_ssg" ~
          "sg",

        folder_context ==
          "tt_ssg" ~
          "tt",

        TRUE ~
          NA_character_
      )
  )



# READ INDIVIDUAL SELECTION NUMBERS FROM RAVEN TABLES

read_selection_numbers <- function(path) {

  x <- tryCatch(

    suppressMessages(
      readr::read_tsv(

        path,

        show_col_types = FALSE,

        progress = FALSE,

        name_repair = "minimal"
      )
    ),

    error =
      function(e) NULL
  )


  if (is.null(x)) {

    return(
      tibble(
        selection_number =
          integer()
      )
    )
  }


  nm <- names(x)

  sel_col <- which(

    str_to_lower(
      str_trim(nm)
    ) ==
      "selection"
  )


  if (length(sel_col) == 0) {

    return(
      tibble(
        selection_number =
          integer()
      )
    )
  }


  tibble(

    selection_number =
      suppressWarnings(
        as.integer(
          x[[sel_col[1]]]
        )
      )
  ) %>%

    filter(
      !is.na(
        selection_number
      )
    ) %>%

    distinct(
      selection_number
    )
}



raven_selections <- selection_index %>%

  mutate(

    selection_data =
      map(
        selection_table,
        read_selection_numbers
      )
  ) %>%

  unnest(
    selection_data
  )



# BUILD CONTOUR -> SIGHTING CANDIDATE MATCHES
#
# Match by:
#
#   context
#   acoustic file
#   Selection number
#
# DO NOT force unique matches yet.

contour_candidates <- contours %>%

  filter(
    parse_ok
  ) %>%

  left_join(

    raven_selections %>%

      select(

        analysis_context,

        acoustic_id,

        selection_number,

        date,

        group_number,

        selection_table
      ),

    by = c(

      "analysis_context",

      "acoustic_id",

      "selection_number"
    )
  )


# DETERMINE WHETHER EACH CONTOUR HAS A UNIQUE SIGHTING

contour_candidates <- contour_candidates %>%

  group_by(
    contour_file
  ) %>%

  mutate(

    n_candidate_rows =
      sum(
        !is.na(date)
      ),

    n_candidate_sightings =
      n_distinct(
        paste(
          date,
          group_number,
          sep = "::"
        )[
          !is.na(date)
        ]
      ),

    mapping_status =
      case_when(

        n_candidate_sightings == 1 ~
          "unique",

        n_candidate_sightings == 0 ~
          "unmatched",

        n_candidate_sightings > 1 ~
          "ambiguous",

        TRUE ~
          "unknown"
      )
  ) %>%

  ungroup()


# QC UNMATCHED / AMBIGUOUS CONTOURS



mapping_summary <- contour_candidates %>%

  distinct(
    contour_file,
    analysis_context,
    mapping_status
  ) %>%

  count(
    analysis_context,
    mapping_status
  )




# KEEP UNIQUE CONTOUR -> SIGHTING ASSIGNMENTS

mapped_contours <- contour_candidates %>%

  filter(
    mapping_status ==
      "unique"
  ) %>%

  distinct(
    contour_file,
    .keep_all = TRUE
  )



# COUNT ANALYSIS WHISTLES BY SIGHTING

whistle_counts_by_sighting <- mapped_contours %>%

  group_by(

    analysis_context,

    date,

    group_number
  ) %>%

  summarise(

    n_whistles =
      n_distinct(
        contour_file
      ),

    n_acoustic_files =
      n_distinct(
        acoustic_id
      ),

    acoustic_files =
      paste(
        sort(
          unique(
            acoustic_id
          )
        ),
        collapse = "; "
      ),

    .groups = "drop"
  ) %>%

  arrange(
    analysis_context,
    date,
    group_number
  )


write_csv(

  whistle_counts_by_sighting,

  file.path(
    output_dir,
    "07_analysis_whistle_counts_by_sighting.csv"
  )
)


# CHECK MAPPED DATASET AGAINST MANUSCRIPT

mapped_summary <- whistle_counts_by_sighting %>%

  group_by(
    analysis_context
  ) %>%

  summarise(

    n_groups =
      n(),

    n_whistles =
      sum(
        n_whistles
      ),

    .groups = "drop"
  ) %>%

  full_join(
    manuscript_targets,
    by = "analysis_context"
  ) %>%

  mutate(

    group_difference =
      n_groups -
      expected_groups,

    whistle_difference =
      n_whistles -
      expected_whistles
  )




# READ SIGHTING DATABASE

db_raw <- read_excel(

  sighting_db,

  sheet =
    "Sightings CostaRica",

  skip =
    6
)


# Optional columns

if (!"Behaviour" %in%
    names(db_raw)) {

  db_raw$Behaviour <-
    NA_character_
}


if (!"Acoustic Recording" %in%
    names(db_raw)) {

  db_raw$`Acoustic Recording` <-
    NA_character_
}


db <- db_raw %>%

  rename(

    date_raw =
      Date,

    boat =
      Boat,

    group_number =
      `Group number`,

    group_type_raw =
      `Single/Mixed Species`,

    species_overall_raw =
      Species,

    species_for_msg_raw =
      `Species (for MSG)`,

    group_min =
      Min,

    group_max =
      Max,

    group_best =
      Best,

    behaviour =
      Behaviour,

    acoustic_recording =
      `Acoustic Recording`
  ) %>%

  mutate(

    date =
      parse_mixed_date(
        date_raw
      ),

    group_number =
      suppressWarnings(
        as.integer(
          group_number
        )
      ),

    boat =
      suppressWarnings(
        as.numeric(
          boat
        )
      ),

    group_min =
      suppressWarnings(
        as.numeric(
          group_min
        )
      ),

    group_max =
      suppressWarnings(
        as.numeric(
          group_max
        )
      ),

    group_best =
      suppressWarnings(
        as.numeric(
          group_best
        )
      ),

    starts_record =
      !is.na(date) &
      !is.na(group_number),

    record_id =
      cumsum(
        starts_record
      )
  ) %>%

  filter(
    record_id > 0
  )


# HANDLE MSG CONTINUATION ROWS

db_long <- db %>%

  group_by(
    record_id
  ) %>%

  fill(

    date,

    boat,

    group_number,

    group_type_raw,

    species_overall_raw,

    behaviour,

    acoustic_recording,

    .direction =
      "down"
  ) %>%

  ungroup() %>%

  mutate(

    group_type =
      canonical_group_type(
        group_type_raw
      ),

    species_overall =
      canonical_species(
        species_overall_raw
      ),

    species_component =
      case_when(

        group_type ==
          "MSG" ~
          canonical_species(
            species_for_msg_raw
          ),

        group_type ==
          "SSG" ~
          species_overall,

        TRUE ~
          NA_character_
      )
  )


# COLLAPSE DATABASE TO ONE ROW PER SIGHTING

db_sightings <- db_long %>%

  group_by(
    record_id
  ) %>%

  summarise(

    date =
      first(date),

    boat =
      first(boat),

    group_number =
      first(group_number),

    group_type =
      first_non_na_chr(
        group_type
      ),

    species_overall =
      first_non_na_chr(
        species_overall
      ),

    behaviour =
      first_non_na_chr(
        behaviour
      ),

    acoustic_recording =
      first_non_na_chr(
        acoustic_recording
      ),


    guiana_min =
      species_value(
        group_min,
        species_component,
        "Sotalia guianensis"
      ),

    guiana_max =
      species_value(
        group_max,
        species_component,
        "Sotalia guianensis"
      ),

    guiana_best =
      species_value(
        group_best,
        species_component,
        "Sotalia guianensis"
      ),


    bottlenose_min =
      species_value(
        group_min,
        species_component,
        "Tursiops truncatus"
      ),

    bottlenose_max =
      species_value(
        group_max,
        species_component,
        "Tursiops truncatus"
      ),

    bottlenose_best =
      species_value(
        group_best,
        species_component,
        "Tursiops truncatus"
      ),

    .groups =
      "drop"
  )


# FILL ZERO FOR ABSENT SSG SPECIES

db_sightings <- db_sightings %>%

  mutate(

    guiana_min =
      if_else(

        group_type == "SSG" &
          species_overall ==
          "Tursiops truncatus",

        0,

        guiana_min
      ),

    guiana_max =
      if_else(

        group_type == "SSG" &
          species_overall ==
          "Tursiops truncatus",

        0,

        guiana_max
      ),

    guiana_best =
      if_else(

        group_type == "SSG" &
          species_overall ==
          "Tursiops truncatus",

        0,

        guiana_best
      ),


    bottlenose_min =
      if_else(

        group_type == "SSG" &
          species_overall ==
          "Sotalia guianensis",

        0,

        bottlenose_min
      ),

    bottlenose_max =
      if_else(

        group_type == "SSG" &
          species_overall ==
          "Sotalia guianensis",

        0,

        bottlenose_max
      ),

    bottlenose_best =
      if_else(

        group_type == "SSG" &
          species_overall ==
          "Sotalia guianensis",

        0,

        bottlenose_best
      )
  ) %>%

  mutate(

    total_min =
      if_else(

        !is.na(guiana_min) &
          !is.na(bottlenose_min),

        guiana_min +
          bottlenose_min,

        NA_real_
      ),

    total_max =
      if_else(

        !is.na(guiana_max) &
          !is.na(bottlenose_max),

        guiana_max +
          bottlenose_max,

        NA_real_
      ),

    total_best =
      if_else(

        !is.na(guiana_best) &
          !is.na(bottlenose_best),

        guiana_best +
          bottlenose_best,

        NA_real_
      ),

    guiana_prop_best =
      if_else(

        !is.na(total_best) &
          total_best > 0,

        guiana_best /
          total_best,

        NA_real_
      ),

    bottlenose_prop_best =
      if_else(

        !is.na(total_best) &
          total_best > 0,

        bottlenose_best /
          total_best,

        NA_real_
      )
  )


write_csv(

  db_sightings,

  file.path(
    output_dir,
    "09_database_sightings_collapsed.csv"
  )
)


# JOIN ANALYSIS SIGHTINGS TO DATABASE

db_candidates <- whistle_counts_by_sighting %>%

  left_join(

    db_sightings,

    by = c(
      "date",
      "group_number"
    )
  ) %>%

  mutate(

    database_type_match =
      case_when(

        analysis_context ==
          "msg" ~
          group_type ==
          "MSG",

        analysis_context ==
          "sg" ~
          group_type ==
          "SSG" &
          species_overall ==
          "Sotalia guianensis",

        analysis_context ==
          "tt" ~
          group_type ==
          "SSG" &
          species_overall ==
          "Tursiops truncatus",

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

    n_db_candidates =
      sum(
        !is.na(record_id)
      ),

    n_type_matches =
      sum(
        database_type_match,
        na.rm = TRUE
      ),

    selected_database_row =
      n_type_matches == 1 &
      database_type_match
  ) %>%

  ungroup()


# WRITE DATABASE MATCH QC


# FINAL SIGHTING TABLE

final_sighting_table <- db_candidates %>%

  filter(
    selected_database_row
  ) %>%

  distinct(

    analysis_context,

    date,

    group_number,

    .keep_all =
      TRUE
  ) %>%

  select(

    analysis_context,

    date,

    group_number,

    boat,

    group_type,

    species_overall,

    behaviour,

    acoustic_recording,


    # Group size
    guiana_min,

    guiana_max,

    guiana_best,

    bottlenose_min,

    bottlenose_max,

    bottlenose_best,

    total_min,

    total_max,

    total_best,

    guiana_prop_best,

    bottlenose_prop_best,


    # Whistle data
    n_whistles,

    n_acoustic_files,

    acoustic_files
  ) %>%

  arrange(

    analysis_context,

    date,

    group_number
  )



# FINAL SAMPLE SUMMARY

final_summary <- final_sighting_table %>%

  group_by(
    analysis_context
  ) %>%

  summarise(

    n_groups =
      n(),

    n_whistles =
      sum(
        n_whistles
      ),

    .groups =
      "drop"
  ) %>%

  full_join(
    manuscript_targets,
    by =
      "analysis_context"
  ) %>%

  mutate(

    group_difference =
      n_groups -
      expected_groups,

    whistle_difference =
      n_whistles -
      expected_whistles
  )




# MSG EQUAL-CALLING EXPECTATION

msg_expected <- final_sighting_table %>%

  filter(
    analysis_context ==
      "msg"
  ) %>%

  mutate(

    composition_complete =
      !is.na(
        guiana_best
      ) &
      !is.na(
        bottlenose_best
      ) &
      !is.na(
        total_best
      ) &
      total_best > 0,

    expected_guiana_whistles =
      if_else(

        composition_complete,

        n_whistles *
          guiana_prop_best,

        NA_real_
      ),

    expected_bottlenose_whistles =
      if_else(

        composition_complete,

        n_whistles *
          bottlenose_prop_best,

        NA_real_
      )
  )



# OVERALL EMPIRICAL EXPECTED MSG RATIO

msg_complete <- msg_expected %>%

  filter(
    composition_complete
  )


msg_ratio <- msg_complete %>%

  summarise(

    n_msg_groups =
      n(),

    total_msg_whistles =
      sum(
        n_whistles
      ),

    total_guiana_best =
      sum(
        guiana_best
      ),

    total_bottlenose_best =
      sum(
        bottlenose_best
      ),

    pooled_guiana_individual_fraction =
      sum(
        guiana_best
      ) /
      sum(
        total_best
      ),

    expected_guiana_whistles =
      sum(
        expected_guiana_whistles
      ),

    expected_bottlenose_whistles =
      sum(
        expected_bottlenose_whistles
      ),

    expected_guiana_whistle_fraction =
      sum(
        expected_guiana_whistles
      ) /
      sum(
        n_whistles
      ),

    expected_bottlenose_whistle_fraction =
      sum(
        expected_bottlenose_whistles
      ) /
      sum(
        n_whistles
      ),

    expected_guiana_whistle_percent =
      100 *
      expected_guiana_whistle_fraction,

    expected_bottlenose_whistle_percent =
      100 *
      expected_bottlenose_whistle_fraction
  )




# INDEX ALL COSTA RICA WAV FILES + CALCULATE DURATIONS

library(tidyverse)
library(tuneR)
library(lubridate)

audio_root <- "/Volumes/LaCie/PhD/Data/Costa Rica"

dir.create(
  output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)


# Get WAV duration without loading the full recording

get_wav_info <- function(path) {

  out <- tryCatch(

    {

      h <- tuneR::readWave(
        path,
        header = TRUE
      )

      # tuneR headers can differ slightly depending on WAV structure,
      # so calculate duration from samples/sample rate when available.

      sample_rate <- h$sample.rate

      samples <- h$samples

      duration_sec <- samples / sample_rate

      tibble(
        read_ok = TRUE,
        sample_rate = sample_rate,
        samples = samples,
        duration_sec = duration_sec,
        duration_min = duration_sec / 60
      )
    },

    error = function(e) {

      tibble(
        read_ok = FALSE,
        sample_rate = NA_real_,
        samples = NA_real_,
        duration_sec = NA_real_,
        duration_min = NA_real_
      )
    }
  )

  out
}


# Find WAVs recursively

wav_files <- list.files(
  audio_root,
  pattern = "\\.wav$",
  recursive = TRUE,
  full.names = TRUE,
  ignore.case = TRUE
)


# Parse filename metadata
#
# Examples:
#
# 230227_0048.wav
# 240229_0052.wav
# 241008_0352.wav
#
# Date:
#   first six digits = YYMMDD
#
# Recording number:
#   digits after final underscore

wav_index <- tibble(

  wav_path = wav_files,

  wav_name = basename(wav_files),

  wav_stem =
    tools::file_path_sans_ext(
      basename(wav_files)
    )

) %>%

  mutate(

    filename_date_code =
      str_extract(
        wav_stem,
        "^\\d{6}"
      ),

    recording_number =
      str_match(
        wav_stem,
        "_0*([0-9]+)$"
      )[, 2],

    recording_number =
      suppressWarnings(
        as.integer(
          recording_number
        )
      ),

    recording_date =
      suppressWarnings(
        ymd(
          paste0(
            "20",
            filename_date_code
          ),
          quiet = TRUE
        )
      )
  )


# Read duration from WAV headers

wav_index <- wav_index %>%

  mutate(

    wav_info =
      map(
        wav_path,
        get_wav_info
      )
  ) %>%

  unnest(
    wav_info
  )


# Save

write_csv(

  wav_index,

  file.path(
    output_dir,
    "WAV_recording_index_with_durations.csv"
  )
)

