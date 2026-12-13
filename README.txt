# Interspecific sociality shapes whistle repertoire diversity and plasticity in sympatric dolphins

## Study overview

This repository accompanies the study **“Interspecific sociality shapes whistle repertoire diversity and plasticity in sympatric dolphins.”** The study examines whether whistle repertoires differ between allopatric and sympatric populations of Guiana dolphins (*Sotalia guianensis*) and common bottlenose dolphins (*Tursiops truncatus*), and whether the acoustic output of naturally occurring mixed-species groups can be reproduced by additive combinations of sympatric single-species repertoires.

The analyses combine multivariate acoustic comparisons, Random Forest classification, ARTwarp whistle categorization, and Hill diversity estimates. Natural mixed-species repertoires are compared with artificial mixtures spanning alternative species contributions, including expectations informed by observed group composition and single-species whistle production rates. Acoustic differences are interpreted as changes in repertoire structure and use associated with social context; mixed-species whistles are not assigned to individual animals or confirmed producing species.

The study includes sympatric single- and mixed-species groups from Costa Rica, with allopatric Guiana dolphin and bottlenose dolphin comparisons from Brazil and Panama, respectively. Full study-area, recording, behavioral-observation, extraction, and statistical methods are provided in the manuscript and its Electronic Supplementary Material (ESM).

## Repository identification and citation

- Archived release: **v1.0.0**.
- Release-specific data/code DOI: https://doi.org/10.5281/zenodo.24535994
- All-version DOI: https://doi.org/10.5281/zenodo.24535993
- Code commit associated with v1.0.0: `29aea17da19b26dcb0cf6f2ed1bc072b0354bc5c`.
- The Zenodo record lists a Creative Commons Attribution 4.0 International license: https://creativecommons.org/licenses/by/4.0/

Cite the study and the specific Zenodo version used for an analysis. The release information above identifies the code and data described here. If this README is included in a new repository release, retain the original release information as provenance and add the new release/version DOI to the record and manuscript data statement.

Author names, correspondence details, and the final publication link should be added after acceptance, in accordance with the journal's instructions. This draft omits author/contact information for peer review.

## Folder and file organization

- `data/`: acoustic measurements, ARTwarp assignments, recording and encounter metadata, field records, and selected derived analysis tables.
- `scripts/`: numbered R scripts for preparing metadata, constructing additive mixtures, running statistical analyses, and producing figures.
- `results/`: output folders created by the analysis scripts. Some scripts read intermediate products from these folders.
- `R_sessionInfo.txt`: R session information supplied from the analysis laptop when preparing this README.
- `R_package_versions.csv`: installed package versions supplied from the same laptop.

The last two files should be placed alongside this README. They document the laptop environment captured during repository preparation. The session output identifies loaded namespaces; the installed-package list can include multiple versions of a package in different libraries.

### Files in `data/`

| File | Contents and purpose |
| --- | --- |
| `00_empirical_MSG_encounter_compositions.csv` | Encounter-level mixed-species group composition and expected Guiana whistle contributions under equal-rate and rate-adjusted assumptions. |
| `02_ENCOUNTER_OOF_SSG_probabilities_AVERAGED.csv` | Single-species whistle predictions averaged across repeated encounter-grouped cross-validation runs; out-of-fold predictions are used as the labeled reference distributions. |
| `02_ENCOUNTER_true_MSG_probabilities_ENSEMBLE.csv` | Natural mixed-species whistle predictions averaged across the encounter-grouped model ensemble. |
| `03_DAY_OOF_SSG_probabilities_AVERAGED.csv` | Single-species out-of-fold predictions from day-grouped cross-validation. |
| `03_DAY_true_MSG_probabilities_ENSEMBLE.csv` | Natural mixed-species predictions from the day-grouped ensemble. |
| `04_ENCOUNTER_BALANCED_reference_ratios.csv` | Random Forest distribution-comparison summaries at selected artificial-mixture reference ratios. |
| `07_analysis_whistle_counts_by_sighting.csv` | Analyzed whistle totals and recording identifiers summarized by social context, date, and sighting. |
| `09_biological_reference_diversity_BOTH.csv` | Natural versus artificial repertoire-diversity summaries at biological reference ratios, for fixed-size empirical and coverage-standardized analyses. |
| `09_database_sightings_collapsed.csv` | Field sighting records collapsed into species-specific and total group-size estimates. |
| `20_MSG_expected_additive_ratios_by_sighting.csv` | Joined sighting, analyzed-whistle, recording-effort, group-composition, and expected-whistle-output information. |
| `RF_recording_to_encounter_crosswalk.csv` | Links acoustic recording identifiers and Random Forest data labels to encounters and observation days. |
| `WAV_recording_index_with_durations.csv` | Audio-file index containing file identifiers, sampling information, read status, and recording durations. |
| `msg_full_it_167.csv` | ARTwarp contour export containing whistle identifiers, social-context labels, contour values, and fine-scale category assignments. |
| `random_forest_all.csv` | Full Luscinia acoustic export, including recording/whistle identifiers and measurement summaries. |
| `random_forest_parameters.csv` | Selected Luscinia acoustic predictors with site, species, and analysis-group labels, used in multivariate and Random Forest analyses. |
| `general_database_Manzanillo_oct2024.xlsx` | Field workbook containing survey effort, environmental conditions, sightings, focal follows, and observer information. |

## Data conventions and relationships

CSV files contain a header row. Keep identifiers as character strings so leading zeros and recording-name punctuation are preserved. Blank cells and `NA` indicate unavailable or inapplicable values; they should not be converted to zero. Zero is a measured or calculated value when present in numeric data.

- **SSG**: single-species group; **MSG**: mixed-species group; **RF**: Random Forest; **OOF**: out-of-fold; **DTW**: dynamic time warping.
- `sg` identifies Guiana dolphin SSGs, `tt` identifies bottlenose dolphin SSGs, and `msg` identifies natural MSGs in contour/context labels. `G` and `B` identify Guiana and bottlenose species labels in classifier data.
- The selected acoustic table uses `guiana_gandoca`, `bottlenose_gandoca`, `guiana_brazil`, `bottlenose_panama`, and `mixed_species` as analysis-group labels. Site codes are `C` (Costa Rica), `R` (Brazil), and `P` (Panama).
- `date` and `day_id` use calendar dates. `encounter_id` combines observation date and group number. Group numbers and recording numbers can recur on different dates and should not be used alone as unique biological identifiers.
- Link recording data to encounters using `RF_recording_to_encounter_crosswalk.csv`; the crosswalk preserves the recording-name normalization and matching method used by the analyses.
- `random_forest_parameters.csv` and `random_forest_all.csv` are paired by row position in the scripts. Preserve their original order and do not sort one independently of the other. `rf_row_id` refers to the source acoustic-data row.
- `p_G` is a classifier probability on a 0–1 scale. It is not a direct estimate of the proportion of animals or a confirmed producing-species label for an MSG whistle.
- Proportions use 0–1; fields ending in `_percent` use 0–100. Counts are dimensionless. Frequency measurements are expressed in the original acoustic-software export scale; contour frequencies represent Hz. Duration fields explicitly ending in `_sec` and `_min` are seconds and minutes, respectively.
- Fine-scale ARTwarp `category` labels are nominal identifiers. Their numeric magnitudes have no biological ordering. Broad contour shapes are a separate post hoc descriptive classification and do not replace the fine-scale categories used in diversity estimation.

### Shared metadata dictionary

| Field or family | Meaning |
| --- | --- |
| `analysis_context`, `group`, `Group` | Social/analysis context or population group, using the labels above. |
| `site`, `species`, `truth` | Sampling locality code, species label, or known SSG species used to evaluate the classifier. MSG species labels may be unavailable. |
| `date`, `recording_date`, `day_id` | Observation or recording calendar date, or the day-level grouping identifier. |
| `encounter_id`, `group_number`, `record_id` | Encounter identifier, field group number within a date, and source sighting-record identifier. |
| `boat`, `group_type`, `species_overall`, `behaviour` | Field vessel, single-/mixed-species classification, recorded species, and observed behavioral context. |
| `guiana_min/max/best`, `bottlenose_min/max/best`, `total_min/max/best` | Minimum, maximum, and best field estimates of the number of animals, separately by species and in total. |
| `guiana_prop_best`, `bottlenose_prop_best` | Species' share of the best total group-size estimate. |
| `n_whistles`, `n_acoustic_files`, `n_audio_files_matched`, `n_rf_rows` | Analyzed-whistle count, associated recording-file count, duration-matched audio-file count, and acoustic-table rows linked to a recording. These counts refer to the named processing stage. |
| `acoustic_recording`, `source_acoustic_id` | Acoustic identifiers as recorded in source field data. |
| `acoustic_files`, `acoustic_files_with_duration` | Recording identifiers associated with an analyzed sighting, and the subset with matched duration information. Multiple identifiers can be separated by semicolons. |
| `individual_name`, `song_name`, `recording_id` | Luscinia label, whistle/song identifier, or recording identifier. The software's individual label is not necessarily an individually identified dolphin. |
| `recording_id_normalized_for_lookup`, `mapping_method` | Standardized recording key and the matching procedure recorded by the crosswalk. |
| `wav_path`, `wav_name`, `wav_stem` | Original audio-file path, basename, and basename without extension. Original paths serve as provenance and need to be changed for local raw-audio processing. |
| `filename_date_code`, `recording_number` | Date token parsed from an audio filename and recording number. |
| `read_ok`, `sample_rate`, `samples` | Whether audio metadata were read successfully, sampling rate in samples/second, and sample count. |
| `duration_sec`, `duration_min`, `recording_duration_min` | Audio duration in seconds/minutes and total matched recording duration for a sighting in minutes. |
| `correct_database_type`, `n_correct_database_records`, `boat2_available`, `selected_database_row` | Matching/selection fields used to identify compatible sighting records, count candidates, record availability of boat-2 observations, and select the record used in rate calculations. |
| `n_dolphins_best`, `dolphin_minutes` | Best total group-size estimate and that estimate multiplied by recording duration in minutes. |
| `whistles_per_min`, `observed_msg_whistles_per_min`, `whistles_per_dolphin_min` | Analyzed whistles per recording minute; observed MSG whistle rate; and analyzed whistles per dolphin-minute. |
| `expected_guiana_prop_equal_rate`, `expected_tt_prop_equal_rate` | Species' expected whistle share under equal per-capita production rates, based on group composition. |
| `expected_guiana_output_pooled/median`, `expected_tt_output_pooled/median` | Species' expected whistles/minute using pooled or median SSG per-capita production-rate estimates and observed species counts. |
| `expected_guiana_prop_pooled/median`, `expected_tt_prop_pooled/median` | Expected species contributions after normalizing the corresponding rate-adjusted expected outputs to sum to one. |
| `expected_total_whistles_per_min_pooled/median` | Sum of the two species' expected whistle outputs under each production-rate assumption. |
| `observed_expected_ratio_pooled/median` | Observed MSG whistle rate divided by the corresponding total expected additive rate. |

### Prediction and mixture-summary dictionary

| Field or family | Meaning |
| --- | --- |
| `rf_row_id` | Row identifier linking a prediction to the original acoustic table. |
| `p_G` | Predicted probability of the Guiana class, averaged over the indicated predictions. |
| `seed_sd`, `n_seed_predictions` | Standard deviation across repeated-seed predictions and number of predictions averaged for an SSG whistle. |
| `model_sd`, `n_model_predictions` | Standard deviation across model predictions and number of predictions averaged for a natural MSG whistle. |
| `reference`, `scheme` | Reference-mixture description and encounter-/day-grouping scheme. |
| `target_guiana_percent`, `requested_guiana_percent` | Target Guiana contribution to the artificial mixture, in percent. |
| `realized_guiana_percent`, `realized_bottlenose_percent` | Species contributions after rounding to integer numbers of sampled whistles, in percent. |
| `n_guiana`, `n_bottlenose`, `n_total`, `n_reps`, `n_successful_reps` | Sampled whistles from each species, total artificial-mixture size, requested repetitions, and successfully calculated repetitions. |
| `ks_D_*` | Kolmogorov–Smirnov distance between natural-MSG and artificial-mixture probability distributions. Smaller values indicate closer distributions. |
| `MSG_minus_artificial_mean_p_G_*` | Natural-MSG mean probability minus artificial-mixture mean probability; positive values indicate a higher Guiana-class probability in natural MSGs. |
| `excess_MSG_ambiguity_*` | Natural-MSG minus artificial-mixture fraction of predictions strictly between 0.40 and 0.60. |
| `excess_MSG_entropy_*` | Natural-MSG minus artificial-mixture mean binary entropy, calculated with natural logarithms as `-[p*log(p) + (1-p)*log(1-p)]`. |
| `order_q`, `hill_metric` | Hill order and associated metric: q=0 richness, q=1 exponential Shannon diversity, q=2 inverse Simpson diversity. |
| `true_qd_median`, `artificial_qd_*` | Natural-MSG and artificial-mixture Hill diversity, expressed as effective numbers of categories. |
| `difference_*`, `abs_difference_median` | Artificial minus natural diversity, and the median absolute difference. |
| `artificial_true_ratio_median` | Median artificial/natural diversity ratio. |
| `prop_artificial_above_true`, `prop_artificial_below_true` | Fractions of repetitions with artificial diversity above or below natural diversity. |
| `analysis` | Whether the diversity summary uses fixed-size empirical diversity or coverage-standardized diversity. |

In these derived summary tables, `_median` denotes the median across repetitions; `_lo` and `_hi` denote the 2.5th and 97.5th percentiles. They describe the distribution generated by the specified resampling procedure.

### Acoustic measurement tables

`random_forest_all.csv` retains the Luscinia export headers, including `Individual name`, `Song name`, syllable/element numbers, and analysis-setting fields. Measurement families summarize peak, mean, median and fundamental frequency; frequency change; harmonicity; Wiener entropy; frequency bandwidth; vibrato; absolute frequency change; and amplitude. Exported summaries include mean, median, variance, maximum, minimum, time of extrema, and start/end values where provided. A trailing unnamed export column is not an acoustic predictor.

`random_forest_parameters.csv` contains the site/species/group metadata, `Duration`, and selected acoustic measurement families. The suffixes `Mean`, `Maximum`, `Minimum`, `Start`, and `End` identify the statistic calculated over a whistle. Frequency-change, entropy, harmonicity, vibrato, and other derived measurements retain Luscinia's definitions and native output scales. Consult the manuscript/ESM and Luscinia documentation for their measurement conventions before assigning physical units or combining these columns with exports from other software.

`msg_full_it_167.csv` contains `name` (source contour identifier), `Group` (social context), `Recording` (recording label), `ctrlength` (source contour-duration metadata), `length` (number of populated contour positions), the `contour_...` frequency-sequence fields, `tempres` (source temporal-resolution metadata), `category` (ARTwarp assignment), and `match` (reported ARTwarp similarity/match score). Empty sequence cells pad contours of different lengths. Use `category` frequencies within each context to construct abundance vectors for Hill-diversity analyses. Consult the extraction/export methods before reconstructing an absolute time axis from contour metadata.

### Field workbook

The workbook retains field-recording layouts, including introductory rows, merged headings, blank formatting rows, comments, and mixed date formats. Read the appropriate sheet/header row rather than treating every sheet as a rectangular analysis table.

| Sheet | Header row | Contents |
| --- | --- | --- |
| `Daily effort` | 1 | Project, lead, vessel, date, departure/return times, and comments. |
| `Effort codes` | 1 | Survey-effort abbreviations and their descriptions. |
| `Weather conditions` | 4 | Date, boat, time, cloud cover (%), Beaufort, swell/chop (m), sightability, salinity (ppt), temperature (C), Secchi depth (m), dissolved oxygen (mg/L), waypoint, coordinates, and comments. |
| `Effort sequences` | 1 | Project, boat, date/time, waypoint, survey type, effort code, and observers. |
| `Sightings CostaRica` | 7 | Date/trip/boat/group, species context, begin/end waypoints and times, coordinates, species-specific group-size estimates, group classification/formation, behavior, vessel response, depth (ft), recording/photo/video references, notes, and observers. |
| `Focal Follow` | 2 | Repeated observations of date/species/group, time, coordinates, behavior, other behavior, species-specific group-size estimates, and comments. The first `Min/Max/Best` block is Guiana and the second is bottlenose. |
| `Observers` | 3 | Observer names and participation by field season. |
| `Sightings Panama` | 2 | Sighting, location, group-size, behavioral, recording, and observer fields for Panama observations. |

Workbook latitude/longitude headings specify decimal degrees. Retain original coordinate signs and check field conventions before mapping records. The field notes describe Beaufort as 0–5 and sightability as 1–5, from very poor to excellent. Unspecified field abbreviations and free-text comments are retained as recorded; source formatting should not be interpreted as a standardized numeric codebook.

### Exact CSV column inventories

The following lists preserve the exported column names of processed metadata and summary tables; definitions shared across files are given above.

**`00_empirical_MSG_encounter_compositions.csv`**

`encounter_id`, `date`, `group_number`, `guiana_best`, `bottlenose_best`, `n_whistles`, `acoustic_recording`, `acoustic_files`, `expected_guiana_prop_equal_rate`, `expected_guiana_prop_pooled`, `expected_guiana_prop_median`.

**`02_ENCOUNTER_OOF_SSG_probabilities_AVERAGED.csv`**

`rf_row_id`, `truth`, `song_name`, `recording_id`, `encounter_id`, `day_id`, `seed_sd`, `n_seed_predictions`, `p_G`.

**`02_ENCOUNTER_true_MSG_probabilities_ENSEMBLE.csv`**

`rf_row_id`, `song_name`, `recording_id`, `model_sd`, `n_model_predictions`, `p_G`.

**`03_DAY_OOF_SSG_probabilities_AVERAGED.csv`**

`rf_row_id`, `truth`, `song_name`, `recording_id`, `encounter_id`, `day_id`, `seed_sd`, `n_seed_predictions`, `p_G`.

**`03_DAY_true_MSG_probabilities_ENSEMBLE.csv`**

`rf_row_id`, `song_name`, `recording_id`, `model_sd`, `n_model_predictions`, `p_G`.

**`04_ENCOUNTER_BALANCED_reference_ratios.csv`**

`reference`, `target_guiana_percent`, `scheme`, `requested_guiana_percent`, `realized_guiana_percent`, `realized_bottlenose_percent`, `n_guiana`, `n_bottlenose`, `n_total`, `n_reps`, `ks_D_median`, `ks_D_lo`, `ks_D_hi`, `MSG_minus_artificial_mean_p_G_median`, `MSG_minus_artificial_mean_p_G_lo`, `MSG_minus_artificial_mean_p_G_hi`, `excess_MSG_ambiguity_median`, `excess_MSG_ambiguity_lo`, `excess_MSG_ambiguity_hi`, `excess_MSG_entropy_median`, `excess_MSG_entropy_lo`, `excess_MSG_entropy_hi`.

**`07_analysis_whistle_counts_by_sighting.csv`**

`analysis_context`, `date`, `group_number`, `n_whistles`, `n_acoustic_files`, `acoustic_files`.

**`09_biological_reference_diversity_BOTH.csv`**

`requested_guiana_percent`, `realized_guiana_percent`, `realized_bottlenose_percent`, `n_guiana`, `n_bottlenose`, `order_q`, `hill_metric`, `n_successful_reps`, `true_qd_median`, `artificial_qd_median`, `artificial_qd_lo`, `artificial_qd_hi`, `difference_median`, `difference_lo`, `difference_hi`, `abs_difference_median`, `artificial_true_ratio_median`, `prop_artificial_above_true`, `prop_artificial_below_true`, `analysis`.

**`09_database_sightings_collapsed.csv`**

`record_id`, `date`, `boat`, `group_number`, `group_type`, `species_overall`, `behaviour`, `acoustic_recording`, `guiana_min`, `guiana_max`, `guiana_best`, `bottlenose_min`, `bottlenose_max`, `bottlenose_best`, `total_min`, `total_max`, `total_best`, `guiana_prop_best`, `bottlenose_prop_best`.

**`20_MSG_expected_additive_ratios_by_sighting.csv`**

`analysis_context`, `date`, `group_number`, `n_whistles`, `n_acoustic_files`, `acoustic_files`, `n_audio_files_matched`, `recording_duration_min`, `acoustic_files_with_duration`, `record_id`, `boat`, `group_type`, `species_overall`, `behaviour`, `acoustic_recording`, `guiana_min`, `guiana_max`, `guiana_best`, `bottlenose_min`, `bottlenose_max`, `bottlenose_best`, `total_min`, `total_max`, `total_best`, `guiana_prop_best`, `bottlenose_prop_best`, `correct_database_type`, `n_correct_database_records`, `boat2_available`, `selected_database_row`, `whistles_per_min`, `n_dolphins_best`, `dolphin_minutes`, `whistles_per_dolphin_min`, `expected_guiana_prop_equal_rate`, `expected_tt_prop_equal_rate`, `expected_guiana_output_pooled`, `expected_tt_output_pooled`, `expected_guiana_prop_pooled`, `expected_tt_prop_pooled`, `expected_guiana_output_median`, `expected_tt_output_median`, `expected_guiana_prop_median`, `expected_tt_prop_median`, `expected_total_whistles_per_min_pooled`, `expected_total_whistles_per_min_median`, `observed_msg_whistles_per_min`, `observed_expected_ratio_pooled`, `observed_expected_ratio_median`.

**`RF_recording_to_encounter_crosswalk.csv`**

`individual_name`, `analysis_context`, `recording_id`, `recording_id_normalized_for_lookup`, `date`, `group_number`, `mapping_method`, `source_acoustic_id`, `n_rf_rows`, `encounter_id`, `day_id`.

**`WAV_recording_index_with_durations.csv`**

`wav_path`, `wav_name`, `wav_stem`, `filename_date_code`, `recording_number`, `recording_date`, `read_ok`, `sample_rate`, `samples`, `duration_sec`, `duration_min`.

## Software and package versions

The supplied laptop snapshot reports **R 4.4.3 (2025-02-28)**, platform **aarch64-apple-darwin20**, running under **macOS 26.5.2**, with locale **en_US.UTF-8** and time zone **America/New_York**. These are the environment details captured during README preparation, rather than a session log saved at the time of each analysis.

The table lists packages directly attached by the archived R scripts. Where the session log records a loaded version, that version is shown. Otherwise, the installed version or versions are listed. Multiple installed versions reflect the supplied package inventory; no choice between unobserved loaded versions is inferred.

| Package | Version information |
| --- | --- |
| `caret` | 7.0-1 (loaded in supplied session) |
| `data.table` | 1.17.0 (loaded in supplied session) |
| `dplyr` | 1.1.4 (loaded in supplied session) |
| `fs` | 1.6.6 (installed) |
| `ggplot2` | 3.5.2 (loaded in supplied session) |
| `ggrepel` | 0.9.6 (installed) |
| `grid` | 4.4.3 (loaded in supplied session) |
| `iNEXT` | 3.0.1 (installed) |
| `janitor` | 2.2.1 (installed) |
| `lubridate` | 1.9.4 (loaded in supplied session) |
| `patchwork` | 1.3.2, 1.3.0 (installed) |
| `randomForest` | 4.7-1.2 (installed) |
| `readr` | 2.1.5 (loaded in supplied session) |
| `readxl` | 1.4.5 (installed) |
| `scales` | 1.4.0 (loaded in supplied session) |
| `tidyverse` | 2.0.0 (installed) |
| `tuneR` | 1.4.7 (installed) |
| `vegan` | 2.6-10 (loaded in supplied session) |

The complete package inventory and session details are provided in `R_package_versions.csv` and `R_sessionInfo.txt`, including transitive dependencies. Package installation for a new environment can begin with:

```r
install.packages(c(
  "tidyverse", "readxl", "lubridate", "fs", "janitor",
  "ggplot2", "vegan", "caret", "ggrepel", "randomForest",
  "data.table", "iNEXT", "patchwork", "scales", "tuneR"
))
```

This command installs the versions available from the configured package repository. Use the version records above when reconstructing the documented laptop environment. `grid` is supplied with R.

Raven Pro, Luscinia, Beluga, and ARTwarp are upstream tools for signal selection, acoustic measurement, extraction, or categorization. The R scripts begin from their exported data rather than implementing all upstream acoustic-processing steps. Raven Pro 1.6 is specified in the manuscript. The ARTwarp software citation is https://doi.org/10.5281/zenodo.7713615. Exact versions of other upstream applications should be taken from retained project/software records when available.

## Methods and protocol references

The manuscript and ESM provide the methods for field observations, recording, whistle selection, acoustic measurements, category assignment, and statistical comparisons. The related methodological framework is described in:

Austin et al. (2025). *A computational framework to characterize and compare the tonal repertoires of toothed whales*. Methods in Ecology and Evolution. https://doi.org/10.1111/2041-210X.70065

Software resources cited in the paper include Luscinia (https://github.com/rflachlan/Luscinia/releases), Beluga (https://soundanalysis.wp.st-andrews.ac.uk), and ARTwarp (https://doi.org/10.5281/zenodo.7713615). No separate protocols.io record is specified in this repository.

Beluga extraction was semi-automatic: the user selected a signal with a box and the contour was extracted using peak frequency. The Noise Filter function was applied before extraction. Settings were peak-frequency extraction, FFT length 2048, frame length 512, frame overlap 87%, and harmonics excluded. ARTwarp used a 96% similarity threshold, following the variance-ratio criterion analysis described in Austin et al. (2025).

## Running the analyses

### Setup and local paths

1. Download and extract the archived release, retaining the `data/` and `scripts/` folders together.
2. Install the required R packages and open an R session.
3. In each script to be run, replace `InsertYourFilePathHere` with the absolute path to the extracted project folder. Setting only the R working directory does not replace these explicit paths.
4. For `14_figure4.R` and `15_figure5.R`, set `ROOT <- project_root` immediately after defining `project_root`, because the figure scripts use `ROOT` when constructing paths.
5. When reconstructing field/audio metadata, configure the raw audio and contour locations in script 01. Contour preparation and the common sampling manifest use individual `.ctr` files in `data/contours/`. Provide those upstream inputs, or use previously generated products for analyses that start from them.
6. Keep generated products in the output directories named by the scripts. Output numbers are internal to an analysis folder and do not indicate a single shared repository-wide sequence.

The original WAV recordings, individual contour files, and upstream application project files are separate inputs to the relevant preparation steps. The processed CSV exports can be inspected directly without those upstream files. A full rerun of a step requires every input named by that step.

### Script guide

| Script | Purpose and principal dependencies |
| --- | --- |
| `01_reconstruct_sighting_dataset.R` | Reconstructs analyzed-whistle counts, collapsed sightings, and audio duration information from field records and upstream recording/contour inputs. Writes to `results/reviewer_sighting_counts/`. |
| `02_whistle_rates_and_reference_ratios.R` | Joins sighting, whistle-count, and recording-duration products; calculates group composition, whistle production rates, and additive reference ratios. Reads the products of script 01. |
| `03_common_ratio_sweep_manifest.R` | Builds the shared Monte Carlo sampling manifest from the contour-file pools and reference-ratio grid; saves `results/ratio_sweep_common/COMMON_ratio_sweep_manifest.rds`. |
| `04_permanova_permdisp_and_pca.R` | Prepares acoustic features and performs PCA, PERMANOVA, PERMDISP, and targeted group contrasts from the selected measurement table. |
| `05_multivariate_ratio_sweep.R` | Compares natural MSG multivariate structure with artificial mixtures using the common manifest and selected acoustic measurements. |
| `06_multivariate_targeted_permutation_tests.R` | Runs targeted multivariate permutation comparisons at selected mixture ratios using the common manifest and acoustic data. |
| `07_multivariate_encounter_null.R` | Tests encounter-specific multivariate additive expectations using acoustic data, the crosswalk, and encounter compositions generated by script 10. |
| `08_rf_grouped_cross_validation.R` | Fits repeated encounter- and day-grouped Random Forest models from the paired acoustic tables and crosswalk, producing performance summaries and SSG/MSG probabilities in `results/rf_grouped_cv_BALANCED/`. |
| `09_rf_ratio_sweep.R` | Compares natural-MSG probability distributions with artificial mixtures using grouped RF predictions and the common manifest. |
| `10_rf_encounter_null.R` | Constructs encounter compositions from script 02 products and runs encounter-specific RF additive-null comparisons using grouped model predictions. Writes to `results/rf_encounter_null/`. |
| `11_diversity_ratio_sweep.R` | Calculates fixed-size and coverage-standardized diversity across artificial-mixture ratios using ARTwarp categories and the common manifest. |
| `12_diversity_encounter_null.R` | Calculates encounter-specific and pooled diversity null comparisons using ARTwarp assignments, the crosswalk, and script 10 encounter compositions. |
| `13_figure2.R` | Produces the sympatry/allopatry figure using objects prepared by script 04 and embedded diversity estimates. Run immediately after script 04 in the same R session. |
| `14_figure4.R` | Produces the multivariate/additive-expectation and RF probability figure using the multivariate sweep and RF prediction/reference products. |
| `15_figure5.R` | Produces the diversity figure from ARTwarp data and reference-diversity summaries. |

A dependency-respecting execution order is:

`01 → 02 → 03 → 04 → 13 → 05 → 06 → 08 → 09 → 10 → 07 → 12 → 11 → 14 → 15`.

Only run the branches needed for the intended analysis. Scripts 07 and 12 follow script 10 because they read its encounter-composition product. Script 13 follows script 04 in the same session because it uses objects that script 04 creates. Full regeneration of the common ratio-sweep branch requires the contour inputs used by script 03 or its previously generated sampling manifest.

### Starting from included processed products

Selected intermediate products are supplied in `data/`, while downstream scripts look for them under `results/`. The following R code copies those included files into the expected locations without replacing existing results. Replace the example project path first.

```r
project_root <- "/absolute/path/to/extracted/project"

stage_file <- function(filename, folder) {
  destination <- file.path(project_root, "results", folder)
  dir.create(destination, recursive = TRUE, showWarnings = FALSE)
  target <- file.path(destination, filename)
  if (!file.exists(target)) {
    ok <- file.copy(file.path(project_root, "data", filename), target)
    if (!ok) stop("Could not stage: ", filename)
  }
}

for (f in c(
  "07_analysis_whistle_counts_by_sighting.csv",
  "09_database_sightings_collapsed.csv",
  "WAV_recording_index_with_durations.csv",
  "20_MSG_expected_additive_ratios_by_sighting.csv"
)) stage_file(f, "reviewer_sighting_counts")

for (f in c(
  "02_ENCOUNTER_OOF_SSG_probabilities_AVERAGED.csv",
  "02_ENCOUNTER_true_MSG_probabilities_ENSEMBLE.csv",
  "03_DAY_OOF_SSG_probabilities_AVERAGED.csv",
  "03_DAY_true_MSG_probabilities_ENSEMBLE.csv"
)) stage_file(f, "rf_grouped_cv_BALANCED")

stage_file("00_empirical_MSG_encounter_compositions.csv", "rf_encounter_null")
stage_file("04_ENCOUNTER_BALANCED_reference_ratios.csv", "rf_ratio_sweep")
stage_file("09_biological_reference_diversity_BOTH.csv", "diversity_ratio_sweep")
```

For example, the supplied metadata can support script 02 without rebuilding raw-audio metadata, and the supplied grouped predictions can be used by script 10. Scripts 07 and 12 can then use encounter-composition products from script 10. To refit the classifier, run script 08 from the paired measurement tables and crosswalk. Set paths within each script before sourcing it.

### Principal analysis settings

- Acoustic preprocessing removes invariant variables, filters correlated predictors at |r| ≥ 0.90, and standardizes retained features as described in the paper. For RF cross-validation, preprocessing is estimated within each training fold.
- The additive-mixture sweep spans 0–100% Guiana contribution in one-percentage-point steps and includes biologically informed reference ratios between grid points. Realized ratios reflect integer whistle counts.
- The common manifest uses repeated sampling without replacement with shared sampling orders across ratios, allowing paired comparisons along the sweep. The manifest settings specify 100 repetitions and seed 20260902.
- The RF models use balanced class sampling, 500 trees, and repeated grouped cross-validation. The code defines the precise fold allocation, seeds, and predictor settings.
- RF summaries compare distributions of predicted probabilities, including KS distance, ambiguity, and entropy. Encounter-specific null settings are defined at the start of their scripts.
- Diversity uses fine-scale ARTwarp categories and Hill orders q=0, 1, and 2. Coverage-standardized analyses use target sample coverage 0.842 (84.2%). Fixed-size empirical and coverage-standardized products are identified separately.
- Broad contour-shape summaries in the paper are descriptive classifications of ARTwarp reference contours; they are distinct from the acoustic classifier's species probabilities and from fine-scale category abundances.

Changing seeds, sampling grids, coverage, filtering, or the included whistle pools changes the analysis and may change derived values. Preserve the archived settings when reproducing the associated study. Generated tables include the analysis choices needed to identify their processing stage.

## Outputs and use

The R scripts create named subfolders under `results/` containing intermediate metadata, prediction tables, resampling summaries, multivariate test results, diversity comparisons, and manuscript figure files. Figure scripts write to `results/manuscript_figures/`. Keep outputs from separate runs in separate project copies to avoid mixing alternative settings. Some figure helpers search recursively for matching result filenames; ensure the intended version is the one available to the script.

This README describes the archived inputs and code workflow. It does not substitute for the manuscript/ESM when interpreting the biological hypotheses, sampling design, or statistical results.
