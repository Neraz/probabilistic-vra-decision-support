# ==============================================================================
# 06_ml_features.R
#
# Purpose:
#   Construct the leakage-free predictor matrix for the ML surrogate.
#
# Inputs:
#   Module 02:
#       simulated agronomic experiments and observed yield data
#
#   Module 05:
#       120,000 dataset-context combinations
#       Bayesian target p_VRA
#       Bayesian recommendation
#       known simulation truth
#
# Scientific principle:
#
#   Predictors must be available BEFORE running the full Bayesian framework.
#
#   Therefore predictors may contain:
#       - experimental design information
#       - observed yield-response descriptors
#       - spatial/economic decision context
#
#   They MUST NOT contain:
#       - Bayesian posterior quantities
#       - stacking / LOO diagnostics
#       - model eligibility
#       - simulation-truth biological parameters
#       - true economic outcomes
#
# Canonical zone ordering:
#
#   Zone A = zone with lower observed linear N-response slope
#   Zone B = zone with higher observed linear N-response slope
#
#   Ties:
#       1. lower observed mean yield -> Zone A
#       2. original zone label as deterministic final tie-break
#
#   This prevents the surrogate from exploiting the arbitrary original
#   Zone 1 / Zone 2 simulation labels.
#
# Primary target:
#
#   p_VRA = P(net VRA benefit > MERB | data)
#
# Biological generalization:
#
#   5 grouped folds at the biological-environment level.
#   All six agronomic datasets from an environment remain in the same fold.
#
# Context generalization:
#
#   80 development contexts
#   20 completely held-out contexts
#
# Output:
#   Output/ML_Surrogate/Features_Implementable/ml_feature_results.rds
#
# ==============================================================================


# ==============================================================================
# 1. CLEAN SESSION
# ==============================================================================

rm(list = ls())
gc()

options(
  stringsAsFactors = FALSE,
  dplyr.summarise.inform = FALSE
)


# ==============================================================================
# 2. PACKAGES
# ==============================================================================

required_packages <- c(
  "dplyr",
  "tidyr",
  "purrr",
  "tibble",
  "readr"
)

missing_packages <- required_packages[
  !vapply(
    required_packages,
    requireNamespace,
    logical(1),
    quietly = TRUE
  )
]

if (length(missing_packages) > 0L) {

  stop(
    "Missing required package(s): ",
    paste(
      missing_packages,
      collapse = ", "
    )
  )
}

library(dplyr)
library(tidyr)
library(purrr)
library(tibble)
library(readr)


# ==============================================================================
# 3. PATHS
# ==============================================================================

source_frames <- lapply(sys.frames(), function(frame) frame$ofile)
source_frames <- Filter(Negate(is.null), source_frames)

if (length(source_frames) == 0L) {
  stop("Run this script using source().")
}

script_file <- normalizePath(tail(source_frames, 1L)[[1L]], mustWork = TRUE)
ml_dir <- dirname(script_file)
project_dir <- dirname(ml_dir)

ml_root <- file.path(project_dir, "Simulations", "Output", "ML_Surrogate")


module_02_file <- file.path(
  ml_root,
  "Biological_Simulation",
  "ml_biological_simulation_results.rds"
)

module_05_file <- file.path(
  ml_root,
  "Context_Expansion_Implementable",
  "Production",
  "ml_context_expansion_results.rds"
)

output_dir <- file.path(
  ml_root,
  "Features_Implementable"
)


dir.create(
  output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)


output_file <- file.path(
  output_dir,
  "ml_feature_results.rds"
)


ml_table_csv_file <- file.path(
  output_dir,
  "ml_feature_table.csv"
)


feature_dictionary_csv_file <- file.path(
  output_dir,
  "ml_feature_dictionary.csv"
)


environment_fold_csv_file <- file.path(
  output_dir,
  "ml_environment_folds.csv"
)


# ==============================================================================
# 4. FROZEN MODULE 06 CONFIGURATION
# ==============================================================================

module_06_master_seed <- 20260903L

expected_n_datasets <- 1200L
expected_n_environments <- 200L
expected_n_contexts <- 100L
expected_n_rows <- 120000L

n_environment_folds <- 5L

expected_environments_per_fold <-
  expected_n_environments /
  n_environment_folds


if (
  expected_environments_per_fold !=
    as.integer(
      expected_environments_per_fold
    )
) {

  stop(
    "Number of biological environments is not divisible by number of folds."
  )
}


# ==============================================================================
# 5. LOAD FROZEN INPUTS
# ==============================================================================

if (!file.exists(module_02_file)) {

  stop(
    "Module 02 output not found:\n",
    module_02_file
  )
}


if (!file.exists(module_05_file)) {

  stop(
    "Module 05 output not found:\n",
    module_05_file
  )
}


cat(
  "Loading frozen Module 02 biological simulation...\n"
)

module_02 <-
  readRDS(
    module_02_file
  )


cat(
  "Loading frozen Module 05 context expansion...\n"
)

module_05 <-
  readRDS(
    module_05_file
  )


cat(
  "Frozen inputs loaded successfully.\n"
)


# ==============================================================================
# 6. IDENTIFY REQUIRED INPUT OBJECTS
# ==============================================================================

if (
  !"simulated_data" %in%
    names(module_02)
) {

  stop(
    "Module 02 does not contain `simulated_data`."
  )
}


if (
  !"expanded_context_results" %in%
    names(module_05)
) {

  stop(
    paste0(
      "Module 05 does not contain `expanded_context_results`.\n",
      "Available objects:\n",
      paste(
        names(module_05),
        collapse = ", "
      )
    )
  )
}


simulated_data <-
  module_02$simulated_data


context_results <-
  module_05$expanded_context_results


# ==============================================================================
# 7. VALIDATE REQUIRED RAW DATA COLUMNS
# ==============================================================================

required_simulation_columns <- c(
  "ml_dataset_id",
  "ml_environment_id",
  "zone",
  "n_rate",
  "observed_yield"
)


missing_simulation_columns <-
  setdiff(
    required_simulation_columns,
    names(simulated_data)
  )


if (
  length(
    missing_simulation_columns
  ) > 0L
) {

  stop(
    paste0(
      "Module 02 simulated_data is missing required column(s): ",
      paste(
        missing_simulation_columns,
        collapse = ", "
      ),
      "\nAvailable columns:\n",
      paste(
        names(simulated_data),
        collapse = ", "
      )
    )
  )
}


required_context_columns <- c(
  "experimental_dataset_id",
  "ml_environment_id",
  "context_id",
  "context_partition",
  "crop_price",
  "nitrogen_price",
  "zone_1_share",
  "zone_2_share",
  "vra_cost",
  "merb",
  "p_vra",
  "bayesian_recommend_vra",
  "true_vra_worthwhile",
  "true_net_benefit",
  "true_gross_benefit",
  "realized_vra_worthwhile",
  "realized_net_benefit",
  "realized_gross_benefit",
  "bayesian_decision_class"
)


missing_context_columns <-
  setdiff(
    required_context_columns,
    names(context_results)
  )


if (
  length(
    missing_context_columns
  ) > 0L
) {

  stop(
    paste0(
      "Module 05 context results are missing required column(s): ",
      paste(
        missing_context_columns,
        collapse = ", "
      )
    )
  )
}


# ==============================================================================
# 8. RAW DATA STRUCTURAL VALIDATION
# ==============================================================================

if (
  n_distinct(
    simulated_data$
      ml_dataset_id
  ) !=
    expected_n_datasets
) {

  stop(
    "Module 02 does not contain exactly 1200 datasets."
  )
}


if (
  n_distinct(
    simulated_data$
      ml_environment_id
  ) !=
    expected_n_environments
) {

  stop(
    "Module 02 does not contain exactly 200 biological environments."
  )
}


if (
  nrow(
    context_results
  ) !=
    expected_n_rows
) {

  stop(
    "Module 05 does not contain exactly 120000 dataset-context rows."
  )
}


# ==============================================================================
# 8A. VERIFY ORIGINAL ZONE LABELS AGAINST MODULE 05
# ==============================================================================

normalize_zone <- function(x) {
  z <- tolower(trimws(as.character(x)))
  z <- gsub("[[:space:]_\\-]+", "", z)
  dplyr::case_when(
    z %in% c("zone1", "1", "z1") ~ 1L,
    z %in% c("zone2", "2", "z2") ~ 2L,
    TRUE ~ NA_integer_
  )
}

raw_zone_codes <- normalize_zone(simulated_data$zone)
if (anyNA(raw_zone_codes) || !setequal(unique(raw_zone_codes), c(1L, 2L))) {
  stop("Unexpected Module 02 zone labels: ",
       paste(unique(simulated_data$zone), collapse = ", "),
       ". Confirm the original zone-to-area-share mapping before proceeding.")
}

if (anyNA(simulated_data$observed_yield) ||
    any(!is.finite(simulated_data$observed_yield)) ||
    anyNA(simulated_data$n_rate) ||
    any(!is.finite(simulated_data$n_rate))) {
  stop("Observed yields and nitrogen rates must be finite and complete.")
}

if (anyNA(context_results$p_vra) ||
    any(!is.finite(context_results$p_vra))) {
  stop("Module 05 target contains missing or non-finite probabilities.")
}

# Do not change Module 02 data or original zone labels.

# ==============================================================================
# 9. EXPERIMENTAL DESIGN FEATURES
# ==============================================================================

cat(
  "Constructing experimental-design features...\n"
)


# ------------------------------------------------------------------------------
# Replication counts
# ------------------------------------------------------------------------------

replication_features <-
  simulated_data %>%

  count(
    ml_dataset_id,
    ml_environment_id,
    zone,
    n_rate,
    name = "n_rep"
  ) %>%

  group_by(
    ml_dataset_id,
    ml_environment_id
  ) %>%

  summarise(

    replicates_per_rate =
      as.integer(
        round(
          median(
            n_rep
          )
        )
      ),

    .groups = "drop"
  )


# ------------------------------------------------------------------------------
# Dataset-level design descriptors
# ------------------------------------------------------------------------------

dataset_design_features <-
  simulated_data %>%

  group_by(
    ml_dataset_id,
    ml_environment_id
  ) %>%

  summarise(

    n_n_rates =
      n_distinct(
        n_rate
      ),

    total_observations =
      n(),

    min_n_rate =
      min(
        n_rate
      ),

    max_n_rate =
      max(
        n_rate
      ),

    .groups = "drop"
  ) %>%

  left_join(
    replication_features,
    by = c(
      "ml_dataset_id",
      "ml_environment_id"
    )
  )


# ------------------------------------------------------------------------------
# N-spacing descriptors
# ------------------------------------------------------------------------------

n_spacing_features <-
  simulated_data %>%

  distinct(
    ml_dataset_id,
    n_rate
  ) %>%

  arrange(
    ml_dataset_id,
    n_rate
  ) %>%

  group_by(
    ml_dataset_id
  ) %>%

  summarise(

    n_rate_range =
      max(n_rate) -
      min(n_rate),

    mean_n_spacing =
      mean(
        diff(
          sort(
            unique(
              n_rate
            )
          )
        )
      ),

    min_n_spacing =
      min(
        diff(
          sort(
            unique(
              n_rate
            )
          )
        )
      ),

    max_n_spacing =
      max(
        diff(
          sort(
            unique(
              n_rate
            )
          )
        )
      ),

    sd_n_spacing =
      if_else(

        length(
          unique(
            n_rate
          )
        ) > 2L,

        sd(
          diff(
            sort(
              unique(
                n_rate
              )
            )
          )
        ),

        0
      ),

    regular_spacing =
      as.integer(

        max(
          diff(
            sort(
              unique(
                n_rate
              )
            )
          )
        ) -

        min(
          diff(
            sort(
              unique(
                n_rate
              )
            )
          )
        ) < 1e-10
      ),

    .groups = "drop"
  )


# ------------------------------------------------------------------------------
# Combine design and spacing features
# ------------------------------------------------------------------------------

dataset_design_features <-
  dataset_design_features %>%

  left_join(
    n_spacing_features,
    by = "ml_dataset_id"
  )

# ==============================================================================
# 10. OBSERVED YIELD MEANS BY N RATE
# ==============================================================================

observed_rate_means <-
  simulated_data %>%

  group_by(
    ml_dataset_id,
    ml_environment_id,
    zone,
    n_rate
  ) %>%

  summarise(

    mean_yield_at_rate =
      mean(
        observed_yield
      ),

    .groups =
      "drop"
  )


# ==============================================================================
# 11. HELPER: SIMPLE OBSERVED RESPONSE DESCRIPTORS
# ==============================================================================

calculate_zone_descriptors <- function(
  zone_data
) {

  dataset_id <-
    unique(
      zone_data$
        ml_dataset_id
    )


  environment_id <-
    unique(
      zone_data$
        ml_environment_id
    )


  zone_name <-
    unique(
      zone_data$
        zone
    )


  if (
    length(dataset_id) !=
      1L ||
      length(environment_id) !=
      1L ||
      length(zone_name) !=
      1L
  ) {

    stop(
      "Zone descriptor input does not identify one unique dataset-zone."
    )
  }


  # ---------------------------------------------------------------------------
  # Raw observed-yield summaries
  # ---------------------------------------------------------------------------

  observed_mean_yield <-
    mean(
      zone_data$
        observed_yield
    )


  observed_sd_yield <-
    sd(
      zone_data$
        observed_yield
    )


  observed_min_yield <-
    min(
      zone_data$
        observed_yield
    )


  observed_max_yield <-
    max(
      zone_data$
        observed_yield
    )


  observed_yield_range <-
    observed_max_yield -
    observed_min_yield


  # ---------------------------------------------------------------------------
  # Mean response at each tested N rate
  # ---------------------------------------------------------------------------

  rate_means <-
    zone_data %>%

    group_by(
      n_rate
    ) %>%

    summarise(

      mean_yield =
        mean(
          observed_yield
        ),

      .groups =
        "drop"
    ) %>%

    arrange(
      n_rate
    )


  lowest_n <-
    min(
      rate_means$
        n_rate
    )


  highest_n <-
    max(
      rate_means$
        n_rate
    )


  yield_at_lowest_n <-
    rate_means %>%

    filter(
      n_rate ==
        lowest_n
    ) %>%

    pull(
      mean_yield
    )


  yield_at_highest_n <-
    rate_means %>%

    filter(
      n_rate ==
        highest_n
    ) %>%

    pull(
      mean_yield
    )


  low_high_yield_change <-
    yield_at_highest_n -
    yield_at_lowest_n


  # ---------------------------------------------------------------------------
  # N rate giving maximum observed mean yield
  #
  # If multiple N rates tie, use the lowest one.
  # ---------------------------------------------------------------------------

  maximum_rate_mean <-
    max(
      rate_means$
        mean_yield
    )


  n_at_max_observed_mean_yield <-
    min(
      rate_means$
        n_rate[
          rate_means$
            mean_yield ==
            maximum_rate_mean
        ]
    )


  # ---------------------------------------------------------------------------
  # Simple OLS linear response descriptor
  # ---------------------------------------------------------------------------

  linear_fit <-
    lm(
      observed_yield ~
        n_rate,
      data =
        zone_data
    )


  observed_linear_slope <-
    unname(
      coef(
        linear_fit
      )[
        "n_rate"
      ]
    )


  # ---------------------------------------------------------------------------
  # Simple quadratic descriptive coefficient
  #
  # This is NOT a Bayesian estimate and is used only as a cheap observed-data
  # feature.
  # ---------------------------------------------------------------------------

  quadratic_fit <-
    lm(
      observed_yield ~
        n_rate +
        I(n_rate^2),
      data =
        zone_data
    )


  observed_quadratic_coefficient <-
    unname(
      coef(
        quadratic_fit
      )[
        "I(n_rate^2)"
      ]
    )


  tibble(

    ml_dataset_id =
      dataset_id,

    ml_environment_id =
      environment_id,

    original_zone =
      zone_name,

    observed_mean_yield =
      observed_mean_yield,

    observed_sd_yield =
      observed_sd_yield,

    observed_min_yield =
      observed_min_yield,

    observed_max_yield =
      observed_max_yield,

    observed_yield_range =
      observed_yield_range,

    yield_at_lowest_n =
      yield_at_lowest_n,

    yield_at_highest_n =
      yield_at_highest_n,

    low_high_yield_change =
      low_high_yield_change,

    observed_linear_slope =
      observed_linear_slope,

    observed_quadratic_coefficient =
      observed_quadratic_coefficient,

    n_at_max_observed_mean_yield =
      n_at_max_observed_mean_yield
  )
}


# ==============================================================================
# 12. CALCULATE DESCRIPTORS FOR ALL 2400 DATASET-ZONES
# ==============================================================================

cat(
  "Constructing observed zone-response descriptors...\n"
)


zone_descriptors <-
  simulated_data %>%

  group_by(
    ml_dataset_id,
    ml_environment_id,
    zone
  ) %>%

  group_split() %>%

  map_dfr(
    calculate_zone_descriptors
  )


if (
  nrow(
    zone_descriptors
  ) !=
    expected_n_datasets *
      2L
) {

  stop(
    "Expected exactly 2400 dataset-zone descriptor rows."
  )
}


# ==============================================================================
# 13. CANONICALIZE ZONES USING OBSERVED DATA ONLY
# ==============================================================================

cat(
  "Canonicalizing zone labels using observed response slopes...\n"
)


# ------------------------------------------------------------------------------
# Ranking rule:
#
# 1. lower observed linear slope
# 2. lower observed mean yield
# 3. original zone label
#
# First row = Zone A
# Second row = Zone B
# ------------------------------------------------------------------------------

zone_canonicalization <-
  zone_descriptors %>%

  arrange(
    ml_dataset_id,
    observed_linear_slope,
    observed_mean_yield,
    original_zone
  ) %>%

  group_by(
    ml_dataset_id
  ) %>%

  mutate(

    canonical_zone =
      c(
        "A",
        "B"
      )

  ) %>%

  ungroup()


canonicalization_check <-
  zone_canonicalization %>%

  count(
    ml_dataset_id,
    canonical_zone,
    name =
      "n"
  )


if (
  any(
    canonicalization_check$
      n !=
      1L
  )
) {

  stop(
    "Canonical zone assignment is not unique."
  )
}


# ==============================================================================
# 14. CREATE CANONICAL AGRONOMIC FEATURES
# ==============================================================================

descriptor_names <- c(
  "observed_mean_yield",
  "observed_sd_yield",
  "observed_min_yield",
  "observed_max_yield",
  "observed_yield_range",
  "yield_at_lowest_n",
  "yield_at_highest_n",
  "low_high_yield_change",
  "observed_linear_slope",
  "observed_quadratic_coefficient",
  "n_at_max_observed_mean_yield"
)


zone_A <-
  zone_canonicalization %>%

  filter(
    canonical_zone ==
      "A"
  ) %>%

  select(
    ml_dataset_id,
    ml_environment_id,
    original_zone_A =
      original_zone,
    all_of(
      descriptor_names
    )
  )


zone_B <-
  zone_canonicalization %>%

  filter(
    canonical_zone ==
      "B"
  ) %>%

  select(
    ml_dataset_id,
    original_zone_B =
      original_zone,
    all_of(
      descriptor_names
    )
  )


# ------------------------------------------------------------------------------
# Rename descriptor columns before joining
# ------------------------------------------------------------------------------

names(zone_A)[
  names(zone_A) %in%
    descriptor_names
] <-
  paste0(
    descriptor_names,
    "_A"
  )


names(zone_B)[
  names(zone_B) %in%
    descriptor_names
] <-
  paste0(
    descriptor_names,
    "_B"
  )


canonical_zone_data <-
  zone_A %>%

  left_join(
    zone_B,
    by =
      "ml_dataset_id"
  )


# ------------------------------------------------------------------------------
# Create label-invariant mean and signed B-A contrasts.
#
# Because A/B ordering is deterministic and based on observed data,
# these quantities retain which response pattern belongs to which area share.
# ------------------------------------------------------------------------------

for (
  descriptor in
    descriptor_names
) {

  col_A <-
    paste0(
      descriptor,
      "_A"
    )

  col_B <-
    paste0(
      descriptor,
      "_B"
    )

  mean_name <-
    paste0(
      descriptor,
      "_mean"
    )

  difference_name <-
    paste0(
      descriptor,
      "_difference_B_minus_A"
    )


  canonical_zone_data[[mean_name]] <-
    (
      canonical_zone_data[[col_A]] +
        canonical_zone_data[[col_B]]
    ) /
      2


  canonical_zone_data[[difference_name]] <-
    canonical_zone_data[[col_B]] -
    canonical_zone_data[[col_A]]
}


# ------------------------------------------------------------------------------
# Keep only canonicalization metadata plus compact mean/contrast representation.
#
# The raw A/B values are mathematically reconstructible from mean and contrast,
# so retaining both would be redundant.
# ------------------------------------------------------------------------------

agronomic_feature_names <-
  c(
    paste0(
      descriptor_names,
      "_mean"
    ),
    paste0(
      descriptor_names,
      "_difference_B_minus_A"
    )
  )


canonical_zone_features <-
  canonical_zone_data %>%

  select(
    ml_dataset_id,
    ml_environment_id,
    original_zone_A,
    original_zone_B,
    all_of(
      agronomic_feature_names
    )
  )


# ==============================================================================
# 15. JOIN EXPERIMENTAL DESIGN + AGRONOMIC FEATURES
# ==============================================================================

dataset_features <-
  dataset_design_features %>%

  left_join(
    canonical_zone_features %>%
      select(
        -original_zone_A,
        -original_zone_B
      ),
    by =
      c(
        "ml_dataset_id",
        "ml_environment_id"
      )
  )


if (
  nrow(
    dataset_features
  ) !=
    expected_n_datasets
) {

  stop(
    "Dataset feature table does not contain exactly 1200 rows."
  )
}


# ==============================================================================
# 16. CREATE CANONICAL AREA SHARE FOR EACH CONTEXT
# ==============================================================================

cat(
  "Canonicalizing spatial area shares...\n"
)


canonicalization_map <-
  canonical_zone_features %>%

  select(
    ml_dataset_id,
    original_zone_A,
    original_zone_B
  )


ml_feature_table <-
  context_results %>%

  left_join(
    canonicalization_map,
    by =
      c(
        "experimental_dataset_id" =
          "ml_dataset_id"
      )
  ) %>%

  mutate(

    zone_A_share =
      case_when(

        normalize_zone(original_zone_A) == 1L ~
          zone_1_share,

        normalize_zone(original_zone_A) == 2L ~
          zone_2_share,

        TRUE ~
          NA_real_
      ),

    zone_B_share =
      1 -
      zone_A_share,

    nitrogen_crop_price_ratio =
      nitrogen_price /
      crop_price
  )


if (
  any(
    is.na(
      ml_feature_table$
        zone_A_share
    )
  )
) {

  stop(
    "Canonical Zone A area share could not be calculated for all rows."
  )
}


# ==============================================================================
# 17. JOIN EXPERIMENTAL/AGRONOMIC FEATURES TO CONTEXT ROWS
# ==============================================================================

ml_feature_table <-
  ml_feature_table %>%

  left_join(
    dataset_features,
    by =
      c(
        "experimental_dataset_id" =
          "ml_dataset_id",
        "ml_environment_id"
      )
  )


if (
  nrow(
    ml_feature_table
  ) !=
    expected_n_rows
) {

  stop(
    "Feature join changed the expected number of rows."
  )
}


# ==============================================================================
# 18. FROZEN PREDICTOR SET
# ==============================================================================

design_predictor_names <- c(
  "n_n_rates",
  "replicates_per_rate",
  "total_observations",
  "min_n_rate",
  "max_n_rate",
  "n_rate_range",
  "mean_n_spacing",
  "min_n_spacing",
  "max_n_spacing",
  "sd_n_spacing",
  "regular_spacing"
)


context_predictor_names <- c(
  "crop_price",
  "nitrogen_price",
  "nitrogen_crop_price_ratio",
  "zone_A_share",
  "vra_cost",
  "merb"
)


predictor_names <- c(
  design_predictor_names,
  agronomic_feature_names,
  context_predictor_names
)


if (
  anyDuplicated(
    predictor_names
  )
) {

  stop(
    "Predictor-name list contains duplicates."
  )
}


missing_predictors <-
  setdiff(
    predictor_names,
    names(
      ml_feature_table
    )
  )


if (
  length(
    missing_predictors
  ) > 0L
) {

  stop(
    "Missing predictor(s): ",
    paste(
      missing_predictors,
      collapse = ", "
    )
  )
}


cat(
  "Frozen predictor count:",
  length(
    predictor_names
  ),
  "\n"
)


# ==============================================================================
# 19. EXPLICIT LEAKAGE BLACKLIST
# ==============================================================================

leakage_blacklist <- c(

  # ---------------------------------------------------------------------------
  # Simulation truth / biological truth
  # ---------------------------------------------------------------------------

  "true_eonr",
  "reference_eonr",
  "mean_reference_eonr",
  "zone_1_reference_eonr",
  "zone_2_reference_eonr",
  "eonr_gap",
  "quadratic_coefficient",
  "residual_sd",
  "intercept",
  "linear_coefficient",
  "expected_yield",
  "simulation_seed",


  # ---------------------------------------------------------------------------
  # True downstream economics
  # ---------------------------------------------------------------------------

  "true_zone_1_eonr",
  "true_zone_2_eonr",
  "true_uniform_eonr",
  "true_vra_profit",
  "true_uniform_profit",
  "true_gross_benefit",
  "true_net_benefit",
  "true_vra_worthwhile",
  "true_decision_margin",
  "realized_vra_profit",
  "realized_uniform_profit",
  "realized_gross_benefit",
  "realized_net_benefit",
  "realized_vra_worthwhile",
  "oracle_p_vra",
  "oracle_posterior_gross_benefit_mean",


  # ---------------------------------------------------------------------------
  # Bayesian/posterior quantities
  # ---------------------------------------------------------------------------

  "posterior_zone_1_eonr_mean",
  "posterior_zone_1_eonr_median",
  "posterior_zone_2_eonr_mean",
  "posterior_zone_2_eonr_median",
  "posterior_uniform_eonr_mean",
  "posterior_uniform_eonr_median",
  "posterior_gross_benefit_mean",
  "posterior_gross_benefit_median",
  "posterior_gross_benefit_q025",
  "posterior_gross_benefit_q975",
  "posterior_net_benefit_mean",
  "posterior_net_benefit_median",
  "posterior_net_benefit_q025",
  "posterior_net_benefit_q975",
  "posterior_mean_decision_margin",
  "p_vra",
  "bayesian_recommend_vra",


  # ---------------------------------------------------------------------------
  # Bayesian fitting diagnostics
  # ---------------------------------------------------------------------------

  "stacking_weights",
  "loo_reliability",
  "maximum_pareto_k",
  "eligible_models",
  "excluded_models",
  "candidate_diagnostics",
  "fit_acceptable",
  "zone_1_loo_status",
  "zone_2_loo_status",
  "worst_loo_status",
  "minimum_accepted_models",
  "recommended_zone_1_n",
  "recommended_zone_2_n",
  "recommended_uniform_n",


  # ---------------------------------------------------------------------------
  # IDs / grouping variables
  # ---------------------------------------------------------------------------

  "experimental_dataset_id",
  "ml_dataset_id",
  "ml_environment_id",
  "context_id"
)


predictor_leakage_overlap <-
  intersect(
    predictor_names,
    leakage_blacklist
  )


if (
  length(
    predictor_leakage_overlap
  ) > 0L
) {

  stop(
    paste0(
      "LEAKAGE DETECTED. Predictor list contains blacklisted variable(s): ",
      paste(
        predictor_leakage_overlap,
        collapse = ", "
      )
    )
  )
}


# ==============================================================================
# 20. TARGET / EVALUATION VARIABLES
# ==============================================================================

target_names <- c(
  "p_vra"
)


evaluation_variable_names <- c(
  "bayesian_recommend_vra",
  "true_vra_worthwhile",
  "true_gross_benefit",
  "true_net_benefit",
  "realized_vra_worthwhile",
  "realized_net_benefit",
  "realized_gross_benefit",
  "bayesian_decision_class"
)


metadata_names <- c(
  "experimental_dataset_id",
  "ml_environment_id",
  "context_id",
  "context_partition",
  "original_zone_A",
  "original_zone_B"
)


# ==============================================================================
# 21. CREATE BIOLOGICAL-ENVIRONMENT GROUPED FOLDS
# ==============================================================================

cat(
  "Creating 5 grouped biological-environment folds...\n"
)


environment_ids <-
  sort(
    unique(
      ml_feature_table$
        ml_environment_id
    )
  )


if (
  length(
    environment_ids
  ) !=
    expected_n_environments
) {

  stop(
    "Expected exactly 200 unique biological environments."
  )
}


set.seed(
  module_06_master_seed
)


random_environment_order <-
  sample(
    environment_ids,
    size =
      length(
        environment_ids
      ),
    replace =
      FALSE
  )


environment_fold_table <-
  tibble(

    ml_environment_id =
      random_environment_order,

    environment_fold =
      rep(
        seq_len(
          n_environment_folds
        ),
        length.out =
          expected_n_environments
      )
  ) %>%

  arrange(
    ml_environment_id
  )


fold_balance <-
  environment_fold_table %>%

  count(
    environment_fold,
    name =
      "n_environments"
  )


if (
  !all(
    fold_balance$
      n_environments ==
      expected_environments_per_fold
  )
) {

  stop(
    "Biological-environment folds are not balanced."
  )
}


ml_feature_table <-
  ml_feature_table %>%

  left_join(
    environment_fold_table,
    by =
      "ml_environment_id"
  )


if (
  any(
    is.na(
      ml_feature_table$
        environment_fold
    )
  )
) {

  stop(
    "Environment fold assignment missing for one or more rows."
  )
}


write_csv(
  environment_fold_table,
  environment_fold_csv_file
)


# ==============================================================================
# 22. DEFINE GENERALIZATION ROLE
# ==============================================================================

# For Module 15, fold k can be used as follows:
#
# Training:
#   context_partition == "development"
#   environment_fold != k
#
# Test A -- unseen biology:
#   development contexts
#   environment_fold == k
#
# Test B -- unseen contexts with seen biology:
#   held-out contexts
#   environment_fold != k
#
# Test C -- unseen biology + unseen contexts:
#   held-out contexts
#   environment_fold == k
#
# This variable is metadata only and is NOT an ML predictor.


# ==============================================================================
# 23. CREATE CLEAN ML DATA OBJECTS
# ==============================================================================

ml_predictors <-
  ml_feature_table %>%

  select(
    all_of(
      predictor_names
    )
  )


ml_target <-
  ml_feature_table %>%

  select(
    all_of(
      target_names
    )
  )


ml_metadata <-
  ml_feature_table %>%

  select(
    all_of(
      metadata_names
    ),
    environment_fold
  )


ml_evaluation <-
  ml_feature_table %>%

  select(
    all_of(
      evaluation_variable_names
    )
  )


# ==============================================================================
# 24. NUMERIC / MISSING-VALUE VALIDATION
# ==============================================================================

non_numeric_predictors <-
  predictor_names[
    !vapply(
      ml_predictors,
      is.numeric,
      logical(1)
    )
  ]


if (
  length(
    non_numeric_predictors
  ) > 0L
) {

  stop(
    "Non-numeric predictor(s) detected: ",
    paste(
      non_numeric_predictors,
      collapse = ", "
    )
  )
}


if (
  anyNA(
    ml_predictors
  )
) {

  missing_summary <-
    tibble(

      predictor =
        names(
          ml_predictors
        ),

      n_missing =
        vapply(
          ml_predictors,
          function(x) {
            sum(
              is.na(x)
            )
          },
          integer(1)
        )
    ) %>%

    filter(
      n_missing >
        0L
    )


  print(
    missing_summary,
    n = Inf
  )


  stop(
    "Missing predictor values detected."
  )
}


finite_predictor_check <-
  vapply(
    ml_predictors,
    function(x) {

      all(
        is.finite(x)
      )
    },
    logical(1)
  )


if (
  !all(
    finite_predictor_check
  )
) {

  stop(
    "One or more predictors contain non-finite values."
  )
}


if (
  anyNA(
    ml_target$p_vra
  ) ||
    any(
      !is.finite(
        ml_target$p_vra
      )
    ) ||
    any(
      ml_target$p_vra <
        0 |
        ml_target$p_vra >
        1
    )
) {

  stop(
    "Invalid p_vra target values detected."
  )
}


# ==============================================================================
# 25. VERIFY CONTEXT HOLDOUT STRUCTURE
# ==============================================================================

context_partition_check <-
  ml_feature_table %>%

  distinct(
    context_id,
    context_partition
  ) %>%

  count(
    context_partition,
    name =
      "n_contexts"
  )


development_context_count <-
  context_partition_check %>%

  filter(
    context_partition ==
      "development"
  ) %>%

  pull(
    n_contexts
  )


heldout_context_count <-
  context_partition_check %>%

  filter(
    context_partition ==
      "held_out"
  ) %>%

  pull(
    n_contexts
  )


# ==============================================================================
# 26. CHECK DATASET-ENVIRONMENT GROUPING
# ==============================================================================

dataset_environment_check <-
  ml_feature_table %>%

  distinct(
    experimental_dataset_id,
    ml_environment_id
  ) %>%

  count(
    experimental_dataset_id,
    name =
      "n_environment_ids"
  )


if (
  !all(
    dataset_environment_check$
      n_environment_ids ==
      1L
  )
) {

  stop(
    "One or more experimental datasets map to multiple biological environments."
  )
}


datasets_per_environment <-
  ml_feature_table %>%

  distinct(
    experimental_dataset_id,
    ml_environment_id
  ) %>%

  count(
    ml_environment_id,
    name =
      "n_datasets"
  )


if (
  !all(
    datasets_per_environment$
      n_datasets ==
      6L
  )
) {

  stop(
    "Expected exactly six agronomic datasets per biological environment."
  )
}


# ==============================================================================
# 26A. STRICT ALIGNMENT AND SPLIT INTEGRITY
# ==============================================================================

if (anyDuplicated(ml_feature_table[c("experimental_dataset_id", "context_id")])) {
  stop("Duplicated dataset-context combinations in ML feature table.")
}

if (anyNA(ml_feature_table[predictor_names])) {
  stop("Incomplete predictor matrix after joins.")
}

if (nrow(ml_feature_table) != nrow(context_results) ||
    !identical(as.character(ml_feature_table$experimental_dataset_id),
               as.character(context_results$experimental_dataset_id)) ||
    !identical(as.character(ml_feature_table$context_id),
               as.character(context_results$context_id)) ||
    !isTRUE(all.equal(ml_feature_table$p_vra, context_results$p_vra,
                      tolerance = 0))) {
  stop("Feature join changed the order or targets of Module 05 rows.")
}

if (anyNA(ml_feature_table$environment_fold) ||
    any(ml_feature_table$environment_fold < 1L |
        ml_feature_table$environment_fold > n_environment_folds)) {
  stop("Invalid biological-environment fold assignments.")
}

if (any(ml_feature_table$zone_A_share +
        (1 - ml_feature_table$zone_A_share) != 1)) {
  stop("Invalid canonical zone shares.")
}

if (any(ml_feature_table$bayesian_recommend_vra !=
        (ml_feature_table$p_vra >= 0.80))) {
  stop("Bayesian recommendation differs from frozen 0.80 threshold.")
}

if (any(ml_feature_table$realized_vra_worthwhile !=
        (ml_feature_table$realized_net_benefit > ml_feature_table$merb))) {
  stop("Realized VRA outcome is inconsistent with MERB.")
}

if (any(!is.finite(ml_feature_table$realized_net_benefit)) ||
    any(!is.finite(ml_feature_table$realized_gross_benefit))) {
  stop("Non-finite realized economic evaluation outcomes.")
}

if (n_distinct(ml_feature_table$context_id, ml_feature_table$context_partition) !=
    expected_n_contexts ||
    n_distinct(ml_feature_table$context_id) != expected_n_contexts) {
  stop("A context is assigned to multiple partitions.")
}

if (any(ml_feature_table$context_partition %in% c("development", "held_out") == FALSE)) {
  stop("Unexpected context partition label.")
}

# ==============================================================================
# 27. FEATURE DICTIONARY
# ==============================================================================

feature_dictionary <-
  tibble(

    feature =
      predictor_names,

    feature_group =
      case_when(

        feature %in%
          design_predictor_names ~
          "Experimental design",

        feature %in%
          agronomic_feature_names ~
          "Observed agronomic response",

        feature %in%
          context_predictor_names ~
          "Economic/spatial context",

        TRUE ~
          "Other"
      ),

    source =
      case_when(

        feature %in%
          design_predictor_names ~
          "Observed experimental design",

        feature %in%
          agronomic_feature_names ~
          "Observed yield data only",

        feature %in%
          context_predictor_names ~
          "Prespecified Module 05 decision context",

        TRUE ~
          NA_character_
      )
  )


write_csv(
  feature_dictionary,
  feature_dictionary_csv_file
)


# ==============================================================================
# 28. FINAL VALIDATION
# ==============================================================================

final_validation <-
  tribble(

    ~check,
    ~valid,

    "Expected number of ML rows",
    nrow(
      ml_feature_table
    ) ==
      expected_n_rows,

    "Exactly 1200 experimental datasets",
    n_distinct(
      ml_feature_table$
        experimental_dataset_id
    ) ==
      expected_n_datasets,

    "Exactly 200 biological environments",
    n_distinct(
      ml_feature_table$
        ml_environment_id
    ) ==
      expected_n_environments,

    "Exactly 100 contexts",
    n_distinct(
      ml_feature_table$
        context_id
    ) ==
      expected_n_contexts,

    "Exactly 80 development contexts",
    length(
      development_context_count
    ) ==
      1L &&
      development_context_count ==
      80L,

    "Exactly 20 held-out contexts",
    length(
      heldout_context_count
    ) ==
      1L &&
      heldout_context_count ==
      20L,

    "Exactly 5 biological-environment folds",
    n_distinct(
      ml_feature_table$
        environment_fold
    ) ==
      n_environment_folds,

    "Exactly 40 environments per fold",
    all(
      fold_balance$
        n_environments ==
        40L
    ),

    "Six experimental datasets per environment",
    all(
      datasets_per_environment$
        n_datasets ==
        6L
    ),

    "All predictors numeric",
    length(
      non_numeric_predictors
    ) ==
      0L,

    "No predictor missing values",
    !anyNA(
      ml_predictors
    ),

    "All predictor values finite",
    all(
      finite_predictor_check
    ),

    "No leakage-blacklist variable used as predictor",
    length(
      predictor_leakage_overlap
    ) ==
      0L,

    "p_vra target complete",
    !anyNA(
      ml_target$
        p_vra
    ),

    "p_vra target within [0,1]",
    all(
      ml_target$
        p_vra >=
        0 &
        ml_target$
          p_vra <=
        1
    ),

    "Canonical Zone A share within [0.2,0.8]",
    all(
      ml_feature_table$
        zone_A_share >=
        0.20 &
        ml_feature_table$
          zone_A_share <=
        0.80
    ),

    "Canonical zone identities complete",
    all(
      !is.na(
        ml_feature_table$
          original_zone_A
      )
    ) &&
      all(
        !is.na(
          ml_feature_table$
            original_zone_B
        )
      ),

    "Module 05 recommendation threshold preserved",
    all(ml_feature_table$bayesian_recommend_vra ==
        (ml_feature_table$p_vra >= 0.80)),

    "Realized outcomes preserve MERB decision",
    all(ml_feature_table$realized_vra_worthwhile ==
        (ml_feature_table$realized_net_benefit > ml_feature_table$merb)),

    "No duplicate dataset-context rows",
    !anyDuplicated(ml_feature_table[c("experimental_dataset_id", "context_id")]),

    "Predictor matrix row count equals target row count",
    nrow(
      ml_predictors
    ) ==
      nrow(
        ml_target
      )
  )


# ==============================================================================
# 29. SUMMARY TABLES
# ==============================================================================

feature_group_summary <-
  feature_dictionary %>%

  count(
    feature_group,
    name =
      "n_features"
  )


fold_summary <-
  ml_feature_table %>%

  distinct(
    ml_environment_id,
    environment_fold
  ) %>%

  count(
    environment_fold,
    name =
      "n_environments"
  )


row_partition_summary <-
  ml_feature_table %>%

  count(
    context_partition,
    name =
      "n_rows"
  ) %>%

  mutate(
    percent =
      100 *
      n_rows /
      sum(
        n_rows
      )
  )


target_summary <-
  ml_feature_table %>%

  summarise(

    n =
      n(),

    mean_p_vra =
      mean(
        p_vra
      ),

    sd_p_vra =
      sd(
        p_vra
      ),

    min_p_vra =
      min(
        p_vra
      ),

    q025_p_vra =
      unname(
        quantile(
          p_vra,
          0.025
        )
      ),

    median_p_vra =
      median(
        p_vra
      ),

    q975_p_vra =
      unname(
        quantile(
          p_vra,
          0.975
        )
      ),

    max_p_vra =
      max(
        p_vra
      )
  )


predictor_summary <-
  ml_predictors %>%

  summarise(
    across(
      everything(),
      list(
        min =
          ~min(.x),
        mean =
          ~mean(.x),
        max =
          ~max(.x)
      )
    )
  )


if (!all(final_validation$valid)) {
  print(final_validation, n = Inf)
  stop("Module 06 validation failed; output files were not saved.")
}

# ==============================================================================
# 30. SAVE ML-READY CSV
# ==============================================================================

# This CSV contains:
#   metadata
#   frozen predictors
#   target
#   evaluation outcomes
#
# IDs and outcomes remain explicitly distinguishable from predictor_names.


ml_export_table <-
  bind_cols(

    ml_metadata,

    ml_predictors,

    ml_target,

    ml_evaluation
  )


write_csv(
  ml_export_table,
  ml_table_csv_file
)


# ==============================================================================
# 31. SAVE FROZEN MODULE 06 OUTPUT
# ==============================================================================

module_06_results <-
  list(

    module =
      "06_ml_features",

    created =
      Sys.time(),

    configuration =
      list(

        master_seed =
          module_06_master_seed,

        n_environment_folds =
          n_environment_folds,

        primary_target =
          "p_vra",

        primary_decision_threshold =
          0.80,

        canonical_zone_rule =
          paste0(
            "Zone A = lower observed linear N-response slope; ",
            "ties resolved by lower observed mean yield and then original zone label."
          ),

        biological_split_rule =
          paste0(
            "Five grouped folds over complete biological environments; ",
            "all six agronomic datasets from each environment remain together."
          ),

        context_split_rule =
          paste0(
            "80 prespecified development contexts and 20 completely held-out contexts."
          )
      ),

    input_md5 =
      list(module_02 = unname(tools::md5sum(module_02_file)),
           module_05 = unname(tools::md5sum(module_05_file))),

    predictor_names =
      predictor_names,

    design_predictor_names =
      design_predictor_names,

    agronomic_predictor_names =
      agronomic_feature_names,

    context_predictor_names =
      context_predictor_names,

    target_names =
      target_names,

    evaluation_variable_names =
      evaluation_variable_names,

    metadata_names =
      metadata_names,

    leakage_blacklist =
      leakage_blacklist,

    feature_dictionary =
      feature_dictionary,

    zone_canonicalization =
      zone_canonicalization %>%

      select(
        ml_dataset_id,
        ml_environment_id,
        original_zone,
        canonical_zone,
        observed_linear_slope,
        observed_mean_yield
      ),

    environment_folds =
      environment_fold_table,

    ml_metadata =
      ml_metadata,

    ml_predictors =
      ml_predictors,

    ml_target =
      ml_target,

    ml_evaluation =
      ml_evaluation,

    ml_feature_table =
      ml_feature_table,

    summaries =
      list(

        feature_groups =
          feature_group_summary,

        folds =
          fold_summary,

        context_partitions =
          row_partition_summary,

        target =
          target_summary,

        predictors =
          predictor_summary
      ),

    validation =
      final_validation
  )


saveRDS(
  module_06_results,
  output_file,
  compress = FALSE
)


# ==============================================================================
# 32. FINAL REPORT
# ==============================================================================

cat("\n")
cat("============================================================\n")
cat("MODULE 06 COMPLETED\n")
cat("============================================================\n")


cat(
  "\nML rows:",
  nrow(
    ml_feature_table
  ),
  "\n"
)


cat(
  "Predictors:",
  length(
    predictor_names
  ),
  "\n"
)


cat(
  "Experimental datasets:",
  n_distinct(
    ml_feature_table$
      experimental_dataset_id
  ),
  "\n"
)


cat(
  "Biological environments:",
  n_distinct(
    ml_feature_table$
      ml_environment_id
  ),
  "\n"
)


cat(
  "Contexts:",
  n_distinct(
    ml_feature_table$
      context_id
  ),
  "\n"
)


cat("\n--- FEATURE GROUPS ---\n")

print(
  feature_group_summary,
  n = Inf
)


cat("\n--- BIOLOGICAL ENVIRONMENT FOLDS ---\n")

print(
  fold_summary,
  n = Inf
)


cat("\n--- CONTEXT PARTITIONS ---\n")

print(
  row_partition_summary,
  n = Inf
)


cat("\n--- TARGET DISTRIBUTION ---\n")

print(
  target_summary,
  width = Inf
)


cat("\n--- FINAL VALIDATION ---\n")

print(
  final_validation,
  n = Inf
)


cat(
  "\nFrozen predictor count:",
  length(
    predictor_names
  ),
  "\n"
)


cat(
  "\nAggregate output:\n ",
  output_file,
  "\n"
)


cat(
  "\nML-ready CSV:\n ",
  ml_table_csv_file,
  "\n"
)


cat(
  "\nFeature dictionary:\n ",
  feature_dictionary_csv_file,
  "\n"
)


cat(
  "\nEnvironment folds:\n ",
  environment_fold_csv_file,
  "\n"
)


if (
  !all(
    final_validation$
      valid
  )
) {

  cat("\n")
  cat("============================================================\n")
  cat("MODULE 06 VALIDATION FAILED\n")
  cat("============================================================\n")

  stop(
    "One or more Module 06 validation checks failed."
  )
}


cat("\n")
cat("============================================================\n")
cat("ALL MODULE 06 VALIDATION CHECKS PASSED.\n")
cat("Module 06 can be frozen after review of the summaries.\n")
cat("============================================================\n")