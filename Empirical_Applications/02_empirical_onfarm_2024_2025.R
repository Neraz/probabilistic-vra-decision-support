# ============================================================
# 02_empirical_onfarm_2024_2025.R
#
# EMPIRICAL APPLICATION 2:
# On-farm N-rate experiment, analysed separately by site-year:
#   2024 = silage maize
#   2025 = winter rye
#
# Purpose:
#   - apply the frozen four-model Bayesian VRA framework;
#   - retain High / Medium / Low as three management zones;
#   - use lower-level frozen zone-fitting / zone-averaging interfaces
#     because the original dataset-level wrappers are hard-coded to 2 zones;
#   - retain genuine approximately-zero yields;
#   - remove only genuinely missing yield;
#   - restrict optimization to the observed N range in each year;
#   - calculate 3-zone VRA vs uniform posterior economics;
#   - evaluate VRA cost x MERB at the prespecified 0.80 threshold;
#   - report upper/lower optimization-boundary probabilities.
#
# IMPORTANT:
#   Frozen Modules 02 and 03 are sourced unchanged.
#   The empirical runner itself generalizes their lower-level interfaces
#   from two to three zones.
#
# Cross-crop prior scale:
#   The frozen yield priors were specified for yields on roughly an
#   8 t/ha scale. The two empirical crops have very different yield
#   magnitudes. To preserve the numerical frozen priors without imposing
#   inappropriate crop-specific yield levels, yield is linearly rescaled
#   within site-year so that the median observed yield equals 8.
#
#   y_model = y_actual / yield_scale
#   crop_price_model = crop_price_actual * yield_scale
#
#   Therefore:
#     crop_price_model * y_model
#       = crop_price_actual * y_actual
#
#   and all economic results remain in actual EUR/ha.
# ============================================================

rm(list = ls())
gc()

# ------------------------------------------------------------
# 1. Repository-relative paths
# ------------------------------------------------------------

script_dir <- if (sys.nframe() > 0L &&
                  !is.null(sys.frame(1)$ofile)) {
  dirname(normalizePath(sys.frame(1)$ofile))
} else {
  getwd()
}

repo_dir <- normalizePath(
  file.path(script_dir, ".."),
  mustWork = TRUE
)

framework_dir <- file.path(repo_dir, "Simulations")

empirical_root <- script_dir
empirical_data_dir <- file.path(empirical_root, "Data")
empirical_output_dir <- file.path(empirical_root, "Output")
empirical_table_dir <- file.path(empirical_output_dir, "Tables")
empirical_result_dir <- file.path(empirical_output_dir, "Results")

dir.create(empirical_table_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(empirical_result_dir, recursive = TRUE, showWarnings = FALSE)

data_file <- file.path(
  empirical_data_dir,
  "features_2024_2025_withN.csv"
)

bayesian_code_dir <- file.path(repo_dir, "Bayesian")
bayesian_stan_directory <- file.path(bayesian_code_dir, "Stan")

module_02_file <- file.path(
  bayesian_code_dir,
  "02_fit_candidate_models.R"
)

module_03_file <- file.path(
  bayesian_code_dir,
  "03_model_averaging.R"
)

required_files <- c(
  data_file,
  module_02_file,
  module_03_file,
  file.path(bayesian_stan_directory, "quadratic.stan"),
  file.path(bayesian_stan_directory, "quadratic_plateau.stan"),
  file.path(bayesian_stan_directory, "linear_plateau.stan"),
  file.path(bayesian_stan_directory, "mitscherlich.stan")
)

missing_files <- required_files[!file.exists(required_files)]

if (length(missing_files) > 0L) {
  stop(
    paste0(
      "Required files are missing:\n",
      paste(missing_files, collapse = "\n"),
      "\n\nCopy features_2024_2025_withN.csv to:\n",
      data_file,
      "\nand confirm the frozen Bayesian/Stan paths."
    )
  )
}


# ------------------------------------------------------------
# 2. Packages
# ------------------------------------------------------------

required_packages <- c(
  "cmdstanr", "posterior", "loo",
  "dplyr", "tidyr", "purrr", "tibble", "readr"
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
    "Missing packages: ",
    paste(missing_packages, collapse = ", ")
  )
}

invisible(
  lapply(
    required_packages,
    library,
    character.only = TRUE
  )
)


# ------------------------------------------------------------
# 3. Frozen-framework specification
# ------------------------------------------------------------

master_seed <- 2026L
bayesian_master_seed <- as.integer(master_seed + 100000L)

bayesian_model_seed_offsets <- c(
  quadratic = 1000L,
  quadratic_plateau = 2000L,
  linear_plateau = 3000L,
  mitscherlich = 4000L
)

bayesian_candidate_models <- c(
  "quadratic",
  "quadratic_plateau",
  "linear_plateau",
  "mitscherlich"
)

bayesian_model_labels <- c(
  quadratic = "Quadratic",
  quadratic_plateau = "Quadratic plateau",
  linear_plateau = "Linear plateau",
  mitscherlich = "Mitscherlich"
)

decision_probability_threshold <- 0.80
bayesian_decision_probability_threshold <-
  decision_probability_threshold

# Economic sensitivity surface retained.
vra_cost_values <- 10:20
merb_values <- 10:50

bayesian_vra_cost_values <- vra_cost_values
bayesian_merb_values <- merb_values

bayesian_economic_grid <- expand.grid(
  vra_extra_cost = bayesian_vra_cost_values,
  merb = bayesian_merb_values,
  KEEP.OUT.ATTRS = FALSE,
  stringsAsFactors = FALSE
)

# ------------------------------------------------------------
# Frozen numerical prior specification
# ------------------------------------------------------------

baseline_yield <- 8.0

prior_sigma_scale <- 1.5

prior_quadratic_y0_mean <- baseline_yield
prior_quadratic_y0_sd <- 2.0

prior_qp_plateau_yield_mean <- 13.0
prior_qp_plateau_yield_sd <- 4.0

prior_lp_intercept_mean <- baseline_yield
prior_lp_intercept_sd <- 2.0
prior_lp_slope_scale <- 0.05

prior_mitscherlich_ymax_mean <- 14.0
prior_mitscherlich_ymax_sd <- 4.0
prior_mitscherlich_amplitude_scale <- 6.0
prior_mitscherlich_log_k_mean <- log(0.01)
prior_mitscherlich_log_k_sd <- 1.0

# Curvature priors are on the model-yield scale and remain numerically
# identical because the response itself is rescaled to the frozen scale.
prior_quadratic_curvature_lower <- -0.00030
prior_quadratic_curvature_upper <- -0.00001

prior_qp_curvature_lower <- -0.00030
prior_qp_curvature_upper <- -0.00001

# Initial placeholders required when sourcing frozen Module 02.
# They are overwritten for each site-year before fitting.
crop_price <- 1
nitrogen_price <- 1
optimization_bounds <- c(0, 300)

prior_quadratic_eonr_lower <- optimization_bounds[1]
prior_quadratic_eonr_upper <- optimization_bounds[2]

prior_qp_plateau_n_lower <- optimization_bounds[1]
prior_qp_plateau_n_upper <- optimization_bounds[2]

prior_lp_plateau_n_lower <- optimization_bounds[1]
prior_lp_plateau_n_upper <- optimization_bounds[2]

bayesian_prediction_n_grid <- 0:300

# Stan production settings retained.
stan_chains <- 4L
stan_parallel_chains <- 4L
stan_warmup <- 1000L
stan_sampling <- 1000L
stan_adapt_delta <- 0.95
stan_retry_adapt_delta <- 0.99
stan_retry_sampling <- 2000L
stan_max_treedepth <- 12L
expected_posterior_draws <- stan_chains * stan_sampling

# Diagnostic eligibility retained.
maximum_acceptable_rhat <- 1.01
minimum_bulk_ess <- 400
minimum_tail_ess <- 400
maximum_acceptable_divergences <- 0L
maximum_acceptable_treedepth_hits <- 0L

# Model averaging retained.
minimum_acceptable_models_for_averaging <- 2L
loo_pareto_k_good <- 0.50
loo_pareto_k_ok <- 0.70
loo_pareto_k_bad <- 1.00

# Objects expected by frozen code.
project_dir <- framework_dir
output_dir <- file.path(framework_dir, "Output")
data_dir <- file.path(output_dir, "Data")

bayesian_directory <- bayesian_code_dir
bayesian_output_directory <- empirical_output_dir
bayesian_fit_directory <- file.path(empirical_output_dir, "Fits")
bayesian_results_directory <- empirical_result_dir
bayesian_diagnostics_directory <- file.path(
  empirical_output_dir,
  "Diagnostics"
)
bayesian_checkpoint_directory <- file.path(
  empirical_output_dir,
  "Checkpoints"
)

bayesian_probability_threshold_values <- sort(
  unique(
    c(
      seq(0.05, 0.95, by = 0.05),
      decision_probability_threshold
    )
  )
)

run_full_bayesian_production <- FALSE


# ------------------------------------------------------------
# 4. Empirical-only seed helper
#
# Same logic as Sieblerfeld v3, generalized deterministically
# to Zone 3 by assigning the next non-overlapping offset (300).
# Frozen Modules 02/03 themselves remain unchanged.
# ------------------------------------------------------------

create_bayesian_model_seed <- function(
    experimental_dataset_id,
    zone_name,
    model_key,
    base_seed = bayesian_master_seed
) {

  if (!model_key %in% bayesian_candidate_models) {
    stop(
      paste0(
        "Unknown Bayesian model key: ",
        model_key
      )
    )
  }

  dataset_number <- suppressWarnings(
    as.integer(
      gsub(
        "[^0-9]",
        "",
        experimental_dataset_id
      )
    )
  )

  if (is.na(dataset_number)) {
    stop(
      paste0(
        "Could not derive numeric dataset index from ",
        experimental_dataset_id
      )
    )
  }

  valid_zones <- c(
    "Zone 1",
    "Zone 2",
    "Zone 3"
  )

  if (!zone_name %in% valid_zones) {
    stop(
      paste0(
        "Unknown Bayesian zone name: ",
        zone_name
      )
    )
  }

  zone_offset <- c(
    "Zone 1" = 100L,
    "Zone 2" = 200L,
    "Zone 3" = 300L
  )[[zone_name]]

  model_offset <- as.integer(
    bayesian_model_seed_offsets[
      model_key
    ]
  )

  seed <- as.integer(
    (
      as.double(base_seed) +
        as.double(dataset_number) * 10000 +
        as.double(zone_offset) +
        as.double(model_offset)
    ) %% .Machine$integer.max
  )

  if (seed <= 0L) {
    seed <- abs(seed) + 1L
  }

  seed
}


# ------------------------------------------------------------
# 5. Source unchanged frozen Modules 02 and 03
# ------------------------------------------------------------

source(
  module_02_file,
  chdir = TRUE
)

source(
  module_03_file,
  chdir = TRUE
)


# ------------------------------------------------------------
# 6. Read and audit empirical data
# ------------------------------------------------------------

raw_data <- readr::read_csv(
  data_file,
  show_col_types = FALSE
)

required_columns <- c(
  "year",
  "yield_mean",
  "Nrate_kgha",
  "mgmt_z"
)

missing_columns <- setdiff(
  required_columns,
  names(raw_data)
)

if (length(missing_columns) > 0L) {
  stop(
    "Missing empirical columns: ",
    paste(
      missing_columns,
      collapse = ", "
    )
  )
}

if (nrow(raw_data) != 300L) {
  stop(
    "Expected 300 source rows; found ",
    nrow(raw_data),
    "."
  )
}

empirical_source <- raw_data |>
  dplyr::mutate(
    year = as.integer(year),
    zone_label = as.character(mgmt_z),
    n_rate = as.numeric(Nrate_kgha),
    observed_yield_actual = as.numeric(yield_mean)
  ) |>
  dplyr::filter(
    year %in% c(2024L, 2025L),
    zone_label %in% c(
      "high",
      "medium",
      "low",
      "High",
      "Medium",
      "Low"
    )
  ) |>
  dplyr::mutate(
    zone_label = dplyr::case_when(
      tolower(zone_label) == "high" ~ "High",
      tolower(zone_label) == "medium" ~ "Medium",
      tolower(zone_label) == "low" ~ "Low",
      TRUE ~ zone_label
    )
  )

# Missing response audit.
missing_yield_audit <- empirical_source |>
  dplyr::filter(
    is.na(observed_yield_actual)
  )

readr::write_csv(
  missing_yield_audit,
  file.path(
    empirical_table_dir,
    "00_missing_yield_audit.csv"
  )
)

# Exclude only missing yield.
# Genuine zero / approximately-zero yield readings are retained.
empirical_source <- empirical_source |>
  dplyr::filter(
    !is.na(observed_yield_actual)
  )

zero_yield_audit <- empirical_source |>
  dplyr::filter(
    observed_yield_actual <= 0
  )

readr::write_csv(
  zero_yield_audit,
  file.path(
    empirical_table_dir,
    "00_zero_yield_audit_retained.csv"
  )
)

if (
  any(
    !is.finite(
      empirical_source$n_rate
    )
  ) ||
  any(
    !is.finite(
      empirical_source$observed_yield_actual
    )
  )
) {
  stop(
    "Non-finite N-rate or retained yield values found."
  )
}

if (
  any(
    empirical_source$observed_yield_actual < 0
  )
) {
  stop(
    "Negative yield values found; inspect before fitting."
  )
}


# ------------------------------------------------------------
# 7. Site-year configuration
# ------------------------------------------------------------

application_config <- tibble::tribble(
  ~year, ~crop,          ~crop_price_actual, ~nitrogen_price, ~n_max,
  2024L, "Silage maize", 25,                 1.30,            174,
  2025L, "Winter rye",   145,                1.30,            131
)

expected_rates <- list(
  `2024` = c(
    0, 58, 87, 116, 145, 174
  ),
  `2025` = c(
    0, 44, 65, 87, 109, 131
  )
)

# Equal plot area (~374 m2), so plot-count proportions equal
# experimental plot-area proportions.
#
# 2024: 128 High, 16 Medium, 12 Low = 156
# 2025: 113 High, 16 Medium, 15 Low = 144
zone_weights <- tibble::tribble(
  ~year, ~zone,     ~zone_label, ~n_plots, ~area_share,
  2024L, "Zone 1",  "High",      128L,      128 / 156,
  2024L, "Zone 2",  "Medium",     16L,       16 / 156,
  2024L, "Zone 3",  "Low",        12L,       12 / 156,
  2025L, "Zone 1",  "High",      113L,      113 / 144,
  2025L, "Zone 2",  "Medium",     16L,       16 / 144,
  2025L, "Zone 3",  "Low",        15L,       15 / 144
)

weight_check <- zone_weights |>
  dplyr::group_by(year) |>
  dplyr::summarise(
    total_area_share = sum(area_share),
    .groups = "drop"
  )

if (
  any(
    abs(
      weight_check$total_area_share - 1
    ) > 1e-12
  )
) {
  stop(
    "Zone weights do not sum to 1."
  )
}


# ------------------------------------------------------------
# 8. Helper: combine 3 independent zone-averaging results
# ------------------------------------------------------------

combine_three_zone_model_averaging <- function(
    zone_results,
    experimental_dataset_id
) {

  loo_summary <- dplyr::bind_rows(
    lapply(
      zone_results,
      function(x) x$loo_summary
    )
  )

  stacking_weights <- dplyr::bind_rows(
    lapply(
      zone_results,
      function(x) x$stacking_weights
    )
  )

  eonr_summary <- dplyr::bind_rows(
    lapply(
      zone_results,
      function(x) x$stacked_eonr_summary
    )
  )

  validation <- dplyr::bind_rows(
    lapply(
      zone_results,
      function(x) x$validation
    )
  )

  overall_validation_pass <-
    all(
      validation$minimum_model_count_pass
    ) &&
    all(
      validation$grid_eonr_check_pass
    )

  max_k <- max(
    validation$maximum_pareto_k,
    na.rm = TRUE
  )

  if (!is.finite(max_k)) {
    overall_loo_reliability <- NA_character_
    loo_acceptable_for_current_inference <- FALSE
  } else {

    overall_loo_reliability <- dplyr::case_when(
      max_k <= loo_pareto_k_ok ~ "Reliable",
      max_k <= loo_pareto_k_bad ~ "Caution",
      TRUE ~ "Problematic"
    )

    loo_acceptable_for_current_inference <-
      overall_loo_reliability != "Problematic"
  }

  list(
    experimental_dataset_id =
      experimental_dataset_id,
    zone_results =
      zone_results,
    loo_summary =
      loo_summary,
    stacking_weights =
      stacking_weights,
    eonr_summary =
      eonr_summary,
    validation =
      validation,
    overall_validation_pass =
      overall_validation_pass,
    overall_loo_reliability =
      overall_loo_reliability,
    loo_acceptable_for_current_inference =
      loo_acceptable_for_current_inference
  )
}


# ------------------------------------------------------------
# 9. Run one site-year
# ------------------------------------------------------------

run_onfarm_site_year <- function(
    yr,
    empirical_source,
    application_config,
    expected_rates,
    zone_weights,
    compiled_models,
    empirical_table_dir,
    empirical_result_dir
) {

  cat(
    "\n============================================================\n"
  )
  cat(
    "ON-FARM EMPIRICAL APPLICATION: ",
    yr,
    "\n",
    sep = ""
  )
  cat(
    "============================================================\n"
  )

  cfg <- application_config |>
    dplyr::filter(
      year == yr
    )

  if (nrow(cfg) != 1L) {
    stop(
      "Expected one configuration row for ",
      yr
    )
  }

  crop_name <- cfg$crop
  crop_price_actual <- cfg$crop_price_actual
  nitrogen_price_year <- cfg$nitrogen_price
  n_max <- cfg$n_max

  year_data <- empirical_source |>
    dplyr::filter(
      year == yr
    )

  # ----------------------------------------------------------
  # Validate treatment structure before any MCMC
  # ----------------------------------------------------------

  observed_rates <- sort(
    unique(
      year_data$n_rate
    )
  )

  required_year_rates <- expected_rates[[as.character(yr)]]

  if (
    !identical(
      as.numeric(observed_rates),
      as.numeric(required_year_rates)
    )
  ) {
    stop(
      "Unexpected N-rate set for ",
      yr,
      "."
    )
  }

  if (
    !setequal(
      unique(year_data$zone_label),
      c("High", "Medium", "Low")
    )
  ) {
    stop(
      "Expected High, Medium, and Low in ",
      yr,
      "."
    )
  }

  for (
    z in c(
      "High",
      "Medium",
      "Low"
    )
  ) {

    zone_rates <- sort(
      unique(
        year_data$n_rate[
          year_data$zone_label == z
        ]
      )
    )

    if (
      !identical(
        as.numeric(zone_rates),
        as.numeric(required_year_rates)
      )
    ) {
      stop(
        z,
        " zone in ",
        yr,
        " does not contain all expected N rates."
      )
    }
  }

  year_weights <- zone_weights |>
    dplyr::filter(
      year == yr
    )

  expected_n_after_missing <- sum(
    year_weights$n_plots
  ) - sum(
    missing_yield_audit$year == yr
  )

  if (
    nrow(year_data) !=
      expected_n_after_missing
  ) {
    stop(
      "Unexpected retained observation count for ",
      yr,
      ": expected ",
      expected_n_after_missing,
      ", found ",
      nrow(year_data),
      "."
    )
  }

  # ----------------------------------------------------------
  # Cross-crop response scaling
  #
  # Robust linear rescaling to the frozen prior-yield scale:
  # median(model yield) = 8.
  #
  # Zero yields remain exactly zero.
  # ----------------------------------------------------------

  yield_median_actual <- stats::median(
    year_data$observed_yield_actual,
    na.rm = TRUE
  )

  if (
    !is.finite(yield_median_actual) ||
      yield_median_actual <= 0
  ) {
    stop(
      "Cannot derive a positive yield-scale factor for ",
      yr,
      "."
    )
  }

  yield_scale_factor <-
    yield_median_actual /
    baseline_yield

  crop_price_model <-
    crop_price_actual *
    yield_scale_factor

  # Framework-compatible columns.
  dataset_id <- paste0(
    "empirical_",
    yr
  )

  year_data <- year_data |>
    dplyr::mutate(
      experimental_dataset_id =
        dataset_id,
      zone =
        dplyr::case_when(
          zone_label == "High" ~ "Zone 1",
          zone_label == "Medium" ~ "Zone 2",
          zone_label == "Low" ~ "Zone 3",
          TRUE ~ NA_character_
        ),
      area_share =
        year_weights$area_share[
          match(
            zone,
            year_weights$zone
          )
        ],
      observed_yield =
        observed_yield_actual /
        yield_scale_factor
    )

  if (
    anyNA(
      year_data[
        ,
        c(
          "zone",
          "area_share",
          "observed_yield"
        )
      ]
    )
  ) {
    stop(
      "Framework-compatible empirical columns contain NA for ",
      yr,
      "."
    )
  }

  # ----------------------------------------------------------
  # Year-specific economics + optimization domain
  # ----------------------------------------------------------

  crop_price <<- crop_price_model
  nitrogen_price <<- nitrogen_price_year

  optimization_bounds <<- c(
    0,
    n_max
  )

  bayesian_prediction_n_grid <<-
    seq(
      optimization_bounds[1],
      optimization_bounds[2],
      by = 1
    )

  # N-scale prior support follows the observed empirical domain.
  prior_quadratic_eonr_lower <<-
    optimization_bounds[1]

  prior_quadratic_eonr_upper <<-
    optimization_bounds[2]

  prior_qp_plateau_n_lower <<-
    optimization_bounds[1]

  prior_qp_plateau_n_upper <<-
    optimization_bounds[2]

  prior_lp_plateau_n_lower <<-
    optimization_bounds[1]

  prior_lp_plateau_n_upper <<-
    optimization_bounds[2]

  # ----------------------------------------------------------
  # Audit tables
  # ----------------------------------------------------------

  treatment_audit <- year_data |>
    dplyr::group_by(
      zone,
      zone_label,
      n_rate
    ) |>
    dplyr::summarise(
      n = dplyr::n(),
      mean_yield_actual = mean(
        observed_yield_actual
      ),
      sd_yield_actual = stats::sd(
        observed_yield_actual
      ),
      mean_yield_model_scale = mean(
        observed_yield
      ),
      .groups = "drop"
    )

  prefix <- paste0(
    "onfarm_",
    yr,
    "_"
  )

  readr::write_csv(
    treatment_audit,
    file.path(
      empirical_table_dir,
      paste0(
        prefix,
        "01_data_audit_by_zone_nrate.csv"
      )
    )
  )

  scaling_table <- tibble::tibble(
    year = yr,
    crop = crop_name,
    source_yield_median =
      yield_median_actual,
    frozen_prior_target_median =
      baseline_yield,
    yield_scale_factor =
      yield_scale_factor,
    crop_price_actual_eur_t =
      crop_price_actual,
    crop_price_model_scale =
      crop_price_model,
    nitrogen_price_eur_kg =
      nitrogen_price_year,
    optimization_lower =
      optimization_bounds[1],
    optimization_upper =
      optimization_bounds[2]
  )

  readr::write_csv(
    scaling_table,
    file.path(
      empirical_table_dir,
      paste0(
        prefix,
        "02_response_scaling_and_economics.csv"
      )
    )
  )

  empirical_validation <- tibble::tibble(
    check = c(
      "Three zones",
      "Six N rates overall",
      "Six N rates in each zone",
      "Finite nonnegative retained yield",
      "Genuine zero yields retained",
      "Area shares sum to one",
      "Optimization upper bound equals observed maximum N",
      "Yield scaling positive and finite"
    ),
    valid = c(
      dplyr::n_distinct(
        year_data$zone
      ) == 3L,
      dplyr::n_distinct(
        year_data$n_rate
      ) == 6L,
      all(
        year_data |>
          dplyr::group_by(
            zone
          ) |>
          dplyr::summarise(
            n_rates =
              dplyr::n_distinct(
                n_rate
              ),
            .groups = "drop"
          ) |>
          dplyr::pull(
            n_rates
          ) == 6L
      ),
      all(
        is.finite(
          year_data$observed_yield_actual
        )
      ) &&
        all(
          year_data$observed_yield_actual >= 0
        ),
      if (yr == 2024L) {
        sum(
          year_data$observed_yield_actual <= 0
        ) >= 1L
      } else {
        TRUE
      },
      abs(
        sum(
          year_weights$area_share
        ) - 1
      ) < 1e-12,
      max(
        year_data$n_rate
      ) ==
        optimization_bounds[2],
      is.finite(
        yield_scale_factor
      ) &&
        yield_scale_factor > 0
    )
  )

  readr::write_csv(
    empirical_validation,
    file.path(
      empirical_table_dir,
      paste0(
        prefix,
        "00_empirical_validation.csv"
      )
    )
  )

  if (
    !all(
      empirical_validation$valid
    )
  ) {
    print(
      empirical_validation,
      n = Inf
    )

    stop(
      "Empirical input validation failed for ",
      yr,
      " before Stan fitting."
    )
  }

  cat(
    "\nEmpirical input validation passed:\n"
  )
  print(
    empirical_validation,
    n = Inf
  )

  cat(
    "\nYield-scale factor:",
    yield_scale_factor,
    "\n"
  )

  cat(
    "Actual crop price: EUR",
    crop_price_actual,
    "/t\n"
  )

  cat(
    "Model-scale crop price: EUR",
    crop_price_model,
    "per model-yield unit\n"
  )

  # ----------------------------------------------------------
  # Fit all four candidates to each of THREE zones
  #
  # We deliberately do NOT call fit_bayesian_dataset(), because
  # the frozen wrapper is hard-coded to Zone 1 and Zone 2.
  # ----------------------------------------------------------

  zone_names <- c(
    "Zone 1",
    "Zone 2",
    "Zone 3"
  )

  fit_three_zones <- function() {

    zone_fit_list <- vector(
      "list",
      length(
        zone_names
      )
    )

    names(
      zone_fit_list
    ) <- zone_names

    for (
      zone_name in zone_names
    ) {

      zone_data <- year_data |>
        dplyr::filter(
          zone == zone_name
        )

      zone_fit_list[[zone_name]] <-
        fit_all_bayesian_candidates_to_zone(
          zone_data =
            zone_data,
          experimental_dataset_id =
            dataset_id,
          zone_name =
            zone_name,
          compiled_models =
            compiled_models,
          refresh =
            0
        )
    }

    diagnostics <- dplyr::bind_rows(
      lapply(
        zone_fit_list,
        function(x) {
          x$diagnostics
        }
      )
    )

    list(
      experimental_dataset_id =
        dataset_id,
      zone_results =
        zone_fit_list,
      diagnostics =
        diagnostics,
      all_models_acceptable =
        all(
          diagnostics$fit_acceptable
        )
    )
  }

  dataset_fit <- fit_three_zones()

  initial_diagnostics <-
    dataset_fit$diagnostics

  readr::write_csv(
    initial_diagnostics,
    file.path(
      empirical_table_dir,
      paste0(
        prefix,
        "03_fit_diagnostics_initial.csv"
      )
    )
  )

  # Same production-style retry used in Sieblerfeld.
  if (
    any(
      !initial_diagnostics$fit_acceptable
    )
  ) {

    message(
      "\nAt least one candidate failed initial diagnostics. ",
      "Refitting all three zones with production retry settings..."
    )

    stan_adapt_delta <<-
      stan_retry_adapt_delta

    stan_sampling <<-
      stan_retry_sampling

    dataset_fit <-
      fit_three_zones()

    # Restore nominal settings for metadata clarity.
    stan_adapt_delta <<- 0.95
    stan_sampling <<- 1000L
  }

  final_diagnostics <-
    dataset_fit$diagnostics

  readr::write_csv(
    final_diagnostics,
    file.path(
      empirical_table_dir,
      paste0(
        prefix,
        "04_fit_diagnostics_final.csv"
      )
    )
  )

  # ----------------------------------------------------------
  # PSIS-LOO + stacking + posterior model averaging
  # for each zone independently.
  #
  # We deliberately do NOT call run_bayesian_model_averaging(),
  # because the frozen wrapper is hard-coded to Zone 1 / Zone 2.
  # ----------------------------------------------------------

  zone_model_averaging <- vector(
    "list",
    length(
      zone_names
    )
  )

  names(
    zone_model_averaging
  ) <- zone_names

  for (
    zone_name in zone_names
  ) {

    cat(
      "\n============================================================\n"
    )
    cat(
      "Bayesian model averaging:",
      dataset_id,
      "-",
      zone_name,
      "\n"
    )
    cat(
      "============================================================\n"
    )

    zone_model_averaging[[zone_name]] <-
      run_zone_model_averaging(
        zone_fit =
          dataset_fit$zone_results[[zone_name]],
        n_model_average_draws =
          expected_posterior_draws
      )
  }

  model_averaging_result <-
    combine_three_zone_model_averaging(
      zone_results =
        zone_model_averaging,
      experimental_dataset_id =
        dataset_id
    )

  readr::write_csv(
    model_averaging_result$loo_summary,
    file.path(
      empirical_table_dir,
      paste0(
        prefix,
        "05_psis_loo_summary.csv"
      )
    )
  )

  readr::write_csv(
    model_averaging_result$stacking_weights,
    file.path(
      empirical_table_dir,
      paste0(
        prefix,
        "06_stacking_weights.csv"
      )
    )
  )

  readr::write_csv(
    model_averaging_result$eonr_summary,
    file.path(
      empirical_table_dir,
      paste0(
        prefix,
        "07_model_averaged_eonr_summary.csv"
      )
    )
  )

  readr::write_csv(
    model_averaging_result$validation,
    file.path(
      empirical_table_dir,
      paste0(
        prefix,
        "08_model_averaging_validation.csv"
      )
    )
  )

  if (
    !isTRUE(
      model_averaging_result$
        overall_validation_pass
    )
  ) {
    stop(
      "Model averaging failed validation for ",
      yr,
      ". Inspect ",
      prefix,
      "08_model_averaging_validation.csv."
    )
  }

  if (
    !isTRUE(
      model_averaging_result$
        loo_acceptable_for_current_inference
    )
  ) {
    warning(
      "PSIS-LOO is classified as problematic for ",
      yr,
      ". Economic results will still be saved for diagnosis."
    )
  }

  # ----------------------------------------------------------
  # 3-zone posterior economics
  # ----------------------------------------------------------

  response_matrices <- lapply(
    zone_names,
    function(
      zone_name
    ) {

      as.matrix(
        model_averaging_result$
          zone_results[[zone_name]]$
          stacked_posterior$
          response_draws
      )
    }
  )

  names(
    response_matrices
  ) <- zone_names

  n_rows <- vapply(
    response_matrices,
    nrow,
    integer(1)
  )

  n_cols <- vapply(
    response_matrices,
    ncol,
    integer(1)
  )

  if (
    length(
      unique(
        n_rows
      )
    ) != 1L
  ) {
    stop(
      "Model-averaged posterior draw counts differ among zones."
    )
  }

  if (
    any(
      n_cols !=
        length(
          bayesian_prediction_n_grid
        )
    )
  ) {
    stop(
      "Posterior response matrices do not match the site-year N grid."
    )
  }

  n_draws <- unique(
    n_rows
  )

  n_grid <-
    bayesian_prediction_n_grid

  weights_vector <-
    year_weights$area_share[
      match(
        zone_names,
        year_weights$zone
      )
    ]

  names(
    weights_vector
  ) <- zone_names

  # Because response draws are on the model yield scale,
  # crop_price is also on the exactly corresponding model scale.
  n_cost <- matrix(
    nitrogen_price *
      n_grid,
    nrow =
      n_draws,
    ncol =
      length(
        n_grid
      ),
    byrow =
      TRUE
  )

  profit_matrices <- lapply(
    response_matrices,
    function(
      response_matrix
    ) {
      crop_price *
        response_matrix -
        n_cost
    }
  )

  opt_indices <- lapply(
    profit_matrices,
    function(
      x
    ) {
      max.col(
        x,
        ties.method = "first"
      )
    }
  )

  opt_n <- lapply(
    opt_indices,
    function(
      idx
    ) {
      n_grid[
        idx
      ]
    }
  )

  max_zone_profit <- Map(
    function(
      profit_matrix,
      idx
    ) {
      profit_matrix[
        cbind(
          seq_len(
            n_draws
          ),
          idx
        )
      ]
    },
    profit_matrices,
    opt_indices
  )

  vra_profit <- Reduce(
    `+`,
    lapply(
      seq_along(
        zone_names
      ),
      function(
        j
      ) {
        weights_vector[j] *
          max_zone_profit[[j]]
      }
    )
  )

  uniform_profit_matrix <- Reduce(
    `+`,
    lapply(
      seq_along(
        zone_names
      ),
      function(
        j
      ) {
        weights_vector[j] *
          profit_matrices[[j]]
      }
    )
  )

  uniform_index <- max.col(
    uniform_profit_matrix,
    ties.method = "first"
  )

  uniform_n <-
    n_grid[
      uniform_index
    ]

  uniform_profit <-
    uniform_profit_matrix[
      cbind(
        seq_len(
          n_draws
        ),
        uniform_index
      )
    ]

  gross_vra_benefit <-
    vra_profit -
    uniform_profit

  if (
    any(
      gross_vra_benefit < -1e-8
    )
  ) {
    stop(
      "Negative gross VRA benefit beyond numerical tolerance."
    )
  }

  posterior_economics_draws <-
    tibble::tibble(
      draw =
        seq_len(
          n_draws
        ),
      high_zone_eonr =
        opt_n[["Zone 1"]],
      medium_zone_eonr =
        opt_n[["Zone 2"]],
      low_zone_eonr =
        opt_n[["Zone 3"]],
      uniform_eonr =
        uniform_n,
      high_zone_max_profit =
        max_zone_profit[["Zone 1"]],
      medium_zone_max_profit =
        max_zone_profit[["Zone 2"]],
      low_zone_max_profit =
        max_zone_profit[["Zone 3"]],
      vra_profit =
        vra_profit,
      uniform_profit =
        uniform_profit,
      gross_vra_benefit =
        gross_vra_benefit
    )

  summarise_draws <- function(
      x
  ) {
    c(
      mean =
        mean(
          x
        ),
      median =
        stats::median(
          x
        ),
      sd =
        stats::sd(
          x
        ),
      q025 =
        unname(
          stats::quantile(
            x,
            0.025
          )
        ),
      q975 =
        unname(
          stats::quantile(
            x,
            0.975
          )
        )
    )
  }

  economic_summary <-
    dplyr::bind_rows(
      tibble::as_tibble_row(
        c(
          quantity =
            "High-zone EONR (kg N/ha)",
          summarise_draws(
            opt_n[["Zone 1"]]
          )
        )
      ),
      tibble::as_tibble_row(
        c(
          quantity =
            "Medium-zone EONR (kg N/ha)",
          summarise_draws(
            opt_n[["Zone 2"]]
          )
        )
      ),
      tibble::as_tibble_row(
        c(
          quantity =
            "Low-zone EONR (kg N/ha)",
          summarise_draws(
            opt_n[["Zone 3"]]
          )
        )
      ),
      tibble::as_tibble_row(
        c(
          quantity =
            "Uniform EONR (kg N/ha)",
          summarise_draws(
            uniform_n
          )
        )
      ),
      tibble::as_tibble_row(
        c(
          quantity =
            "Gross VRA benefit (EUR/ha)",
          summarise_draws(
            gross_vra_benefit
          )
        )
      )
    )

  for (
    nm in setdiff(
      names(
        economic_summary
      ),
      "quantity"
    )
  ) {
    economic_summary[[nm]] <-
      as.numeric(
        economic_summary[[nm]]
      )
  }

  # ----------------------------------------------------------
  # Boundary-optimum diagnostics
  # ----------------------------------------------------------

  lower_bound <- min(
    n_grid
  )

  upper_bound <- max(
    n_grid
  )

  boundary_summary <- dplyr::bind_rows(
    lapply(
      zone_names,
      function(
        zone_name
      ) {

        zone_label <-
          year_weights$zone_label[
            match(
              zone_name,
              year_weights$zone
            )
          ]

        x <-
          opt_n[[zone_name]]

        tibble::tibble(
          year =
            yr,
          crop =
            crop_name,
          strategy =
            zone_label,
          lower_boundary_probability =
            mean(
              x ==
                lower_bound
            ),
          upper_boundary_probability =
            mean(
              x ==
                upper_bound
            ),
          any_boundary_probability =
            mean(
              x ==
                lower_bound |
                x ==
                  upper_bound
            )
        )
      }
    ),
    tibble::tibble(
      year =
        yr,
      crop =
        crop_name,
      strategy =
        "Uniform",
      lower_boundary_probability =
        mean(
          uniform_n ==
            lower_bound
        ),
      upper_boundary_probability =
        mean(
          uniform_n ==
            upper_bound
        ),
      any_boundary_probability =
        mean(
          uniform_n ==
            lower_bound |
            uniform_n ==
              upper_bound
        )
    )
  )

  # ----------------------------------------------------------
  # VRA cost x MERB decision surface
  # ----------------------------------------------------------

  decision_surface <-
    bayesian_economic_grid |>
    dplyr::rowwise() |>
    dplyr::mutate(
      year =
        yr,
      crop =
        crop_name,
      required_gross_benefit =
        vra_extra_cost +
        merb,
      probability_net_benefit_exceeds_merb =
        mean(
          gross_vra_benefit -
            vra_extra_cost >
            merb
        ),
      recommend_vra =
        probability_net_benefit_exceeds_merb >=
        decision_probability_threshold
    ) |>
    dplyr::ungroup() |>
    dplyr::select(
      year,
      crop,
      dplyr::everything()
    )

  reference_scenarios <-
    tibble::tribble(
      ~vra_extra_cost, ~merb,
      10, 10,
      15, 10,
      20, 10,
      10, 20,
      15, 20,
      20, 20,
      10, 30,
      15, 30,
      20, 30
    ) |>
    dplyr::left_join(
      decision_surface,
      by = c(
        "vra_extra_cost",
        "merb"
      )
    )

  # ----------------------------------------------------------
  # Save site-year tables
  # ----------------------------------------------------------

  readr::write_csv(
    economic_summary,
    file.path(
      empirical_table_dir,
      paste0(
        prefix,
        "09_posterior_economic_summary.csv"
      )
    )
  )

  readr::write_csv(
    boundary_summary,
    file.path(
      empirical_table_dir,
      paste0(
        prefix,
        "10_boundary_optimum_diagnostics.csv"
      )
    )
  )

  readr::write_csv(
    decision_surface,
    file.path(
      empirical_table_dir,
      paste0(
        prefix,
        "11_vra_cost_merb_decision_surface.csv"
      )
    )
  )

  readr::write_csv(
    reference_scenarios,
    file.path(
      empirical_table_dir,
      paste0(
        prefix,
        "12_reference_decision_scenarios.csv"
      )
    )
  )

  # ----------------------------------------------------------
  # Save complete site-year result
  # ----------------------------------------------------------

  empirical_result <- list(
    metadata = list(
      application =
        paste(
          "On-farm",
          crop_name,
          yr
        ),
      year =
        yr,
      crop =
        crop_name,
      dataset_id =
        dataset_id,
      source_yield_unit =
        "t/ha",
      model_yield_scale =
        paste0(
          "source yield divided by ",
          signif(
            yield_scale_factor,
            6
          )
        ),
      yield_scale_factor =
        yield_scale_factor,
      crop_price_actual_eur_per_t =
        crop_price_actual,
      crop_price_model_scale =
        crop_price_model,
      nitrogen_price_eur_per_kg_n =
        nitrogen_price_year,
      zone_area_shares =
        stats::setNames(
          year_weights$area_share,
          year_weights$zone_label
        ),
      optimization_bounds =
        optimization_bounds,
      decision_probability_threshold =
        decision_probability_threshold,
      vra_cost_values =
        vra_cost_values,
      merb_values =
        merb_values,
      candidate_models =
        bayesian_candidate_models,
      genuine_zero_yields_retained =
        TRUE,
      missing_yields_excluded =
        TRUE,
      loo_reliability =
        model_averaging_result$
          overall_loo_reliability,
      loo_acceptable =
        model_averaging_result$
          loo_acceptable_for_current_inference
    ),
    data =
      year_data,
    treatment_audit =
      treatment_audit,
    response_scaling =
      scaling_table,
    empirical_validation =
      empirical_validation,
    fit_diagnostics =
      final_diagnostics,
    model_averaging =
      model_averaging_result,
    posterior_economics_draws =
      posterior_economics_draws,
    economic_summary =
      economic_summary,
    boundary_summary =
      boundary_summary,
    decision_surface =
      decision_surface,
    reference_scenarios =
      reference_scenarios
  )

  result_file <-
    file.path(
      empirical_result_dir,
      paste0(
        prefix,
        "bayesian_results.rds"
      )
    )

  saveRDS(
    empirical_result,
    result_file
  )

  # ----------------------------------------------------------
  # Console report
  # ----------------------------------------------------------

  cat(
    "\n============================================================\n"
  )

  cat(
    "ON-FARM ",
    yr,
    " ",
    toupper(
      crop_name
    ),
    " COMPLETE\n",
    sep = ""
  )

  cat(
    "============================================================\n"
  )

  cat(
    "Observations:",
    nrow(
      year_data
    ),
    "\n"
  )

  cat(
    "Actual crop price: EUR",
    crop_price_actual,
    "/t\n"
  )

  cat(
    "N price: EUR",
    nitrogen_price_year,
    "/kg N\n"
  )

  cat(
    "Optimization range:",
    optimization_bounds[1],
    "-",
    optimization_bounds[2],
    "kg N/ha\n"
  )

  cat(
    "Zone shares:",
    paste(
      paste0(
        year_weights$zone_label,
        "=",
        round(
          year_weights$area_share,
          4
        )
      ),
      collapse = ", "
    ),
    "\n"
  )

  cat(
    "LOO reliability:",
    model_averaging_result$
      overall_loo_reliability,
    "\n"
  )

  cat(
    "Overall validation:",
    model_averaging_result$
      overall_validation_pass,
    "\n\n"
  )

  cat(
    "Final fit diagnostics:\n"
  )
  print(
    final_diagnostics,
    n = Inf
  )

  cat(
    "\nStacking weights:\n"
  )
  print(
    model_averaging_result$
      stacking_weights,
    n = Inf
  )

  cat(
    "\nPosterior economic summary:\n"
  )
  print(
    economic_summary,
    n = Inf
  )

  cat(
    "\nBoundary diagnostics:\n"
  )
  print(
    boundary_summary,
    n = Inf
  )

  cat(
    "\nReference VRA decisions:\n"
  )
  print(
    reference_scenarios,
    n = Inf
  )

  cat(
    "\nComplete RDS saved to:\n"
  )
  cat(
    result_file,
    "\n"
  )

  cat(
    "============================================================\n"
  )

  empirical_result
}


# ------------------------------------------------------------
# 10. Compile the same four Stan models ONCE
# ------------------------------------------------------------

compiled_models <-
  compile_bayesian_candidate_models()


# ------------------------------------------------------------
# 11. Run 2024 and 2025 independently
# ------------------------------------------------------------

result_2024 <-
  run_onfarm_site_year(
    yr =
      2024L,
    empirical_source =
      empirical_source,
    application_config =
      application_config,
    expected_rates =
      expected_rates,
    zone_weights =
      zone_weights,
    compiled_models =
      compiled_models,
    empirical_table_dir =
      empirical_table_dir,
    empirical_result_dir =
      empirical_result_dir
  )

result_2025 <-
  run_onfarm_site_year(
    yr =
      2025L,
    empirical_source =
      empirical_source,
    application_config =
      application_config,
    expected_rates =
      expected_rates,
    zone_weights =
      zone_weights,
    compiled_models =
      compiled_models,
    empirical_table_dir =
      empirical_table_dir,
    empirical_result_dir =
      empirical_result_dir
  )


# ------------------------------------------------------------
# 12. Combined empirical summaries
# ------------------------------------------------------------

combined_economic_summary <-
  dplyr::bind_rows(
    result_2024$
      economic_summary |>
      dplyr::mutate(
        year =
          2024L,
        crop =
          "Silage maize",
        .before =
          1
      ),
    result_2025$
      economic_summary |>
      dplyr::mutate(
        year =
          2025L,
        crop =
          "Winter rye",
        .before =
          1
      )
  )

combined_boundary_summary <-
  dplyr::bind_rows(
    result_2024$
      boundary_summary,
    result_2025$
      boundary_summary
  )

combined_decision_surface <-
  dplyr::bind_rows(
    result_2024$
      decision_surface,
    result_2025$
      decision_surface
  )

combined_stacking_weights <-
  dplyr::bind_rows(
    result_2024$
      model_averaging$
      stacking_weights |>
      dplyr::mutate(
        year =
          2024L,
        crop =
          "Silage maize",
        .before =
          1
      ),
    result_2025$
      model_averaging$
      stacking_weights |>
      dplyr::mutate(
        year =
          2025L,
        crop =
          "Winter rye",
        .before =
          1
      )
  )

combined_loo_summary <-
  dplyr::bind_rows(
    result_2024$
      model_averaging$
      loo_summary |>
      dplyr::mutate(
        year =
          2024L,
        crop =
          "Silage maize",
        .before =
          1
      ),
    result_2025$
      model_averaging$
      loo_summary |>
      dplyr::mutate(
        year =
          2025L,
        crop =
          "Winter rye",
        .before =
          1
      )
  )

readr::write_csv(
  combined_economic_summary,
  file.path(
    empirical_table_dir,
    "onfarm_combined_economic_summary.csv"
  )
)

readr::write_csv(
  combined_boundary_summary,
  file.path(
    empirical_table_dir,
    "onfarm_combined_boundary_diagnostics.csv"
  )
)

readr::write_csv(
  combined_decision_surface,
  file.path(
    empirical_table_dir,
    "onfarm_combined_decision_surface.csv"
  )
)

readr::write_csv(
  combined_stacking_weights,
  file.path(
    empirical_table_dir,
    "onfarm_combined_stacking_weights.csv"
  )
)

readr::write_csv(
  combined_loo_summary,
  file.path(
    empirical_table_dir,
    "onfarm_combined_psis_loo_summary.csv"
  )
)

combined_result <- list(
  result_2024 =
    result_2024,
  result_2025 =
    result_2025,
  combined_economic_summary =
    combined_economic_summary,
  combined_boundary_summary =
    combined_boundary_summary,
  combined_decision_surface =
    combined_decision_surface,
  combined_stacking_weights =
    combined_stacking_weights,
  combined_loo_summary =
    combined_loo_summary
)

combined_result_file <-
  file.path(
    empirical_result_dir,
    "onfarm_2024_2025_bayesian_results.rds"
  )

saveRDS(
  combined_result,
  combined_result_file
)

cat(
  "\n============================================================\n"
)
cat(
  "ALL ON-FARM EMPIRICAL ANALYSES COMPLETE\n"
)
cat(
  "============================================================\n"
)

cat(
  "2024 validation:",
  result_2024$
    model_averaging$
    overall_validation_pass,
  "\n"
)

cat(
  "2025 validation:",
  result_2025$
    model_averaging$
    overall_validation_pass,
  "\n"
)

cat(
  "\nCombined result saved to:\n"
)
cat(
  combined_result_file,
  "\n"
)

cat(
  "============================================================\n"
)
