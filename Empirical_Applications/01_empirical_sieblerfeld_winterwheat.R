# ============================================================
# 01_empirical_sieblerfeld_winterwheat.R
#
# EMPIRICAL APPLICATION 1:
# Sieblerfeld winter-wheat N-response experiment
#
# Purpose:
#   - apply the frozen Bayesian VRA framework to one real dataset;
#   - preserve the four candidate response models, priors,
#     diagnostics, PSIS-LOO, stacking, and posterior model averaging;
#   - calculate posterior zone-specific and uniform economic optima;
#   - evaluate VRA cost x MERB using the prespecified 0.80 threshold;
#   - NEVER load, validate, rerun, or modify frozen simulation outputs.
#
# Data assumptions:
#   Ertrag      = yield in dt/ha -> converted to t/ha
#   Ngesamt     = total N, kg N/ha
#   Ertragszone = Hoch / Niedrig
#   area shares = 0.50 / 0.50
#
# Economics:
#   crop price = 29 EUR/dt = 290 EUR/t
#   N price    = 2.50 EUR/kg N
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
  "Daten_Sieblerfeld.txt"
)

# Reuse the frozen Bayesian framework from the repository.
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
      "\n\nThe empirical dataset is not publicly distributed.",
      "\nAuthorized users should place Daten_Sieblerfeld.txt in:\n",
      empirical_data_dir,
      "\nand verify the Bayesian/Stan file paths."
    )
  )
}

if (length(missing_files) > 0L) {
  stop(
    paste0(
      "Required files are missing:\n",
      paste(missing_files, collapse = "\n"),
      "\n\nCopy Daten_Sieblerfeld.txt to:\n",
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
  !vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)
]

if (length(missing_packages) > 0L) {
  stop("Missing packages: ", paste(missing_packages, collapse = ", "))
}

invisible(lapply(required_packages, library, character.only = TRUE))

# ------------------------------------------------------------
# 3. Frozen-framework specification
#
# These values reproduce the Bayesian production specification,
# except for the empirical crop/N prices and the explicitly
# prespecified empirical optimization range 0-300 kg N/ha.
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

# Economics: original experiment used 29 EUR/dt and 2.5 EUR/kg N.
# Yield is converted to t/ha, therefore crop price is 290 EUR/t.
crop_price <- 290
nitrogen_price <- 2.50

decision_probability_threshold <- 0.80
bayesian_decision_probability_threshold <- decision_probability_threshold

optimization_bounds <- c(0, 300)
bayesian_prediction_n_grid <- seq(
  optimization_bounds[1],
  optimization_bounds[2],
  by = 1
)

# Economic sensitivity surface retained from the simulation framework.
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

# Priors retained from frozen Bayesian framework.
baseline_yield <- 8.0

prior_sigma_scale <- 1.5

prior_quadratic_y0_mean <- baseline_yield
prior_quadratic_y0_sd <- 2.0
prior_quadratic_eonr_lower <- optimization_bounds[1]
prior_quadratic_eonr_upper <- optimization_bounds[2]
prior_quadratic_curvature_lower <- -0.00030
prior_quadratic_curvature_upper <- -0.00001

prior_qp_plateau_yield_mean <- 13.0
prior_qp_plateau_yield_sd <- 4.0
prior_qp_plateau_n_lower <- optimization_bounds[1]
prior_qp_plateau_n_upper <- optimization_bounds[2]
prior_qp_curvature_lower <- -0.00030
prior_qp_curvature_upper <- -0.00001

prior_lp_intercept_mean <- baseline_yield
prior_lp_intercept_sd <- 2.0
prior_lp_plateau_n_lower <- optimization_bounds[1]
prior_lp_plateau_n_upper <- optimization_bounds[2]
prior_lp_slope_scale <- 0.05

prior_mitscherlich_ymax_mean <- 14.0
prior_mitscherlich_ymax_sd <- 4.0
prior_mitscherlich_amplitude_scale <- 6.0
prior_mitscherlich_log_k_mean <- log(0.01)
prior_mitscherlich_log_k_sd <- 1.0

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

# Objects required by the frozen helper module.
project_dir <- framework_dir
output_dir <- file.path(framework_dir, "Output")
data_dir <- file.path(output_dir, "Data")

bayesian_directory <- bayesian_code_dir
bayesian_output_directory <- empirical_output_dir
bayesian_fit_directory <- file.path(empirical_output_dir, "Fits")
bayesian_results_directory <- empirical_result_dir
bayesian_diagnostics_directory <- file.path(empirical_output_dir, "Diagnostics")
bayesian_checkpoint_directory <- file.path(empirical_output_dir, "Checkpoints")

bayesian_probability_threshold_values <- sort(unique(c(
  seq(0.05, 0.95, by = 0.05),
  decision_probability_threshold
)))

run_full_bayesian_production <- FALSE

# ------------------------------------------------------------
# 4. Empirical-only helper layer + frozen fitting/averaging
#
# IMPORTANT:
#   DO NOT source 01_bayesian_helpers.R here.
#
# The frozen Module 01 is a simulation-production initializer:
# it loads module_01_results.rds, validates the original
# simulation tasks, and performs production-only structural
# checks. Those checks are intentionally incompatible with this
# 11-rate empirical experiment.
#
# Module 02 only needs the reproducible model-seed helper from
# Module 01. We reproduce that helper verbatim in logic here,
# then source the unchanged frozen Modules 02 and 03.
# ------------------------------------------------------------

create_bayesian_model_seed <- function(
    experimental_dataset_id,
    zone_name,
    model_key,
    base_seed = bayesian_master_seed
) {

  if (!model_key %in% bayesian_candidate_models) {
    stop(paste0("Unknown Bayesian model key: ", model_key))
  }

  dataset_number <- suppressWarnings(
    as.integer(gsub("[^0-9]", "", experimental_dataset_id))
  )

  if (is.na(dataset_number)) {
    stop(
      paste0(
        "Could not derive numeric dataset index from ",
        experimental_dataset_id
      )
    )
  }

  if (!zone_name %in% c("Zone 1", "Zone 2")) {
    stop(paste0("Unknown Bayesian zone name: ", zone_name))
  }

  zone_offset <- if (zone_name == "Zone 1") 100L else 200L

  model_offset <- as.integer(
    bayesian_model_seed_offsets[model_key]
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

# Frozen fitting and model-averaging code.
source(module_02_file, chdir = TRUE)
source(module_03_file, chdir = TRUE)

# Empirical values remain authoritative.
crop_price <- 290
nitrogen_price <- 2.50
optimization_bounds <- c(0, 300)
nitrogen_rates <- c(
  0, 80, 100, 120, 140, 160,
  180, 200, 220, 240, 260
)
bayesian_prediction_n_grid <- 0:300

# ------------------------------------------------------------
# 5. Read and audit empirical data
# ------------------------------------------------------------

raw_data <- read.delim(
  data_file,
  header = TRUE,
  sep = "\t",
  stringsAsFactors = FALSE,
  check.names = FALSE,
  strip.white = TRUE
)

# The source text file has a trailing tab after the final field,
# which can create an unnamed empty column. dplyr/tibble refuses
# data frames with empty column names, so remove only columns whose
# names are blank AND whose contents are entirely empty/NA.
blank_name_cols <- which(is.na(names(raw_data)) | names(raw_data) == "")

if (length(blank_name_cols) > 0L) {

  removable_blank_cols <- blank_name_cols[
    vapply(
      raw_data[blank_name_cols],
      function(x) all(is.na(x) | trimws(as.character(x)) == ""),
      logical(1)
    )
  ]

  if (length(removable_blank_cols) > 0L) {
    raw_data <- raw_data[, -removable_blank_cols, drop = FALSE]
  }
}

# Any remaining unnamed column would indicate real data and should
# stop the analysis rather than being silently discarded.
if (any(is.na(names(raw_data)) | names(raw_data) == "")) {
  stop(
    "The input file contains one or more unnamed columns with non-empty data."
  )
}

required_columns <- c(
  "Ertragszone", "EZ", "Wdh", "NST",
  "VB", "EC30", "EC32", "EC49",
  "Ngesamt", "Parznr", "Ertrag"
)

missing_columns <- setdiff(required_columns, names(raw_data))

if (length(missing_columns) > 0L) {
  stop("Missing empirical columns: ", paste(missing_columns, collapse = ", "))
}

if (nrow(raw_data) != 88L) {
  stop("Expected 88 observations; found ", nrow(raw_data), ".")
}

if (anyNA(raw_data[, required_columns])) {
  stop("Missing values found in required empirical columns.")
}

if (!setequal(unique(raw_data$Ertragszone), c("Hoch", "Niedrig"))) {
  stop("Expected exactly the zones Hoch and Niedrig.")
}

expected_n_rates <- c(0, 80, 100, 120, 140, 160, 180, 200, 220, 240, 260)

if (!setequal(unique(raw_data$Ngesamt), expected_n_rates)) {
  stop("Observed N-rate set differs from expected 0-260 kg N/ha design.")
}

replication_audit <- raw_data |>
  dplyr::count(Ertragszone, Ngesamt, name = "n")

if (
  nrow(replication_audit) != 22L ||
  any(replication_audit$n != 4L)
) {
  stop("Expected four observations at every N rate within each zone.")
}

# Keep the original columns and add framework-compatible columns.
empirical_data <- raw_data |>
  dplyr::mutate(
    experimental_dataset_id = "empirical_001",
    zone = dplyr::recode(
      Ertragszone,
      "Hoch" = "Zone 1",
      "Niedrig" = "Zone 2"
    ),
    zone_label = Ertragszone,
    area_share = 0.50,
    n_rate = as.numeric(Ngesamt),
    observed_yield = as.numeric(Ertrag) / 10
  )

stopifnot(
  nrow(empirical_data) == 88L,
  all(is.finite(empirical_data$n_rate)),
  all(is.finite(empirical_data$observed_yield)),
  all(empirical_data$observed_yield > 0),
  abs(sum(unique(empirical_data[, c("zone", "area_share")])$area_share) - 1) < 1e-12
)

audit_table <- empirical_data |>
  dplyr::group_by(zone, zone_label, n_rate) |>
  dplyr::summarise(
    n = dplyr::n(),
    mean_yield_t_ha = mean(observed_yield),
    sd_yield_t_ha = sd(observed_yield),
    .groups = "drop"
  )

readr::write_csv(
  audit_table,
  file.path(empirical_table_dir, "01_data_audit_by_zone_nrate.csv")
)

# ------------------------------------------------------------
# 5b. Empirical framework validation
# ------------------------------------------------------------

empirical_validation <- tibble::tibble(
  check = c(
    "88 observations",
    "Two zones",
    "11 N rates overall",
    "11 N rates in each zone",
    "Four replicates per zone x N rate",
    "Finite positive yield",
    "Area shares sum to one"
  ),
  valid = c(
    nrow(empirical_data) == 88L,
    dplyr::n_distinct(empirical_data$zone) == 2L,
    dplyr::n_distinct(empirical_data$n_rate) == 11L,
    all(
      empirical_data |>
        dplyr::group_by(zone) |>
        dplyr::summarise(n_rates = dplyr::n_distinct(n_rate), .groups = "drop") |>
        dplyr::pull(n_rates) == 11L
    ),
    all(replication_audit$n == 4L),
    all(is.finite(empirical_data$observed_yield)) &&
      all(empirical_data$observed_yield > 0),
    abs(
      sum(
        empirical_data |>
          dplyr::distinct(zone, area_share) |>
          dplyr::pull(area_share)
      ) - 1
    ) < 1e-12
  )
)

readr::write_csv(
  empirical_validation,
  file.path(empirical_table_dir, "00_empirical_validation.csv")
)

if (!all(empirical_validation$valid)) {
  print(empirical_validation, n = Inf)
  stop("Empirical input validation failed before Stan fitting.")
}

cat("\nEmpirical input validation passed:\n")
print(empirical_validation, n = Inf)

# ------------------------------------------------------------
# 6. Compile the same four Stan candidate models
# ------------------------------------------------------------

compiled_models <- compile_bayesian_candidate_models()

# ------------------------------------------------------------
# 7. Fit all four candidates to both zones
# ------------------------------------------------------------

dataset_fit <- fit_bayesian_dataset(
  all_simulated_data = empirical_data,
  experimental_dataset_id = "empirical_001",
  compiled_models = compiled_models,
  refresh = 0
)

initial_diagnostics <- dataset_fit$diagnostics

readr::write_csv(
  initial_diagnostics,
  file.path(empirical_table_dir, "02_fit_diagnostics_initial.csv")
)

# Production-style retry:
# If any candidate is diagnostically unacceptable, refit the full
# empirical dataset with the frozen stronger sampling settings.
if (any(!initial_diagnostics$fit_acceptable)) {

  message(
    "\nAt least one candidate failed initial diagnostics. ",
    "Refitting with production retry settings..."
  )

  stan_adapt_delta <- stan_retry_adapt_delta
  stan_sampling <- stan_retry_sampling

  dataset_fit <- fit_bayesian_dataset(
    all_simulated_data = empirical_data,
    experimental_dataset_id = "empirical_001",
    compiled_models = compiled_models,
    refresh = 0
  )

  # Restore nominal settings for metadata clarity.
  stan_adapt_delta <- 0.95
  stan_sampling <- 1000L
}

final_diagnostics <- dataset_fit$diagnostics

readr::write_csv(
  final_diagnostics,
  file.path(empirical_table_dir, "03_fit_diagnostics_final.csv")
)

# ------------------------------------------------------------
# 8. PSIS-LOO, eligibility, stacking, model averaging
# ------------------------------------------------------------

model_averaging_result <- run_bayesian_model_averaging(
  dataset_fit = dataset_fit,
  n_model_average_draws = expected_posterior_draws
)

readr::write_csv(
  model_averaging_result$loo_summary,
  file.path(empirical_table_dir, "04_psis_loo_summary.csv")
)

readr::write_csv(
  model_averaging_result$stacking_weights,
  file.path(empirical_table_dir, "05_stacking_weights.csv")
)

readr::write_csv(
  model_averaging_result$eonr_summary,
  file.path(empirical_table_dir, "06_model_averaged_eonr_summary.csv")
)

readr::write_csv(
  model_averaging_result$validation,
  file.path(empirical_table_dir, "07_model_averaging_validation.csv")
)

# Do not silently ignore problematic LOO.
if (!isTRUE(model_averaging_result$overall_validation_pass)) {
  stop(
    "Model averaging failed validation. Inspect Tables/07_model_averaging_validation.csv."
  )
}

if (!isTRUE(model_averaging_result$loo_acceptable_for_current_inference)) {
  warning(
    "PSIS-LOO is classified as problematic. ",
    "Economic results will be calculated and saved for diagnosis, ",
    "but should not be treated as primary inference without review."
  )
}

# ------------------------------------------------------------
# 9. Posterior economics
#
# Same conceptual calculation as frozen Module 4, but without
# simulation-truth metadata/performance requirements.
# ------------------------------------------------------------

z1 <- model_averaging_result$zone_results[["Zone 1"]]$stacked_posterior
z2 <- model_averaging_result$zone_results[["Zone 2"]]$stacked_posterior

response_1 <- as.matrix(z1$response_draws)
response_2 <- as.matrix(z2$response_draws)

if (nrow(response_1) != nrow(response_2)) {
  stop("Model-averaged posterior draw counts differ between zones.")
}

if (
  ncol(response_1) != length(bayesian_prediction_n_grid) ||
  ncol(response_2) != length(bayesian_prediction_n_grid)
) {
  stop("Posterior response matrices do not match 0:300 N grid.")
}

n_draws <- nrow(response_1)
n_grid <- bayesian_prediction_n_grid

n_cost <- matrix(
  nitrogen_price * n_grid,
  nrow = n_draws,
  ncol = length(n_grid),
  byrow = TRUE
)

profit_1 <- crop_price * response_1 - n_cost
profit_2 <- crop_price * response_2 - n_cost

opt_index_1 <- max.col(profit_1, ties.method = "first")
opt_index_2 <- max.col(profit_2, ties.method = "first")

opt_n_1 <- n_grid[opt_index_1]
opt_n_2 <- n_grid[opt_index_2]

max_profit_1 <- profit_1[cbind(seq_len(n_draws), opt_index_1)]
max_profit_2 <- profit_2[cbind(seq_len(n_draws), opt_index_2)]

# Equal experimental representation: 50/50.
w1 <- 0.50
w2 <- 0.50

vra_profit <- w1 * max_profit_1 + w2 * max_profit_2

uniform_profit_matrix <- w1 * profit_1 + w2 * profit_2
uniform_index <- max.col(uniform_profit_matrix, ties.method = "first")
uniform_n <- n_grid[uniform_index]
uniform_profit <- uniform_profit_matrix[
  cbind(seq_len(n_draws), uniform_index)
]

gross_vra_benefit <- vra_profit - uniform_profit

posterior_economics_draws <- tibble::tibble(
  draw = seq_len(n_draws),
  high_zone_eonr = opt_n_1,
  low_zone_eonr = opt_n_2,
  uniform_eonr = uniform_n,
  high_zone_max_profit = max_profit_1,
  low_zone_max_profit = max_profit_2,
  vra_profit = vra_profit,
  uniform_profit = uniform_profit,
  gross_vra_benefit = gross_vra_benefit
)

summarise_draws <- function(x) {
  c(
    mean = mean(x),
    median = median(x),
    sd = sd(x),
    q025 = unname(quantile(x, 0.025)),
    q975 = unname(quantile(x, 0.975))
  )
}

economic_summary <- dplyr::bind_rows(
  tibble::as_tibble_row(
    c(quantity = "High-zone EONR (kg N/ha)", summarise_draws(opt_n_1))
  ),
  tibble::as_tibble_row(
    c(quantity = "Low-zone EONR (kg N/ha)", summarise_draws(opt_n_2))
  ),
  tibble::as_tibble_row(
    c(quantity = "Uniform EONR (kg N/ha)", summarise_draws(uniform_n))
  ),
  tibble::as_tibble_row(
    c(quantity = "Gross VRA benefit (EUR/ha)", summarise_draws(gross_vra_benefit))
  )
)

# Convert numeric summary columns back to numeric after row binding.
for (nm in setdiff(names(economic_summary), "quantity")) {
  economic_summary[[nm]] <- as.numeric(economic_summary[[nm]])
}

# ------------------------------------------------------------
# 10. VRA cost x MERB decision surface
# ------------------------------------------------------------

decision_surface <- bayesian_economic_grid |>
  dplyr::rowwise() |>
  dplyr::mutate(
    required_gross_benefit = vra_extra_cost + merb,
    probability_net_benefit_exceeds_merb =
      mean(gross_vra_benefit - vra_extra_cost > merb),
    recommend_vra =
      probability_net_benefit_exceeds_merb >=
      decision_probability_threshold
  ) |>
  dplyr::ungroup()

# A compact reference set for easy inspection.
reference_scenarios <- tibble::tribble(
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
    by = c("vra_extra_cost", "merb")
  )

readr::write_csv(
  economic_summary,
  file.path(empirical_table_dir, "08_posterior_economic_summary.csv")
)

readr::write_csv(
  decision_surface,
  file.path(empirical_table_dir, "09_vra_cost_merb_decision_surface.csv")
)

readr::write_csv(
  reference_scenarios,
  file.path(empirical_table_dir, "10_reference_decision_scenarios.csv")
)

# ------------------------------------------------------------
# 11. Save complete empirical result
# ------------------------------------------------------------

empirical_result <- list(
  metadata = list(
    application = "Sieblerfeld winter wheat",
    dataset_id = "empirical_001",
    source_yield_unit = "dt/ha",
    model_yield_unit = "t/ha",
    crop_price_eur_per_t = crop_price,
    nitrogen_price_eur_per_kg_n = nitrogen_price,
    high_zone_area_share = w1,
    low_zone_area_share = w2,
    optimization_bounds = optimization_bounds,
    decision_probability_threshold = decision_probability_threshold,
    vra_cost_values = vra_cost_values,
    merb_values = merb_values,
    candidate_models = bayesian_candidate_models,
    loo_reliability = model_averaging_result$overall_loo_reliability,
    loo_acceptable = model_averaging_result$loo_acceptable_for_current_inference
  ),
  data_audit = audit_table,
  fit_diagnostics = final_diagnostics,
  model_averaging = model_averaging_result,
  posterior_economics_draws = posterior_economics_draws,
  economic_summary = economic_summary,
  decision_surface = decision_surface,
  reference_scenarios = reference_scenarios
)

result_file <- file.path(
  empirical_result_dir,
  "sieblerfeld_winterwheat_bayesian_results.rds"
)

saveRDS(empirical_result, result_file)

# ------------------------------------------------------------
# 12. Console report
# ------------------------------------------------------------

cat("\n============================================================\n")
cat("SIEBLERFELD WINTER-WHEAT EMPIRICAL APPLICATION COMPLETE\n")
cat("============================================================\n")
cat("Observations:", nrow(empirical_data), "\n")
cat("Crop price: EUR", crop_price, "/t\n")
cat("N price: EUR", nitrogen_price, "/kg N\n")
cat("Zone shares: 0.50 / 0.50\n")
cat("LOO reliability:", model_averaging_result$overall_loo_reliability, "\n")
cat("Overall validation:", model_averaging_result$overall_validation_pass, "\n\n")

cat("Final fit diagnostics:\n")
print(final_diagnostics, n = Inf)

cat("\nStacking weights:\n")
print(model_averaging_result$stacking_weights, n = Inf)

cat("\nPosterior economic summary:\n")
print(economic_summary, n = Inf)

cat("\nReference VRA decisions:\n")
print(reference_scenarios, n = Inf)

cat("\nFull decision surface saved to:\n")
cat(file.path(empirical_table_dir, "09_vra_cost_merb_decision_surface.csv"), "\n")

cat("\nComplete RDS saved to:\n")
cat(result_file, "\n")
cat("============================================================\n")
