# ============================================================
# 01_bayesian_helpers.R
#
# COMMON HELPERS FOR BAYESIAN VRA PRODUCTION ANALYSIS
#
# Purpose:
#   - load the existing simulation inputs without rerunning
#     the simulation;
#   - validate Bayesian input data;
#   - extract experimental datasets and management zones;
#   - construct Stan data objects;
#   - provide reproducible model-specific Stan seeds;
#   - define the same four response functions used by the
#     frequentist analysis;
#   - provide common economic optimization functions;
#   - provide utilities for posterior economic propagation.
#
# Important:
#   This module does NOT fit Bayesian models.
#
# Prerequisites:
#   source("00_config.R")
#   source("Bayesian/00_bayesian_config.R")
# ============================================================


# ------------------------------------------------------------
# 1. Required packages
# ------------------------------------------------------------

required_bayesian_helper_packages <- c(
  "dplyr",
  "tidyr",
  "purrr",
  "tibble"
)


missing_bayesian_helper_packages <-
  required_bayesian_helper_packages[
    !vapply(
      required_bayesian_helper_packages,
      requireNamespace,
      logical(1),
      quietly = TRUE
    )
  ]


if (
  length(
    missing_bayesian_helper_packages
  ) > 0
) {

  stop(
    paste0(
      "Bayesian Helper Module 1 requires: ",
      paste(
        missing_bayesian_helper_packages,
        collapse = ", "
      ),
      ". Install the missing packages before starting ",
      "Bayesian production."
    )
  )
}


invisible(
  lapply(
    required_bayesian_helper_packages,
    library,
    character.only = TRUE
  )
)


# ------------------------------------------------------------
# 2. Check Bayesian configuration
# ------------------------------------------------------------

required_bayesian_config_objects <- c(

  # Parent simulation configuration
  "project_dir",
  "output_dir",
  "data_dir",
  "crop_price",
  "nitrogen_price",
  "nitrogen_rates",
  "optimization_bounds",

  # Bayesian configuration
  "bayesian_directory",
  "bayesian_stan_directory",
  "bayesian_output_directory",
  "bayesian_fit_directory",
  "bayesian_results_directory",
  "bayesian_diagnostics_directory",
  "bayesian_checkpoint_directory",

  "bayesian_master_seed",
  "bayesian_model_seed_offsets",

  "bayesian_candidate_models",
  "bayesian_model_labels",

  "bayesian_prediction_n_grid",

  "bayesian_nitrogen_price_values",
  "bayesian_vra_cost_values",
  "bayesian_merb_values",

  "bayesian_decision_probability_threshold",
  "bayesian_probability_threshold_values",

  "expected_posterior_draws",
  "stan_chains",
  "stan_sampling",
  "minimum_acceptable_models_for_averaging",
  "run_full_bayesian_production"
)


missing_bayesian_config_objects <-
  required_bayesian_config_objects[
    !vapply(
      required_bayesian_config_objects,
      exists,
      logical(1),
      inherits = TRUE
    )
  ]


if (
  length(
    missing_bayesian_config_objects
  ) > 0
) {

  stop(
    paste0(
      "The following Bayesian configuration objects ",
      "are missing:\n",
      paste(
        missing_bayesian_config_objects,
        collapse = ", "
      ),
      "\n\nSource 00_config.R and ",
      "Bayesian/00_bayesian_config.R before ",
      "Bayesian/01_bayesian_helpers.R."
    )
  )
}


# ------------------------------------------------------------
# 3. Existing simulation-input path
# ------------------------------------------------------------

bayesian_module_01_file <-
  file.path(
    data_dir,
    "module_01_results.rds"
  )


if (
  !file.exists(
    bayesian_module_01_file
  )
) {

  stop(
    paste0(
      "Required simulation input file was not found:\n",
      bayesian_module_01_file,
      "\n\nThe Bayesian production analysis must use ",
      "the completed simulation datasets."
    )
  )
}


# ------------------------------------------------------------
# 4. Load existing simulation inputs
# ------------------------------------------------------------

load_bayesian_simulation_inputs <- function() {

  module_01_results <-
    readRDS(
      bayesian_module_01_file
    )


  required_module_01_objects <- c(
    "biological_environments",
    "zone_parameters",
    "true_gross_benefit",
    "simulation_tasks",
    "simulated_data"
  )


  missing_module_01_objects <-
    setdiff(
      required_module_01_objects,
      names(
        module_01_results
      )
    )


  if (
    length(
      missing_module_01_objects
    ) > 0
  ) {

    stop(
      paste0(
        "module_01_results.rds does not contain: ",
        paste(
          missing_module_01_objects,
          collapse = ", "
        )
      )
    )
  }


  list(
    biological_environments =
      module_01_results$
        biological_environments,

    zone_parameters =
      module_01_results$
        zone_parameters,

    true_gross_benefit =
      module_01_results$
        true_gross_benefit,

    simulation_tasks =
      module_01_results$
        simulation_tasks,

    simulated_data =
      module_01_results$
        simulated_data
  )
}


bayesian_simulation_inputs <-
  load_bayesian_simulation_inputs()


bayesian_biological_environments <-
  bayesian_simulation_inputs$
    biological_environments

bayesian_zone_parameters <-
  bayesian_simulation_inputs$
    zone_parameters

bayesian_true_gross_benefit <-
  bayesian_simulation_inputs$
    true_gross_benefit

bayesian_simulation_tasks <-
  bayesian_simulation_inputs$
    simulation_tasks

bayesian_simulated_data <-
  bayesian_simulation_inputs$
    simulated_data


# ------------------------------------------------------------
# 5. Validate loaded simulation inputs
# ------------------------------------------------------------

validate_bayesian_simulation_inputs <- function(
    simulated_data = bayesian_simulated_data,
    simulation_tasks = bayesian_simulation_tasks
) {
  # Check the full experimental design, not only its row counts.
  # A missing N rate, duplicate replicate or mismatched dataset ID
  # must be detected before any Stan model is fitted.
  required_data_columns <- c(
    "experimental_dataset_id", "study_component", "environment_id",
    "simulation_repetition", "simulation_seed", "replicates_per_rate",
    "zone", "area_share", "n_rate", "replicate", "observed_yield"
  )
  missing_columns <- setdiff(required_data_columns, names(simulated_data))
  if (length(missing_columns)) {
    stop("Bayesian simulated data are missing columns: ",
         paste(missing_columns, collapse = ", "))
  }
  if (!"experimental_dataset_id" %in% names(simulation_tasks)) {
    stop("Simulation tasks must contain experimental_dataset_id.")
  }
  if (!nrow(simulated_data) || !nrow(simulation_tasks)) {
    stop("Simulation inputs and tasks must not be empty.")
  }

  expected_zones <- c("Zone 1", "Zone 2")
  expected_rates <- as.numeric(nitrogen_rates)
  dataset_ids <- unique(as.character(simulated_data$experimental_dataset_id))
  task_ids <- as.character(simulation_tasks$experimental_dataset_id)
  identifiers <- c("study_component", "environment_id",
                   "simulation_repetition", "simulation_seed",
                   "replicates_per_rate")
  missing_required <- anyNA(simulated_data[, required_data_columns, drop = FALSE]) ||
    anyNA(task_ids) || any(!nzchar(task_ids)) ||
    any(!nzchar(dataset_ids))
  finite_numeric <- all(is.finite(simulated_data$observed_yield)) &&
    all(is.finite(simulated_data$n_rate)) &&
    all(is.finite(simulated_data$area_share)) &&
    all(is.finite(simulated_data$replicates_per_rate)) &&
    all(is.finite(simulated_data$replicate))
  ids_match <- !anyDuplicated(task_ids) &&
    length(dataset_ids) == length(task_ids) &&
    setequal(dataset_ids, task_ids)
  unique_keys <- !anyDuplicated(simulated_data[c(
    "experimental_dataset_id", "zone", "n_rate", "replicate"
  )])

  # Each dataset has two complete zones, and each zone contains
  # exactly the specified N rates and replicate numbers 1,...,r.
  by_dataset <- split(simulated_data, simulated_data$experimental_dataset_id)
  design_valid <- vapply(by_dataset, function(dat) {
    r <- unique(dat$replicates_per_rate)
    if (length(r) != 1L || !is.finite(r) || r < 1 || r != as.integer(r)) {
      return(FALSE)
    }
    if (!setequal(unique(as.character(dat$zone)), expected_zones) ||
        length(unique(dat$zone)) != 2L ||
        length(unique(dat$n_rate)) != length(expected_rates) ||
        !setequal(unique(dat$n_rate), expected_rates) ||
        nrow(dat) != 2L * length(expected_rates) * r) {
      return(FALSE)
    }
    all(vapply(expected_zones, function(z) {
      zone_dat <- dat[dat$zone == z, , drop = FALSE]
      if (!setequal(unique(zone_dat$n_rate), expected_rates)) return(FALSE)
      all(vapply(expected_rates, function(n) {
        reps <- zone_dat$replicate[zone_dat$n_rate == n]
        length(reps) == r && setequal(reps, seq_len(r)) &&
          !anyDuplicated(reps)
      }, logical(1)))
    }, logical(1)))
  }, logical(1))

  metadata_valid <- vapply(by_dataset, function(dat) {
    all(vapply(identifiers, function(col) {
      length(unique(dat[[col]])) == 1L
    }, logical(1)))
  }, logical(1))

  shares_valid <- vapply(by_dataset, function(dat) {
    shares <- lapply(expected_zones, function(z) unique(dat$area_share[dat$zone == z]))
    all(lengths(shares) == 1L) &&
      all(is.finite(unlist(shares))) &&
      all(unlist(shares) > 0) &&
      abs(sum(unlist(shares)) - 1) <= 1e-8
  }, logical(1))

  # Where task metadata are available, they must agree with the data.
  common_task_columns <- intersect(identifiers, names(simulation_tasks))
  task_metadata_valid <- if (!ids_match) FALSE else {
    task_index <- match(dataset_ids, task_ids)
    all(vapply(common_task_columns, function(col) {
      all(vapply(seq_along(dataset_ids), function(i) {
        identical(as.character(unique(by_dataset[[dataset_ids[i]]][[col]])),
                  as.character(simulation_tasks[[col]][task_index[i]]))
      }, logical(1)))
    }, logical(1)))
  }

  checks <- c(
    "Nonmissing required fields" = !missing_required,
    "Finite numeric inputs" = finite_numeric,
    "Dataset IDs match simulation tasks" = ids_match,
    "Unique dataset-zone-rate-replicate keys" = unique_keys,
    "Complete two-zone N-rate and replicate design" = all(design_valid),
    "Consistent dataset identifiers" = all(metadata_valid),
    "Valid and consistent zone area shares" = all(shares_valid),
    "Task metadata agree with observations" = task_metadata_valid
  )
  tibble::tibble(check = names(checks), valid = unname(checks),
                 overall_valid = all(checks))
}


bayesian_input_validation <-
  validate_bayesian_simulation_inputs()


if (
  !all(
    bayesian_input_validation$
      valid
  )
) {

  failed_checks <- bayesian_input_validation$check[
    !bayesian_input_validation$valid
  ]
  stop("Bayesian simulation-input validation failed: ",
       paste(failed_checks, collapse = "; "))
}


# ------------------------------------------------------------
# 6. Construct compact experimental-dataset index
# ------------------------------------------------------------

create_bayesian_dataset_index <- function(
    simulated_data =
      bayesian_simulated_data
) {

  simulated_data %>%

    distinct(
      experimental_dataset_id,
      study_component,
      environment_id,
      replicates_per_rate,
      simulation_repetition,
      simulation_seed
    ) %>%

    arrange(
      study_component,
      environment_id,
      replicates_per_rate,
      simulation_repetition,
      experimental_dataset_id
    ) %>%

    mutate(
      bayesian_dataset_index =
        row_number(),
      .before =
        experimental_dataset_id
    )
}


bayesian_dataset_index <-
  create_bayesian_dataset_index()

if (anyDuplicated(bayesian_dataset_index$experimental_dataset_id)) {
  stop("Dataset index contains duplicated experimental dataset IDs.")
}


# ------------------------------------------------------------
# 7. Retrieve one experimental dataset
# ------------------------------------------------------------

get_bayesian_experimental_dataset <- function(
    experimental_dataset_id,
    simulated_data =
      bayesian_simulated_data
) {

  selected_data <-
    simulated_data %>%
    filter(
      .data$
        experimental_dataset_id ==
        !!experimental_dataset_id
    )


  if (
    nrow(
      selected_data
    ) == 0
  ) {

    stop(
      paste0(
        "Experimental dataset not found: ",
        experimental_dataset_id
      )
    )
  }


  identifiers <-
    selected_data %>%

    distinct(
      experimental_dataset_id,
      study_component,
      environment_id,
      replicates_per_rate,
      simulation_repetition,
      simulation_seed
    )


  if (
    nrow(
      identifiers
    ) != 1
  ) {

    stop(
      paste0(
        "Experimental dataset ",
        experimental_dataset_id,
        " contains inconsistent identifiers."
      )
    )
  }


  selected_data %>%
    arrange(
      zone,
      n_rate,
      replicate
    )
}


# ------------------------------------------------------------
# 8. Retrieve one management zone
# ------------------------------------------------------------

get_bayesian_zone_data <- function(experimental_data, zone_name) {
  required_columns <- c("experimental_dataset_id", "zone", "n_rate",
                        "replicate", "replicates_per_rate", "observed_yield")
  missing_columns <- setdiff(required_columns, names(experimental_data))
  if (length(missing_columns)) {
    stop("Experimental data are missing columns: ",
         paste(missing_columns, collapse = ", "))
  }
  if (length(zone_name) != 1L || !zone_name %in% c("Zone 1", "Zone 2")) {
    stop("Unknown Bayesian management zone.")
  }
  selected_zone <- experimental_data %>%
    filter(.data$zone == !!zone_name) %>%
    arrange(.data$n_rate, .data$replicate)
  if (!nrow(selected_zone)) stop("Zone not found: ", zone_name)
  validation <- validate_bayesian_zone_data(selected_zone)
  if (!isTRUE(validation$valid)) {
    stop("Incomplete or invalid experimental design in ", zone_name, ".")
  }
  selected_zone
}


# ------------------------------------------------------------
# 9. Validate one zone before Stan fitting
# ------------------------------------------------------------

validate_bayesian_zone_data <- function(zone_data) {
  required_columns <- c("n_rate", "observed_yield", "replicate",
                        "replicates_per_rate")
  missing_columns <- setdiff(required_columns, names(zone_data))
  if (length(missing_columns)) {
    stop("Zone data are missing required columns: ",
         paste(missing_columns, collapse = ", "))
  }
  expected_rates <- as.numeric(nitrogen_rates)
  r <- unique(zone_data$replicates_per_rate)
  valid_reps <- length(r) == 1L && is.finite(r) && r >= 1 &&
    r == as.integer(r)
  complete_design <- valid_reps &&
    nrow(zone_data) == length(expected_rates) * r &&
    length(unique(zone_data$n_rate)) == length(expected_rates) &&
    setequal(unique(zone_data$n_rate), expected_rates)
  if (complete_design) {
    complete_design <- all(vapply(expected_rates, function(n) {
      reps <- zone_data$replicate[zone_data$n_rate == n]
      length(reps) == r && setequal(reps, seq_len(r)) &&
        !anyDuplicated(reps)
    }, logical(1)))
  }
  valid <- nrow(zone_data) > 0L && complete_design &&
    !anyNA(zone_data[, required_columns, drop = FALSE]) &&
    all(is.finite(zone_data$n_rate)) &&
    all(is.finite(zone_data$observed_yield))
  list(valid = isTRUE(valid), n_observations = nrow(zone_data),
       n_unique_n_rates = length(unique(zone_data$n_rate)))
}


# ------------------------------------------------------------
# 10. Construct generic Stan data
# ------------------------------------------------------------

create_bayesian_stan_data <- function(
    zone_data
) {

  validation <-
    validate_bayesian_zone_data(
      zone_data
    )


  if (
    !isTRUE(
      validation$
        valid
    )
  ) {

    stop(
      "Zone data failed validation before Stan-data construction."
    )
  }


  list(
    N =
      as.integer(
        nrow(
          zone_data
        )
      ),

    n_rate =
      as.vector(
        as.numeric(
          zone_data$
            n_rate
        )
      ),

    observed_yield =
      as.vector(
        as.numeric(
          zone_data$
            observed_yield
        )
      ),

    crop_price =
      as.numeric(
        crop_price
      ),

    nitrogen_price =
      as.numeric(
        nitrogen_price
      ),

    optimization_lower =
      as.numeric(
        optimization_bounds[1]
      ),

    optimization_upper =
      as.numeric(
        optimization_bounds[2]
      )
  )
}


# ------------------------------------------------------------
# 11. Reproducible model-specific Stan seed
# ------------------------------------------------------------

create_bayesian_model_seed <- function(
    experimental_dataset_id, zone_name, model_key,
    base_seed = bayesian_master_seed
) {
  # Dataset numbers are taken from the established D000001-style IDs.
  # The model and zone offsets are retained to preserve reproducibility.
  if (length(experimental_dataset_id) != 1L ||
      is.na(experimental_dataset_id) ||
      !grepl("^D[0-9]+$", experimental_dataset_id)) {
    stop("Expected a dataset ID such as D000001.")
  }
  if (length(model_key) != 1L || !model_key %in% bayesian_candidate_models) {
    stop("Unknown Bayesian model key: ", model_key)
  }
  if (length(zone_name) != 1L || !zone_name %in% c("Zone 1", "Zone 2")) {
    stop("Unknown Bayesian zone name: ", zone_name)
  }
  dataset_number <- suppressWarnings(as.integer(sub("^D", "", experimental_dataset_id)))
  if (is.na(dataset_number) || dataset_number < 1L) {
    stop("Dataset number must be a positive integer.")
  }
  if (length(base_seed) != 1L || !is.finite(base_seed) ||
      base_seed < 1 || base_seed != as.integer(base_seed)) {
    stop("base_seed must be a positive integer.")
  }
  zone_offset <- if (zone_name == "Zone 1") 100L else 200L
  model_offset <- unname(as.integer(bayesian_model_seed_offsets[model_key]))
  if (length(model_offset) != 1L || is.na(model_offset)) {
    stop("Missing deterministic model seed offset.")
  }
  seed <- (as.double(base_seed) + as.double(dataset_number) * 10000 +
           zone_offset + model_offset) %% .Machine$integer.max
  if (seed <= 0) seed <- seed + 1
  as.integer(seed)
}


# ------------------------------------------------------------
# 12. Candidate response functions
#
# These reproduce the mathematical response forms used
# in the four candidate Stan models.
# ------------------------------------------------------------


# ------------------------------------------------------------
# 12a. Quadratic
# ------------------------------------------------------------

bayesian_quadratic_response <- function(
    n_rate,
    y0,
    economic_optimum,
    curvature,
    crop_price_value =
      crop_price,
    nitrogen_price_value =
      nitrogen_price
) {

  linear_coefficient <-
    nitrogen_price_value /
      crop_price_value -
    2 *
      curvature *
      economic_optimum


  y0 +
    linear_coefficient *
      n_rate +
    curvature *
      n_rate^2
}


# ------------------------------------------------------------
# 12b. Linear plateau
# ------------------------------------------------------------

bayesian_linear_plateau_response <- function(
    n_rate,
    intercept,
    slope,
    plateau_n
) {

  intercept +
    slope *
      pmin(
        n_rate,
        plateau_n
      )
}


# ------------------------------------------------------------
# 12c. Quadratic plateau
# ------------------------------------------------------------

bayesian_quadratic_plateau_response <- function(
    n_rate,
    y0,
    economic_optimum,
    curvature,
    crop_price_value = crop_price,
    nitrogen_price_value = nitrogen_price
) {

  # The response is parameterized by the reference-price EONR,
  # consistently with quadratic_plateau.stan.
  linear_coefficient <-
    nitrogen_price_value / crop_price_value -
    2 * curvature * economic_optimum

  plateau_point <-
    -linear_coefficient / (2 * curvature)

  plateau_yield <-
    y0 +
    linear_coefficient * plateau_point +
    curvature * plateau_point^2

  ifelse(
    n_rate < plateau_point,
    y0 + linear_coefficient * n_rate + curvature * n_rate^2,
    plateau_yield
  )
}

# ------------------------------------------------------------
# 12d. Mitscherlich
# ------------------------------------------------------------

bayesian_mitscherlich_response <- function(
    n_rate,
    asymptote,
    amplitude,
    rate_constant
) {

  asymptote -
    amplitude *
      exp(
        -rate_constant *
          n_rate
      )
}


# ------------------------------------------------------------
# 13. Generic candidate-response dispatcher
# ------------------------------------------------------------

predict_bayesian_candidate_response <- function(
    model_key,
    n_rate,
    parameters
) {

  if (
    model_key ==
      "quadratic"
  ) {

    return(
      bayesian_quadratic_response(
        n_rate =
          n_rate,

        y0 =
          parameters$
            y0,

        economic_optimum =
          parameters$
            economic_optimum,

        curvature =
          parameters$
            curvature
      )
    )
  }


  if (
    model_key ==
      "quadratic_plateau"
  ) {

    return(
      bayesian_quadratic_plateau_response(
        n_rate = n_rate,
        y0 = parameters$y0,
        economic_optimum = parameters$economic_optimum,
        curvature = parameters$curvature
      )
    )
  }

  if (
    model_key ==
      "linear_plateau"
  ) {

    return(
      bayesian_linear_plateau_response(
        n_rate =
          n_rate,

        intercept =
          parameters$
            intercept,

        slope =
          parameters$
            slope,

        plateau_n =
          parameters$
            plateau_n
      )
    )
  }


  if (
    model_key ==
      "mitscherlich"
  ) {

    return(
      bayesian_mitscherlich_response(
        n_rate =
          n_rate,

        asymptote =
          parameters$
            asymptote,

        amplitude =
          parameters$
            amplitude,

        rate_constant =
          parameters$
            rate_constant
      )
    )
  }


  stop(
    paste0(
      "Unknown Bayesian model key: ",
      model_key
    )
  )
}


# ------------------------------------------------------------
# 13a. Common economic-input validation
# ------------------------------------------------------------

validate_bayesian_economic_inputs <- function(
    n_grid, crop_price_value = crop_price,
    nitrogen_price_value = nitrogen_price
) {
  if (!is.numeric(n_grid) || length(n_grid) < 2L ||
      any(!is.finite(n_grid)) || any(diff(n_grid) <= 0)) {
    stop("The N grid must contain at least two finite, increasing values.")
  }
  if (length(crop_price_value) != 1L ||
      !is.finite(crop_price_value) || crop_price_value <= 0 ||
      length(nitrogen_price_value) != 1L ||
      !is.finite(nitrogen_price_value) || nitrogen_price_value < 0) {
    stop("Crop and nitrogen prices must be finite economic scalars.")
  }
  invisible(TRUE)
}

validate_bayesian_zone_shares <- function(zone_1_share, zone_2_share) {
  shares <- c(zone_1_share, zone_2_share)
  if (length(shares) != 2L || any(!is.finite(shares)) ||
      any(shares <= 0) || abs(sum(shares) - 1) > 1e-8) {
    stop("Zone area shares must be positive, finite and sum to one.")
  }
  invisible(TRUE)
}

validate_bayesian_posterior_draw_keys <- function(x, label) {
  if (!all(c("posterior_draw", "maximum_profit", "economic_optimum") %in%
           names(x))) {
    stop(label, " lacks posterior draw, maximum profit or optimum columns.")
  }
  if (!nrow(x) || anyNA(x$posterior_draw) ||
      anyDuplicated(x$posterior_draw) ||
      !setequal(x$posterior_draw, seq_len(nrow(x))) ||
      any(!is.finite(x$maximum_profit)) ||
      any(!is.finite(x$economic_optimum))) {
    stop(label, " contains missing, duplicate or invalid posterior draws.")
  }
  invisible(TRUE)
}

# ------------------------------------------------------------
# 14. Generic economic profit function
# ------------------------------------------------------------

calculate_bayesian_profit <- function(
    predicted_yield,
    n_rate,
    crop_price_value =
      crop_price,
    nitrogen_price_value =
      nitrogen_price
) {

  crop_price_value *
    predicted_yield -
  nitrogen_price_value *
    n_rate
}


# ------------------------------------------------------------
# 15. Find economic optimum from a predicted response curve
# ------------------------------------------------------------

find_bayesian_economic_optimum <- function(
    n_grid, predicted_yield,
    crop_price_value = crop_price,
    nitrogen_price_value = nitrogen_price
) {
  validate_bayesian_economic_inputs(n_grid, crop_price_value,
                                    nitrogen_price_value)
  if (length(predicted_yield) != length(n_grid) ||
      !is.numeric(predicted_yield) || any(!is.finite(predicted_yield))) {
    stop("Predicted yields must be finite and match the N grid.")
  }
  profit <- calculate_bayesian_profit(predicted_yield, n_grid,
                                      crop_price_value, nitrogen_price_value)
  if (any(!is.finite(profit))) stop("Non-finite profit encountered.")
  optimum_index <- which.max(profit)
  optimum_n <- n_grid[optimum_index]
  tibble::tibble(
    economic_optimum = as.numeric(optimum_n),
    maximum_profit = as.numeric(profit[optimum_index]),
    yield_at_optimum = as.numeric(predicted_yield[optimum_index]),
    optimum_at_lower_boundary = optimum_n == min(n_grid),
    optimum_at_upper_boundary = optimum_n == max(n_grid)
  )
}


# ------------------------------------------------------------
# 16. Calculate zone-specific posterior economic optimum
#
# posterior_prediction_matrix:
#
#   rows    = posterior draws
#   columns = N-grid values
#
# Applied to posterior response draws following model averaging.
# ------------------------------------------------------------

calculate_posterior_zone_optima <- function(
    posterior_prediction_matrix,
    n_grid = bayesian_prediction_n_grid,
    nitrogen_price_value = nitrogen_price
) {
  validate_bayesian_economic_inputs(n_grid, nitrogen_price_value = nitrogen_price_value)
  posterior_prediction_matrix <- as.matrix(posterior_prediction_matrix)
  if (!is.numeric(posterior_prediction_matrix) ||
      nrow(posterior_prediction_matrix) < 1L ||
      ncol(posterior_prediction_matrix) != length(n_grid) ||
      any(!is.finite(posterior_prediction_matrix))) {
    stop("Posterior response matrix is empty, non-finite or mismatches the N grid.")
  }
  purrr::map_dfr(seq_len(nrow(posterior_prediction_matrix)), function(i) {
    optimum <- find_bayesian_economic_optimum(
      n_grid, posterior_prediction_matrix[i, ],
      nitrogen_price_value = nitrogen_price_value
    )
    dplyr::mutate(optimum, posterior_draw = as.integer(i), .before = 1L)
  })
}


# ------------------------------------------------------------
# 17. Calculate posterior VRA profit
#
# Each supplied zone table must contain:
#
#   posterior_draw
#   maximum_profit
#
# The zone shares default to the simulation design of 0.5/0.5,
# but arbitrary valid shares can be supplied.
# ------------------------------------------------------------

calculate_posterior_vra_profit <- function(
    zone_1_optima, zone_2_optima,
    zone_1_share = 0.50, zone_2_share = 0.50
) {
  validate_bayesian_zone_shares(zone_1_share, zone_2_share)
  validate_bayesian_posterior_draw_keys(zone_1_optima, "Zone 1")
  validate_bayesian_posterior_draw_keys(zone_2_optima, "Zone 2")
  if (!setequal(zone_1_optima$posterior_draw, zone_2_optima$posterior_draw)) {
    stop("Zone posterior draw IDs differ; joining would silently discard draws.")
  }
  result <- zone_1_optima %>%
    select(posterior_draw, zone_1_profit = maximum_profit,
           zone_1_eonr = economic_optimum) %>%
    inner_join(zone_2_optima %>%
                 select(posterior_draw, zone_2_profit = maximum_profit,
                        zone_2_eonr = economic_optimum),
               by = "posterior_draw", relationship = "one-to-one") %>%
    arrange(posterior_draw) %>%
    mutate(posterior_vra_profit = zone_1_share * zone_1_profit +
             zone_2_share * zone_2_profit)
  if (nrow(result) != nrow(zone_1_optima) ||
      any(!is.finite(result$posterior_vra_profit))) {
    stop("Posterior VRA profit lost draws or contains non-finite values.")
  }
  result
}


# ------------------------------------------------------------
# 18. Calculate posterior uniform-rate optimum
#
# Both posterior matrices must contain the same posterior draws
# and N-grid columns.
#
# The same uniform N rate is applied to both zones for each
# posterior draw.
# ------------------------------------------------------------

calculate_posterior_uniform_optimum <- function(
    zone_1_prediction_matrix, zone_2_prediction_matrix,
    n_grid = bayesian_prediction_n_grid,
    zone_1_share = 0.50, zone_2_share = 0.50,
    nitrogen_price_value = nitrogen_price
) {
  validate_bayesian_zone_shares(zone_1_share, zone_2_share)
  validate_bayesian_economic_inputs(n_grid, nitrogen_price_value = nitrogen_price_value)
  zone_1_prediction_matrix <- as.matrix(zone_1_prediction_matrix)
  zone_2_prediction_matrix <- as.matrix(zone_2_prediction_matrix)
  if (!identical(dim(zone_1_prediction_matrix), dim(zone_2_prediction_matrix)) ||
      !is.numeric(zone_1_prediction_matrix) ||
      !is.numeric(zone_2_prediction_matrix) ||
      nrow(zone_1_prediction_matrix) < 1L ||
      ncol(zone_1_prediction_matrix) != length(n_grid) ||
      any(!is.finite(zone_1_prediction_matrix)) ||
      any(!is.finite(zone_2_prediction_matrix))) {
    stop("Zone posterior response matrices have invalid dimensions or values.")
  }
  purrr::map_dfr(seq_len(nrow(zone_1_prediction_matrix)), function(i) {
    weighted_yield <- zone_1_share * zone_1_prediction_matrix[i, ] +
      zone_2_share * zone_2_prediction_matrix[i, ]
    optimum <- find_bayesian_economic_optimum(
      n_grid, weighted_yield, nitrogen_price_value = nitrogen_price_value
    )
    tibble::tibble(
      posterior_draw = as.integer(i),
      posterior_uniform_eonr = optimum$economic_optimum,
      posterior_uniform_profit = optimum$maximum_profit,
      uniform_optimum_at_lower_boundary = optimum$optimum_at_lower_boundary,
      uniform_optimum_at_upper_boundary = optimum$optimum_at_upper_boundary
    )
  })
}


# ------------------------------------------------------------
# 19. Calculate posterior gross VRA benefit
# ------------------------------------------------------------

calculate_posterior_gross_vra_benefit <- function(
    posterior_vra_profit, posterior_uniform_profit
) {
  required_vra <- c("posterior_draw", "posterior_vra_profit")
  required_uniform <- c("posterior_draw", "posterior_uniform_eonr",
                        "posterior_uniform_profit")
  if (!all(required_vra %in% names(posterior_vra_profit)) ||
      !all(required_uniform %in% names(posterior_uniform_profit))) {
    stop("Posterior profit tables are missing required columns.")
  }
  ids1 <- posterior_vra_profit$posterior_draw
  ids2 <- posterior_uniform_profit$posterior_draw
  if (!length(ids1) || anyNA(ids1) || anyNA(ids2) ||
      anyDuplicated(ids1) || anyDuplicated(ids2) ||
      !setequal(ids1, ids2) ||
      any(!is.finite(posterior_vra_profit$posterior_vra_profit)) ||
      any(!is.finite(posterior_uniform_profit$posterior_uniform_profit))) {
    stop("Posterior profit draws are incomplete, duplicated or non-finite.")
  }
  result <- posterior_vra_profit %>%
    inner_join(posterior_uniform_profit %>%
                 select(posterior_draw, posterior_uniform_eonr,
                        posterior_uniform_profit),
               by = "posterior_draw", relationship = "one-to-one") %>%
    arrange(posterior_draw) %>%
    mutate(posterior_delta_profit = posterior_vra_profit -
             posterior_uniform_profit)
  if (nrow(result) != length(ids1) ||
      any(!is.finite(result$posterior_delta_profit)) ||
      any(result$posterior_delta_profit < -1e-8)) {
    stop("Gross VRA benefit is invalid or unexpectedly negative.")
  }
  result
}


# ------------------------------------------------------------
# 20. Expand posterior gross benefit over economic grid
# ------------------------------------------------------------

evaluate_posterior_economic_decisions <- function(
    posterior_gross_benefit,
    vra_cost_values = bayesian_vra_cost_values,
    merb_values = bayesian_merb_values,
    nitrogen_price_value = nitrogen_price,
    decision_threshold = bayesian_decision_probability_threshold
) {
  # The decision compares gross benefit with cost + MERB using strict >.
  # Sorting once is much faster than scanning every posterior draw for
  # every cost-by-MERB combination; equality is counted as non-support.
  required_columns <- c("posterior_draw", "posterior_delta_profit")
  if (!all(required_columns %in% names(posterior_gross_benefit))) {
    stop("Posterior gross-benefit table is missing required columns.")
  }
  draws <- posterior_gross_benefit$posterior_delta_profit
  ids <- posterior_gross_benefit$posterior_draw
  if (!length(draws) || any(!is.finite(draws)) || anyNA(ids) ||
      anyDuplicated(ids) || !setequal(ids, seq_along(ids))) {
    stop("Posterior gross-benefit draws are invalid or incomplete.")
  }
  if (!is.numeric(vra_cost_values) || !length(vra_cost_values) ||
      any(!is.finite(vra_cost_values)) || anyDuplicated(vra_cost_values) ||
      !is.numeric(merb_values) || !length(merb_values) ||
      any(!is.finite(merb_values)) || anyDuplicated(merb_values) ||
      length(decision_threshold) != 1L ||
      !is.finite(decision_threshold) || decision_threshold <= 0 ||
      decision_threshold > 1 || length(nitrogen_price_value) != 1L ||
      !is.finite(nitrogen_price_value) || nitrogen_price_value < 0) {
    stop("Economic-grid values or decision threshold are invalid.")
  }
  economic_grid <- tidyr::crossing(
    vra_extra_cost = vra_cost_values, merb = merb_values
  ) %>% mutate(required_gross_benefit = vra_extra_cost + merb)
  sorted_draws <- sort(draws)
  # findInterval counts values <= the threshold, including ties.
  n_not_exceeding <- findInterval(economic_grid$required_gross_benefit,
                                  sorted_draws)
  support <- (length(sorted_draws) - n_not_exceeding) / length(sorted_draws)
  economic_grid %>%
    mutate(
      nitrogen_price = as.numeric(nitrogen_price_value),
      posterior_probability_net_benefit_exceeds_merb = support,
      bayesian_support_for_vra = support >= decision_threshold,
      bayesian_recommendation = if_else(support >= decision_threshold,
                                        "VRA", "Uniform")
    ) %>%
    select(nitrogen_price, vra_extra_cost, merb, required_gross_benefit,
           posterior_probability_net_benefit_exceeds_merb,
           bayesian_support_for_vra, bayesian_recommendation)
}


# ------------------------------------------------------------
# 21. Posterior distribution summary helper
# ------------------------------------------------------------

summarise_posterior_distribution <- function(
    x, interval_level = posterior_interval_level
) {
  # Never silently discard failed posterior draws in production.
  if (!is.numeric(x) || !length(x) || any(!is.finite(x))) {
    stop("Posterior summary requires nonempty, finite numeric draws.")
  }
  if (length(interval_level) != 1L || !is.finite(interval_level) ||
      interval_level <= 0 || interval_level >= 1) {
    stop("Posterior interval level must be between zero and one.")
  }
  alpha <- (1 - interval_level) / 2
  tibble::tibble(
    n_draws = as.integer(length(x)),
    posterior_mean = mean(x),
    posterior_median = median(x),
    posterior_sd = stats::sd(x),
    lower = as.numeric(stats::quantile(x, alpha, names = FALSE)),
    upper = as.numeric(stats::quantile(x, 1 - alpha, names = FALSE))
  )
}


# ------------------------------------------------------------
# 22. Generic interval-coverage helper
# ------------------------------------------------------------

posterior_interval_contains_truth <- function(
    lower,
    upper,
    truth
) {

  is.finite(
    lower
  ) &
  is.finite(
    upper
  ) &
  is.finite(
    truth
  ) &
  lower <=
    truth &
  upper >=
    truth
}

# ------------------------------------------------------------
# 23. Final production structural validation
# ------------------------------------------------------------

expected_number_of_datasets <-
  nrow(
    bayesian_simulation_tasks
  )


observed_number_of_datasets <-
  dplyr::n_distinct(
    bayesian_simulated_data$
      experimental_dataset_id
  )


stopifnot(

  nrow(
    bayesian_dataset_index
  ) ==
    observed_number_of_datasets,

  observed_number_of_datasets ==
    expected_number_of_datasets,

  all(
    bayesian_dataset_index$
      experimental_dataset_id %in%
      bayesian_simulated_data$
        experimental_dataset_id
  ),

  length(
    bayesian_candidate_models
  ) ==
    4L,

  length(
    bayesian_prediction_n_grid
  ) ==
    (
      optimization_bounds[2] -
      optimization_bounds[1] +
      1
    ),

  expected_bayesian_economic_decision_points ==
    length(bayesian_nitrogen_price_values) *
    length(
      bayesian_vra_cost_values
    ) *
    length(
      bayesian_merb_values
    ),

  expected_posterior_draws ==
    stan_chains *
    stan_sampling,

  all(
    bayesian_probability_threshold_values >
      0
  ),

  all(
    bayesian_probability_threshold_values <=
      1
  ),
  minimum_acceptable_models_for_averaging >= 2L,

  minimum_acceptable_models_for_averaging <=
    length(
      bayesian_candidate_models
    )
)


# ------------------------------------------------------------
# 24. Configuration and input summary
# ------------------------------------------------------------

cat(
  "\n============================================================\n"
)

cat(
  "Bayesian helper functions and simulation inputs loaded.\n"
)

cat(
  "============================================================\n"
)

cat(
  "Experimental datasets:",
  observed_number_of_datasets,
  "\n"
)

cat(
  "Total simulated observations:",
  nrow(
    bayesian_simulated_data
  ),
  "\n"
)

cat(
  "Study components:",
  paste(
    sort(
      unique(
        bayesian_simulated_data$
          study_component
      )
    ),
    collapse = ", "
  ),
  "\n"
)

cat(
  "Replication levels:",
  paste(
    sort(
      unique(
        bayesian_simulated_data$
          replicates_per_rate
      )
    ),
    collapse = ", "
  ),
  "\n"
)

cat(
  "Candidate models:",
  length(
    bayesian_candidate_models
  ),
  "\n"
)

cat(
  "Posterior draws per candidate fit:",
  expected_posterior_draws,
  "\n"
)

cat(
  "N prediction grid:",
  min(
    bayesian_prediction_n_grid
  ),
  "to",
  max(
    bayesian_prediction_n_grid
  ),
  "kg N/ha\n"
)

cat(
  "Economic decision points per dataset:",
  expected_bayesian_economic_decision_points,
  "\n"
)

cat(
  "Probability-threshold values:",
  length(
    bayesian_probability_threshold_values
  ),
  "\n"
)

cat(
  "Full Bayesian production enabled:",
  run_full_bayesian_production,
  "\n"
)

cat(
  "============================================================\n\n"
)