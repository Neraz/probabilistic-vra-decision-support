# ============================================================
# 02_fit_candidate_models.R
#
# BAYESIAN MODULE 2
#
# FOUR-MODEL CANDIDATE FITTING ENGINE
#
# Purpose:
#   - compile the four validated Stan candidate models;
#   - construct model-specific Stan data;
#   - fit every candidate model to one management zone;
#   - fit both zones of one experimental dataset;
#   - extract standardized convergence and sampler diagnostics;
#   - retain pointwise log-likelihood for later PSIS-LOO;
#   - provide the fitting interface required by Module 3.
#
# Model averaging using PSIS-LOO and stacking is implemented
# separately in Module 3.
# ============================================================


# ------------------------------------------------------------
# 1. Required packages
# ------------------------------------------------------------

required_bayesian_module_2_packages <- c(
  "cmdstanr",
  "posterior",
  "dplyr",
  "tibble"
)


missing_bayesian_module_2_packages <-
  required_bayesian_module_2_packages[
    !vapply(
      required_bayesian_module_2_packages,
      requireNamespace,
      logical(1),
      quietly = TRUE
    )
  ]


if (
  length(
    missing_bayesian_module_2_packages
  ) > 0
) {

  stop(
    paste0(
      "Bayesian Module 2 requires: ",
      paste(
        missing_bayesian_module_2_packages,
        collapse = ", "
      )
    )
  )
}


# ------------------------------------------------------------
# 2. Required framework objects and functions
# ------------------------------------------------------------

required_bayesian_module_2_objects <- c(

  # Parent economic configuration
  "crop_price",
  "nitrogen_price",
  "optimization_bounds",

  # Bayesian directories and model registry
  "bayesian_stan_directory",
  "bayesian_candidate_models",

  # Stan sampling configuration
  "stan_chains",
  "stan_parallel_chains",
  "stan_warmup",
  "stan_sampling",
  "stan_adapt_delta",
  "stan_max_treedepth",
  "stan_sampling_attempts",
  "minimum_acceptable_models_for_averaging",

  # Diagnostic requirements
  "maximum_acceptable_rhat",
  "minimum_bulk_ess",
  "minimum_tail_ess",
  "maximum_acceptable_divergences",
  "maximum_acceptable_treedepth_hits",

  # Common prior
  "prior_sigma_scale",

  # Quadratic priors
  "prior_quadratic_y0_mean",
  "prior_quadratic_y0_sd",
  "prior_quadratic_curvature_lower",
  "prior_quadratic_curvature_upper",

  # Quadratic-plateau priors
  "prior_qp_curvature_lower",
  "prior_qp_curvature_upper",

  # Linear-plateau priors
  "prior_lp_intercept_mean",
  "prior_lp_intercept_sd",
  "prior_lp_slope_scale",

  # Mitscherlich priors
  "prior_mitscherlich_ymax_mean",
  "prior_mitscherlich_ymax_sd",
  "prior_mitscherlich_amplitude_scale",
  "prior_mitscherlich_log_k_mean",
  "prior_mitscherlich_log_k_sd",

  # Module 1 helper
  "create_bayesian_model_seed",
  "validate_bayesian_zone_data",
  "create_bayesian_stan_data"
)


missing_bayesian_module_2_objects <-
  required_bayesian_module_2_objects[
    !vapply(
      required_bayesian_module_2_objects,
      exists,
      logical(1),
      inherits = TRUE
    )
  ]


if (
  length(
    missing_bayesian_module_2_objects
  ) > 0
) {

  stop(
    paste0(
      "The following Bayesian framework objects are missing: ",
      paste(
        missing_bayesian_module_2_objects,
        collapse = ", "
      ),
      ". Source 00_config.R, 00_bayesian_config.R, and ",
      "01_bayesian_helpers.R first."
    )
  )
}

# ------------------------------------------------------------
# 3. Stan-file registry
# ------------------------------------------------------------

bayesian_stan_files <-
  c(

    quadratic =
      file.path(
        bayesian_stan_directory,
        "quadratic.stan"
      ),

    quadratic_plateau =
      file.path(
        bayesian_stan_directory,
        "quadratic_plateau.stan"
      ),

    linear_plateau =
      file.path(
        bayesian_stan_directory,
        "linear_plateau.stan"
      ),

    mitscherlich =
      file.path(
        bayesian_stan_directory,
        "mitscherlich.stan"
      )
  )


missing_bayesian_stan_files <-
  bayesian_stan_files[
    !file.exists(
      bayesian_stan_files
    )
  ]


if (
  length(
    missing_bayesian_stan_files
  ) > 0
) {

  stop(
    paste0(
      "The following Stan files are missing:\n",
      paste(
        missing_bayesian_stan_files,
        collapse = "\n"
      )
    )
  )
}


if (
  !setequal(
    names(
      bayesian_stan_files
    ),
    bayesian_candidate_models
  )
) {

  stop(
    "Stan-file registry does not match the Bayesian candidate-model registry."
  )
}

# ------------------------------------------------------------
# 4. Compile candidate models
# ------------------------------------------------------------

compile_bayesian_candidate_models <-
  function(
    force_recompile = FALSE
  ) {

    compiled_models <-
      vector(
        mode = "list",
        length =
          length(
            bayesian_stan_files
          )
      )


    names(
      compiled_models
    ) <-
      names(
        bayesian_stan_files
      )


    for (
      model_key in
      names(
        bayesian_stan_files
      )
    ) {

      cat(
        "\nCompiling/loading Bayesian candidate:",
        model_key,
        "\n"
      )


      compiled_models[[model_key]] <-
        cmdstanr::cmdstan_model(

          stan_file =
            bayesian_stan_files[[model_key]],

          compile =
            TRUE,

          force_recompile =
            force_recompile
        )
    }


    compiled_models
  }



# ------------------------------------------------------------
# 5. Generic base Stan data
#
# The common helper validates the full experimental design before
# fitting. Incomplete zones must not reach Stan unnoticed.
# ------------------------------------------------------------

create_base_zone_stan_data <- function(zone_data) {
  create_bayesian_stan_data(zone_data)
}


# ------------------------------------------------------------
# 6. Model-specific Stan data
#
# Prior names correspond to the specifications in
# 00_bayesian_config.R.
# ------------------------------------------------------------

create_candidate_stan_data <-
  function(
    zone_data,
    model_key
  ) {

    valid_model_keys <-
      bayesian_candidate_models    


    if (
      !model_key %in%
      valid_model_keys
    ) {

      stop(
        paste0(
          "Unknown Bayesian candidate model: ",
          model_key
        )
      )
    }


    stan_data <-
      create_base_zone_stan_data(
        zone_data
      )


    # --------------------------------------------------------
    # Quadratic
    # --------------------------------------------------------

    if (
      model_key ==
      "quadratic"
    ) {

      stan_data$prior_y0_mean <-
        as.numeric(
          prior_quadratic_y0_mean
        )

      stan_data$prior_y0_sd <-
        as.numeric(
          prior_quadratic_y0_sd
        )

      stan_data$prior_curvature_lower <-
        as.numeric(
          prior_quadratic_curvature_lower
        )

      stan_data$prior_curvature_upper <-
        as.numeric(
          prior_quadratic_curvature_upper
        )

      stan_data$prior_sigma_scale <-
        as.numeric(
          prior_sigma_scale
        )
    }


    # --------------------------------------------------------
    # Quadratic plateau
    # --------------------------------------------------------

    if (
      model_key ==
      "quadratic_plateau"
    ) {

      # The Stan quadratic-plateau model parameterizes baseline
      # yield and EONR, rather than plateau yield and location.
      # Use the same baseline-yield prior as the quadratic model.
      stan_data$prior_y0_mean <-
        as.numeric(
          prior_quadratic_y0_mean
        )

      stan_data$prior_y0_sd <-
        as.numeric(
          prior_quadratic_y0_sd
        )

      stan_data$prior_curvature_lower <-
        as.numeric(
          prior_qp_curvature_lower
        )

      stan_data$prior_curvature_upper <-
        as.numeric(
          prior_qp_curvature_upper
        )

      stan_data$prior_sigma_scale <-
        as.numeric(
          prior_sigma_scale
        )
    }


    # --------------------------------------------------------
    # Linear plateau
    # --------------------------------------------------------

    if (
      model_key ==
      "linear_plateau"
    ) {

      stan_data$prior_intercept_mean <-
        as.numeric(
          prior_lp_intercept_mean
        )

      stan_data$prior_intercept_sd <-
        as.numeric(
          prior_lp_intercept_sd
        )

      stan_data$prior_slope_scale <-
        as.numeric(
          prior_lp_slope_scale
        )

      stan_data$prior_sigma_scale <-
        as.numeric(
          prior_sigma_scale
        )
    }


    # --------------------------------------------------------
    # Mitscherlich
    # --------------------------------------------------------

    if (
      model_key ==
      "mitscherlich"
    ) {

      stan_data$prior_asymptote_mean <-
        as.numeric(
          prior_mitscherlich_ymax_mean
        )

      stan_data$prior_asymptote_sd <-
        as.numeric(
          prior_mitscherlich_ymax_sd
        )

      stan_data$prior_amplitude_scale <-
        as.numeric(
          prior_mitscherlich_amplitude_scale
        )

      stan_data$prior_log_rate_mean <-
        as.numeric(
          prior_mitscherlich_log_k_mean
        )

      stan_data$prior_log_rate_sd <-
        as.numeric(
          prior_mitscherlich_log_k_sd
        )

      stan_data$prior_sigma_scale <-
        as.numeric(
          prior_sigma_scale
        )
    }


    stan_data
  }
# ------------------------------------------------------------
# 7. Standardized fit diagnostics
# ------------------------------------------------------------

# A failed fit still contributes one diagnostic row. This preserves
# the complete four-model inventory for every management zone.
empty_bayesian_fit_diagnostics <- function(dataset_id, zone_name,
                                           model_key, error_message = NA_character_) {
  tibble::tibble(
    experimental_dataset_id = dataset_id,
    zone = zone_name,
    model = model_key,
    maximum_rhat = NA_real_,
    minimum_bulk_ess = NA_real_,
    minimum_tail_ess = NA_real_,
    n_divergent = NA_real_,
    n_treedepth_hits = NA_real_,
    convergence_pass = FALSE,
    sampler_pass = FALSE,
    fit_acceptable = FALSE,
    error_message = error_message
  )
}

summarise_bayesian_candidate_fit <- function(fit, experimental_dataset_id,
                                             zone_name, model_key) {
  fit_summary <- fit$summary()
  # Exclude generated prediction arrays and the fixed,
  # deterministic nitrogen-price transformation.
  parameter_rows <- fit_summary[
    !grepl(
      "^(log_lik|y_rep)\\[|^log_nitrogen_price$",
      fit_summary$variable
    ),
    , drop = FALSE
  ]

  # Missing, non-finite, or empty diagnostic summaries are failures.
  finite_max <- function(x) {
    if (!length(x) || any(!is.finite(x))) return(NA_real_)
    max(x)
  }
  finite_min <- function(x) {
    if (!length(x) || any(!is.finite(x))) return(NA_real_)
    min(x)
  }

  maximum_rhat_value <- finite_max(parameter_rows$rhat)
  minimum_bulk_ess_value <- finite_min(parameter_rows$ess_bulk)
  minimum_tail_ess_value <- finite_min(parameter_rows$ess_tail)
  sampler <- fit$diagnostic_summary()
  divergent <- sampler$num_divergent
  treedepth <- sampler$num_max_treedepth
  n_divergent <- if (length(divergent) && all(is.finite(divergent)))
    sum(divergent) else NA_real_
  n_treedepth_hits <- if (length(treedepth) && all(is.finite(treedepth)))
    sum(treedepth) else NA_real_

  convergence_pass <- isTRUE(
    is.finite(maximum_rhat_value) &&
      is.finite(minimum_bulk_ess_value) &&
      is.finite(minimum_tail_ess_value) &&
      maximum_rhat_value <= maximum_acceptable_rhat &&
      minimum_bulk_ess_value >= minimum_bulk_ess &&
      minimum_tail_ess_value >= minimum_tail_ess
  )
  sampler_pass <- isTRUE(
    is.finite(n_divergent) && is.finite(n_treedepth_hits) &&
      n_divergent <= maximum_acceptable_divergences &&
      n_treedepth_hits <= maximum_acceptable_treedepth_hits
  )

  tibble::tibble(
    experimental_dataset_id = experimental_dataset_id,
    zone = zone_name,
    model = model_key,
    maximum_rhat = maximum_rhat_value,
    minimum_bulk_ess = minimum_bulk_ess_value,
    minimum_tail_ess = minimum_tail_ess_value,
    n_divergent = n_divergent,
    n_treedepth_hits = n_treedepth_hits,
    convergence_pass = convergence_pass,
    sampler_pass = sampler_pass,
    fit_acceptable = convergence_pass && sampler_pass,
    error_message = NA_character_
  )
}


# ------------------------------------------------------------
# 8. Fit one candidate to one zone
#
# Sampling settings are passed explicitly. No global configuration
# variable is modified, including during retries.
# ------------------------------------------------------------

fit_bayesian_candidate_to_zone <- function(
    zone_data, experimental_dataset_id, zone_name, model_key,
    compiled_models, refresh = 0,
    sampling_settings = stan_sampling_attempts[[1L]],
    attempt_number = 1L) {

  if (!model_key %in% names(compiled_models)) {
    stop("Compiled model not found: ", model_key)
  }
  if (!is.list(sampling_settings) ||
      !all(c("label", "adapt_delta", "warmup", "sampling") %in%
           names(sampling_settings))) {
    stop("Invalid sampling settings for candidate fit.")
  }

  stan_data <- create_candidate_stan_data(zone_data, model_key)
  base_seed <- create_bayesian_model_seed(
    experimental_dataset_id, zone_name, model_key
  )
  # Keep seeds deterministic while changing the stream on each retry.
  # This offset is small relative to the dataset/model seed spacing.
  model_seed <- as.integer((as.double(base_seed) + attempt_number - 1) %%
                             (.Machine$integer.max - 1))
  if (model_seed < 1L) model_seed <- 1L

  cat("\nFitting", model_key, "to", experimental_dataset_id,
      "-", zone_name, "(attempt", attempt_number, ":",
      sampling_settings$label, ")...\n")

  fit <- compiled_models[[model_key]]$sample(
    data = stan_data,
    seed = model_seed,
    chains = stan_chains,
    parallel_chains = stan_parallel_chains,
    iter_warmup = sampling_settings$warmup,
    iter_sampling = sampling_settings$sampling,
    adapt_delta = sampling_settings$adapt_delta,
    max_treedepth = stan_max_treedepth,
    refresh = refresh
  )

  diagnostics <- summarise_bayesian_candidate_fit(
    fit, experimental_dataset_id, zone_name, model_key
  )

  # The LOO module expects one log-likelihood column per observation,
  # in exactly the same order as the Stan input rows.
  log_lik <- fit$draws(variables = "log_lik", format = "draws_matrix")
  if (!is.matrix(log_lik) || nrow(log_lik) < 1L ||
      ncol(log_lik) != stan_data$N || any(!is.finite(log_lik))) {
    stop("Invalid pointwise log-likelihood dimensions or values for ",
         experimental_dataset_id, " / ", zone_name, " / ", model_key)
  }
  expected_rows <- stan_chains * sampling_settings$sampling
  if (nrow(log_lik) != expected_rows) {
    stop("Unexpected log-likelihood draw count: expected ", expected_rows,
         ", observed ", nrow(log_lik))
  }

  list(
    model = model_key,
    zone = zone_name,
    seed = model_seed,
    stan_data = stan_data,
    fit = fit,
    diagnostics = diagnostics,
    log_lik = log_lik,
    sampling_attempt = attempt_number,
    sampling_settings = sampling_settings
  )
}


# ------------------------------------------------------------
# 9. Fit all four candidates to one zone
#
# A model-specific failure must not discard successful fits from
# other candidates. Retry only the affected candidate, then retain
# a structured failure record if all attempts are exhausted.
# ------------------------------------------------------------

fit_all_bayesian_candidates_to_zone <- function(
    zone_data, experimental_dataset_id, zone_name,
    compiled_models, refresh = 0) {

  candidate_results <- setNames(
    vector("list", length(bayesian_candidate_models)),
    bayesian_candidate_models
  )
  attempt_history <- list()

  for (model_key in bayesian_candidate_models) {
    result <- NULL
    last_error <- NA_character_
    attempts <- vector("list", length(stan_sampling_attempts))

    for (i in seq_along(stan_sampling_attempts)) {
      settings <- stan_sampling_attempts[[i]]
      trial <- tryCatch(
        fit_bayesian_candidate_to_zone(
          zone_data, experimental_dataset_id, zone_name,
          model_key, compiled_models, refresh,
          sampling_settings = settings, attempt_number = i
        ),
        error = function(e) e
      )

      if (inherits(trial, "error")) {
        last_error <- conditionMessage(trial)
        attempts[[i]] <- tibble::tibble(
          experimental_dataset_id = experimental_dataset_id,
          zone = zone_name, model = model_key,
          attempt = i, label = settings$label,
          seed = NA_integer_, acceptable = FALSE,
          error_message = last_error
        )
      } else {
        attempts[[i]] <- tibble::tibble(
          experimental_dataset_id = experimental_dataset_id,
          zone = zone_name, model = model_key,
          attempt = i, label = settings$label,
          seed = trial$seed,
          acceptable = isTRUE(trial$diagnostics$fit_acceptable),
          error_message = NA_character_
        )
        # Keep the last completed fit even if it is diagnostically
        # unacceptable, so the full diagnostics table remains available.
        result <- trial
        if (isTRUE(trial$diagnostics$fit_acceptable)) break
      }
    }

    attempt_history[[model_key]] <- dplyr::bind_rows(attempts)
    if (is.null(result)) {
      result <- list(
        model = model_key, zone = zone_name,
        seed = NA_integer_, stan_data = NULL, fit = NULL,
        diagnostics = empty_bayesian_fit_diagnostics(
          experimental_dataset_id, zone_name, model_key, last_error
        ),
        log_lik = NULL, sampling_attempt = NA_integer_,
        sampling_settings = NULL
      )
    }
    candidate_results[[model_key]] <- result
  }

  diagnostics <- dplyr::bind_rows(lapply(candidate_results, `[[`, "diagnostics"))
  list(
    experimental_dataset_id = experimental_dataset_id,
    zone = zone_name,
    candidate_results = candidate_results,
    diagnostics = diagnostics,
    attempt_history = dplyr::bind_rows(attempt_history),
    all_models_acceptable = all(diagnostics$fit_acceptable),
    enough_models_acceptable = sum(diagnostics$fit_acceptable) >=
      minimum_acceptable_models_for_averaging
  )
}


# ------------------------------------------------------------
# 10. Fit both zones of one experimental dataset
# ------------------------------------------------------------

fit_bayesian_dataset <- function(all_simulated_data, experimental_dataset_id,
                                 compiled_models, refresh = 0) {
  dataset_data <- get_bayesian_experimental_dataset(
    experimental_dataset_id, all_simulated_data
  )
  expected_zones <- c("Zone 1", "Zone 2")
  if (!setequal(unique(dataset_data$zone), expected_zones)) {
    stop("Dataset ", experimental_dataset_id,
         " does not contain exactly the two expected management zones.")
  }

  zone_results <- setNames(vector("list", 2L), expected_zones)
  for (zone_name in expected_zones) {
    zone_data <- get_bayesian_zone_data(dataset_data, zone_name)
    zone_results[[zone_name]] <- fit_all_bayesian_candidates_to_zone(
      zone_data, experimental_dataset_id, zone_name,
      compiled_models, refresh
    )
  }

  diagnostics <- dplyr::bind_rows(lapply(zone_results, `[[`, "diagnostics"))
  list(
    experimental_dataset_id = experimental_dataset_id,
    zone_results = zone_results,
    diagnostics = diagnostics,
    attempt_history = dplyr::bind_rows(
      lapply(zone_results, `[[`, "attempt_history")
    ),
    all_models_acceptable = all(diagnostics$fit_acceptable),
    enough_models_acceptable = all(vapply(
      zone_results, `[[`, logical(1), "enough_models_acceptable"
    ))
  )
}


# ------------------------------------------------------------
# 11. Module completion
# ------------------------------------------------------------

cat(
  "\n============================================================\n"
)

cat(
  "Bayesian Module 2 fitting functions loaded.\n"
)

cat(
  "============================================================\n"
)

cat(
  "Available production interfaces:\n"
)

cat(
  "  compile_bayesian_candidate_models()\n"
)

cat(
  "  fit_bayesian_candidate_to_zone()\n"
)

cat(
  "  fit_all_bayesian_candidates_to_zone()\n"
)

cat(
  "  fit_bayesian_dataset()\n"
)

cat(
  "============================================================\n\n"
)