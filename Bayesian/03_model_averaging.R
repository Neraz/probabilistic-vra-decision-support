# ============================================================
# 03_model_averaging.R
#
# BAYESIAN MODULE 3
#
# PSIS-LOO, STACKING, AND POSTERIOR MODEL AVERAGING
#
# Purpose:
#   - evaluate the four Bayesian candidate models using
#     PSIS-LOO;
#   - diagnose Pareto-k reliability;
#   - calculate stacking weights separately for each zone;
#   - reconstruct posterior response curves for every model;
#   - construct a stacking-weighted posterior mixture;
#   - derive model-averaged posterior response curves;
#   - derive model-averaged EONR distributions at the reference N price;
#   - provide the posterior quantities required by the
#     Bayesian economic-analysis module.
#
# IMPORTANT:
#
#   Model averaging is performed on common predictive
#   quantities, NOT on model-specific coefficients.
#
#   The four response models have different parameterizations.
#   They become comparable through:
#
#       yield response Y(N)
#
#   and through derived economic quantities such as EONR.
#
#   Model-specific Stan EONR quantities use the reference nitrogen
#   price. Price-specific economic optimization is performed in Module 4.
# ============================================================
# ------------------------------------------------------------
# 1. Required packages
# ------------------------------------------------------------
required_bayesian_module_3_packages <- c(
  "loo",
  "posterior",
  "dplyr",
  "tibble"
)
missing_bayesian_module_3_packages <-
  required_bayesian_module_3_packages[
    !vapply(
      required_bayesian_module_3_packages,
      requireNamespace,
      logical(1),
      quietly = TRUE
    )
  ]
if (
  length(
    missing_bayesian_module_3_packages
  ) > 0
) {
  stop(
    paste0(
      "Bayesian Module 3 requires: ",
      paste(
        missing_bayesian_module_3_packages,
        collapse = ", "
      )
    )
  )
}
# ------------------------------------------------------------
# 2. Required framework objects
# ------------------------------------------------------------
required_bayesian_module_3_objects <- c(
  "bayesian_candidate_models",
  "bayesian_prediction_n_grid",
  "crop_price",
  "nitrogen_price",
  "expected_posterior_draws",
  "minimum_acceptable_models_for_averaging",
  "master_seed"
)
missing_bayesian_module_3_objects <-
  required_bayesian_module_3_objects[
    !vapply(
      required_bayesian_module_3_objects,
      exists,
      logical(1),
      inherits = TRUE
    )
  ]
if (
  length(
    missing_bayesian_module_3_objects
  ) > 0
) {
  stop(
    paste0(
      "The following Bayesian framework objects are missing: ",
      paste(
        missing_bayesian_module_3_objects,
        collapse = ", "
      ),
      ". Source 00_config.R, 00_bayesian_config.R, ",
      "01_bayesian_helpers.R, and 02_fit_candidate_models.R ",
      "before sourcing Module 3."
    )
  )
}
# ------------------------------------------------------------
# 3. Validate candidate-model keys
# ------------------------------------------------------------
supported_model_averaging_models <- c(
  "quadratic",
  "quadratic_plateau",
  "linear_plateau",
  "mitscherlich"
)
if (
  !setequal(
    bayesian_candidate_models,
    supported_model_averaging_models
  )
) {
  stop(
    paste0(
      "Bayesian candidate-model registry is incompatible with Module 3. ",
      "Module 3 currently supports exactly: ",
      paste(
        supported_model_averaging_models,
        collapse = ", "
      )
    )
  )
}
# ------------------------------------------------------------
# 4. Deterministic model-averaging seed
# ------------------------------------------------------------
create_model_averaging_seed <-
  function(
    experimental_dataset_id,
    zone_name
  ) {
    seed_text <-
      paste0(
        experimental_dataset_id,
        "__",
        zone_name,
        "__model_average"
      )
    character_code <-
      utf8ToInt(
        seed_text
      )
    weighted_code <-
      sum(
        character_code *
          seq_along(
            character_code
          )
      )
    resolved_seed <-
      as.integer(
        (
          as.numeric(
            master_seed
          ) +
          weighted_code
        ) %%
          2147483646
      )
    if (
      resolved_seed < 1
    ) {
      resolved_seed <- 1L
    }
    resolved_seed
  }
# ------------------------------------------------------------
# 5. Extract chain IDs for LOO relative efficiency
# ------------------------------------------------------------
extract_log_lik_chain_id <-
  function(
    candidate_result
  ) {
    log_lik_draws_df <-
      candidate_result$
        fit$
        draws(
          variables =
            "log_lik",
          format =
            "draws_df"
        )
    chain_id <-
      as.integer(
        log_lik_draws_df$
          .chain
      )
    if (
      length(
        chain_id
      ) !=
      nrow(
        candidate_result$
          log_lik
      )
    ) {
      stop(
        paste0(
          "Chain-ID length does not match log-likelihood ",
          "draw count for model ",
          candidate_result$model,
          "."
        )
      )
    }
    chain_id
  }
# ------------------------------------------------------------
# 6. Calculate PSIS-LOO for one candidate model
# ------------------------------------------------------------
calculate_candidate_loo <-
  function(
    candidate_result
  ) {

    # Only completed, diagnostically acceptable fits may enter PSIS-LOO.
    if (is.null(candidate_result$fit) ||
        !isTRUE(candidate_result$diagnostics$fit_acceptable)) {
      stop("PSIS-LOO requires a completed, acceptable candidate fit.")
    }


    log_lik <-
      candidate_result$
        log_lik
    if (
      !is.matrix(
        log_lik
      )
    ) {
      log_lik <-
        as.matrix(
          log_lik
        )
    }
    if (
      nrow(
        log_lik
      ) < 1 ||
      ncol(
        log_lik
      ) < 1
    ) {
      stop(
        paste0(
          "Empty log-likelihood matrix for model ",
          candidate_result$model,
          "."
        )
      )
    }
    if (
      any(
        !is.finite(
          log_lik
        )
      )
    ) {
      stop(
        paste0(
          "Non-finite log-likelihood values detected for model ",
          candidate_result$model,
          "."
        )
      )
    }
    chain_id <-
      extract_log_lik_chain_id(
        candidate_result
      )
    relative_efficiency <- loo::relative_eff(
      log_lik, chain_id = chain_id, log = TRUE
    )
    loo_result <-
      loo::loo(
        log_lik,
        r_eff =
          relative_efficiency,
        save_psis =
          TRUE
      )
    list(
      loo =
        loo_result,
      relative_efficiency =
        relative_efficiency
    )
  }
# ------------------------------------------------------------
# 7. Summarise Pareto-k diagnostics
# ------------------------------------------------------------
summarise_pareto_k <-
  function(
    loo_result
  ) {
    pareto_k <-
      loo::pareto_k_values(
        loo_result
      )
    # A complete finite Pareto-k vector is required for reliability assessment.
    if (length(pareto_k) == 0L || any(!is.finite(pareto_k))) {
      stop("PSIS-LOO returned missing or non-finite Pareto-k diagnostics.")
    }
    tibble::tibble(
      n_observations =
        length(
          pareto_k
        ),
      maximum_pareto_k =
        max(
          pareto_k,
          na.rm = TRUE
        ),
      mean_pareto_k =
        mean(
          pareto_k,
          na.rm = TRUE
        ),
      n_k_le_0_5 =
        sum(
          pareto_k <=
            0.5,
          na.rm = TRUE
        ),
      n_k_0_5_to_0_7 =
        sum(
          pareto_k >
            0.5 &
          pareto_k <=
            0.7,
          na.rm = TRUE
        ),
      n_k_0_7_to_1 =
        sum(
          pareto_k >
            0.7 &
          pareto_k <=
            1,
          na.rm = TRUE
        ),
      n_k_gt_1 =
        sum(
          pareto_k >
            1,
          na.rm = TRUE
        ),
      all_pareto_k_le_0_7 =
        all(
          pareto_k <=
            0.7,
          na.rm = TRUE
        ),
      any_pareto_k_gt_1 =
        any(
          pareto_k >
            1,
          na.rm = TRUE
        )
    )
  }
# ------------------------------------------------------------
# 7b. Classify PSIS-LOO reliability
#
# Reliable:
#   all Pareto k <= 0.7
#
# Caution:
#   at least one Pareto k > 0.7,
#   but none > 1
#
# Problematic:
#   at least one Pareto k > 1
#
# Caution cases are retained for inference but explicitly
# flagged. Problematic cases require additional treatment
# before final inference.
# ------------------------------------------------------------
classify_loo_reliability <-
  function(
    maximum_pareto_k
  ) {
    if (
      length(
        maximum_pareto_k
      ) != 1 ||
      !is.finite(
        maximum_pareto_k
      )
    ) {
      return(
        "Unknown"
      )
    }
    if (
      maximum_pareto_k >
      1
    ) {
      return(
        "Problematic"
      )
    }
    if (
      maximum_pareto_k >
      0.7
    ) {
      return(
        "Caution"
      )
    }
    "Reliable"
  }
# ------------------------------------------------------------
# 8. Summarise one LOO object
# ------------------------------------------------------------
summarise_candidate_loo <-
  function(
    loo_result,
    experimental_dataset_id,
    zone_name,
    model_key
  ) {
    pareto_summary <-
      summarise_pareto_k(
        loo_result
      )
    tibble::tibble(
      experimental_dataset_id =
        experimental_dataset_id,
      zone =
        zone_name,
      model =
        model_key,
      elpd_loo =
        unname(
          loo_result$
            estimates[
              "elpd_loo",
              "Estimate"
            ]
        ),
      se_elpd_loo =
        unname(
          loo_result$
            estimates[
              "elpd_loo",
              "SE"
            ]
        ),
      p_loo =
        unname(
          loo_result$
            estimates[
              "p_loo",
              "Estimate"
            ]
        ),
      se_p_loo =
        unname(
          loo_result$
            estimates[
              "p_loo",
              "SE"
            ]
        ),
      looic =
        unname(
          loo_result$
            estimates[
              "looic",
              "Estimate"
            ]
        ),
      se_looic =
        unname(
          loo_result$
            estimates[
              "looic",
              "SE"
            ]
        )
    ) %>%
      dplyr::bind_cols(
        pareto_summary
      )
  }
# ------------------------------------------------------------
# 9. Calculate LOO for eligible models in one zone
# ------------------------------------------------------------
calculate_zone_loo <-
  function(
    zone_fit,
    eligible_models
  ) {

    # Every candidate must describe the same observations in the same order.
    # Never silently recycle or combine incompatible likelihood matrices.
    if (anyDuplicated(eligible_models)) {
      stop("Eligible model keys contain duplicates.")
    }
    observation_counts <- vapply(eligible_models, function(key) {
      candidate <- zone_fit$candidate_results[[key]]
      if (is.null(candidate) || is.null(candidate$log_lik) ||
          !isTRUE(candidate$diagnostics$fit_acceptable)) {
        stop("Eligible model is missing a valid fit: ", key)
      }
      if (!is.matrix(candidate$log_lik) ||
          any(!is.finite(candidate$log_lik))) {
        stop("Invalid log-likelihood matrix: ", key)
      }
      if (ncol(candidate$log_lik) != candidate$stan_data$N) {
        stop("Log-likelihood observation count differs from Stan input: ", key)
      }
      as.integer(candidate$stan_data$N)
    }, integer(1))
    if (length(unique(observation_counts)) != 1L) {
      stop("Candidate models have different observation counts.")
    }
    reference <- zone_fit$candidate_results[[eligible_models[[1L]]]]$stan_data
    for (key in eligible_models) {
      current <- zone_fit$candidate_results[[key]]$stan_data
      if (!identical(current$n_rate, reference$n_rate) ||
          !identical(current$observed_yield, reference$observed_yield)) {
        stop("Candidate models do not share the same ordered observations: ", key)
      }
    }


    candidate_results <-
      zone_fit$
        candidate_results
    if (
      length(
        eligible_models
      ) < 1
    ) {
      stop(
        paste0(
          "No eligible candidate models supplied for ",
          zone_fit$
            experimental_dataset_id,
          " - ",
          zone_fit$
            zone,
          "."
        )
      )
    }
    unsupported_models <-
      setdiff(
        eligible_models,
        supported_model_averaging_models
      )
    if (
      length(
        unsupported_models
      ) > 0
    ) {
      stop(
        paste0(
          "Unsupported eligible candidate models: ",
          paste(
            unsupported_models,
            collapse = ", "
          )
        )
      )
    }
    missing_models <-
      setdiff(
        eligible_models,
        names(
          candidate_results
        )
      )
    if (
      length(
        missing_models
      ) > 0
    ) {
      stop(
        paste0(
          "Zone fit is missing eligible candidate models: ",
          paste(
            missing_models,
            collapse = ", "
          )
        )
      )
    }
    loo_results <-
      vector(
        mode = "list",
        length =
          length(
            eligible_models
          )
      )
    names(
      loo_results
    ) <-
      eligible_models
    relative_efficiency <-
      vector(
        mode = "list",
        length =
          length(
            eligible_models
          )
      )
    names(
      relative_efficiency
    ) <-
      eligible_models
    loo_summaries <-
      vector(
        mode = "list",
        length =
          length(
            eligible_models
          )
      )
    names(
      loo_summaries
    ) <-
      eligible_models
    for (
      model_key in
      eligible_models
    ) {
      candidate_result <-
        candidate_results[[model_key]]
      loo_calculation <-
        calculate_candidate_loo(
          candidate_result
        )
      loo_results[[model_key]] <-
        loo_calculation$
          loo
      relative_efficiency[[model_key]] <-
        loo_calculation$
          relative_efficiency
      loo_summaries[[model_key]] <-
        summarise_candidate_loo(
          loo_result =
            loo_calculation$
              loo,
          experimental_dataset_id =
            zone_fit$
              experimental_dataset_id,
          zone_name =
            zone_fit$
              zone,
          model_key =
            model_key
        )
    }
    loo_summary <-
      dplyr::bind_rows(
        loo_summaries
      )
    comparison_matrix <-
      loo::loo_compare(
        loo_results
      )
    loo_comparison <-
      tibble::as_tibble(
        comparison_matrix,
        rownames =
          "model"
      )
    list(
      eligible_models =
        eligible_models,
      loo_results =
        loo_results,
      relative_efficiency =
        relative_efficiency,
      loo_summary =
        loo_summary,
      loo_comparison =
        loo_comparison
    )
  }
# ------------------------------------------------------------
# 10. Calculate stacking weights
# ------------------------------------------------------------
calculate_stacking_weights <-
  function(
    loo_results,
    experimental_dataset_id,
    zone_name
  ) {

    if (
      length(loo_results) < 2L ||
      is.null(names(loo_results)) ||
      anyNA(names(loo_results)) ||
      anyDuplicated(names(loo_results)) ||
      any(!nzchar(names(loo_results)))
    ) {
      stop("Stacking requires at least two uniquely named LOO results.")
    }

    # Extract pointwise expected log predictive densities.
    elpd_list <- lapply(
      loo_results,
      function(x) {
        x$pointwise[, "elpd_loo"]
      }
    )

    # All models must describe the same number of observations.
    observation_counts <- lengths(elpd_list)

    if (
      any(observation_counts < 1L) ||
      length(unique(observation_counts)) != 1L
    ) {
      stop(
        "Candidate models have inconsistent pointwise ELPD dimensions."
      )
    }

    # Construct observations-by-models ELPD matrix.
    elpd_matrix <- do.call(
      cbind,
      elpd_list
    )

    colnames(elpd_matrix) <- names(loo_results)

    if (any(!is.finite(elpd_matrix))) {
      stop("Non-finite pointwise ELPD values.")
    }

    # Calculate stacking weights directly from pointwise ELPD.
    # This avoids the dimension error encountered with
    # loo_model_weights() when candidate fits have different
    # numbers of posterior draws.
    stacking_weights <- loo::stacking_weights(
      elpd_matrix
    )

    stacking_weights <- as.numeric(
      stacking_weights
    )

    names(stacking_weights) <- names(loo_results)

    # Validate stacking weights.
    if (any(!is.finite(stacking_weights))) {
      stop(
        paste0(
          "Non-finite stacking weights for ",
          experimental_dataset_id,
          " - ",
          zone_name,
          "."
        )
      )
    }

    if (any(stacking_weights < -1e-10)) {
      stop("Stacking weights cannot be negative.")
    }

    if (abs(sum(stacking_weights) - 1) > 1e-6) {
      stop(
        paste0(
          "Stacking weights do not sum to one for ",
          experimental_dataset_id,
          " - ",
          zone_name,
          "."
        )
      )
    }

    tibble::tibble(
      experimental_dataset_id = experimental_dataset_id,
      zone = zone_name,
      model = names(stacking_weights),
      stacking_weight = stacking_weights
    ) %>%
      dplyr::arrange(
        dplyr::desc(stacking_weight)
      )
  }
# ------------------------------------------------------------
# 11. Extract model-specific posterior response curves
# ------------------------------------------------------------
extract_candidate_posterior_response <-
  function(
    candidate_result,
    n_grid =
      bayesian_prediction_n_grid
  ) {

    if (is.null(candidate_result$fit) ||
        !isTRUE(candidate_result$diagnostics$fit_acceptable)) {
      stop("Cannot reconstruct a posterior from a failed candidate fit.")
    }
    if (!is.numeric(n_grid) || length(n_grid) < 2L ||
        any(!is.finite(n_grid)) || anyDuplicated(n_grid) ||
        is.unsorted(n_grid, strictly = TRUE)) {
      stop("Posterior prediction N grid must be finite, unique and increasing.")
    }


    # A one-dimensional numeric grid is required by outer().
    n_grid <- as.numeric(n_grid)

    model_key <-
      candidate_result$
        model
    # --------------------------------------------------------
    # Quadratic
    # --------------------------------------------------------
    if (
      model_key ==
      "quadratic"
    ) {
      posterior_draws <-
        candidate_result$
          fit$
          draws(
            variables = c(
              "y0",
              "linear_coefficient",
              "curvature",
              "economic_optimum"
            ),
            format =
              "draws_matrix"
          )
      y0 <-
        posterior_draws[
          ,
          "y0"
        ]
      linear_coefficient <-
        posterior_draws[
          ,
          "linear_coefficient"
        ]
      curvature <-
        posterior_draws[
          ,
          "curvature"
        ]
      economic_optimum <-
        posterior_draws[
          ,
          "economic_optimum"
        ]
      # Drop singleton dimensions from posterior draw arrays.
      # Each coefficient must be one scalar per posterior draw.
      y0 <- as.numeric(y0)
      linear_coefficient <- as.numeric(linear_coefficient)
      curvature <- as.numeric(curvature)
      economic_optimum <- as.numeric(economic_optimum)

      response_matrix <-
        outer(
          y0,
          rep(
            1,
            length(
              n_grid
            )
          )
        ) +
        outer(
          linear_coefficient,
          n_grid
        ) +
        outer(
          curvature,
          n_grid^2
        )
    }
    # --------------------------------------------------------
    # Quadratic plateau
    # --------------------------------------------------------
    if (
      model_key ==
      "quadratic_plateau"
    ) {
      posterior_draws <-
        candidate_result$
          fit$
          draws(
            variables = c(
              "y0",
              "linear_coefficient",
              "curvature",
              "plateau_point",
              "plateau_yield",
              "economic_optimum"
            ),
            format =
              "draws_matrix"
          )
      y0 <-
        posterior_draws[
          ,
          "y0"
        ]
      linear_coefficient <-
        posterior_draws[
          ,
          "linear_coefficient"
        ]
      curvature <-
        posterior_draws[
          ,
          "curvature"
        ]
      plateau_point <-
        posterior_draws[
          ,
          "plateau_point"
        ]
      plateau_yield <-
        posterior_draws[
          ,
          "plateau_yield"
        ]
      economic_optimum <-
        posterior_draws[
          ,
          "economic_optimum"
        ]
      # Drop singleton dimensions from posterior draw arrays.
      # Each coefficient must be one scalar per posterior draw.
      y0 <- as.numeric(y0)
      linear_coefficient <- as.numeric(linear_coefficient)
      curvature <- as.numeric(curvature)
      plateau_point <- as.numeric(plateau_point)
      plateau_yield <- as.numeric(plateau_yield)
      economic_optimum <- as.numeric(economic_optimum)

      response_matrix <-
        outer(
          y0,
          rep(
            1,
            length(
              n_grid
            )
          )
        ) +
        outer(
          linear_coefficient,
          n_grid
        ) +
        outer(
          curvature,
          n_grid^2
        )
      plateau_mask <-
        outer(
          plateau_point,
          n_grid,
          FUN =
            function(
              plateau_value,
              n_value
            ) {
              n_value >=
                plateau_value
            }
        )
      plateau_matrix <-
        outer(
          plateau_yield,
          rep(
            1,
            length(
              n_grid
            )
          )
        )
      response_matrix[
        plateau_mask
      ] <-
        plateau_matrix[
          plateau_mask
        ]
    }
    # --------------------------------------------------------
    # Linear plateau
    # --------------------------------------------------------
    if (
      model_key ==
      "linear_plateau"
    ) {
      posterior_draws <-
        candidate_result$
          fit$
          draws(
            variables = c(
              "intercept",
              "slope",
              "plateau_n",
              "economic_optimum"
            ),
            format =
              "draws_matrix"
          )
      intercept <-
        as.numeric(
          posterior_draws[
            ,
            "intercept"
          ]
        )
      slope <-
        as.numeric(
          posterior_draws[
            ,
            "slope"
          ]
        )
      plateau_n <-
        as.numeric(
          posterior_draws[
            ,
            "plateau_n"
          ]
        )
      economic_optimum <-
        as.numeric(
          posterior_draws[
            ,
            "economic_optimum"
          ]
        )
      n_posterior_draws <-
        length(
          intercept
        )
      n_grid_points <-
        length(
          n_grid
        )
      # ------------------------------------------------------
      # Construct draw-by-N matrices explicitly
      # ------------------------------------------------------
      n_grid_matrix <-
        matrix(
          rep(
            n_grid,
            each =
              n_posterior_draws
          ),
          nrow =
            n_posterior_draws,
          ncol =
            n_grid_points
        )
      plateau_matrix <-
        matrix(
          plateau_n,
          nrow =
            n_posterior_draws,
          ncol =
            n_grid_points
        )
      truncated_n_matrix <-
        pmin(
          n_grid_matrix,
          plateau_matrix
        )
      intercept_matrix <-
        matrix(
          intercept,
          nrow =
            n_posterior_draws,
          ncol =
            n_grid_points
        )
      slope_matrix <-
        matrix(
          slope,
          nrow =
            n_posterior_draws,
          ncol =
            n_grid_points
        )
      response_matrix <-
        intercept_matrix +
        slope_matrix *
        truncated_n_matrix
    }    
    # --------------------------------------------------------
    # Mitscherlich
    # --------------------------------------------------------
    if (
      model_key ==
      "mitscherlich"
    ) {
      posterior_draws <-
        candidate_result$
          fit$
          draws(
            variables = c(
              "asymptote",
              "amplitude",
              "rate_constant",
              "economic_optimum"
            ),
            format =
              "draws_matrix"
          )
      asymptote <-
        posterior_draws[
          ,
          "asymptote"
        ]
      amplitude <-
        posterior_draws[
          ,
          "amplitude"
        ]
      rate_constant <-
        posterior_draws[
          ,
          "rate_constant"
        ]
      economic_optimum <-
        posterior_draws[
          ,
          "economic_optimum"
        ]
      # Drop singleton dimensions from posterior draw arrays.
      # Each coefficient must be one scalar per posterior draw.
      asymptote <- as.numeric(asymptote)
      amplitude <- as.numeric(amplitude)
      rate_constant <- as.numeric(rate_constant)
      economic_optimum <- as.numeric(economic_optimum)

      exponential_matrix <-
        exp(
          -outer(
            rate_constant,
            n_grid
          )
        )
      response_matrix <-
        outer(
          asymptote,
          rep(
            1,
            length(
              n_grid
            )
          )
        ) -
        outer(
          amplitude,
          rep(
            1,
            length(
              n_grid
            )
          )
        ) *
        exponential_matrix
    }
    if (
      !model_key %in%
      supported_model_averaging_models
    ) {
      stop(
        paste0(
          "Unsupported candidate model: ",
          model_key
        )
      )
    }
    if (
      any(
        !is.finite(
          response_matrix
        )
      )
    ) {
      stop(
        paste0(
          "Non-finite posterior response predictions detected ",
          "for model ",
          model_key,
          "."
        )
      )
    }
    if (
      any(
        !is.finite(
          economic_optimum
        )
      )
    ) {
      stop(
        paste0(
          "Non-finite posterior EONR values detected for model ",
          model_key,
          "."
        )
      )
    }
    # All parameter draws must have the same length as EONR draws.
    if (length(economic_optimum) != nrow(candidate_result$fit$draws(
      variables = "economic_optimum", format = "draws_matrix"
    ))) {
      stop("EONR draw count mismatch for model ", model_key)
    }

    # ------------------------------------------------------------
    # Standardize posterior response dimensions
    # ------------------------------------------------------------
    n_posterior_draws <-
      length(
        as.numeric(
          economic_optimum
        )
      )
    expected_response_values <-
      n_posterior_draws *
      length(
        n_grid
      )
    if (
      length(
        response_matrix
      ) !=
      expected_response_values
    ) {
      stop(
        paste0(
          "Posterior response dimensions are inconsistent for model ",
          model_key,
          ". Expected ",
          expected_response_values,
          " values but found ",
          length(
            response_matrix
          ),
          "."
        )
      )
    }
    # Validate the actual draw-by-grid layout without silently reshaping
    # or recycling predictions. Report dimensions to aid pilot debugging.
    expected_dimensions <- as.integer(c(n_posterior_draws, length(n_grid)))
    actual_dimensions <- dim(response_matrix)
    if (!is.matrix(response_matrix) ||
        length(actual_dimensions) != 2L ||
        !identical(as.integer(actual_dimensions), expected_dimensions)) {
      actual_description <- if (is.null(actual_dimensions)) {
        paste0("none (length=", length(response_matrix), ")")
      } else {
        paste(actual_dimensions, collapse = " x ")
      }
      stop(
        "Posterior response has incorrect draw-by-grid dimensions for ",
        model_key,
        ". Actual: ", actual_description,
        "; expected: ", paste(expected_dimensions, collapse = " x "),
        "; class: ", paste(class(response_matrix), collapse = ", "),
        "."
      )
    }
    response_matrix <-
      matrix(
        as.numeric(
          response_matrix
        ),
        nrow =
          n_posterior_draws,
        ncol =
          length(
            n_grid
          )
      )
    economic_optimum <-
      as.numeric(
        economic_optimum
      )
    list(
      model =
        model_key,
      n_grid =
        n_grid,
      response_draws =
        response_matrix,
      economic_optimum_draws =
        as.numeric(
          economic_optimum
        ),
      n_draws =
        nrow(
          response_matrix
        )
    )
  }
# ------------------------------------------------------------
# 12. Summarise one model-specific posterior response
# ------------------------------------------------------------
summarise_candidate_response <-
  function(
    candidate_response
  ) {
    response_matrix <-
      candidate_response$
        response_draws
    n_grid <-
      candidate_response$
        n_grid
    tibble::tibble(
      model =
        candidate_response$
          model,
      n_rate =
        n_grid,
      posterior_mean_yield =
        apply(
          response_matrix,
          2,
          mean
        ),
      posterior_median_yield =
        apply(
          response_matrix,
          2,
          median
        ),
      lower_95_yield =
        apply(
          response_matrix,
          2,
          stats::quantile,
          probs =
            0.025,
          names =
            FALSE
        ),
      upper_95_yield =
        apply(
          response_matrix,
          2,
          stats::quantile,
          probs =
            0.975,
          names =
            FALSE
        )
    )
  }
# ------------------------------------------------------------
# 13. Allocate stacked posterior draws
#
# We use deterministic counts proportional to the stacking
# weights rather than drawing model membership completely at
# random. This reduces unnecessary Monte Carlo noise.
# ------------------------------------------------------------
allocate_stacking_draw_counts <-
  function(
    stacking_weights,
    n_draws
  ) {

    if (!is.numeric(n_draws) || length(n_draws) != 1L ||
        !is.finite(n_draws) || n_draws < 1L || n_draws != as.integer(n_draws)) {
      stop("Stacked draw count must be a positive integer.")
    }
    if (!is.numeric(stacking_weights) || length(stacking_weights) < 1L ||
        any(!is.finite(stacking_weights)) || any(stacking_weights < 0) ||
        anyDuplicated(names(stacking_weights)) ||
        abs(sum(stacking_weights) - 1) > 1e-6) {
      stop("Invalid stacking weights for draw allocation.")
    }


    raw_counts <-
      stacking_weights *
      n_draws
    draw_counts <-
      floor(
        raw_counts
      )
    remainder <-
      n_draws -
      sum(
        draw_counts
      )
    if (
      remainder > 0
    ) {
      fractional_parts <-
        raw_counts -
        draw_counts
      allocation_order <-
        order(
          fractional_parts,
          decreasing = TRUE
        )
      add_to <-
        allocation_order[
          seq_len(
            remainder
          )
        ]
      draw_counts[
        add_to
      ] <-
        draw_counts[
          add_to
        ] +
        1
    }
    names(
      draw_counts
    ) <-
      names(
        stacking_weights
      )
    as.integer(
      draw_counts
    ) |>
      stats::setNames(
        names(
          stacking_weights
        )
      )
  }
# ------------------------------------------------------------
# 14. Construct stacking-weighted posterior mixture
# ------------------------------------------------------------
construct_stacked_posterior <-
  function(
    candidate_responses,
    stacking_weights,
    experimental_dataset_id,
    zone_name,
    n_draws =
      expected_posterior_draws
  ) {

    # Validate the full response matrices before selecting posterior rows.
    if (!is.numeric(stacking_weights) ||
        any(!is.finite(stacking_weights)) || any(stacking_weights < 0) ||
        anyDuplicated(names(stacking_weights)) ||
        abs(sum(stacking_weights) - 1) > 1e-6) {
      stop("Invalid stacking-weight vector.")
    }
    reference_grid <- NULL
    for (key in names(stacking_weights)) {
      response <- candidate_responses[[key]]
      if (is.null(response) || !is.matrix(response$response_draws) ||
          nrow(response$response_draws) < 1L ||
          nrow(response$response_draws) != length(response$economic_optimum_draws) ||
          ncol(response$response_draws) != length(response$n_grid) ||
          any(!is.finite(response$response_draws)) ||
          any(!is.finite(response$economic_optimum_draws))) {
        stop("Invalid candidate posterior dimensions or values: ", key)
      }
      if (is.null(reference_grid)) reference_grid <- response$n_grid
      if (!identical(response$n_grid, reference_grid)) {
        stop("Candidate response grids are not identical: ", key)
      }
    }


    if (
      n_draws < 1
    ) {
      stop(
        "n_draws must be at least 1."
      )
    }
    eligible_models <-
      names(
        stacking_weights
      )
    if (
      length(
        eligible_models
      ) < 1
    ) {
      stop(
        paste0(
          "No stacking-weighted models supplied for ",
          experimental_dataset_id,
          " - ",
          zone_name,
          "."
        )
      )
    }
    unsupported_models <-
      setdiff(
        eligible_models,
        supported_model_averaging_models
      )
    if (
      length(
        unsupported_models
      ) > 0
    ) {
      stop(
        paste0(
          "Unsupported models in stacking weights: ",
          paste(
            unsupported_models,
            collapse = ", "
          )
        )
      )
    }
    missing_response_models <-
      setdiff(
        eligible_models,
        names(
          candidate_responses
        )
      )
    if (
      length(
        missing_response_models
      ) > 0
    ) {
      stop(
        paste0(
          "Candidate responses are missing stacking-weighted models: ",
          paste(
            missing_response_models,
            collapse = ", "
          )
        )
      )
    }
    if (
      any(
        !is.finite(
          stacking_weights
        )
      )
    ) {
      stop(
        "Non-finite stacking weights detected."
      )
    }
    if (
      abs(
        sum(
          stacking_weights
        ) -
          1
      ) >
        1e-6
    ) {
      stop(
        paste0(
          "Stacking weights do not sum to one for ",
          experimental_dataset_id,
          " - ",
          zone_name,
          "."
        )
      )
    }    
    draw_counts <-
      allocate_stacking_draw_counts(
        stacking_weights =
          stacking_weights,
        n_draws =
          n_draws
      )
    averaging_seed <-
      create_model_averaging_seed(
        experimental_dataset_id =
          experimental_dataset_id,
        zone_name =
          zone_name
      )
    old_seed_exists <-
      exists(
        ".Random.seed",
        envir =
          .GlobalEnv,
        inherits =
          FALSE
      )
    if (
      old_seed_exists
    ) {
      old_seed <-
        get(
          ".Random.seed",
          envir =
            .GlobalEnv
        )
    }
    on.exit(
      {
        if (
          old_seed_exists
        ) {
          assign(
            ".Random.seed",
            old_seed,
            envir =
              .GlobalEnv
          )
        } else {
          if (
            exists(
              ".Random.seed",
              envir =
                .GlobalEnv,
              inherits =
                FALSE
            )
          ) {
            rm(
              ".Random.seed",
              envir =
                .GlobalEnv
            )
          }
        }
      },
      add =
        TRUE
    )
    set.seed(
      averaging_seed
    )
    response_blocks <-
      list()
    eonr_blocks <-
      list()
    model_blocks <-
      list()
    source_draw_blocks <-
      list()
    for (
      model_key in
      eligible_models
    ) {
      current_n <-
        draw_counts[
          model_key
        ]
      if (
        current_n == 0
      ) {
        next
      }
      candidate_response <-
        candidate_responses[[model_key]]
      available_draws <-
        candidate_response$
          n_draws
      replace_draws <-
        current_n >
        available_draws
      selected_rows <-
        sample(
          seq_len(
            available_draws
          ),
          size =
            current_n,
          replace =
            replace_draws
        )
      response_blocks[[model_key]] <-
        candidate_response$
          response_draws[
            selected_rows,
            ,
            drop = FALSE
          ]
      eonr_blocks[[model_key]] <-
        candidate_response$
          economic_optimum_draws[
            selected_rows
          ]
      model_blocks[[model_key]] <-
        rep(
          model_key,
          current_n
        )
      source_draw_blocks[[model_key]] <-
        selected_rows
    }
    stacked_response_draws <-
      do.call(
        rbind,
        response_blocks
      )
    stacked_eonr_draws <-
      unlist(
        eonr_blocks,
        use.names =
          FALSE
      )
    stacked_model <-
      unlist(
        model_blocks,
        use.names =
          FALSE
      )
    stacked_source_draw <-
      unlist(
        source_draw_blocks,
        use.names =
          FALSE
      )
    if (
      nrow(
        stacked_response_draws
      ) !=
      n_draws
    ) {
      stop(
        "Stacked response draw count does not equal requested draw count."
      )
    }
    shuffle_order <-
      sample(
        seq_len(
          n_draws
        )
      )
    stacked_response_draws <-
      stacked_response_draws[
        shuffle_order,
        ,
        drop = FALSE
      ]
    stacked_eonr_draws <-
      stacked_eonr_draws[
        shuffle_order
      ]
    stacked_model <-
      stacked_model[
        shuffle_order
      ]
    stacked_source_draw <-
      stacked_source_draw[
        shuffle_order
      ]
    realized_weights <-
      table(
        stacked_model
      ) /
      n_draws
    realized_weights <-
      tibble::tibble(
        model =
          names(
            realized_weights
          ),
        realized_weight =
          as.numeric(
            realized_weights
          )
      )
    list(
      seed =
        averaging_seed,
      requested_draws =
        n_draws,
      draw_counts =
        draw_counts,
      realized_weights =
        realized_weights,
      response_draws =
        stacked_response_draws,
      economic_optimum_draws =
        stacked_eonr_draws,
      source_model =
        stacked_model,
      source_draw =
        stacked_source_draw
    )
  }
# ------------------------------------------------------------
# 15. Summarise stacked response curves
# ------------------------------------------------------------
summarise_stacked_response <-
  function(
    stacked_posterior,
    n_grid =
      bayesian_prediction_n_grid
  ) {
    response_matrix <-
      stacked_posterior$
        response_draws
    if (
      ncol(
        response_matrix
      ) !=
      length(
        n_grid
      )
    ) {
      stop(
        "Stacked response matrix does not match N prediction grid."
      )
    }
    tibble::tibble(
      n_rate =
        n_grid,
      posterior_mean_yield =
        apply(
          response_matrix,
          2,
          mean
        ),
      posterior_median_yield =
        apply(
          response_matrix,
          2,
          median
        ),
      lower_95_yield =
        apply(
          response_matrix,
          2,
          stats::quantile,
          probs =
            0.025,
          names =
            FALSE
        ),
      upper_95_yield =
        apply(
          response_matrix,
          2,
          stats::quantile,
          probs =
            0.975,
          names =
            FALSE
        )
    )
  }
# ------------------------------------------------------------
# 16. Summarise model-averaged EONR
# ------------------------------------------------------------
summarise_stacked_eonr <-
  function(
    stacked_posterior
  ) {
    eonr <-
      stacked_posterior$
        economic_optimum_draws
    tibble::tibble(
      n_draws =
        length(
          eonr
        ),
      posterior_mean_eonr =
        mean(
          eonr
        ),
      posterior_median_eonr =
        median(
          eonr
        ),
      posterior_sd_eonr =
        stats::sd(
          eonr
        ),
      lower_95_eonr =
        stats::quantile(
          eonr,
          0.025,
          names =
            FALSE
        ),
      upper_95_eonr =
        stats::quantile(
          eonr,
          0.975,
          names =
            FALSE
        ),
      minimum_eonr =
        min(
          eonr
        ),
      maximum_eonr =
        max(
          eonr
        )
    )
  }
# ------------------------------------------------------------
# 17. Derive profit-optimum distribution from stacked curves
#
# This independently identifies the profit-maximizing N rate
# on the common prediction grid.
#
# It checks the reference-price grid optima against the mixture
# of model-specific EONR draws.
# ------------------------------------------------------------
derive_stacked_profit_optima <-
  function(
    stacked_posterior,
    n_grid =
      bayesian_prediction_n_grid
  ) {
    response_matrix <-
      stacked_posterior$
        response_draws
    nitrogen_cost <-
      nitrogen_price *
      n_grid
    profit_matrix <-
      crop_price *
      response_matrix -
      matrix(
        nitrogen_cost,
        nrow =
          nrow(
            response_matrix
          ),
        ncol =
          length(
            nitrogen_cost
          ),
        byrow =
          TRUE
      )
    optimum_index <-
      max.col(
        profit_matrix,
        ties.method =
          "first"
      )
    grid_eonr <-
      n_grid[
        optimum_index
      ]
    maximum_profit <-
      profit_matrix[
        cbind(
          seq_len(
            nrow(
              profit_matrix
            )
          ),
          optimum_index
        )
      ]
    eonr_difference <-
      grid_eonr -
      stacked_posterior$
        economic_optimum_draws
    list(
      grid_eonr_draws =
        grid_eonr,
      maximum_profit_draws =
        maximum_profit,
      eonr_difference =
        eonr_difference,
      maximum_absolute_eonr_difference =
        max(
          abs(
            eonr_difference
          )
        ),
      median_absolute_eonr_difference =
        median(
          abs(
            eonr_difference
          )
        ),
      grid_check_pass =
        max(
          abs(
            eonr_difference
          )
        ) <=
        1
    )
  }
# ------------------------------------------------------------
# 18. Run complete model averaging for one zone
# ------------------------------------------------------------
run_zone_model_averaging <-
  function(
    zone_fit,
    n_model_average_draws =
      expected_posterior_draws
  ) {

    # Module 2 records one row per model, including structured failures.
    # Exclude failures from PSIS-LOO without losing the diagnostic record.
    if (is.null(zone_fit$diagnostics) ||
        nrow(zone_fit$diagnostics) != length(supported_model_averaging_models) ||
        anyDuplicated(zone_fit$diagnostics$model) ||
        !setequal(zone_fit$diagnostics$model, supported_model_averaging_models) ||
        anyNA(zone_fit$diagnostics$fit_acceptable)) {
      stop("Incomplete or inconsistent candidate diagnostic inventory.")
    }


    fit_diagnostics <-
      zone_fit$
        diagnostics
    eligible_models <-
      fit_diagnostics$
        model[
          fit_diagnostics$
            fit_acceptable
        ]
    eligible_models <-
      intersect(
        supported_model_averaging_models,
        eligible_models
      )
    excluded_models <-
      setdiff(
        supported_model_averaging_models,
        eligible_models
      )
    if (
      length(
        eligible_models
      ) <
      minimum_acceptable_models_for_averaging
    ) {
      stop(
        paste0(
          "Insufficient diagnostically acceptable candidate models for ",
          zone_fit$
            experimental_dataset_id,
          " - ",
          zone_fit$
            zone,
          ". Required at least ",
          minimum_acceptable_models_for_averaging,
          " but found ",
          length(
            eligible_models
          ),
          "."
        )
      )
    }
    # --------------------------------------------------------
    # LOO
    # --------------------------------------------------------
    loo_analysis <-
      calculate_zone_loo(
        zone_fit =
          zone_fit,
        eligible_models =
          eligible_models
      )    
    # --------------------------------------------------------
    # Stacking weights
    # --------------------------------------------------------
    stacking_table <-
      calculate_stacking_weights(
        loo_results =
          loo_analysis$
            loo_results,
        experimental_dataset_id =
          zone_fit$
            experimental_dataset_id,
        zone_name =
          zone_fit$
            zone
      )
    stacking_weight_vector <-
      stacking_table$
        stacking_weight
    names(
      stacking_weight_vector
    ) <-
      stacking_table$
        model
    # --------------------------------------------------------
    # Candidate response distributions
    # --------------------------------------------------------
    candidate_responses <-
      vector(
        mode = "list",
        length =
          length(
            eligible_models
          )
      )
    names(
      candidate_responses
    ) <-
      eligible_models    
    candidate_response_summaries <-
      vector(
        mode = "list",
        length =
          length(
            eligible_models
          )
      )
    names(
      candidate_response_summaries
    ) <-
      eligible_models
    for (
      model_key in
      eligible_models
    ) {
      candidate_response <-
        extract_candidate_posterior_response(
          candidate_result =
            zone_fit$
              candidate_results[[model_key]],
          n_grid =
            bayesian_prediction_n_grid
        )
      candidate_responses[[model_key]] <-
        candidate_response
      candidate_response_summaries[[model_key]] <-
        summarise_candidate_response(
          candidate_response
        ) %>%
        dplyr::mutate(
          experimental_dataset_id =
            zone_fit$
              experimental_dataset_id,
          zone =
            zone_fit$
              zone,
          .before =
            1
        )
    }
    candidate_response_summary <-
      dplyr::bind_rows(
        candidate_response_summaries
      )
    # --------------------------------------------------------
    # Stacked posterior mixture
    # --------------------------------------------------------
    stacked_posterior <-
      construct_stacked_posterior(
        candidate_responses =
          candidate_responses,
        stacking_weights =
          stacking_weight_vector,
        experimental_dataset_id =
          zone_fit$
            experimental_dataset_id,
        zone_name =
          zone_fit$
            zone,
        n_draws =
          n_model_average_draws
      )
    # --------------------------------------------------------
    # Model-averaged summaries
    # --------------------------------------------------------
    stacked_response_summary <-
      summarise_stacked_response(
        stacked_posterior
      ) %>%
      dplyr::mutate(
        experimental_dataset_id =
          zone_fit$
            experimental_dataset_id,
        zone =
          zone_fit$
            zone,
        .before =
          1
      )
    stacked_eonr_summary <-
      summarise_stacked_eonr(
        stacked_posterior
      ) %>%
      dplyr::mutate(
        experimental_dataset_id =
          zone_fit$
            experimental_dataset_id,
        zone =
          zone_fit$
            zone,
        .before =
          1
      )
    # --------------------------------------------------------
    # Independent profit-grid validation
    # --------------------------------------------------------
    profit_optimum_check <-
      derive_stacked_profit_optima(
        stacked_posterior
      )
    # --------------------------------------------------------
    # Zone-level validation and LOO reliability
    # --------------------------------------------------------
    zone_maximum_pareto_k <-
      max(
        loo_analysis$
          loo_summary$
          maximum_pareto_k
      )
    loo_reliability_status <-
      classify_loo_reliability(
        zone_maximum_pareto_k
      )
    n_eligible_models <-
      length(
        eligible_models
      )
    n_excluded_models <-
      length(
        excluded_models
      )
    minimum_model_count_pass <-
      n_eligible_models >=
      minimum_acceptable_models_for_averaging
    all_candidate_fits_acceptable <-
      n_excluded_models == 0L    
    validation_summary <-
      tibble::tibble(
        experimental_dataset_id =
          zone_fit$
            experimental_dataset_id,
        zone =
          zone_fit$
            zone,
        n_candidate_models =
          length(
            supported_model_averaging_models
          ),
        n_eligible_models =
          n_eligible_models,
        n_excluded_models =
          n_excluded_models,          
        eligible_models =
          paste(
            eligible_models,
            collapse = ";"
          ),
        excluded_models =
          if (
            length(
              excluded_models
            ) > 0
          ) {
            paste(
              excluded_models,
              collapse = ";"
            )
          } else {
            NA_character_
          },
        all_candidate_fits_acceptable =
          all_candidate_fits_acceptable,
        minimum_model_count_pass =
          minimum_model_count_pass,
        maximum_pareto_k =
          zone_maximum_pareto_k,
        loo_reliability_status =
          loo_reliability_status,
        loo_reliable =
          loo_reliability_status ==
          "Reliable",
        loo_caution =
          loo_reliability_status ==
          "Caution",
        loo_problematic =
          loo_reliability_status ==
          "Problematic",
        any_pareto_k_gt_0_7 =
          any(
            loo_analysis$
              loo_summary$
              maximum_pareto_k >
              0.7
          ),
        any_pareto_k_gt_1 =
          any(
            loo_analysis$
              loo_summary$
              maximum_pareto_k >
              1
          ),
        stacking_weights_sum =
          sum(
            stacking_weight_vector
          ),
        maximum_grid_eonr_difference =
          profit_optimum_check$
            maximum_absolute_eonr_difference,
        median_grid_eonr_difference =
          profit_optimum_check$
            median_absolute_eonr_difference,
        grid_eonr_check_pass =
          profit_optimum_check$
            grid_check_pass
      ) 
    list(
      experimental_dataset_id =
        zone_fit$
          experimental_dataset_id,
      zone =
        zone_fit$
          zone,
      eligible_models =
        eligible_models,
      excluded_models =
        excluded_models,
      loo_results =
        loo_analysis$
          loo_results,
      loo_summary =
        loo_analysis$
          loo_summary,
      loo_comparison =
        loo_analysis$
          loo_comparison,
      stacking_weights =
        stacking_table,
      candidate_response_summary =
        candidate_response_summary,
      stacked_posterior =
        stacked_posterior,
      stacked_response_summary =
        stacked_response_summary,
      stacked_eonr_summary =
        stacked_eonr_summary,
      profit_optimum_check =
        profit_optimum_check,
      validation =
        validation_summary
    )
  }
# ------------------------------------------------------------
# 19. Run model averaging for both zones of one dataset
# ------------------------------------------------------------
run_bayesian_model_averaging <-
  function(
    dataset_fit,
    n_model_average_draws =
      expected_posterior_draws
  ) {
    required_zones <-
      c(
        "Zone 1",
        "Zone 2"
      )
    missing_zones <-
      setdiff(
        required_zones,
        names(
          dataset_fit$
            zone_results
        )
      )
    if (
      length(
        missing_zones
      ) > 0
    ) {
      stop(
        paste0(
          "Dataset fit is missing zones: ",
          paste(
            missing_zones,
            collapse = ", "
          )
        )
      )
    }
    zone_model_averaging <-
      vector(
        mode = "list",
        length =
          length(
            required_zones
          )
      )
    names(
      zone_model_averaging
    ) <-
      required_zones
    for (
      zone_name in
      required_zones
    ) {
      cat(
        "\n============================================================\n"
      )
      cat(
        "Bayesian model averaging:",
        dataset_fit$
          experimental_dataset_id,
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
            dataset_fit$
              zone_results[[zone_name]],
          n_model_average_draws =
            n_model_average_draws
        )
      cat(
        "\nStacking weights:\n"
      )
      print(
        zone_model_averaging[[zone_name]]$
          stacking_weights
      )
      cat(
        "\nModel-averaged EONR:\n"
      )
      print(
        zone_model_averaging[[zone_name]]$
          stacked_eonr_summary
      )
    }
    combined_loo_summary <-
      dplyr::bind_rows(
        lapply(
          zone_model_averaging,
          function(x) {
            x$loo_summary
          }
        )
      )
    combined_stacking_weights <-
      dplyr::bind_rows(
        lapply(
          zone_model_averaging,
          function(x) {
            x$stacking_weights
          }
        )
      )
    combined_eonr_summary <-
      dplyr::bind_rows(
        lapply(
          zone_model_averaging,
          function(x) {
            x$stacked_eonr_summary
          }
        )
      )
    combined_validation <-
      dplyr::bind_rows(
        lapply(
          zone_model_averaging,
          function(x) {
            x$validation
          }
        )
      )
    overall_validation_pass <-
      all(
        combined_validation$
          minimum_model_count_pass
      ) &&
      all(
        abs(
          combined_validation$
            stacking_weights_sum -
            1
        ) <
          1e-6
      ) &&
      all(
        combined_validation$
          grid_eonr_check_pass
      )
    overall_loo_reliability <-
      if (
        any(
          combined_validation$
            loo_problematic
        )
      ) {
        "Problematic"
      } else if (
        any(
          combined_validation$
            loo_caution
        )
      ) {
        "Caution"
      } else {
        "Reliable"
      }
    loo_acceptable_for_current_inference <-
      !any(
        combined_validation$
          loo_problematic
      )
    metadata <-
      list(
        experimental_dataset_id =
          dataset_fit$
            experimental_dataset_id,
        candidate_model_library =
          supported_model_averaging_models,
        minimum_acceptable_models_for_averaging =
          minimum_acceptable_models_for_averaging,
        model_weight_method =
          "PSIS-LOO stacking",
        n_model_average_draws =
          n_model_average_draws,
        prediction_grid_min =
          min(
            bayesian_prediction_n_grid
          ),
        prediction_grid_max =
          max(
            bayesian_prediction_n_grid
          ),
        prediction_grid_points =
          length(
            bayesian_prediction_n_grid
          ),
        loo_version =
          as.character(
            utils::packageVersion(
              "loo"
            )
          )
      )
    list(
      experimental_dataset_id =
        dataset_fit$
          experimental_dataset_id,
      metadata =
        metadata,
      zone_results =
        zone_model_averaging,
      loo_summary =
        combined_loo_summary,
      stacking_weights =
        combined_stacking_weights,
      eonr_summary =
        combined_eonr_summary,
      validation =
        combined_validation,
      overall_validation_pass =
        overall_validation_pass,
      overall_loo_reliability =
        overall_loo_reliability,
      loo_acceptable_for_current_inference =
        loo_acceptable_for_current_inference
    )
  }
# ------------------------------------------------------------
# 20. Compact model-averaging diagnostics
# ------------------------------------------------------------
summarise_bayesian_model_averaging <-
  function(
    model_averaging_result
  ) {
    weight_summary <-
      model_averaging_result$
        stacking_weights %>%
      dplyr::group_by(
        zone
      ) %>%
      dplyr::slice_max(
        order_by =
          stacking_weight,
        n =
          1,
        with_ties =
          FALSE
      ) %>%
      dplyr::ungroup() %>%
      dplyr::select(
        zone,
        dominant_model =
          model,
        dominant_stacking_weight =
          stacking_weight
      )
    validation_summary <-
      model_averaging_result$
        validation %>%
      dplyr::select(
        zone,
        n_candidate_models,
        n_eligible_models,
        n_excluded_models,
        eligible_models,
        excluded_models,
        all_candidate_fits_acceptable,
        minimum_model_count_pass,
        maximum_pareto_k,
        loo_reliability_status,
        loo_reliable,
        loo_caution,
        loo_problematic,
        any_pareto_k_gt_0_7,
        any_pareto_k_gt_1,
        maximum_grid_eonr_difference,
        grid_eonr_check_pass
      )
    model_averaging_result$
      eonr_summary %>%
      dplyr::left_join(
        weight_summary,
        by =
          "zone"
      ) %>%
      dplyr::left_join(
        validation_summary,
        by =
          "zone"
      )
  }
# ------------------------------------------------------------
# 21. Save model-averaging result
# ------------------------------------------------------------
save_bayesian_model_averaging <- function(model_averaging_result, output_file) {
  # Write to a temporary file in the same directory and publish by rename.
  # The previous result remains intact if serialization fails.
  output_directory <- dirname(output_file)
  dir.create(output_directory, recursive = TRUE, showWarnings = FALSE)
  temporary_file <- tempfile(pattern = ".bayesian_model_average_",
                             tmpdir = output_directory, fileext = ".rds")
  on.exit(unlink(temporary_file), add = TRUE)
  saveRDS(model_averaging_result, temporary_file)
  if (!file.rename(temporary_file, output_file)) {
    stop("Could not publish model-averaging result: ", output_file)
  }
  invisible(output_file)
}

# ------------------------------------------------------------
# 22. Module completion
# ------------------------------------------------------------
cat(
  "\n============================================================\n"
)
cat(
  "Bayesian Module 3 model-averaging functions loaded.\n"
)
cat(
  "============================================================\n"
)
cat(
  "Available interfaces:\n"
)
cat(
  "  calculate_candidate_loo()\n"
)
cat(
  "  calculate_zone_loo()\n"
)
cat(
  "  calculate_stacking_weights()\n"
)
cat(
  "  extract_candidate_posterior_response()\n"
)
cat(
  "  construct_stacked_posterior()\n"
)
cat(
  "  run_zone_model_averaging()\n"
)
cat(
  "  run_bayesian_model_averaging()\n"
)
cat(
  "  summarise_bayesian_model_averaging()\n"
)
cat(
  "  save_bayesian_model_averaging()\n"
)
cat(
  "============================================================\n\n"
)