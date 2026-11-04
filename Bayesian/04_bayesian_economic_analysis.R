# ============================================================
# 04_bayesian_economic_analysis.R
#
# BAYESIAN MODULE 4
#
# POSTERIOR VRA ECONOMIC ANALYSIS
#
# Purpose:
#   - convert model-averaged posterior crop-response curves
#     into posterior economic outcomes;
#   - compare zone-specific VRA management with the optimal
#     uniform N strategy;
#   - estimate the posterior distribution of gross VRA
#     benefit;
#   - evaluate the same VRA-cost x MERB decision surface used
#     in the frequentist/bootstrap framework;
#   - calculate posterior decision probabilities;
#   - classify Bayesian VRA recommendations;
#   - compare recommendations against known simulation truth.
#
# Core economic quantities:
#
#   gross VRA benefit
#     = VRA profit - optimal uniform profit
#
#   net VRA benefit
#     = gross VRA benefit - additional VRA cost
#
# Bayesian recommendation:
#
#   P(net VRA benefit > MERB | data)
#       >= decision_probability_threshold
#
# IMPORTANT:
#
#   VRA cost is NOT subtracted before calculating the gross
#   VRA benefit. This preserves the same conceptual separation
#   used in the deterministic and bootstrap analyses.
#
#   All posterior economic optimization is performed over the
#   common Bayesian N grid.
#
# ============================================================


# ------------------------------------------------------------
# 1. Required packages
# ------------------------------------------------------------

required_bayesian_module_4_packages <- c(
  "dplyr",
  "tibble",
  "tidyr"
)


missing_bayesian_module_4_packages <-
  required_bayesian_module_4_packages[
    !vapply(
      required_bayesian_module_4_packages,
      requireNamespace,
      logical(1),
      quietly = TRUE
    )
  ]


if (
  length(
    missing_bayesian_module_4_packages
  ) > 0
) {

  stop(
    paste0(
      "Bayesian Module 4 requires: ",
      paste(
        missing_bayesian_module_4_packages,
        collapse = ", "
      )
    )
  )
}


# ------------------------------------------------------------
# 2. Required framework objects
# ------------------------------------------------------------

required_bayesian_module_4_objects <- c(
  "crop_price",
  "nitrogen_price",
  "bayesian_nitrogen_price_values",
  "optimization_bounds",
  "bayesian_prediction_n_grid",
  "vra_cost_values",
  "merb_values",
  "decision_probability_threshold"
)


missing_bayesian_module_4_objects <-
  required_bayesian_module_4_objects[
    !vapply(
      required_bayesian_module_4_objects,
      exists,
      logical(1),
      inherits = TRUE
    )
  ]


if (
  length(
    missing_bayesian_module_4_objects
  ) > 0
) {

  stop(
    paste0(
      "The following framework objects are missing: ",
      paste(
        missing_bayesian_module_4_objects,
        collapse = ", "
      ),
      ". Source 00_config.R, 00_bayesian_config.R, ",
      "01_bayesian_helpers.R, 02_fit_candidate_models.R, ",
      "and 03_model_averaging.R first."
    )
  )
}


# A small shared guard keeps invalid posterior values from propagating
# into optimizers, probabilities, or the final decision surface.
validate_bayesian_numeric_values <- function(x, label, allow_zero_length = FALSE) {
  if (!is.numeric(x) || (!allow_zero_length && length(x) == 0L) ||
      any(!is.finite(x))) {
    stop(label, " must be nonempty, numeric, and finite.")
  }
  invisible(TRUE)
}

validate_bayesian_n_grid <- function(n_grid) {
  validate_bayesian_numeric_values(n_grid, "Nitrogen prediction grid")
  if (length(n_grid) < 2L || any(diff(n_grid) <= 0)) {
    stop("Nitrogen prediction grid must be strictly increasing and unique.")
  }
  invisible(TRUE)
}

# ------------------------------------------------------------
# 3. Extract dataset metadata
# ------------------------------------------------------------

extract_bayesian_dataset_metadata <-
  function(
    all_simulated_data,
    experimental_dataset_id
  ) {

    dataset_data <-
      all_simulated_data %>%
      dplyr::filter(
        experimental_dataset_id ==
          !!experimental_dataset_id
      )


    if (
      nrow(
        dataset_data
      ) == 0
    ) {

      stop(
        paste0(
          "Dataset not found: ",
          experimental_dataset_id
        )
      )
    }


    metadata_columns <-
      c(
        "experimental_dataset_id",
        "study_component",
        "environment_id",
        "simulation_repetition",
        "simulation_seed",
        "replicates_per_rate"
      )


    metadata <-
      dataset_data %>%
      dplyr::select(
        dplyr::all_of(
          metadata_columns
        )
      ) %>%
      dplyr::distinct()


    if (
      nrow(
        metadata
      ) != 1
    ) {

      stop(
        paste0(
          "Dataset metadata are not unique for ",
          experimental_dataset_id,
          "."
        )
      )
    }


    if (anyNA(metadata) || any(!nzchar(as.character(metadata$experimental_dataset_id))) ||
        any(!is.finite(as.numeric(metadata$simulation_seed))) ||
        any(!is.finite(as.numeric(metadata$replicates_per_rate))) ||
        any(metadata$replicates_per_rate < 1)) {
      stop("Dataset metadata contain missing or invalid values for ", experimental_dataset_id, ".")
    }

    metadata
  }


# ------------------------------------------------------------
# 4. Extract and validate zone area shares
# ------------------------------------------------------------

extract_bayesian_zone_area_shares <-
  function(
    all_simulated_data,
    experimental_dataset_id
  ) {

    area_table <-
      all_simulated_data %>%

      dplyr::filter(
        experimental_dataset_id ==
          !!experimental_dataset_id
      ) %>%

      dplyr::select(
        zone,
        area_share
      ) %>%

      dplyr::distinct() %>%

      dplyr::arrange(
        zone
      )


    required_zones <-
      c(
        "Zone 1",
        "Zone 2"
      )


    if (
      !all(
        required_zones %in%
          area_table$zone
      )
    ) {

      stop(
        paste0(
          experimental_dataset_id,
          " does not contain both required zones."
        )
      )
    }


    if (
      nrow(
        area_table
      ) != 2
    ) {

      stop(
        paste0(
          "Expected exactly two unique zone-area shares for ",
          experimental_dataset_id,
          "."
        )
      )
    }


    if (
      any(
        !is.finite(
          area_table$area_share
        )
      ) ||
      any(
        area_table$area_share <= 0
      )
    ) {

      stop(
        "Zone area shares must be finite and positive."
      )
    }


    if (
      abs(
        sum(
          area_table$area_share
        ) -
        1
      ) >
      1e-8
    ) {

      stop(
        paste0(
          "Zone area shares do not sum to one for ",
          experimental_dataset_id,
          "."
        )
      )
    }


    area_table
  }


# ------------------------------------------------------------
# 5. Pair Zone 1 and Zone 2 posterior draws
#
# The two zone models are fitted independently.
#
# Pairing the model-averaged posterior draws by row therefore
# represents draws from the joint posterior under independent
# zone-specific model fits.
#
# Both zones must contain the same number of stacked draws.
# ------------------------------------------------------------

validate_bayesian_zone_posterior_pairing <-
  function(model_averaging_result) {
    required_zones <- c("Zone 1", "Zone 2")
    if (!is.list(model_averaging_result$zone_results) ||
        !all(required_zones %in% names(model_averaging_result$zone_results))) {
      stop("Model-averaging result does not contain both zones.")
    }
    validate_bayesian_n_grid(bayesian_prediction_n_grid)
    expected_draw_count <- expected_posterior_draws
    for (zone_name in required_zones) {
      posterior <- model_averaging_result$zone_results[[zone_name]]$stacked_posterior
      response <- posterior$response_draws
      if (!is.matrix(response) || !is.numeric(response) ||
          nrow(response) != expected_draw_count ||
          ncol(response) != length(bayesian_prediction_n_grid) ||
          any(!is.finite(response))) {
        stop("Invalid posterior response matrix for ", zone_name, ".")
      }
      if (length(posterior$economic_optimum_draws) != nrow(response) ||
          any(!is.finite(posterior$economic_optimum_draws))) {
        stop("Invalid posterior EONR draws for ", zone_name, ".")
      }
      if (length(posterior$source_model) != nrow(response) ||
          length(posterior$source_draw) != nrow(response)) {
        stop("Posterior source identifiers are incomplete for ", zone_name, ".")
      }
    }
    tibble::tibble(
      n_paired_draws = expected_draw_count,
      prediction_grid_points = length(bayesian_prediction_n_grid),
      pairing_valid = TRUE
    )
  }


# ------------------------------------------------------------
# 6. Construct posterior profit matrix for one zone
# ------------------------------------------------------------

create_bayesian_zone_profit_matrix <-
  function(
    response_draws,
    n_grid =
      bayesian_prediction_n_grid,
    nitrogen_price_value = nitrogen_price
  ) {

    if (
      !is.matrix(
        response_draws
      )
    ) {

      response_draws <-
        as.matrix(
          response_draws
        )
    }


    if (
      ncol(
        response_draws
      ) !=
      length(
        n_grid
      )
    ) {

      stop(
        "Response matrix does not match N grid."
      )
    }


    validate_bayesian_n_grid(n_grid)
    validate_bayesian_numeric_values(as.numeric(response_draws), "Posterior response")
    if (nrow(response_draws) < 1L || length(nitrogen_price_value) != 1L ||
        !is.finite(nitrogen_price_value) || nitrogen_price_value < 0 ||
        length(crop_price) != 1L || !is.finite(crop_price) || crop_price <= 0) {
      stop("Invalid response draws or economic prices.")
    }

    nitrogen_cost_matrix <-
      matrix(
        nitrogen_price_value *
          n_grid,
        nrow =
          nrow(
            response_draws
          ),
        ncol =
          length(
            n_grid
          ),
        byrow =
          TRUE
      )


    crop_price *
      response_draws -
      nitrogen_cost_matrix
  }


# ------------------------------------------------------------
# 7. Find row-wise economic optima
# ------------------------------------------------------------

find_bayesian_profit_optima <-
  function(
    profit_matrix,
    n_grid =
      bayesian_prediction_n_grid
  ) {

    validate_bayesian_n_grid(n_grid)
    if (!is.matrix(profit_matrix) || !is.numeric(profit_matrix) ||
        nrow(profit_matrix) < 1L || ncol(profit_matrix) != length(n_grid) ||
        any(!is.finite(profit_matrix))) {
      stop("Profit matrix must be finite, nonempty, and aligned with the N grid.")
    }

    optimum_index <-
      max.col(
        profit_matrix,
        ties.method =
          "first"
      )


    optimum_n <-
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


    list(

      optimum_index =
        optimum_index,

      optimum_n =
        optimum_n,

      maximum_profit =
        maximum_profit
    )
  }


# ------------------------------------------------------------
# 8. Calculate posterior VRA economics
#
# For every paired posterior draw:
#
#   1. optimize each zone separately;
#   2. area-weight the two zone-specific maximum profits;
#   3. calculate the area-weighted uniform response at each N;
#   4. optimize the uniform strategy;
#   5. calculate gross VRA benefit.
#
# ------------------------------------------------------------

calculate_bayesian_vra_economics <-
  function(
    model_averaging_result,
    zone_area_shares,
    nitrogen_price_value = nitrogen_price
  ) {

    zone_1_response <-
      model_averaging_result$
        zone_results[["Zone 1"]]$
        stacked_posterior$
        response_draws


    zone_2_response <-
      model_averaging_result$
        zone_results[["Zone 2"]]$
        stacked_posterior$
        response_draws


    if (
      nrow(
        zone_1_response
      ) !=
      nrow(
        zone_2_response
      )
    ) {

      stop(
        "Zone posterior response draw counts do not match."
      )
    }


    area_zone_1 <-
      zone_area_shares %>%
      dplyr::filter(
        zone ==
          "Zone 1"
      ) %>%
      dplyr::pull(
        area_share
      )


    area_zone_2 <-
      zone_area_shares %>%
      dplyr::filter(
        zone ==
          "Zone 2"
      ) %>%
      dplyr::pull(
        area_share
      )


    if (
      length(
        area_zone_1
      ) != 1 ||
      length(
        area_zone_2
      ) != 1
    ) {

      stop(
        "Could not identify exactly one area share per zone."
      )
    }


    if (!is.finite(area_zone_1) || !is.finite(area_zone_2) ||
        area_zone_1 <= 0 || area_zone_2 <= 0 ||
        abs(area_zone_1 + area_zone_2 - 1) > 1e-8) {
      stop("Zone area shares must be positive and sum to one.")
    }

    # --------------------------------------------------------
    # Zone-specific VRA profits
    # --------------------------------------------------------

    zone_1_profit_matrix <-
      create_bayesian_zone_profit_matrix(
        zone_1_response,
        nitrogen_price_value = nitrogen_price_value
      )


    zone_2_profit_matrix <-
      create_bayesian_zone_profit_matrix(
        zone_2_response,
        nitrogen_price_value = nitrogen_price_value
      )


    zone_1_optimum <-
      find_bayesian_profit_optima(
        zone_1_profit_matrix
      )


    zone_2_optimum <-
      find_bayesian_profit_optima(
        zone_2_profit_matrix
      )


    vra_profit <-
      area_zone_1 *
        zone_1_optimum$
          maximum_profit +
      area_zone_2 *
        zone_2_optimum$
          maximum_profit


    # --------------------------------------------------------
    # Uniform strategy
    #
    # The same N rate must be applied to both zones.
    # --------------------------------------------------------

    uniform_response <-
      area_zone_1 *
        zone_1_response +
      area_zone_2 *
        zone_2_response


    uniform_profit_matrix <-
      create_bayesian_zone_profit_matrix(
        uniform_response,
        nitrogen_price_value = nitrogen_price_value
      )


    uniform_optimum <-
      find_bayesian_profit_optima(
        uniform_profit_matrix
      )


    uniform_profit <-
      uniform_optimum$
        maximum_profit


    # --------------------------------------------------------
    # Gross VRA benefit
    # --------------------------------------------------------

    gross_vra_benefit <-
      vra_profit -
      uniform_profit


    tibble::tibble(

      nitrogen_price =
        as.numeric(nitrogen_price_value),

      posterior_draw =
        seq_along(
          gross_vra_benefit
        ),

      zone_1_optimal_n =
        zone_1_optimum$
          optimum_n,

      zone_2_optimal_n =
        zone_2_optimum$
          optimum_n,

      uniform_optimal_n =
        uniform_optimum$
          optimum_n,

      zone_1_maximum_profit =
        zone_1_optimum$
          maximum_profit,

      zone_2_maximum_profit =
        zone_2_optimum$
          maximum_profit,

      vra_profit =
        vra_profit,

      uniform_profit =
        uniform_profit,

      gross_vra_benefit =
        gross_vra_benefit
    )
  }


# ------------------------------------------------------------
# 9. Validate posterior VRA economics
#
# Because VRA can reproduce the uniform strategy as a special
# case, its optimized gross benefit should never be materially
# negative.
# ------------------------------------------------------------

validate_bayesian_vra_economics <-
  function(posterior_economics, negative_tolerance = 1e-8) {
    numeric_columns <- c(
      "nitrogen_price", "posterior_draw", "zone_1_optimal_n",
      "zone_2_optimal_n", "uniform_optimal_n", "zone_1_maximum_profit",
      "zone_2_maximum_profit", "vra_profit", "uniform_profit",
      "gross_vra_benefit"
    )
    if (!all(numeric_columns %in% names(posterior_economics)) ||
        nrow(posterior_economics) != expected_posterior_draws ||
        anyDuplicated(posterior_economics$posterior_draw) ||
        !setequal(posterior_economics$posterior_draw,
                  seq_len(expected_posterior_draws))) {
      stop("Posterior economics have incomplete or duplicated draws.")
    }
    for (column in numeric_columns) {
      validate_bayesian_numeric_values(posterior_economics[[column]], column)
    }
    benefit <- posterior_economics$gross_vra_benefit
    n_negative <- sum(benefit < -negative_tolerance)
    tibble::tibble(
      n_posterior_draws = nrow(posterior_economics),
      minimum_gross_vra_benefit = min(benefit),
      maximum_gross_vra_benefit = max(benefit),
      n_materially_negative_gross_benefits = n_negative,
      gross_benefit_nonnegative = n_negative == 0L,
      all_values_finite = TRUE
    )
  }


# ------------------------------------------------------------
# 10. Summarise posterior gross VRA benefit
# ------------------------------------------------------------

summarise_bayesian_gross_vra_benefit <-
  function(
    posterior_economics
  ) {

    benefit <-
      posterior_economics$
        gross_vra_benefit


    tibble::tibble(

      n_draws =
        length(
          benefit
        ),

      posterior_mean_gross_benefit =
        mean(
          benefit
        ),

      posterior_median_gross_benefit =
        median(
          benefit
        ),

      posterior_sd_gross_benefit =
        stats::sd(
          benefit
        ),

      lower_95_gross_benefit =
        stats::quantile(
          benefit,
          0.025,
          names =
            FALSE
        ),

      upper_95_gross_benefit =
        stats::quantile(
          benefit,
          0.975,
          names =
            FALSE
        ),

      minimum_gross_benefit =
        min(
          benefit
        ),

      maximum_gross_benefit =
        max(
          benefit
        ),

      probability_gross_benefit_positive =
        mean(
          benefit >
            0
        )
    )
  }


# ------------------------------------------------------------
# 11. Summarise posterior N recommendations
# ------------------------------------------------------------

summarise_bayesian_n_optima <-
  function(
    posterior_economics
  ) {

    summarise_one <-
      function(
        x,
        strategy
      ) {

        tibble::tibble(

          strategy =
            strategy,

          posterior_mean_n =
            mean(
              x
            ),

          posterior_median_n =
            median(
              x
            ),

          posterior_sd_n =
            stats::sd(
              x
            ),

          lower_95_n =
            stats::quantile(
              x,
              0.025,
              names =
                FALSE
            ),

          upper_95_n =
            stats::quantile(
              x,
              0.975,
              names =
                FALSE
            )
        )
      }


    dplyr::bind_rows(

      summarise_one(
        posterior_economics$
          zone_1_optimal_n,
        "Zone 1"
      ),

      summarise_one(
        posterior_economics$
          zone_2_optimal_n,
        "Zone 2"
      ),

      summarise_one(
        posterior_economics$
          uniform_optimal_n,
        "Uniform"
      )
    )
  }


# ------------------------------------------------------------
# 12. Create Bayesian economic decision grid
# ------------------------------------------------------------

create_bayesian_economic_grid <-
  function(vra_cost_values_input = vra_cost_values,
           merb_values_input = merb_values,
           nitrogen_price_values_input = bayesian_nitrogen_price_values) {
    for (item in list(vra_cost_values_input, merb_values_input,
                      nitrogen_price_values_input)) {
      validate_bayesian_numeric_values(item, "Economic scenario values")
      if (anyDuplicated(item) || any(item < 0)) {
        stop("Economic scenario values must be unique and nonnegative.")
      }
    }
    tidyr::crossing(
      nitrogen_price = as.numeric(nitrogen_price_values_input),
      vra_extra_cost = as.numeric(vra_cost_values_input),
      merb = as.numeric(merb_values_input)
    ) %>%
      dplyr::mutate(required_gross_benefit = vra_extra_cost + merb)
  }


# ------------------------------------------------------------
# 13. Evaluate posterior economic decision surface
# ------------------------------------------------------------

evaluate_bayesian_economic_surface <-
  function(posterior_economics,
           economic_grid = create_bayesian_economic_grid(),
           probability_threshold = decision_probability_threshold) {
    price_value <- unique(posterior_economics$nitrogen_price)
    if (length(price_value) != 1L || !is.finite(price_value)) {
      stop("Posterior economics must contain exactly one nitrogen price.")
    }
    if (length(probability_threshold) != 1L ||
        !is.finite(probability_threshold) || probability_threshold <= 0 ||
        probability_threshold > 1) {
      stop("Probability threshold must be finite and in (0, 1].")
    }
    benefit <- posterior_economics$gross_vra_benefit
    validate_bayesian_numeric_values(benefit, "Gross VRA benefit draws")
    if (length(benefit) != expected_posterior_draws) {
      stop("Incorrect number of posterior gross-benefit draws.")
    }
    economic_grid <- economic_grid %>%
      dplyr::filter(nitrogen_price == price_value)
    if (nrow(economic_grid) != length(vra_cost_values) * length(merb_values) ||
        anyDuplicated(economic_grid[c("vra_extra_cost", "merb")]) ||
        !setequal(economic_grid$vra_extra_cost, vra_cost_values) ||
        !setequal(economic_grid$merb, merb_values)) {
      stop("Economic decision grid is incomplete or contains duplicate scenarios.")
    }
    if (any(!is.finite(as.matrix(economic_grid[c(
      "nitrogen_price", "vra_extra_cost", "merb", "required_gross_benefit"
    )]))) || any(abs(economic_grid$required_gross_benefit -
                   (economic_grid$vra_extra_cost + economic_grid$merb)) > 1e-8)) {
      stop("Economic decision grid contains invalid threshold values.")
    }

    # The identity P(gross benefit - cost > MERB) = P(gross benefit > cost + MERB)
    # allows us to sort the 4,000 draws once, instead of recomputing them
    # for every cost-by-MERB combination. findInterval counts draws <=
    # the threshold, preserving the strict '>' decision rule at ties.
    ordered_benefit <- sort(benefit)
    threshold <- economic_grid$required_gross_benefit
    n_not_exceeding <- findInterval(threshold, ordered_benefit)
    support <- (length(benefit) - n_not_exceeding) / length(benefit)
    benefit_quantiles <- as.numeric(stats::quantile(
      benefit, probs = c(0.025, 0.975), names = FALSE
    ))
    economic_grid %>%
      dplyr::mutate(
        posterior_mean_net_benefit = mean(benefit) - vra_extra_cost,
        posterior_median_net_benefit = stats::median(benefit) - vra_extra_cost,
        lower_95_net_benefit = benefit_quantiles[1] - vra_extra_cost,
        upper_95_net_benefit = benefit_quantiles[2] - vra_extra_cost,
        probability_net_benefit_exceeds_merb = support,
        decision_probability_threshold = probability_threshold,
        bayesian_recommendation = ifelse(support >= probability_threshold,
                                         "VRA", "No VRA")
      )
  }


# ------------------------------------------------------------
# 14. Calculate known true economic benchmark
#
# This uses the actual quadratic data-generating parameters.
#
# It is intended only for simulation validation.
# It will not be available when Module 4 is later applied to
# real field data.
# ------------------------------------------------------------

calculate_true_dataset_economics <-
  function(
    all_simulated_data,
    experimental_dataset_id,
    nitrogen_price_value = nitrogen_price
  ) {

    truth_table <-
      all_simulated_data %>%

      dplyr::filter(
        experimental_dataset_id ==
          !!experimental_dataset_id
      ) %>%

      dplyr::select(
        zone,
        area_share,
        intercept,
        linear_coefficient,
        quadratic_coefficient
      ) %>%

      dplyr::distinct() %>%

      dplyr::arrange(
        zone
      )


    if (
      nrow(
        truth_table
      ) != 2
    ) {

      stop(
        "Expected exactly two true zone parameter rows."
      )
    }


    if (!identical(as.character(truth_table$zone), c("Zone 1", "Zone 2")) ||
        any(!is.finite(as.matrix(truth_table[c(
          "area_share", "intercept", "linear_coefficient", "quadratic_coefficient"
        )]))) || any(truth_table$area_share <= 0) ||
        abs(sum(truth_table$area_share) - 1) > 1e-8 ||
        any(truth_table$quadratic_coefficient >= 0) ||
        length(nitrogen_price_value) != 1L ||
        !is.finite(nitrogen_price_value) || nitrogen_price_value < 0) {
      stop("True zone parameters, shares, or nitrogen price are invalid.")
    }

    true_zone_profit_function <-
      function(
        n_rate,
        intercept,
        linear_coefficient,
        quadratic_coefficient
      ) {

        yield <-
          intercept +
          linear_coefficient *
            n_rate +
          quadratic_coefficient *
            n_rate^2


        crop_price *
          yield -
          nitrogen_price_value *
            n_rate
      }


    zone_results <-
      vector(
        mode = "list",
        length =
          2
      )


    for (
      i in 1:2
    ) {

      current <-
        truth_table[
          i,
        ]


      optimum <-
        stats::optimize(

          f =
            function(
              n_rate
            ) {

              -true_zone_profit_function(

                n_rate =
                  n_rate,

                intercept =
                  current$
                    intercept,

                linear_coefficient =
                  current$
                    linear_coefficient,

                quadratic_coefficient =
                  current$
                    quadratic_coefficient
              )
            },

          interval =
            optimization_bounds
        )


      zone_results[[i]] <-
        tibble::tibble(

          zone =
            current$
              zone,

          area_share =
            current$
              area_share,

          true_optimal_n =
            optimum$
              minimum,

          true_maximum_profit =
            -optimum$
              objective
        )
    }


    true_zone_results <-
      dplyr::bind_rows(
        zone_results
      )


    # --------------------------------------------------------
    # True optimal VRA profit
    # --------------------------------------------------------

    true_vra_profit <-
      sum(
        true_zone_results$
          area_share *
        true_zone_results$
          true_maximum_profit
      )


    # --------------------------------------------------------
    # True optimal uniform profit
    # --------------------------------------------------------

    uniform_profit_function <-
      function(
        n_rate
      ) {

        zone_profits <-
          true_zone_profit_function(

            n_rate =
              n_rate,

            intercept =
              truth_table$
                intercept,

            linear_coefficient =
              truth_table$
                linear_coefficient,

            quadratic_coefficient =
              truth_table$
                quadratic_coefficient
          )


        sum(
          truth_table$
            area_share *
          zone_profits
        )
      }


    uniform_optimum <-
      stats::optimize(

        f =
          function(
            n_rate
          ) {

            -uniform_profit_function(
              n_rate
            )
          },

        interval =
          optimization_bounds
      )


    true_uniform_n <-
      uniform_optimum$
        minimum


    true_uniform_profit <-
      -uniform_optimum$
        objective


    true_gross_vra_benefit <-
      true_vra_profit -
      true_uniform_profit


    list(

      nitrogen_price = nitrogen_price_value,

      zone_results =
        true_zone_results,

      true_uniform_n =
        true_uniform_n,

      true_uniform_profit =
        true_uniform_profit,

      true_vra_profit =
        true_vra_profit,

      true_gross_vra_benefit =
        true_gross_vra_benefit
    )
  }


# ------------------------------------------------------------
# 15. Add known truth to Bayesian decision surface
# ------------------------------------------------------------

attach_true_bayesian_decision_benchmark <-
  function(
    bayesian_decisions,
    true_economics
  ) {

    true_gross_benefit <-
      true_economics$
        true_gross_vra_benefit


    bayesian_decisions %>%

      dplyr::mutate(

        true_gross_vra_benefit =
          true_gross_benefit,

        true_net_vra_benefit =
          true_gross_vra_benefit -
          vra_extra_cost,

        true_recommendation =
          ifelse(
            true_net_vra_benefit >
              merb,
            "VRA",
            "No VRA"
          ),

        bayesian_decision_correct =
          bayesian_recommendation ==
          true_recommendation,

        decision_error_type =
          dplyr::case_when(

            true_recommendation ==
              "VRA" &
            bayesian_recommendation ==
              "VRA" ~
              "Correct VRA",

            true_recommendation ==
              "No VRA" &
            bayesian_recommendation ==
              "No VRA" ~
              "Correct no VRA",

            true_recommendation ==
              "No VRA" &
            bayesian_recommendation ==
              "VRA" ~
              "False positive",

            true_recommendation ==
              "VRA" &
            bayesian_recommendation ==
              "No VRA" ~
              "False negative",

            TRUE ~
              "Unclassified"
          )
      )
  }


# ------------------------------------------------------------
# 16. Summarise Bayesian decision performance
# ------------------------------------------------------------

summarise_bayesian_decision_performance <-
  function(
    decision_surface
  ) {

    if (
      !"true_recommendation" %in%
      names(
        decision_surface
      )
    ) {

      stop(
        "Decision surface does not contain simulation truth."
      )
    }


    true_vra_rows <-
      decision_surface$
        true_recommendation ==
      "VRA"


    true_no_vra_rows <-
      decision_surface$
        true_recommendation ==
      "No VRA"


    tibble::tibble(

      n_decisions =
        nrow(
          decision_surface
        ),

      true_vra_rate =
        mean(
          true_vra_rows
        ),

      bayesian_vra_rate =
        mean(
          decision_surface$
            bayesian_recommendation ==
            "VRA"
        ),

      correct_decision_rate =
        mean(
          decision_surface$
            bayesian_decision_correct
        ),

      false_positive_rate =
        if (
          any(
            true_no_vra_rows
          )
        ) {

          mean(
            decision_surface$
              bayesian_recommendation[
                true_no_vra_rows
              ] ==
              "VRA"
          )

        } else {

          NA_real_
        },

      false_negative_rate =
        if (
          any(
            true_vra_rows
          )
        ) {

          mean(
            decision_surface$
              bayesian_recommendation[
                true_vra_rows
              ] ==
              "No VRA"
          )

        } else {

          NA_real_
        }
    )
  }


# ------------------------------------------------------------
# 17. Run complete Bayesian economic analysis for one dataset
# ------------------------------------------------------------

run_bayesian_economic_analysis <-
  function(
    model_averaging_result,
    all_simulated_data,
    include_simulation_truth = TRUE,
    require_valid_model_averaging = TRUE,
    require_loo_acceptable = TRUE
  ) {

    experimental_dataset_id <- model_averaging_result$experimental_dataset_id

    if (require_valid_model_averaging &&
        !isTRUE(model_averaging_result$overall_validation_pass)) {
      stop(paste0("Model averaging did not pass validation for ",
                 experimental_dataset_id, "."))
    }
    if (require_loo_acceptable &&
        !isTRUE(model_averaging_result$loo_acceptable_for_current_inference)) {
      stop(paste0("PSIS-LOO is problematic for ",
                 experimental_dataset_id, "."))
    }

    metadata <- extract_bayesian_dataset_metadata(
      all_simulated_data, experimental_dataset_id
    )
    zone_area_shares <- extract_bayesian_zone_area_shares(
      all_simulated_data, experimental_dataset_id
    )
    posterior_pairing_validation <- validate_bayesian_zone_posterior_pairing(
      model_averaging_result
    )

    economic_grid <- create_bayesian_economic_grid()
    price_values <- as.numeric(bayesian_nitrogen_price_values)
    if (length(price_values) == 0L || any(!is.finite(price_values)) ||
        anyDuplicated(price_values)) {
      stop("Nitrogen-price scenarios must be nonempty, finite, and unique.")
    }

    posterior_parts <- vector("list", length(price_values))
    decision_parts <- vector("list", length(price_values))
    benefit_parts <- vector("list", length(price_values))
    n_optima_parts <- vector("list", length(price_values))
    validation_parts <- vector("list", length(price_values))
    truth_parts <- vector("list", length(price_values))
    performance_parts <- vector("list", length(price_values))

    # Biological posterior curves are reused; only the economic
    # objective and simulation-truth optima change with nitrogen price.
    for (i in seq_along(price_values)) {
      current_price <- price_values[i]

      current_posterior <- calculate_bayesian_vra_economics(
        model_averaging_result = model_averaging_result,
        zone_area_shares = zone_area_shares,
        nitrogen_price_value = current_price
      )
      current_validation <- validate_bayesian_vra_economics(current_posterior)
      if (!isTRUE(current_validation$gross_benefit_nonnegative) ||
          !isTRUE(current_validation$all_values_finite)) {
        stop("Posterior VRA economics failed validation for ",
             experimental_dataset_id, " at nitrogen price ", current_price, ".")
      }
      current_benefit <- summarise_bayesian_gross_vra_benefit(current_posterior)
      current_optima <- summarise_bayesian_n_optima(current_posterior)
      current_decisions <- evaluate_bayesian_economic_surface(
        posterior_economics = current_posterior,
        economic_grid = economic_grid,
        probability_threshold = decision_probability_threshold
      )

      current_decisions <- current_decisions %>%
        dplyr::mutate(
          experimental_dataset_id = experimental_dataset_id,
          study_component = metadata$study_component,
          environment_id = metadata$environment_id,
          replicates_per_rate = metadata$replicates_per_rate,
          simulation_repetition = metadata$simulation_repetition,
          simulation_seed = metadata$simulation_seed,
          loo_reliability = model_averaging_result$overall_loo_reliability,
          .before = 1
        )

      if (include_simulation_truth) {
        current_truth <- calculate_true_dataset_economics(
          all_simulated_data = all_simulated_data,
          experimental_dataset_id = experimental_dataset_id,
          nitrogen_price_value = current_price
        )
        current_decisions <- attach_true_bayesian_decision_benchmark(
          bayesian_decisions = current_decisions,
          true_economics = current_truth
        )
        truth_parts[[i]] <- current_truth
        performance_parts[[i]] <-
          summarise_bayesian_decision_performance(current_decisions) %>%
          dplyr::mutate(
            experimental_dataset_id = experimental_dataset_id,
            nitrogen_price = current_price,
            study_component = metadata$study_component,
            environment_id = metadata$environment_id,
            replicates_per_rate = metadata$replicates_per_rate,
            simulation_repetition = metadata$simulation_repetition,
            .before = 1
          )
      }

      posterior_parts[[i]] <- current_posterior
      decision_parts[[i]] <- current_decisions
      benefit_parts[[i]] <- dplyr::mutate(
        current_benefit, nitrogen_price = current_price, .before = 1
      )
      n_optima_parts[[i]] <- dplyr::mutate(
        current_optima, nitrogen_price = current_price, .before = 1
      )
      validation_parts[[i]] <- dplyr::mutate(
        current_validation, nitrogen_price = current_price, .before = 1
      )
    }

    posterior_economics <- dplyr::bind_rows(posterior_parts) %>%
      dplyr::mutate(experimental_dataset_id = experimental_dataset_id,
                    .before = 1)
    decision_surface <- dplyr::bind_rows(decision_parts)
    gross_benefit_summary <- dplyr::bind_rows(benefit_parts)
    n_optima_summary <- dplyr::bind_rows(n_optima_parts)
    economic_validation <- dplyr::bind_rows(validation_parts)
    true_economics <- if (include_simulation_truth) {
      stats::setNames(truth_parts, as.character(price_values))
    } else NULL
    decision_performance <- if (include_simulation_truth) {
      dplyr::bind_rows(performance_parts)
    } else NULL

    expected_rows <- length(price_values) * length(vra_cost_values) *
      length(merb_values)
    overall_economic_validation_pass <-
      all(economic_validation$gross_benefit_nonnegative) &&
      all(economic_validation$all_values_finite) &&
      nrow(decision_surface) == expected_rows &&
      !anyDuplicated(decision_surface[c(
        "nitrogen_price", "vra_extra_cost", "merb"
      )]) &&
      setequal(unique(decision_surface$nitrogen_price), price_values)

    if (!isTRUE(overall_economic_validation_pass) ||
        any(!is.finite(decision_surface$probability_net_benefit_exceeds_merb)) ||
        any(decision_surface$probability_net_benefit_exceeds_merb < 0 | 
            decision_surface$probability_net_benefit_exceeds_merb > 1) ||
        !setequal(
          paste(decision_surface$nitrogen_price, decision_surface$vra_extra_cost,
                decision_surface$merb, sep = "|"),
          paste(economic_grid$nitrogen_price, economic_grid$vra_extra_cost,
                economic_grid$merb, sep = "|")
        )) {
      stop("Bayesian economic decision surface failed full-grid validation for ",
           experimental_dataset_id, ".")
    }

    list(
      experimental_dataset_id = experimental_dataset_id,
      metadata = metadata,
      zone_area_shares = zone_area_shares,
      posterior_pairing_validation = posterior_pairing_validation,
      model_averaging_validation = model_averaging_result$validation,
      loo_reliability = model_averaging_result$overall_loo_reliability,
      posterior_economics = posterior_economics,
      gross_benefit_summary = gross_benefit_summary,
      n_optima_summary = n_optima_summary,
      economic_grid = economic_grid,
      decision_surface = decision_surface,
      true_economics = true_economics,
      decision_performance = decision_performance,
      economic_validation = economic_validation,
      overall_economic_validation_pass = overall_economic_validation_pass
    )
  }


# ------------------------------------------------------------
# 18. Compact Bayesian economic summary
# ------------------------------------------------------------

summarise_bayesian_economic_analysis <-
  function(economic_result) {
    decision_summary <- economic_result$decision_surface %>%
      dplyr::group_by(nitrogen_price) %>%
      dplyr::summarise(
        n_decisions = dplyr::n(),
        proportion_recommend_vra = mean(bayesian_recommendation == "VRA"),
        mean_probability_support = mean(probability_net_benefit_exceeds_merb),
        maximum_probability_support = max(probability_net_benefit_exceeds_merb),
        .groups = "drop"
      )

    economic_result$gross_benefit_summary %>%
      dplyr::left_join(decision_summary, by = "nitrogen_price") %>%
      dplyr::mutate(
        experimental_dataset_id = economic_result$experimental_dataset_id,
        loo_reliability = economic_result$loo_reliability,
        overall_economic_validation_pass =
          economic_result$overall_economic_validation_pass,
        .before = 1
      )
  }


# ------------------------------------------------------------
# 19. Save Bayesian economic-analysis result
# ------------------------------------------------------------

save_bayesian_economic_analysis <-
  function(economic_result, output_file) {
    dir.create(dirname(output_file), recursive = TRUE, showWarnings = FALSE)
    # Write beside the destination so the final rename is on the same
    # filesystem. A failed write must not replace a valid result.
    temporary_file <- tempfile(pattern = ".bayesian_economics_",
                               tmpdir = dirname(output_file), fileext = ".rds")
    on.exit(unlink(temporary_file), add = TRUE)
    saveRDS(economic_result, temporary_file)
    if (!identical(readRDS(temporary_file)$experimental_dataset_id,
                   economic_result$experimental_dataset_id)) {
      stop("Temporary economic-analysis file failed read-back validation.")
    }
    if (file.exists(output_file)) {
      stop("Refusing to overwrite an existing economic-analysis file: ", output_file)
    }
    if (!file.rename(temporary_file, output_file)) {
      stop("Could not publish economic-analysis result: ", output_file)
    }
    invisible(output_file)
  }


# ------------------------------------------------------------
# 20. Module completion
# ------------------------------------------------------------

cat(
  "\n============================================================\n"
)

cat(
  "Bayesian Module 4 functions loaded.\n"
)

cat(
  "============================================================\n"
)

cat(
  "Available interfaces:\n"
)

cat(
  "  extract_bayesian_zone_area_shares()\n"
)

cat(
  "  calculate_bayesian_vra_economics()\n"
)

cat(
  "  evaluate_bayesian_economic_surface()\n"
)

cat(
  "  calculate_true_dataset_economics()\n"
)

cat(
  "  run_bayesian_economic_analysis()\n"
)

cat(
  "  summarise_bayesian_economic_analysis()\n"
)

cat(
  "  save_bayesian_economic_analysis()\n"
)

cat(
  "============================================================\n\n"
)