# ============================================================
# 05_bayesian_decision_performance.R
#
# BAYESIAN MODULE 5
#
# DECISION CLASSIFICATION AND PERFORMANCE ANALYSIS
#
# Purpose:
#   - evaluate Bayesian VRA recommendations against known
#     simulation truth;
#   - quantify false-positive and false-negative decisions;
#   - distinguish profitable opportunities from economically
#     irrelevant cases;
#   - relate identification performance to:
#       * true economic margin,
#       * replication,
#       * residual uncertainty,
#       * EONR gap,
#       * response curvature,
#       * VRA cost,
#       * MERB;
#   - evaluate performance by nitrogen-price scenario and
#     sensitivity to the Bayesian evidential threshold;
#   - prepare standardized performance outputs for eventual
#     aggregation across all simulated datasets.
#
# Core decision quantity:
#
#   posterior support =
#
#       P(
#         gross VRA benefit - VRA cost > MERB
#         | data
#       )
#
# True economic margin:
#
#   true gross VRA benefit
#       - VRA cost
#       - MERB
#
# Truth:
#
#   VRA profitable if true economic margin > 0
#
# Bayesian recommendation:
#
#   VRA if posterior support >= probability threshold
#
# IMPORTANT:
#
#   This module does NOT refit models and does NOT rerun
#   posterior economic calculations.
#
#   Probability-threshold sensitivity is therefore cheap:
#   the same posterior-support values are reclassified under
#   alternative evidential thresholds.
#
# ============================================================


# ------------------------------------------------------------
# 1. Required packages
# ------------------------------------------------------------

required_bayesian_module_5_packages <- c(
  "dplyr",
  "tibble",
  "tidyr"
)


missing_bayesian_module_5_packages <-
  required_bayesian_module_5_packages[
    !vapply(
      required_bayesian_module_5_packages,
      requireNamespace,
      logical(1),
      quietly = TRUE
    )
  ]


if (
  length(
    missing_bayesian_module_5_packages
  ) > 0
) {

  stop(
    paste0(
      "Bayesian Module 5 requires: ",
      paste(
        missing_bayesian_module_5_packages,
        collapse = ", "
      )
    )
  )
}


# ------------------------------------------------------------
# 2. Required framework objects
# ------------------------------------------------------------


required_bayesian_module_5_objects <- c(
  "decision_probability_threshold",
  "bayesian_probability_threshold_values",
  "bayesian_nitrogen_price_values",
  "vra_cost_values",
  "merb_values"
)


missing_bayesian_module_5_objects <-
  required_bayesian_module_5_objects[
    !vapply(
      required_bayesian_module_5_objects,
      exists,
      logical(1),
      inherits = TRUE
    )
  ]


if (
  length(
    missing_bayesian_module_5_objects
  ) > 0
) {

  stop(
    paste0(
      "Missing framework objects: ",
      paste(
        missing_bayesian_module_5_objects,
        collapse = ", "
      )
    )
  )
}


# ------------------------------------------------------------
# 4. Validate one Bayesian economic result
# ------------------------------------------------------------

validate_bayesian_economic_result_for_performance <-
  function(
    economic_result
  ) {

    required_components <- c(
      "experimental_dataset_id",
      "decision_surface",
      "true_economics"
    )


    missing_components <-
      required_components[
        !required_components %in%
          names(
            economic_result
          )
      ]


    if (
      length(
        missing_components
      ) > 0
    ) {

      stop(
        paste0(
          "Economic result is missing: ",
          paste(
            missing_components,
            collapse = ", "
          )
        )
      )
    }


    if (
      is.null(
        economic_result$
          true_economics
      )
    ) {

      stop(
        paste0(
          "Simulation truth is unavailable for ",
          economic_result$
            experimental_dataset_id,
          ". Module 5 performance analysis requires ",
          "simulation truth."
        )
      )
    }


    required_decision_columns <- c(
      "experimental_dataset_id",
      "study_component",
      "environment_id",
      "replicates_per_rate",
      "simulation_repetition",
      "nitrogen_price",
      "vra_extra_cost",
      "merb",
      "required_gross_benefit",
      "probability_net_benefit_exceeds_merb",
      "true_gross_vra_benefit",
      "true_net_vra_benefit",
      "true_recommendation"
    )


    missing_decision_columns <-
      setdiff(
        required_decision_columns,
        names(
          economic_result$
            decision_surface
        )
      )


    if (
      length(
        missing_decision_columns
      ) > 0
    ) {

      stop(
        paste0(
          "Decision surface is missing: ",
          paste(
            missing_decision_columns,
            collapse = ", "
          )
        )
      )
    }


    surface <- economic_result$decision_surface
    keys <- c("nitrogen_price", "vra_extra_cost", "merb")
    if (nrow(surface) == 0L ||
        any(!is.finite(surface$nitrogen_price)) ||
        anyDuplicated(surface[keys])) {
      stop("Economic decision surface has invalid or duplicate price/cost/MERB keys.")
    }
    if (!isTRUE(economic_result$overall_economic_validation_pass)) {
      stop("Economic result did not pass Module 4 validation.")
    }

    TRUE
  }


# ------------------------------------------------------------
# 5. Extract dataset-level biological characteristics
#
# These quantities describe the environment that created the
# potential economic value and the uncertainty with which it
# must be identified.
# ------------------------------------------------------------

extract_bayesian_performance_environment <-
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


    environment_summary <-
      dataset_data %>%

      dplyr::summarise(

        experimental_dataset_id =
          dplyr::first(
            experimental_dataset_id
          ),

        study_component =
          dplyr::first(
            study_component
          ),

        environment_id =
          dplyr::first(
            environment_id
          ),

        simulation_repetition =
          dplyr::first(
            simulation_repetition
          ),

        simulation_seed =
          dplyr::first(
            simulation_seed
          ),

        replicates_per_rate =
          dplyr::first(
            replicates_per_rate
          ),

        eonr_gap =
          dplyr::first(
            eonr_gap
          ),

        quadratic_coefficient =
          dplyr::first(
            quadratic_coefficient
          ),

        residual_sd =
          dplyr::first(
            residual_sd
          )
      )


    environment_summary
  }


# ------------------------------------------------------------
# 6. Standardize one decision surface
#
# Adds the true economic margin explicitly.
#
# ------------------------------------------------------------

standardize_bayesian_decision_surface <-
  function(
    economic_result,
    all_simulated_data
  ) {

    validate_bayesian_economic_result_for_performance(
      economic_result
    )


    experimental_dataset_id <-
      economic_result$
        experimental_dataset_id


    environment_metadata <-
      extract_bayesian_performance_environment(

        all_simulated_data =
          all_simulated_data,

        experimental_dataset_id =
          experimental_dataset_id
      )


    decision_surface <-
      economic_result$
        decision_surface


    decision_surface %>%

      dplyr::mutate(

        true_economic_margin =
          true_gross_vra_benefit -
          required_gross_benefit,

        absolute_true_economic_margin =
          abs(
            true_economic_margin
          ),

        true_vra =
          true_economic_margin >
          0,

        posterior_support =
          probability_net_benefit_exceeds_merb,

        loo_reliability =
          economic_result$
            loo_reliability,

        overall_economic_validation_pass =
          economic_result$
            overall_economic_validation_pass
      ) %>%

      dplyr::select(
        -dplyr::any_of(
          c(
            "eonr_gap",
            "quadratic_coefficient",
            "residual_sd"
          )
        )
      ) %>%

      dplyr::mutate(

        eonr_gap =
          environment_metadata$
            eonr_gap,

        quadratic_coefficient =
          environment_metadata$
            quadratic_coefficient,

        residual_sd =
          environment_metadata$
            residual_sd
      )
  }


# ------------------------------------------------------------
# 7. Reclassify decisions at one probability threshold
# ------------------------------------------------------------

classify_bayesian_decisions_at_threshold <-
  function(
    standardized_decisions,
    probability_threshold
  ) {

    if (
      length(
        probability_threshold
      ) != 1 ||
      !is.finite(
        probability_threshold
      ) ||
      probability_threshold <= 0 ||
      probability_threshold > 1
    ) {

      stop(
        "Probability threshold must be a finite scalar in (0, 1]."
      )
    }


    standardized_decisions %>%

      dplyr::mutate(

        probability_threshold =
          probability_threshold,

        recommend_vra =
          posterior_support >=
          probability_threshold,

        decision_correct =
          recommend_vra ==
          true_vra,

        decision_class =
          dplyr::case_when(

            true_vra &
            recommend_vra ~
              "True positive",

            !true_vra &
            !recommend_vra ~
              "True negative",

            !true_vra &
            recommend_vra ~
              "False positive",

            true_vra &
            !recommend_vra ~
              "False negative",

            TRUE ~
              "Unclassified"
          )
      )
  }


# ------------------------------------------------------------
# 8. Evaluate all probability thresholds
# ------------------------------------------------------------

create_bayesian_threshold_decision_surface <-
  function(
    standardized_decisions,
    probability_threshold_values =
      bayesian_probability_threshold_values
  ) {

    threshold_results <-
      lapply(

        probability_threshold_values,

        function(
          current_threshold
        ) {

          classify_bayesian_decisions_at_threshold(

            standardized_decisions =
              standardized_decisions,

            probability_threshold =
              current_threshold
          )
        }
      )


    dplyr::bind_rows(
      threshold_results
    )
  }


# ------------------------------------------------------------
# 9. Safe performance-rate helper
# ------------------------------------------------------------

safe_rate <-
  function(
    numerator,
    denominator
  ) {

    if (
      denominator <= 0
    ) {

      return(
        NA_real_
      )
    }


    numerator /
      denominator
  }


# ------------------------------------------------------------
# 10. Summarise classification performance
# ------------------------------------------------------------

summarise_bayesian_classification_performance <-
  function(
    classified_decisions
  ) {

    n_total <-
      nrow(
        classified_decisions
      )


    n_true_vra <-
      sum(
        classified_decisions$
          true_vra
      )


    n_true_no_vra <-
      sum(
        !classified_decisions$
          true_vra
      )


    n_tp <-
      sum(
        classified_decisions$
          decision_class ==
          "True positive"
      )


    n_tn <-
      sum(
        classified_decisions$
          decision_class ==
          "True negative"
      )


    n_fp <-
      sum(
        classified_decisions$
          decision_class ==
          "False positive"
      )


    n_fn <-
      sum(
        classified_decisions$
          decision_class ==
          "False negative"
      )


    sensitivity <-
      safe_rate(
        n_tp,
        n_true_vra
      )


    specificity <-
      safe_rate(
        n_tn,
        n_true_no_vra
      )


    false_positive_rate <-
      safe_rate(
        n_fp,
        n_true_no_vra
      )


    false_negative_rate <-
      safe_rate(
        n_fn,
        n_true_vra
      )


    positive_predictive_value <-
      safe_rate(
        n_tp,
        n_tp +
          n_fp
      )


    negative_predictive_value <-
      safe_rate(
        n_tn,
        n_tn +
          n_fn
      )


    balanced_accuracy <-
      if (
        is.finite(
          sensitivity
        ) &&
        is.finite(
          specificity
        )
      ) {

        mean(
          c(
            sensitivity,
            specificity
          )
        )

      } else {

        NA_real_
      }


    tibble::tibble(

      n_decisions =
        n_total,

      n_true_vra =
        n_true_vra,

      n_true_no_vra =
        n_true_no_vra,

      n_true_positive =
        n_tp,

      n_true_negative =
        n_tn,

      n_false_positive =
        n_fp,

      n_false_negative =
        n_fn,

      true_vra_rate =
        mean(
          classified_decisions$
            true_vra
        ),

      recommended_vra_rate =
        mean(
          classified_decisions$
            recommend_vra
        ),

      accuracy =
        mean(
          classified_decisions$
            decision_correct
        ),

      sensitivity =
        sensitivity,

      specificity =
        specificity,

      false_positive_rate =
        false_positive_rate,

      false_negative_rate =
        false_negative_rate,

      positive_predictive_value =
        positive_predictive_value,

      negative_predictive_value =
        negative_predictive_value,

      balanced_accuracy =
        balanced_accuracy,

      mean_posterior_support =
        mean(
          classified_decisions$
            posterior_support
        )
    )
  }


# ------------------------------------------------------------
# Stable grouped performance assembly
#
# Uses explicit group keys and row indices instead of
# group_modify(). This keeps grouping keys separate from the
# fixed classification-summary schema and verifies that every
# group produces exactly one summary row.
# ------------------------------------------------------------

summarise_bayesian_grouped_performance <- function(grouped_decisions) {
  if (!inherits(grouped_decisions, "grouped_df")) {
    stop("Grouped performance input must be a grouped tibble.")
  }

  group_keys_table <- dplyr::group_keys(grouped_decisions)
  group_indices <- dplyr::group_rows(grouped_decisions)
  ungrouped_decisions <- dplyr::ungroup(grouped_decisions)

  if (length(group_indices) != nrow(group_keys_table)) {
    stop("Grouped performance keys and group indices are inconsistent.")
  }

  summaries <- lapply(seq_along(group_indices), function(i) {
    group_summary <- summarise_bayesian_classification_performance(
      ungrouped_decisions[group_indices[[i]], , drop = FALSE]
    )
    if (!is.data.frame(group_summary) || nrow(group_summary) != 1L) {
      stop(paste0("Classification summary must contain one row for group ", i, "."))
    }
    if (anyDuplicated(names(group_summary))) {
      stop("Classification summary contains duplicate column names.")
    }
    group_summary
  })

  if (length(summaries) == 0L) {
    stop("Cannot summarise an empty set of decision groups.")
  }

  summary_table <- dplyr::bind_rows(summaries)
  if (nrow(summary_table) != nrow(group_keys_table)) {
    stop("Grouped performance summary row count does not match group keys.")
  }
  overlapping_columns <- intersect(names(group_keys_table), names(summary_table))
  if (length(overlapping_columns) > 0L) {
    stop(paste0("Grouped performance key/summary column overlap: ",
                paste(overlapping_columns, collapse = ", ")))
  }
  dplyr::bind_cols(group_keys_table, summary_table)
}


# ------------------------------------------------------------
# 11. Performance by probability threshold
# ------------------------------------------------------------

summarise_bayesian_performance_by_threshold <-
  function(
    threshold_decision_surface
  ) {

    threshold_decision_surface %>%

      dplyr::group_by(
        probability_threshold
      ) %>%

      summarise_bayesian_grouped_performance()
  }


# ------------------------------------------------------------
# 11a. Performance by nitrogen-price scenario
# ------------------------------------------------------------

summarise_bayesian_performance_by_nitrogen_price <-
  function(classified_decisions) {
    classified_decisions %>%
      dplyr::group_by(nitrogen_price) %>%
      summarise_bayesian_grouped_performance()
  }


summarise_bayesian_performance_by_price_and_threshold <-
  function(threshold_decision_surface) {
    threshold_decision_surface %>%
      dplyr::group_by(nitrogen_price, probability_threshold) %>%
      summarise_bayesian_grouped_performance()
  }


# ------------------------------------------------------------
# 12. True-margin bands
#
# Negative:
#   VRA is truly not economically justified.
#
# Positive:
#   VRA is truly economically justified.
#
# ------------------------------------------------------------

create_true_margin_band <-
  function(
    true_economic_margin
  ) {

    cut(
      true_economic_margin,

      breaks =
        c(
          -Inf,
          -20,
          -10,
          -5,
          0,
          5,
          10,
          20,
          Inf
        ),

      labels =
        c(
          "<= -20",
          "-20 to -10",
          "-10 to -5",
          "-5 to 0",
          "0 to 5",
          "5 to 10",
          "10 to 20",
          "> 20"
        ),

      right =
        TRUE,

      include.lowest =
        TRUE
    )
  }


# ------------------------------------------------------------
# 13. Performance by true economic margin
# ------------------------------------------------------------

summarise_bayesian_performance_by_true_margin <-
  function(
    classified_decisions
  ) {

    classified_decisions %>%

      dplyr::mutate(

        true_margin_band =
          create_true_margin_band(
            true_economic_margin
          )
      ) %>%

      dplyr::group_by(
        true_margin_band
      ) %>%

      dplyr::summarise(

        n_decisions =
          dplyr::n(),

        mean_true_margin =
          mean(
            true_economic_margin
          ),

        true_vra_rate =
          mean(
            true_vra
          ),

        recommended_vra_rate =
          mean(
            recommend_vra
          ),

        accuracy =
          mean(
            decision_correct
          ),

        false_positive_rate =
          if (
            any(
              !true_vra
            )
          ) {

            mean(
              recommend_vra[
                !true_vra
              ]
            )

          } else {

            NA_real_
          },

        false_negative_rate =
          if (
            any(
              true_vra
            )
          ) {

            mean(
              !recommend_vra[
                true_vra
              ]
            )

          } else {

            NA_real_
          },

        mean_posterior_support =
          mean(
            posterior_support
          ),

        .groups =
          "drop"
      )
  }


# ------------------------------------------------------------
# 14. False-negative diagnostic
# ------------------------------------------------------------

summarise_bayesian_false_negatives <-
  function(
    classified_decisions
  ) {

    false_negatives <-
      classified_decisions %>%

      dplyr::filter(
        decision_class ==
          "False negative"
      )


    if (
      nrow(
        false_negatives
      ) == 0
    ) {

      return(
        tibble::tibble(

          n_false_negatives =
            0L,

          minimum_true_margin =
            NA_real_,

          q25_true_margin =
            NA_real_,

          median_true_margin =
            NA_real_,

          mean_true_margin =
            NA_real_,

          q75_true_margin =
            NA_real_,

          maximum_true_margin =
            NA_real_,

          mean_posterior_support =
            NA_real_
        )
      )
    }


    tibble::tibble(

      n_false_negatives =
        nrow(
          false_negatives
        ),

      minimum_true_margin =
        min(
          false_negatives$
            true_economic_margin
        ),

      q25_true_margin =
        stats::quantile(
          false_negatives$
            true_economic_margin,
          0.25,
          names =
            FALSE
        ),

      median_true_margin =
        median(
          false_negatives$
            true_economic_margin
        ),

      mean_true_margin =
        mean(
          false_negatives$
            true_economic_margin
        ),

      q75_true_margin =
        stats::quantile(
          false_negatives$
            true_economic_margin,
          0.75,
          names =
            FALSE
        ),

      maximum_true_margin =
        max(
          false_negatives$
            true_economic_margin
        ),

      mean_posterior_support =
        mean(
          false_negatives$
            posterior_support
        )
    )
  }


# ------------------------------------------------------------
# 15. False-positive diagnostic
# ------------------------------------------------------------

summarise_bayesian_false_positives <-
  function(
    classified_decisions
  ) {

    false_positives <-
      classified_decisions %>%

      dplyr::filter(
        decision_class ==
          "False positive"
      )


    if (
      nrow(
        false_positives
      ) == 0
    ) {

      return(
        tibble::tibble(

          n_false_positives =
            0L,

          minimum_true_margin =
            NA_real_,

          q25_true_margin =
            NA_real_,

          median_true_margin =
            NA_real_,

          mean_true_margin =
            NA_real_,

          q75_true_margin =
            NA_real_,

          maximum_true_margin =
            NA_real_,

          mean_posterior_support =
            NA_real_
        )
      )
    }


    tibble::tibble(

      n_false_positives =
        nrow(
          false_positives
        ),

      minimum_true_margin =
        min(
          false_positives$
            true_economic_margin
        ),

      q25_true_margin =
        stats::quantile(
          false_positives$
            true_economic_margin,
          0.25,
          names =
            FALSE
        ),

      median_true_margin =
        median(
          false_positives$
            true_economic_margin
        ),

      mean_true_margin =
        mean(
          false_positives$
            true_economic_margin
        ),

      q75_true_margin =
        stats::quantile(
          false_positives$
            true_economic_margin,
          0.75,
          names =
            FALSE
        ),

      maximum_true_margin =
        max(
          false_positives$
            true_economic_margin
        ),

      mean_posterior_support =
        mean(
          false_positives$
            posterior_support
        )
    )
  }


# ------------------------------------------------------------
# 16. Performance by VRA cost
# ------------------------------------------------------------

summarise_bayesian_performance_by_vra_cost <-
  function(
    classified_decisions
  ) {

    classified_decisions %>%

      dplyr::group_by(
        vra_extra_cost
      ) %>%

      summarise_bayesian_grouped_performance()
  }


# ------------------------------------------------------------
# 17. Performance by MERB
# ------------------------------------------------------------

summarise_bayesian_performance_by_merb <-
  function(
    classified_decisions
  ) {

    classified_decisions %>%

      dplyr::group_by(
        merb
      ) %>%

      summarise_bayesian_grouped_performance()
  }


# ------------------------------------------------------------
# 18. Performance by replication
#
# Most useful after several datasets have been combined.
# ------------------------------------------------------------

summarise_bayesian_performance_by_replication <-
  function(
    classified_decisions
  ) {

    classified_decisions %>%

      dplyr::group_by(
        study_component,
        replicates_per_rate
      ) %>%

      summarise_bayesian_grouped_performance()
  }


# ------------------------------------------------------------
# 19. Performance by LOO reliability
# ------------------------------------------------------------

summarise_bayesian_performance_by_loo_reliability <-
  function(
    classified_decisions
  ) {

    classified_decisions %>%

      dplyr::group_by(
        loo_reliability
      ) %>%

      summarise_bayesian_grouped_performance()
  }


# ------------------------------------------------------------
# 20. Threshold trade-off table
#
# This is central to:
#
#   "How does the evidential threshold change the risk of
#    false adoption versus missed opportunities?"
#
# ------------------------------------------------------------

create_bayesian_threshold_tradeoff_table <-
  function(
    threshold_performance
  ) {

    threshold_performance %>%

      dplyr::select(
        probability_threshold,
        n_decisions,
        true_vra_rate,
        recommended_vra_rate,
        accuracy,
        balanced_accuracy,
        sensitivity,
        specificity,
        false_positive_rate,
        false_negative_rate,
        positive_predictive_value,
        negative_predictive_value
      )
  }


# ------------------------------------------------------------
# Permanent stage-aware error reporting
# ------------------------------------------------------------

bayesian_performance_stage <- function(stage, expression) {
  tryCatch(
    force(expression),
    error = function(e) {
      stop(paste0("Module 05 [", stage, "]: ", conditionMessage(e)),
           call. = FALSE)
    }
  )
}


# ------------------------------------------------------------
# 21. Run Module 5 for one economic result
# ------------------------------------------------------------

run_bayesian_decision_performance <-
  function(
    economic_result,
    all_simulated_data,
    probability_threshold_values =
      bayesian_probability_threshold_values
  ) {

    experimental_dataset_id <-
      economic_result$
        experimental_dataset_id


    cat(
      "\n============================================================\n"
    )

    cat(
      "Bayesian decision-performance analysis:",
      experimental_dataset_id,
      "\n"
    )

    cat(
      "============================================================\n"
    )


    # --------------------------------------------------------
    # Standardized base surface
    # --------------------------------------------------------

    standardized_decisions <-
      bayesian_performance_stage("standardization", standardize_bayesian_decision_surface(

        economic_result =
          economic_result,

        all_simulated_data =
          all_simulated_data
      ))


    # --------------------------------------------------------
    # Production-threshold classification
    # --------------------------------------------------------

    production_decisions <-
      classify_bayesian_decisions_at_threshold(

        standardized_decisions =
          standardized_decisions,

        probability_threshold =
          decision_probability_threshold
      )


    overall_performance <-
      bayesian_performance_stage("overall classification", summarise_bayesian_classification_performance(
        production_decisions
      )) %>%

      dplyr::mutate(

        experimental_dataset_id =
          experimental_dataset_id,

        probability_threshold =
          decision_probability_threshold,

        .before =
          1
      )


    performance_by_nitrogen_price <-
      bayesian_performance_stage("nitrogen-price summary", summarise_bayesian_performance_by_nitrogen_price(
        production_decisions
      ))


    # --------------------------------------------------------
    # True-margin performance
    # --------------------------------------------------------

    performance_by_true_margin <-
      bayesian_performance_stage("true-margin summary", summarise_bayesian_performance_by_true_margin(
        production_decisions
      ))


    # --------------------------------------------------------
    # False-positive / false-negative diagnostics
    # --------------------------------------------------------

    false_negative_summary <-
      bayesian_performance_stage("false-negative summary", summarise_bayesian_false_negatives(
        production_decisions
      ))


    false_positive_summary <-
      bayesian_performance_stage("false-positive summary", summarise_bayesian_false_positives(
        production_decisions
      ))


    # --------------------------------------------------------
    # Economic-threshold dimensions
    # --------------------------------------------------------

    performance_by_vra_cost <-
      bayesian_performance_stage("VRA-cost summary", summarise_bayesian_performance_by_vra_cost(
        production_decisions
      ))


    performance_by_merb <-
      bayesian_performance_stage("MERB summary", summarise_bayesian_performance_by_merb(
        production_decisions
      ))


    # --------------------------------------------------------
    # Probability-threshold sensitivity
    # --------------------------------------------------------

    threshold_decision_surface <-
      bayesian_performance_stage("threshold surface", create_bayesian_threshold_decision_surface(

        standardized_decisions =
          standardized_decisions,

        probability_threshold_values =
          probability_threshold_values
      ))


    performance_by_threshold <-
      bayesian_performance_stage("threshold summary", summarise_bayesian_performance_by_threshold(
        threshold_decision_surface
      ))


    threshold_tradeoff <-
      bayesian_performance_stage("threshold tradeoff", create_bayesian_threshold_tradeoff_table(
        performance_by_threshold
      ))


    performance_by_price_and_threshold <-
      bayesian_performance_stage("price-by-threshold summary", summarise_bayesian_performance_by_price_and_threshold(
        threshold_decision_surface
      ))


    # --------------------------------------------------------
    # Validation
    # --------------------------------------------------------

    expected_decisions_per_threshold <-
      nrow(
        standardized_decisions
      )


    threshold_surface_valid <-
      nrow(
        threshold_decision_surface
      ) ==
      expected_decisions_per_threshold *
      length(
        probability_threshold_values
      )


    probability_values_valid <-
      all(
        standardized_decisions$
          posterior_support >=
          0 &
        standardized_decisions$
          posterior_support <=
          1
      )


    expected_price_values <- as.numeric(bayesian_nitrogen_price_values)
    price_grid_valid <-
      length(expected_price_values) > 0L &&
      !anyDuplicated(expected_price_values) &&
      nrow(standardized_decisions) ==
        length(expected_price_values) * length(vra_cost_values) *
        length(merb_values) &&
      setequal(unique(standardized_decisions$nitrogen_price),
               expected_price_values) &&
      all(vapply(split(standardized_decisions,
                       standardized_decisions$nitrogen_price),
                 nrow, integer(1)) ==
          length(vra_cost_values) * length(merb_values))


    truth_consistency_valid <-
      all(
        standardized_decisions$
          true_vra ==
        (
          standardized_decisions$
            true_economic_margin >
          0
        )
      )


    overall_validation_pass <-
      threshold_surface_valid &&
      probability_values_valid &&
      truth_consistency_valid &&
      price_grid_valid


    validation <-
      tibble::tibble(

        experimental_dataset_id =
          experimental_dataset_id,

        n_base_decisions =
          expected_decisions_per_threshold,

        n_probability_thresholds =
          length(
            probability_threshold_values
          ),

        expected_threshold_rows =
          expected_decisions_per_threshold *
          length(
            probability_threshold_values
          ),

        actual_threshold_rows =
          nrow(
            threshold_decision_surface
          ),

        threshold_surface_valid =
          threshold_surface_valid,

        probability_values_valid =
          probability_values_valid,

        truth_consistency_valid =
          truth_consistency_valid,

        price_grid_valid =
          price_grid_valid,

        overall_validation_pass =
          overall_validation_pass
      )


    # --------------------------------------------------------
    # Result object
    # --------------------------------------------------------

    list(

      experimental_dataset_id =
        experimental_dataset_id,

      probability_threshold_values =
        probability_threshold_values,

      standardized_decisions =
        standardized_decisions,

      production_decisions =
        production_decisions,

      overall_performance =
        overall_performance,

      performance_by_nitrogen_price =
        performance_by_nitrogen_price,

      performance_by_price_and_threshold =
        performance_by_price_and_threshold,

      performance_by_true_margin =
        performance_by_true_margin,

      false_negative_summary =
        false_negative_summary,

      false_positive_summary =
        false_positive_summary,

      performance_by_vra_cost =
        performance_by_vra_cost,

      performance_by_merb =
        performance_by_merb,

      threshold_decision_surface =
        threshold_decision_surface,

      performance_by_threshold =
        performance_by_threshold,

      threshold_tradeoff =
        threshold_tradeoff,

      validation =
        validation,

      overall_validation_pass =
        overall_validation_pass
    )
  }


# ------------------------------------------------------------
# 22. Combine multiple Module 5 results
#
# Aggregates completed dataset-level performance results.
# ------------------------------------------------------------

combine_bayesian_decision_performance_results <-
  function(
    performance_results
  ) {

    if (
      length(
        performance_results
      ) < 1
    ) {

      stop(
        "No performance results supplied."
      )
    }


    combined_production_decisions <-
      dplyr::bind_rows(

        lapply(
          performance_results,
          function(x) {
            x$production_decisions
          }
        )
      )


    combined_threshold_decisions <-
      dplyr::bind_rows(

        lapply(
          performance_results,
          function(x) {
            x$threshold_decision_surface
          }
        )
      )


    combined_validation <-
      dplyr::bind_rows(

        lapply(
          performance_results,
          function(x) {
            x$validation
          }
        )
      )


    # --------------------------------------------------------
    # Aggregate performance
    # --------------------------------------------------------

    overall_performance <-
      summarise_bayesian_classification_performance(
        combined_production_decisions
      )


    performance_by_nitrogen_price <-
      summarise_bayesian_performance_by_nitrogen_price(
        combined_production_decisions
      )


    performance_by_replication <-
      summarise_bayesian_performance_by_replication(
        combined_production_decisions
      )


    performance_by_vra_cost <-
      summarise_bayesian_performance_by_vra_cost(
        combined_production_decisions
      )


    performance_by_merb <-
      summarise_bayesian_performance_by_merb(
        combined_production_decisions
      )


    performance_by_true_margin <-
      summarise_bayesian_performance_by_true_margin(
        combined_production_decisions
      )


    performance_by_loo_reliability <-
      summarise_bayesian_performance_by_loo_reliability(
        combined_production_decisions
      )


    performance_by_threshold <-
      summarise_bayesian_performance_by_threshold(
        combined_threshold_decisions
      )


    threshold_tradeoff <-
      create_bayesian_threshold_tradeoff_table(
        performance_by_threshold
      )


    performance_by_price_and_threshold <-
      summarise_bayesian_performance_by_price_and_threshold(
        combined_threshold_decisions
      )


    false_negative_summary <-
      summarise_bayesian_false_negatives(
        combined_production_decisions
      )


    false_positive_summary <-
      summarise_bayesian_false_positives(
        combined_production_decisions
      )


    # --------------------------------------------------------
    # Replication x true-margin interaction
    # --------------------------------------------------------

    performance_by_replication_and_margin <-
      combined_production_decisions %>%

      dplyr::mutate(

        true_margin_band =
          create_true_margin_band(
            true_economic_margin
          )
      ) %>%

      dplyr::group_by(
        replicates_per_rate,
        true_margin_band
      ) %>%

      dplyr::summarise(

        n_decisions =
          dplyr::n(),

        accuracy =
          mean(
            decision_correct
          ),

        false_positive_rate =
          if (
            any(
              !true_vra
            )
          ) {

            mean(
              recommend_vra[
                !true_vra
              ]
            )

          } else {

            NA_real_
          },

        false_negative_rate =
          if (
            any(
              true_vra
            )
          ) {

            mean(
              !recommend_vra[
                true_vra
              ]
            )

          } else {

            NA_real_
          },

        mean_posterior_support =
          mean(
            posterior_support
          ),

        .groups =
          "drop"
      )


    # --------------------------------------------------------
    # Environment-level summaries
    # --------------------------------------------------------

    performance_by_environment <-
      combined_production_decisions %>%

      dplyr::group_by(
        study_component,
        environment_id,
        eonr_gap,
        quadratic_coefficient,
        residual_sd
      ) %>%

      summarise_bayesian_grouped_performance()


    # --------------------------------------------------------
    # Validation
    # --------------------------------------------------------

    all_datasets_valid <-
      all(
        combined_validation$
          overall_validation_pass
      )


    list(

      production_decisions =
        combined_production_decisions,

      threshold_decision_surface =
        combined_threshold_decisions,

      overall_performance =
        overall_performance,

      performance_by_nitrogen_price =
        performance_by_nitrogen_price,

      performance_by_price_and_threshold =
        performance_by_price_and_threshold,

      performance_by_replication =
        performance_by_replication,

      performance_by_vra_cost =
        performance_by_vra_cost,

      performance_by_merb =
        performance_by_merb,

      performance_by_true_margin =
        performance_by_true_margin,

      performance_by_replication_and_margin =
        performance_by_replication_and_margin,

      performance_by_environment =
        performance_by_environment,

      performance_by_loo_reliability =
        performance_by_loo_reliability,

      performance_by_threshold =
        performance_by_threshold,

      threshold_tradeoff =
        threshold_tradeoff,

      false_negative_summary =
        false_negative_summary,

      false_positive_summary =
        false_positive_summary,

      validation =
        combined_validation,

      all_datasets_valid =
        all_datasets_valid
    )
  }


# ------------------------------------------------------------
# 23. Compact Module 5 summary
# ------------------------------------------------------------

summarise_bayesian_decision_analysis <-
  function(
    performance_result
  ) {

    performance_result$
      overall_performance
  }


# ------------------------------------------------------------
# 24. Save Module 5 result
# ------------------------------------------------------------

save_bayesian_decision_performance <-
  function(
    performance_result,
    output_file
  ) {

    output_directory <-
      dirname(
        output_file
      )


    dir.create(
      output_directory,
      recursive =
        TRUE,
      showWarnings =
        FALSE
    )


    saveRDS(
      performance_result,
      output_file
    )


    invisible(
      output_file
    )
  }


# ------------------------------------------------------------
# 25. Module completion
# ------------------------------------------------------------

cat(
  "\n============================================================\n"
)

cat(
  "Bayesian Module 5 functions loaded.\n"
)

cat(
  "============================================================\n"
)

cat(
  "Available interfaces:\n"
)

cat(
  "  standardize_bayesian_decision_surface()\n"
)

cat(
  "  classify_bayesian_decisions_at_threshold()\n"
)

cat(
  "  create_bayesian_threshold_decision_surface()\n"
)

cat(
  "  run_bayesian_decision_performance()\n"
)

cat(
  "  combine_bayesian_decision_performance_results()\n"
)

cat(
  "  summarise_bayesian_decision_analysis()\n"
)

cat(
  "  save_bayesian_decision_performance()\n"
)

cat(
  "============================================================\n\n"
)