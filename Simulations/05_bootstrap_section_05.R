# ============================================================
# 05_bootstrap_section_05.R
#
# PROBABILISTIC ECONOMIC DECISION SURFACE
# ============================================================
#
# Converts bootstrap distributions of gross VRA benefit into
# probabilistic management decisions across:
#
#   - nitrogen-price scenarios,
#   - incremental VRA implementation costs, and
#   - minimum economically relevant benefits (MERB).
#
# Decision rule:
#
#   Recommend VRA when
#
#   P(gross VRA benefit - VRA implementation cost > MERB)
#     >= alpha
#
# where alpha is the configured decision probability threshold.
#
# Bootstrap model fitting is not repeated for VRA-cost or MERB
# scenarios. These decision thresholds are evaluated directly
# from the bootstrap gross-benefit distribution estimated at
# each nitrogen-price scenario.
# ============================================================


# ------------------------------------------------------------
# 1. Required packages and objects
# ------------------------------------------------------------

required_packages <- c(
  "dplyr",
  "tidyr",
  "purrr",
  "tibble"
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
    paste0(
      "Required packages are not installed: ",
      paste(
        missing_packages,
        collapse = ", "
      )
    )
  )
}

invisible(
  lapply(
    required_packages,
    library,
    character.only = TRUE
  )
)


required_objects <- c(
  "true_economic_surface",
  "vra_cost_values",
  "merb_values",
  "nitrogen_price_values",
  "decision_probability_threshold",
  "bootstrap_lower_probability",
  "bootstrap_upper_probability"
)

missing_objects <- required_objects[
  !vapply(
    required_objects,
    exists,
    logical(1),
    inherits = TRUE
  )
]

if (length(missing_objects) > 0L) {
  stop(
    paste0(
      "Required objects are missing: ",
      paste(
        missing_objects,
        collapse = ", "
      ),
      ". Source the configuration, Modules 01-04, and ",
      "Bootstrap Sections 01-04 first."
    )
  )
}


# ------------------------------------------------------------
# 2. Economic decision grid
# ------------------------------------------------------------

validate_economic_decision_grid <- function(
    vra_cost_values_input,
    merb_values_input
) {

  if (
    !is.numeric(vra_cost_values_input) ||
      length(vra_cost_values_input) < 1L ||
      anyNA(vra_cost_values_input) ||
      !all(is.finite(vra_cost_values_input)) ||
      any(vra_cost_values_input < 0)
  ) {
    stop(
      paste0(
        "vra_cost_values must contain one or more ",
        "finite non-negative numeric values."
      )
    )
  }


  if (
    !is.numeric(merb_values_input) ||
      length(merb_values_input) < 1L ||
      anyNA(merb_values_input) ||
      !all(is.finite(merb_values_input)) ||
      any(merb_values_input < 0)
  ) {
    stop(
      paste0(
        "merb_values must contain one or more ",
        "finite non-negative numeric values."
      )
    )
  }


  crossing(
    vra_extra_cost =
      sort(
        unique(
          as.numeric(
            vra_cost_values_input
          )
        )
      ),

    merb =
      sort(
        unique(
          as.numeric(
            merb_values_input
          )
        )
      )
  ) %>%

    mutate(
      required_gross_benefit =
        vra_extra_cost +
        merb
    )
}


bootstrap_economic_grid <-
  validate_economic_decision_grid(
    vra_cost_values_input =
      vra_cost_values,

    merb_values_input =
      merb_values
  )


# ------------------------------------------------------------
# 3. Probability threshold
# ------------------------------------------------------------

validate_decision_probability_threshold <- function(
    probability_threshold
) {

  if (
    !is.numeric(probability_threshold) ||
      length(probability_threshold) != 1L ||
      !is.finite(probability_threshold) ||
      probability_threshold <= 0 ||
      probability_threshold > 1
  ) {
    stop(
      paste0(
        "decision_probability_threshold must ",
        "lie in (0, 1]."
      )
    )
  }


  invisible(TRUE)
}


validate_decision_probability_threshold(
  decision_probability_threshold
)


# ------------------------------------------------------------
# 4. Evaluate one dataset and one N-price scenario
# ------------------------------------------------------------

evaluate_bootstrap_economic_surface_one_price <- function(
    bootstrap_gross_benefit_results,
    economic_grid =
      bootstrap_economic_grid,
    probability_threshold =
      decision_probability_threshold,
    lower_probability =
      bootstrap_lower_probability,
    upper_probability =
      bootstrap_upper_probability
) {

  required_columns <- c(
    "experimental_dataset_id",
    "study_component",
    "environment_id",
    "replicates_per_rate",
    "simulation_repetition",
    "simulation_seed",
    "bootstrap_replicate",
    "nitrogen_price",
    "bootstrap_delta_profit"
  )


  missing_columns <- setdiff(
    required_columns,
    names(
      bootstrap_gross_benefit_results
    )
  )


  if (length(missing_columns) > 0L) {
    stop(
      paste0(
        "Bootstrap gross-benefit results are missing: ",
        paste(
          missing_columns,
          collapse = ", "
        )
      )
    )
  }


  validate_decision_probability_threshold(
    probability_threshold
  )


  identifiers <-
    bootstrap_gross_benefit_results %>%

    distinct(
      experimental_dataset_id,
      study_component,
      environment_id,
      replicates_per_rate,
      simulation_repetition,
      simulation_seed,
      nitrogen_price
    )


  if (nrow(identifiers) != 1L) {
    stop(
      paste0(
        "evaluate_bootstrap_economic_surface_one_price() ",
        "requires exactly one experimental dataset and ",
        "one nitrogen-price scenario."
      )
    )
  }


  delta_profit <-
    bootstrap_gross_benefit_results$
      bootstrap_delta_profit


  if (
    length(delta_profit) < 1L ||
      anyNA(delta_profit) ||
      !all(is.finite(delta_profit))
  ) {
    stop(
      paste0(
        "The bootstrap gross-benefit distribution ",
        "contains missing or non-finite values."
      )
    )
  }


  n_successful <-
    n_distinct(
      bootstrap_gross_benefit_results$
        bootstrap_replicate
    )


  if (
    n_successful !=
      nrow(
        bootstrap_gross_benefit_results
      )
  ) {
    stop(
      paste0(
        "Each bootstrap replicate must contribute exactly ",
        "one gross-benefit value within a dataset and ",
        "nitrogen-price scenario."
      )
    )
  }


  mean_delta_profit <-
    mean(
      delta_profit
    )

  median_delta_profit <-
    median(
      delta_profit
    )

  sd_delta_profit <-
    if (length(delta_profit) > 1L) {
      sd(delta_profit)
    } else {
      NA_real_
    }

  lower_delta_profit <-
    quantile(
      delta_profit,
      probs =
        lower_probability,
      names = FALSE,
      type = 8
    )

  upper_delta_profit <-
    quantile(
      delta_profit,
      probs =
        upper_probability,
      names = FALSE,
      type = 8
    )

  probability_delta_profit_positive <-
    mean(
      delta_profit > 0
    )


  decision_surface <-
    economic_grid %>%

    mutate(
      n_successful_bootstrap =
        n_successful,

      mean_delta_profit =
        mean_delta_profit,

      median_delta_profit =
        median_delta_profit,

      sd_delta_profit =
        sd_delta_profit,

      lower_delta_profit =
        lower_delta_profit,

      upper_delta_profit =
        upper_delta_profit,

      probability_delta_profit_positive =
        probability_delta_profit_positive,

      mean_net_benefit =
        mean_delta_profit -
        vra_extra_cost,

      median_net_benefit =
        median_delta_profit -
        vra_extra_cost,

      sd_net_benefit =
        sd_delta_profit,

      lower_net_benefit =
        lower_delta_profit -
        vra_extra_cost,

      upper_net_benefit =
        upper_delta_profit -
        vra_extra_cost,

      probability_net_benefit_positive =
        map_dbl(
          vra_extra_cost,
          function(cost_value) {
            mean(
              delta_profit >
                cost_value
            )
          }
        ),

      probability_net_benefit_exceeds_merb =
        map_dbl(
          required_gross_benefit,
          function(required_benefit) {
            mean(
              delta_profit >
                required_benefit
            )
          }
        ),

      decision_probability_threshold =
        probability_threshold,

      probabilistic_support_for_vra =
        probability_net_benefit_exceeds_merb >=
        probability_threshold,

      probabilistic_recommendation =
        if_else(
          probabilistic_support_for_vra,
          "VRA",
          "Uniform"
        ),

      recommendation_strength =
        case_when(
          probability_net_benefit_exceeds_merb >=
            0.95 ~
            "Very strong support for VRA",

          probability_net_benefit_exceeds_merb >=
            probability_threshold ~
            "Sufficient support for VRA",

          probability_net_benefit_exceeds_merb >
            (1 - probability_threshold) ~
            "Decision remains uncertain",

          TRUE ~
            "Strong support for uniform management"
        ),

      interval_entirely_above_merb =
        lower_net_benefit >
        merb,

      interval_entirely_below_merb =
        upper_net_benefit <=
        merb
    )


  bind_cols(
    identifiers[
      rep(
        1L,
        nrow(
          decision_surface
        )
      ),
    ],

    decision_surface
  ) %>%

    relocate(
      experimental_dataset_id,
      study_component,
      environment_id,
      replicates_per_rate,
      simulation_repetition,
      simulation_seed,
      nitrogen_price,
      vra_extra_cost,
      merb,
      required_gross_benefit
    )
}


# ------------------------------------------------------------
# 5. Evaluate all datasets and N-price scenarios
# ------------------------------------------------------------

evaluate_bootstrap_economic_surface <- function(
    bootstrap_gross_benefit_results,
    economic_grid =
      bootstrap_economic_grid,
    probability_threshold =
      decision_probability_threshold
) {

  required_columns <- c(
    "experimental_dataset_id",
    "nitrogen_price"
  )


  missing_columns <- setdiff(
    required_columns,
    names(
      bootstrap_gross_benefit_results
    )
  )


  if (length(missing_columns) > 0L) {
    stop(
      paste0(
        "bootstrap_gross_benefit_results must contain: ",
        paste(
          missing_columns,
          collapse = ", "
        )
      )
    )
  }


  bootstrap_gross_benefit_results %>%

    group_by(
      experimental_dataset_id,
      nitrogen_price
    ) %>%

    group_split() %>%

    map_dfr(
      evaluate_bootstrap_economic_surface_one_price,
      economic_grid =
        economic_grid,
      probability_threshold =
        probability_threshold
    )
}


# ------------------------------------------------------------
# 6. Standardize the true economic benchmark
# ------------------------------------------------------------

create_true_decision_benchmark <- function(
    benchmark_source =
      true_economic_surface
) {

  required_columns <- c(
    "study_component",
    "environment_id",
    "nitrogen_price",
    "vra_extra_cost",
    "merb",
    "true_delta_profit",
    "true_net_benefit",
    "true_margin_over_merb",
    "true_vra_decision",
    "true_decision"
  )


  missing_columns <- setdiff(
    required_columns,
    names(
      benchmark_source
    )
  )


  if (length(missing_columns) > 0L) {
    stop(
      paste0(
        "The true economic benchmark is missing: ",
        paste(
          missing_columns,
          collapse = ", "
        )
      )
    )
  }


  benchmark_table <-
    benchmark_source %>%

    transmute(
      study_component,
      environment_id,
      nitrogen_price,
      vra_extra_cost,
      merb,
      true_delta_profit,
      true_net_benefit,
      true_margin_over_merb,

      true_exceeds_merb =
        true_vra_decision,

      true_recommendation =
        true_decision
    )


  duplicate_check <-
    benchmark_table %>%

    count(
      study_component,
      environment_id,
      nitrogen_price,
      vra_extra_cost,
      merb,
      name = "n"
    ) %>%

    filter(
      n > 1L
    )


  if (nrow(duplicate_check) > 0L) {
    stop(
      paste0(
        "The standardized true economic benchmark contains ",
        "duplicated environment x nitrogen-price x cost x ",
        "MERB rows."
      )
    )
  }


  benchmark_table
}


true_decision_benchmark <-
  create_true_decision_benchmark()


# ------------------------------------------------------------
# 7. Attach truth and classify probabilistic decisions
# ------------------------------------------------------------

validate_probabilistic_recommendations <- function(
    probabilistic_results,
    benchmark_source =
      true_decision_benchmark
) {

  required_columns <- c(
    "experimental_dataset_id",
    "study_component",
    "environment_id",
    "replicates_per_rate",
    "simulation_repetition",
    "nitrogen_price",
    "vra_extra_cost",
    "merb",
    "mean_delta_profit",
    "mean_net_benefit",
    "probability_net_benefit_exceeds_merb",
    "probabilistic_recommendation"
  )


  missing_columns <- setdiff(
    required_columns,
    names(
      probabilistic_results
    )
  )


  if (length(missing_columns) > 0L) {
    stop(
      paste0(
        "Probabilistic results are missing: ",
        paste(
          missing_columns,
          collapse = ", "
        )
      )
    )
  }


  validated_results <-
    probabilistic_results %>%

    left_join(
      benchmark_source,

      by = c(
        "study_component",
        "environment_id",
        "nitrogen_price",
        "vra_extra_cost",
        "merb"
      )
    )


  if (
    anyNA(
      validated_results$
        true_recommendation
    )
  ) {
    stop(
      paste0(
        "At least one probabilistic result could not ",
        "be matched to the true economic benchmark."
      )
    )
  }


  validated_results %>%

    mutate(
      correct_recommendation =
        probabilistic_recommendation ==
        true_recommendation,

      decision_error_type =
        case_when(
          correct_recommendation ~
            "Correct",

          probabilistic_recommendation ==
            "VRA" &
            true_recommendation ==
            "Uniform" ~
            "False positive",

          probabilistic_recommendation ==
            "Uniform" &
            true_recommendation ==
            "VRA" ~
            "False negative",

          TRUE ~
            "Unclassified"
        ),

      false_positive =
        decision_error_type ==
        "False positive",

      false_negative =
        decision_error_type ==
        "False negative",

      delta_profit_bias =
        mean_delta_profit -
        true_delta_profit,

      absolute_delta_profit_error =
        abs(
          delta_profit_bias
        ),

      squared_delta_profit_error =
        delta_profit_bias^2,

      net_benefit_bias =
        mean_net_benefit -
        true_net_benefit,

      absolute_net_benefit_error =
        abs(
          net_benefit_bias
        ),

      squared_net_benefit_error =
        net_benefit_bias^2,

      probability_support_error =
        probability_net_benefit_exceeds_merb -
        as.numeric(
          true_exceeds_merb
        )
    )
}


# ------------------------------------------------------------
# 8. Performance across independent simulations
# ------------------------------------------------------------

summarise_probabilistic_decision_performance <- function(
    validated_results
) {

  validated_results %>%

    group_by(
      study_component,
      environment_id,
      replicates_per_rate,
      nitrogen_price,
      vra_extra_cost,
      merb,
      true_recommendation
    ) %>%

    summarise(
      n_simulation_repetitions =
        n_distinct(
          simulation_repetition
        ),

      recommendation_accuracy =
        mean(
          correct_recommendation
        ),

      false_positive_rate =
        mean(
          false_positive
        ),

      false_negative_rate =
        mean(
          false_negative
        ),

      mean_probability_support =
        mean(
          probability_net_benefit_exceeds_merb
        ),

      median_probability_support =
        median(
          probability_net_benefit_exceeds_merb
        ),

      sd_probability_support =
        if (n() > 1L) {
          sd(
            probability_net_benefit_exceeds_merb
          )
        } else {
          NA_real_
        },

      mean_delta_profit_bias =
        mean(
          delta_profit_bias
        ),

      mean_absolute_delta_profit_error =
        mean(
          absolute_delta_profit_error
        ),

      root_mean_squared_delta_profit_error =
        sqrt(
          mean(
            squared_delta_profit_error
          )
        ),

      mean_net_benefit_bias =
        mean(
          net_benefit_bias
        ),

      mean_absolute_net_benefit_error =
        mean(
          absolute_net_benefit_error
        ),

      root_mean_squared_net_benefit_error =
        sqrt(
          mean(
            squared_net_benefit_error
          )
        ),

      .groups = "drop"
    )
}


# ------------------------------------------------------------
# 9. Overall probabilistic validation metrics
# ------------------------------------------------------------

calculate_overall_probabilistic_metrics <- function(
    validated_results
) {

  n_true_vra <-
    sum(
      validated_results$
        true_recommendation ==
        "VRA"
    )

  n_true_uniform <-
    sum(
      validated_results$
        true_recommendation ==
        "Uniform"
    )


  tibble(
    n_decisions =
      nrow(
        validated_results
      ),

    n_true_vra =
      n_true_vra,

    n_true_uniform =
      n_true_uniform,

    true_vra_rate =
      n_true_vra /
      nrow(
        validated_results
      ),

    recommended_vra_rate =
      mean(
        validated_results$
          probabilistic_recommendation ==
          "VRA"
      ),

    overall_accuracy =
      mean(
        validated_results$
          correct_recommendation
      ),

    false_positive_rate_among_uniform =
      if (n_true_uniform > 0L) {
        sum(
          validated_results$
            false_positive
        ) /
          n_true_uniform
      } else {
        NA_real_
      },

    false_negative_rate_among_vra =
      if (n_true_vra > 0L) {
        sum(
          validated_results$
            false_negative
        ) /
          n_true_vra
      } else {
        NA_real_
      },

    mean_delta_profit_bias =
      mean(
        validated_results$
          delta_profit_bias
      ),

    mean_absolute_delta_profit_error =
      mean(
        validated_results$
          absolute_delta_profit_error
      ),

    root_mean_squared_delta_profit_error =
      sqrt(
        mean(
          validated_results$
            squared_delta_profit_error
        )
      ),

    mean_net_benefit_bias =
      mean(
        validated_results$
          net_benefit_bias
      ),

    mean_absolute_net_benefit_error =
      mean(
        validated_results$
          absolute_net_benefit_error
      ),

    root_mean_squared_net_benefit_error =
      sqrt(
        mean(
          validated_results$
            squared_net_benefit_error
        )
      ),

    mean_probability_support_error =
      mean(
        validated_results$
          probability_support_error
      )
  )
}


# ------------------------------------------------------------
# 10. Performance by experimental replication
# ------------------------------------------------------------

summarise_performance_by_replication <- function(
    validated_results
) {

  validated_results %>%

    group_by(
      study_component,
      replicates_per_rate
    ) %>%

    summarise(
      n_decisions =
        n(),

      true_vra_rate =
        mean(
          true_recommendation ==
            "VRA"
        ),

      recommended_vra_rate =
        mean(
          probabilistic_recommendation ==
            "VRA"
        ),

      overall_accuracy =
        mean(
          correct_recommendation
        ),

      false_positive_rate =
        if (
          any(
            true_recommendation ==
              "Uniform"
          )
        ) {
          mean(
            probabilistic_recommendation[
              true_recommendation ==
                "Uniform"
            ] ==
              "VRA"
          )
        } else {
          NA_real_
        },

      false_negative_rate =
        if (
          any(
            true_recommendation ==
              "VRA"
          )
        ) {
          mean(
            probabilistic_recommendation[
              true_recommendation ==
                "VRA"
            ] ==
              "Uniform"
          )
        } else {
          NA_real_
        },

      mean_probability_support =
        mean(
          probability_net_benefit_exceeds_merb
        ),

      mean_absolute_delta_profit_error =
        mean(
          absolute_delta_profit_error
        ),

      .groups = "drop"
    )
}


# ------------------------------------------------------------
# 11. Performance by nitrogen price
# ------------------------------------------------------------

summarise_performance_by_nitrogen_price <- function(
    validated_results
) {

  validated_results %>%

    group_by(
      study_component,
      nitrogen_price
    ) %>%

    summarise(
      n_decisions =
        n(),

      true_vra_rate =
        mean(
          true_recommendation ==
            "VRA"
        ),

      recommended_vra_rate =
        mean(
          probabilistic_recommendation ==
            "VRA"
        ),

      recommendation_accuracy =
        mean(
          correct_recommendation
        ),

      false_positive_rate =
        if (
          any(
            true_recommendation ==
              "Uniform"
          )
        ) {
          mean(
            probabilistic_recommendation[
              true_recommendation ==
                "Uniform"
            ] ==
              "VRA"
          )
        } else {
          NA_real_
        },

      false_negative_rate =
        if (
          any(
            true_recommendation ==
              "VRA"
          )
        ) {
          mean(
            probabilistic_recommendation[
              true_recommendation ==
                "VRA"
            ] ==
              "Uniform"
          )
        } else {
          NA_real_
        },

      mean_probability_support =
        mean(
          probability_net_benefit_exceeds_merb
        ),

      .groups = "drop"
    )
}


# ------------------------------------------------------------
# 12. Performance by VRA implementation cost
# ------------------------------------------------------------

summarise_performance_by_vra_cost <- function(
    validated_results
) {

  validated_results %>%

    group_by(
      study_component,
      vra_extra_cost
    ) %>%

    summarise(
      n_decisions =
        n(),

      true_vra_rate =
        mean(
          true_recommendation ==
            "VRA"
        ),

      recommended_vra_rate =
        mean(
          probabilistic_recommendation ==
            "VRA"
        ),

      recommendation_accuracy =
        mean(
          correct_recommendation
        ),

      mean_probability_support =
        mean(
          probability_net_benefit_exceeds_merb
        ),

      .groups = "drop"
    )
}


# ------------------------------------------------------------
# 13. Performance by MERB
# ------------------------------------------------------------

summarise_performance_by_merb <- function(
    validated_results
) {

  validated_results %>%

    group_by(
      study_component,
      merb
    ) %>%

    summarise(
      n_decisions =
        n(),

      true_vra_rate =
        mean(
          true_recommendation ==
            "VRA"
        ),

      recommended_vra_rate =
        mean(
          probabilistic_recommendation ==
            "VRA"
        ),

      recommendation_accuracy =
        mean(
          correct_recommendation
        ),

      mean_probability_support =
        mean(
          probability_net_benefit_exceeds_merb
        ),

      .groups = "drop"
    )
}


# ------------------------------------------------------------
# 14. Performance by true management class
# ------------------------------------------------------------

summarise_performance_by_true_class <- function(
    validated_results
) {

  validated_results %>%

    group_by(
      study_component,
      true_recommendation
    ) %>%

    summarise(
      n_decisions =
        n(),

      recommendation_accuracy =
        mean(
          correct_recommendation
        ),

      mean_probability_support_for_vra =
        mean(
          probability_net_benefit_exceeds_merb
        ),

      mean_estimated_delta_profit =
        mean(
          mean_delta_profit
        ),

      mean_true_delta_profit =
        mean(
          true_delta_profit
        ),

      mean_estimated_net_benefit =
        mean(
          mean_net_benefit
        ),

      mean_true_net_benefit =
        mean(
          true_net_benefit
        ),

      mean_delta_profit_bias =
        mean(
          delta_profit_bias
        ),

      .groups = "drop"
    )
}


# ------------------------------------------------------------
# 15. Validate Section 05 interface
# ------------------------------------------------------------

required_section_05_functions <- c(
  "validate_economic_decision_grid",
  "validate_decision_probability_threshold",
  "evaluate_bootstrap_economic_surface_one_price",
  "evaluate_bootstrap_economic_surface",
  "create_true_decision_benchmark",
  "validate_probabilistic_recommendations",
  "summarise_probabilistic_decision_performance",
  "calculate_overall_probabilistic_metrics",
  "summarise_performance_by_replication",
  "summarise_performance_by_nitrogen_price",
  "summarise_performance_by_vra_cost",
  "summarise_performance_by_merb",
  "summarise_performance_by_true_class"
)


missing_section_05_functions <-
  required_section_05_functions[
    !vapply(
      required_section_05_functions,
      exists,
      logical(1),
      inherits = TRUE
    )
  ]


if (
  length(
    missing_section_05_functions
  ) > 0L
) {
  stop(
    paste0(
      "Bootstrap Section 05 did not create: ",
      paste(
        missing_section_05_functions,
        collapse = ", "
      )
    )
  )
}


# ------------------------------------------------------------
# 16. Configuration checks
# ------------------------------------------------------------

expected_economic_grid_rows <-
  length(
    vra_cost_values
  ) *
  length(
    merb_values
  )


if (
  nrow(
    bootstrap_economic_grid
  ) !=
  expected_economic_grid_rows
) {
  stop(
    "The bootstrap economic decision grid has an unexpected size."
  )
}


expected_decision_rows_per_dataset <-
  length(
    nitrogen_price_values
  ) *
  expected_economic_grid_rows


cat(
  "\nBootstrap Section 05 loaded successfully.\n",
  "Economic thresholds per N-price scenario: ",
  expected_economic_grid_rows,
  "\n",
  "N-price scenarios: ",
  length(
    nitrogen_price_values
  ),
  "\n",
  "Decision contexts per experimental dataset: ",
  expected_decision_rows_per_dataset,
  "\n",
  sep = ""
)