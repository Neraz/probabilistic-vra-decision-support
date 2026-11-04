# ============================================================
# 05_bootstrap_section_07.R
#
# Bootstrap uncertainty analysis for the probabilistic VRA
# decision framework.
#
# SECTION 7 — BOOTSTRAP QUALITY ASSURANCE AND STABILITY
#
# Main tasks:
#   - quantify Monte Carlo uncertainty in bootstrap-derived
#     decision probabilities;
#   - assess bootstrap success and model-support quality;
#   - diagnose bootstrap failures;
#   - evaluate recommendation stability around the configured
#     probability threshold;
#   - generate decision-level and dataset-level quality flags;
#   - identify results suitable for final inference.
#
# This section must be sourced after bootstrap Sections 1-6.
# ============================================================


# ------------------------------------------------------------
# 1. Packages
# ------------------------------------------------------------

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

if (length(missing_packages) > 0) {
  stop(
    paste0(
      "Missing required package(s): ",
      paste(missing_packages, collapse = ", "),
      ". Install them before running the analysis."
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


# ------------------------------------------------------------
# 2. Check prerequisites
# ------------------------------------------------------------

required_previous_objects <- c(
  "decision_probability_threshold",
  "minimum_bootstrap_success_rate",
  "n_bootstrap",
  "bootstrap_aggregate_dir"
)

missing_previous_objects <- required_previous_objects[
  !vapply(
    required_previous_objects,
    exists,
    logical(1),
    inherits = TRUE
  )
]

if (length(missing_previous_objects) > 0) {
  stop(
    paste0(
      "The following required objects are missing: ",
      paste(missing_previous_objects, collapse = ", "),
      ". Source 00_config.R and bootstrap Sections 1-6 ",
      "before Section 7."
    )
  )
}


# ------------------------------------------------------------
# 3. Quality-control settings
# ------------------------------------------------------------

# Maximum tolerated Monte Carlo standard error for
# P(net VRA benefit > MERB).
maximum_probability_mcse <- 0.025

# Probabilities close to the decision threshold are identified
# separately because the resulting recommendation may be
# sensitive to finite bootstrap sampling.
decision_stability_margin <- 0.05

# At p = 0.5, 400 successful bootstrap draws are sufficient
# for a binomial Monte Carlo standard error of 0.025.
minimum_successful_bootstrap_replicates <- 400L

# Normal-approximation multiplier used for Monte Carlo
# probability intervals.
probability_mc_confidence_multiplier <- 1.96


# ------------------------------------------------------------
# 4. Validate quality-control settings
# ------------------------------------------------------------

stopifnot(
  is.numeric(maximum_probability_mcse),
  length(maximum_probability_mcse) == 1,
  is.finite(maximum_probability_mcse),
  maximum_probability_mcse > 0,
  maximum_probability_mcse < 0.5,

  is.numeric(decision_stability_margin),
  length(decision_stability_margin) == 1,
  is.finite(decision_stability_margin),
  decision_stability_margin >= 0,
  decision_stability_margin < 0.5,

  is.numeric(minimum_successful_bootstrap_replicates),
  length(minimum_successful_bootstrap_replicates) == 1,
  minimum_successful_bootstrap_replicates >= 1L,

  is.numeric(probability_mc_confidence_multiplier),
  length(probability_mc_confidence_multiplier) == 1,
  is.finite(probability_mc_confidence_multiplier),
  probability_mc_confidence_multiplier > 0
)


# ------------------------------------------------------------
# 5. Calculate Monte Carlo uncertainty for probabilities
# ------------------------------------------------------------

calculate_probability_mcse <- function(
    probability,
    n_successful
) {

  if (
    anyNA(probability) ||
    any(!is.finite(probability))
  ) {
    stop(
      "Probability values must be finite and non-missing."
    )
  }

  if (
    any(probability < 0 | probability > 1)
  ) {
    stop(
      "All probability values must lie between 0 and 1."
    )
  }

  if (
    anyNA(n_successful) ||
    any(!is.finite(n_successful)) ||
    any(n_successful < 1)
  ) {
    stop(
      "n_successful must contain positive finite values."
    )
  }

  sqrt(
    probability *
      (1 - probability) /
      n_successful
  )
}


# ------------------------------------------------------------
# 6. Add probability Monte Carlo diagnostics
# ------------------------------------------------------------

add_probability_monte_carlo_diagnostics <- function(
    probabilistic_results,
    confidence_multiplier =
      probability_mc_confidence_multiplier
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
    "required_gross_benefit",
    "n_successful_bootstrap",
    "probability_net_benefit_exceeds_merb",
    "decision_probability_threshold",
    "probabilistic_recommendation"
  )

  missing_columns <- setdiff(
    required_columns,
    names(probabilistic_results)
  )

  if (length(missing_columns) > 0) {
    stop(
      paste0(
        "The probabilistic result table is missing: ",
        paste(missing_columns, collapse = ", ")
      )
    )
  }

  if (
    !is.numeric(confidence_multiplier) ||
    length(confidence_multiplier) != 1 ||
    !is.finite(confidence_multiplier) ||
    confidence_multiplier <= 0
  ) {
    stop(
      "confidence_multiplier must be a positive finite number."
    )
  }

  probabilistic_results %>%
    mutate(
      probability_mcse =
        calculate_probability_mcse(
          probability =
            probability_net_benefit_exceeds_merb,
          n_successful =
            n_successful_bootstrap
        ),

      probability_mc_lower =
        pmax(
          0,
          probability_net_benefit_exceeds_merb -
            confidence_multiplier * probability_mcse
        ),

      probability_mc_upper =
        pmin(
          1,
          probability_net_benefit_exceeds_merb +
            confidence_multiplier * probability_mcse
        ),

      probability_mc_interval_crosses_threshold =
        probability_mc_lower <=
          decision_probability_threshold &
        probability_mc_upper >=
          decision_probability_threshold,

      adequate_probability_precision =
        probability_mcse <=
          maximum_probability_mcse
    )
}


# ------------------------------------------------------------
# 7. Assess recommendation stability
# ------------------------------------------------------------

classify_recommendation_stability <- function(
    probability_diagnostics,
    stability_margin =
      decision_stability_margin
) {

  if (
    !is.numeric(stability_margin) ||
    length(stability_margin) != 1 ||
    !is.finite(stability_margin) ||
    stability_margin < 0 ||
    stability_margin >= 0.5
  ) {
    stop(
      "stability_margin must lie in [0, 0.5)."
    )
  }

  probability_diagnostics %>%
    mutate(
      distance_from_probability_threshold =
        abs(
          probability_net_benefit_exceeds_merb -
            decision_probability_threshold
        ),

      recommendation_near_threshold =
        distance_from_probability_threshold <
          stability_margin,

      recommendation_stability =
        case_when(
          probability_mc_interval_crosses_threshold ~
            "Monte Carlo interval crosses threshold",

          recommendation_near_threshold ~
            "Probability close to threshold",

          probabilistic_recommendation == "VRA" ~
            "Stable support for VRA",

          TRUE ~
            "Stable support for uniform management"
        ),

      stable_probability_decision =
        !probability_mc_interval_crosses_threshold &
        !recommendation_near_threshold
    )
}


# ------------------------------------------------------------
# 8. Diagnose bootstrap failures
# ------------------------------------------------------------

summarise_bootstrap_failures <- function(
    replicate_status
) {

  required_columns <- c(
    "experimental_dataset_id",
    "study_component",
    "environment_id",
    "replicates_per_rate",
    "simulation_repetition",
    "simulation_seed",
    "bootstrap_replicate",
    "success",
    "completion_stage",
    "failure_message"
  )

  missing_columns <- setdiff(
    required_columns,
    names(replicate_status)
  )

  if (length(missing_columns) > 0) {
    stop(
      paste0(
        "The replicate-status table is missing: ",
        paste(missing_columns, collapse = ", ")
      )
    )
  }

  replicate_status %>%
    mutate(
      failure_stage =
        if_else(
          success,
          "Successful",
          completion_stage
        ),

      failure_message_clean =
        if_else(
          success,
          NA_character_,
          coalesce(
            failure_message,
            "No failure message recorded"
          )
        )
    ) %>%

    count(
      experimental_dataset_id,
      study_component,
      environment_id,
      replicates_per_rate,
      simulation_repetition,
      simulation_seed,
      failure_stage,
      failure_message_clean,
      name = "n_replicates"
    ) %>%

    group_by(
      experimental_dataset_id,
      study_component,
      environment_id,
      replicates_per_rate,
      simulation_repetition,
      simulation_seed
    ) %>%

    mutate(
      proportion_of_requested =
        n_replicates / sum(n_replicates)
    ) %>%

    ungroup()
}


# ------------------------------------------------------------
# 9. Helpers for safe summary statistics
# ------------------------------------------------------------

safe_mean <- function(x) {

  if (
    length(x) == 0 ||
    all(is.na(x))
  ) {
    return(NA_real_)
  }

  mean(
    x,
    na.rm = TRUE
  )
}


safe_min <- function(x) {

  if (
    length(x) == 0 ||
    all(is.na(x))
  ) {
    return(NA_real_)
  }

  min(
    x,
    na.rm = TRUE
  )
}


safe_max <- function(x) {

  if (
    length(x) == 0 ||
    all(is.na(x))
  ) {
    return(NA_real_)
  }

  max(
    x,
    na.rm = TRUE
  )
}


# ------------------------------------------------------------
# 10. Summarise bootstrap convergence/model-support quality
# ------------------------------------------------------------

summarise_bootstrap_convergence <- function(
    replicate_status
) {

  required_columns <- c(
    "experimental_dataset_id",
    "study_component",
    "environment_id",
    "replicates_per_rate",
    "simulation_repetition",
    "simulation_seed",
    "success",
    "n_converged_models",
    "n_eligible_models",
    "minimum_eligible_models_per_zone"
  )

  missing_columns <- setdiff(
    required_columns,
    names(replicate_status)
  )

  if (length(missing_columns) > 0) {
    stop(
      paste0(
        "The replicate-status table is missing: ",
        paste(missing_columns, collapse = ", ")
      )
    )
  }

  replicate_status %>%
    group_by(
      experimental_dataset_id,
      study_component,
      environment_id,
      replicates_per_rate,
      simulation_repetition,
      simulation_seed
    ) %>%

    summarise(
      n_bootstrap_requested =
        n(),

      n_bootstrap_successful =
        sum(success),

      bootstrap_success_rate =
        mean(success),

      mean_converged_models =
        safe_mean(n_converged_models),

      minimum_converged_models =
        safe_min(n_converged_models),

      mean_eligible_models =
        safe_mean(n_eligible_models),

      minimum_eligible_models =
        safe_min(n_eligible_models),

      mean_minimum_eligible_models_per_zone =
        safe_mean(minimum_eligible_models_per_zone),

      minimum_supported_models_per_zone =
        safe_min(minimum_eligible_models_per_zone),

      any_zone_with_single_supported_model =
        if (
          all(
            is.na(
              minimum_eligible_models_per_zone
            )
          )
        ) {
          NA
        } else {
          any(
            minimum_eligible_models_per_zone == 1,
            na.rm = TRUE
          )
        },

      .groups = "drop"
    )
}


# ------------------------------------------------------------
# 11. Create decision-level quality-control flags
# ------------------------------------------------------------

create_bootstrap_quality_flags <- function(
    probability_stability_results,
    run_summaries
) {

  required_run_columns <- c(
    "experimental_dataset_id",
    "study_component",
    "environment_id",
    "replicates_per_rate",
    "simulation_repetition",
    "simulation_seed",
    "n_bootstrap_requested",
    "n_bootstrap_successful",
    "n_bootstrap_failed",
    "bootstrap_success_rate",
    "minimum_required_success_rate",
    "accepted_success_rate"
  )

  missing_run_columns <- setdiff(
    required_run_columns,
    names(run_summaries)
  )

  if (length(missing_run_columns) > 0) {
    stop(
      paste0(
        "The run-summary table is missing: ",
        paste(missing_run_columns, collapse = ", ")
      )
    )
  }

  probability_stability_results %>%
    left_join(
      run_summaries %>%
        select(
          all_of(required_run_columns)
        ),

      by = c(
        "experimental_dataset_id",
        "study_component",
        "environment_id",
        "replicates_per_rate",
        "simulation_repetition",
        "simulation_seed"
      )
    ) %>%

    mutate(
      adequate_success_rate =
        bootstrap_success_rate >=
          minimum_bootstrap_success_rate,

      adequate_successful_replicates =
        n_bootstrap_successful >=
          minimum_successful_bootstrap_replicates,

      bootstrap_quality_status =
        case_when(
          is.na(bootstrap_success_rate) ~
            "Reject: bootstrap run information missing",

          !adequate_success_rate ~
            "Reject: excessive bootstrap failures",

          !adequate_successful_replicates ~
            "Caution: too few successful replicates",

          !adequate_probability_precision ~
            "Caution: probability Monte Carlo error is high",

          probability_mc_interval_crosses_threshold ~
            "Caution: recommendation is Monte Carlo-sensitive",

          recommendation_near_threshold ~
            "Acceptable: decision is substantively close to threshold",

          TRUE ~
            "Acceptable for inference"
        ),

      acceptable_for_final_inference =
        adequate_success_rate &
        adequate_successful_replicates &
        adequate_probability_precision &
        !probability_mc_interval_crosses_threshold
    )
}


# ------------------------------------------------------------
# 12. Compact decision-level quality summary
# ------------------------------------------------------------

summarise_bootstrap_quality <- function(
    quality_results
) {

  quality_results %>%
    count(
      bootstrap_quality_status,
      name = "n_decisions"
    ) %>%

    mutate(
      proportion =
        n_decisions /
        sum(n_decisions)
    ) %>%

    arrange(
      desc(n_decisions)
    )
}


# ------------------------------------------------------------
# 13. Dataset-level quality summary
# ------------------------------------------------------------

summarise_bootstrap_quality_by_dataset <- function(
    quality_results
) {

  quality_results %>%
    group_by(
      experimental_dataset_id,
      study_component,
      environment_id,
      replicates_per_rate,
      simulation_repetition,
      simulation_seed
    ) %>%

    summarise(
      n_economic_decision_points =
        n(),

      n_nitrogen_price_scenarios =
        n_distinct(nitrogen_price),

      n_bootstrap_successful =
        first(n_bootstrap_successful),

      bootstrap_success_rate =
        first(bootstrap_success_rate),

      maximum_probability_mcse =
        safe_max(probability_mcse),

      n_mc_sensitive_decisions =
        sum(
          probability_mc_interval_crosses_threshold,
          na.rm = TRUE
        ),

      n_near_threshold_decisions =
        sum(
          recommendation_near_threshold,
          na.rm = TRUE
        ),

      n_acceptable_decisions =
        sum(
          acceptable_for_final_inference,
          na.rm = TRUE
        ),

      proportion_acceptable_for_final_inference =
        mean(
          acceptable_for_final_inference,
          na.rm = TRUE
        ),

      any_mc_sensitive_decision =
        any(
          probability_mc_interval_crosses_threshold,
          na.rm = TRUE
        ),

      all_decisions_acceptable =
        all(
          acceptable_for_final_inference
        ),

      .groups = "drop"
    )
}


# ------------------------------------------------------------
# 14. Quality summary by experimental replication
# ------------------------------------------------------------

summarise_bootstrap_quality_by_replication <- function(
    quality_results
) {

  quality_results %>%
    group_by(
      study_component,
      replicates_per_rate
    ) %>%

    summarise(
      n_decisions =
        n(),

      mean_probability_mcse =
        safe_mean(probability_mcse),

      maximum_probability_mcse =
        safe_max(probability_mcse),

      proportion_mc_sensitive =
        safe_mean(
          probability_mc_interval_crosses_threshold
        ),

      proportion_near_threshold =
        safe_mean(
          recommendation_near_threshold
        ),

      proportion_acceptable_for_final_inference =
        safe_mean(
          acceptable_for_final_inference
        ),

      .groups = "drop"
    )
}


# ------------------------------------------------------------
# 15. Quality summary by nitrogen price
# ------------------------------------------------------------

summarise_bootstrap_quality_by_nitrogen_price <- function(
    quality_results
) {

  quality_results %>%
    group_by(
      nitrogen_price
    ) %>%

    summarise(
      n_decisions =
        n(),

      mean_probability_mcse =
        safe_mean(probability_mcse),

      maximum_probability_mcse =
        safe_max(probability_mcse),

      proportion_mc_sensitive =
        safe_mean(
          probability_mc_interval_crosses_threshold
        ),

      proportion_near_threshold =
        safe_mean(
          recommendation_near_threshold
        ),

      proportion_acceptable_for_final_inference =
        safe_mean(
          acceptable_for_final_inference
        ),

      .groups = "drop"
    )
}


# ------------------------------------------------------------
# 16. Quality across the economic decision space
# ------------------------------------------------------------

summarise_bootstrap_quality_by_economic_threshold <- function(
    quality_results
) {

  quality_results %>%
    group_by(
      nitrogen_price,
      vra_extra_cost,
      merb,
      required_gross_benefit
    ) %>%

    summarise(
      n_decisions =
        n(),

      mean_probability_mcse =
        safe_mean(probability_mcse),

      maximum_probability_mcse =
        safe_max(probability_mcse),

      proportion_mc_sensitive =
        safe_mean(
          probability_mc_interval_crosses_threshold
        ),

      proportion_near_threshold =
        safe_mean(
          recommendation_near_threshold
        ),

      proportion_acceptable_for_final_inference =
        safe_mean(
          acceptable_for_final_inference
        ),

      .groups = "drop"
    )
}


# ------------------------------------------------------------
# 17. Required bootstrap size for target MCSE
# ------------------------------------------------------------

required_bootstrap_size_for_mcse <- function(
    target_mcse =
      maximum_probability_mcse,
    conservative_probability =
      0.5
) {

  if (
    !is.numeric(target_mcse) ||
    length(target_mcse) != 1 ||
    !is.finite(target_mcse) ||
    target_mcse <= 0 ||
    target_mcse >= 0.5
  ) {
    stop(
      "target_mcse must lie in (0, 0.5)."
    )
  }

  if (
    !is.numeric(conservative_probability) ||
    length(conservative_probability) != 1 ||
    !is.finite(conservative_probability) ||
    conservative_probability <= 0 ||
    conservative_probability >= 1
  ) {
    stop(
      "conservative_probability must lie in (0, 1)."
    )
  }

  ceiling(
    conservative_probability *
      (1 - conservative_probability) /
      target_mcse^2
  )
}


# ------------------------------------------------------------
# 18. Apply diagnostics to aggregated bootstrap results
# ------------------------------------------------------------

evaluate_aggregated_bootstrap_quality <- function(
    aggregated_results
) {

  required_elements <- c(
    "probabilistic_recommendations",
    "run_summaries",
    "replicate_status"
  )

  if (
    !all(
      required_elements %in%
        names(aggregated_results)
    )
  ) {
    stop(
      paste0(
        "aggregated_results must contain: ",
        paste(required_elements, collapse = ", ")
      )
    )
  }

  probability_diagnostics <-
    add_probability_monte_carlo_diagnostics(
      aggregated_results$
        probabilistic_recommendations
    )

  probability_stability <-
    classify_recommendation_stability(
      probability_diagnostics
    )

  quality_flags <-
    create_bootstrap_quality_flags(
      probability_stability_results =
        probability_stability,
      run_summaries =
        aggregated_results$run_summaries
    )

  failure_summary <-
    summarise_bootstrap_failures(
      aggregated_results$replicate_status
    )

  convergence_summary <-
    summarise_bootstrap_convergence(
      aggregated_results$replicate_status
    )

  quality_summary <-
    summarise_bootstrap_quality(
      quality_flags
    )

  quality_by_dataset <-
    summarise_bootstrap_quality_by_dataset(
      quality_flags
    )

  quality_by_replication <-
    summarise_bootstrap_quality_by_replication(
      quality_flags
    )

  quality_by_nitrogen_price <-
    summarise_bootstrap_quality_by_nitrogen_price(
      quality_flags
    )

  quality_by_economic_threshold <-
    summarise_bootstrap_quality_by_economic_threshold(
      quality_flags
    )

  list(
    probability_diagnostics =
      probability_diagnostics,

    probability_stability =
      probability_stability,

    quality_flags =
      quality_flags,

    failure_summary =
      failure_summary,

    convergence_summary =
      convergence_summary,

    quality_summary =
      quality_summary,

    quality_by_dataset =
      quality_by_dataset,

    quality_by_replication =
      quality_by_replication,

    quality_by_nitrogen_price =
      quality_by_nitrogen_price,

    quality_by_economic_threshold =
      quality_by_economic_threshold,

    conservative_required_bootstrap_size =
      required_bootstrap_size_for_mcse()
  )
}


# ------------------------------------------------------------
# 19. Save quality-assurance outputs
# ------------------------------------------------------------

save_bootstrap_quality_outputs <- function(
    quality_results
) {

  dir.create(
    bootstrap_aggregate_dir,
    recursive = TRUE,
    showWarnings = FALSE
  )

  output_mapping <- list(
    "bootstrap_probability_mcse.csv" =
      quality_results$probability_diagnostics,

    "bootstrap_recommendation_stability.csv" =
      quality_results$probability_stability,

    "bootstrap_quality_flags.csv" =
      quality_results$quality_flags,

    "bootstrap_failure_summary.csv" =
      quality_results$failure_summary,

    "bootstrap_convergence_summary.csv" =
      quality_results$convergence_summary,

    "bootstrap_quality_summary.csv" =
      quality_results$quality_summary,

    "bootstrap_quality_by_dataset.csv" =
      quality_results$quality_by_dataset,

    "bootstrap_quality_by_replication.csv" =
      quality_results$quality_by_replication,

    "bootstrap_quality_by_nitrogen_price.csv" =
      quality_results$quality_by_nitrogen_price,

    "bootstrap_quality_by_economic_threshold.csv" =
      quality_results$quality_by_economic_threshold
  )

  iwalk(
    output_mapping,
    function(table, file_name) {
      write_csv(
        table,
        file.path(
          bootstrap_aggregate_dir,
          file_name
        )
      )
    }
  )

  saveRDS(
    quality_results,
    file.path(
      bootstrap_aggregate_dir,
      "bootstrap_quality_assurance.rds"
    )
  )

  invisible(
    output_mapping
  )
}


# ------------------------------------------------------------
# 20. Section validation
# ------------------------------------------------------------

stopifnot(
  required_bootstrap_size_for_mcse(
    target_mcse = 0.025
  ) == 400L,

  all(
    c(
      "calculate_probability_mcse",
      "add_probability_monte_carlo_diagnostics",
      "classify_recommendation_stability",
      "summarise_bootstrap_failures",
      "summarise_bootstrap_convergence",
      "create_bootstrap_quality_flags",
      "evaluate_aggregated_bootstrap_quality",
      "save_bootstrap_quality_outputs"
    ) %in%
      ls()
  )
)


# ------------------------------------------------------------
# 21. Console summary
# ------------------------------------------------------------

cat(
  "\n============================================================\n"
)

cat(
  "Bootstrap Section 7 loaded successfully.\n"
)

cat(
  "Maximum accepted probability MCSE:",
  maximum_probability_mcse,
  "\n"
)

cat(
  "Decision stability margin:",
  decision_stability_margin,
  "\n"
)

cat(
  "Minimum successful bootstrap replicates:",
  minimum_successful_bootstrap_replicates,
  "\n"
)

cat(
  "Configured bootstrap replicates:",
  n_bootstrap,
  "\n"
)

cat(
  "Conservative bootstrap size required for MCSE <=",
  maximum_probability_mcse,
  ":",
  required_bootstrap_size_for_mcse(),
  "\n"
)

cat(
  "============================================================\n\n"
)