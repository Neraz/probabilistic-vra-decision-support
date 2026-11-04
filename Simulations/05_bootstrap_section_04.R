# ============================================================
# 05_bootstrap_section_04.R
#
# BOOTSTRAP ENGINE
# ============================================================
#
# Orchestrates the complete bootstrap analysis for one
# experimental dataset:
#
#   1. stratified resampling,
#   2. candidate-model refitting,
#   3. model averaging,
#   4. economic optimization across N-price scenarios,
#   5. validation and failure tracking, and
#   6. aggregation of successful bootstrap results.
#
# Bootstrap replicates are retained for inference only when the
# configured minimum success rate is reached.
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
  "create_bootstrap_seed_table",
  "resample_experimental_dataset",
  "validate_bootstrap_sample",
  "refit_one_bootstrap_sample",
  "summarise_bootstrap_refit_status",
  "evaluate_one_bootstrap_refit",
  "summarise_bootstrap_economic_status",
  "validate_bootstrap_economic_result",
  "n_bootstrap",
  "bootstrap_lower_probability",
  "bootstrap_upper_probability",
  "minimum_bootstrap_success_rate",
  "nitrogen_price_values"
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
      ". Source Bootstrap Sections 01–03 first."
    )
  )
}


# ------------------------------------------------------------
# 2. Engine controls
# ------------------------------------------------------------

# Production runs record failed bootstrap replicates and continue
# with the remaining replicates. This allows the overall bootstrap
# success rate and failure mechanisms to be evaluated explicitly.

bootstrap_fail_fast <- FALSE


# Full bootstrap samples and fitted-model objects can require
# substantial memory. They are not required for routine inference.

retain_full_bootstrap_objects <- FALSE


# ------------------------------------------------------------
# 3. Validate one original experimental dataset
# ------------------------------------------------------------

validate_original_bootstrap_dataset <- function(
    experimental_data
) {

  required_columns <- c(
    "experimental_dataset_id",
    "study_component",
    "environment_id",
    "replicates_per_rate",
    "simulation_repetition",
    "simulation_seed",
    "zone",
    "n_rate",
    "replicate",
    "observed_yield"
  )


  missing_columns <- setdiff(
    required_columns,
    names(
      experimental_data
    )
  )


  if (length(missing_columns) > 0L) {
    stop(
      paste0(
        "The original experimental dataset is missing: ",
        paste(
          missing_columns,
          collapse = ", "
        )
      )
    )
  }


  dataset_ids <- experimental_data %>%
    distinct(
      experimental_dataset_id,
      study_component,
      environment_id,
      replicates_per_rate,
      simulation_repetition,
      simulation_seed
    )


  if (nrow(dataset_ids) != 1L) {
    stop(
      "run_bootstrap_dataset() requires exactly one experimental dataset."
    )
  }


  if (
    anyNA(
      experimental_data$observed_yield
    )
  ) {
    stop(
      "The original experimental dataset contains missing yield values."
    )
  }


  if (
    !all(
      is.finite(
        experimental_data$observed_yield
      )
    )
  ) {
    stop(
      "The original experimental dataset contains non-finite yield values."
    )
  }


  stratum_check <- experimental_data %>%
    count(
      zone,
      n_rate,
      name = "n_observations"
    )


  if (
    any(
      stratum_check$n_observations < 2L
    )
  ) {
    warning(
      paste0(
        "At least one zone x N-rate stratum has fewer than two ",
        "observations. The nonparametric bootstrap will have ",
        "very limited variability within that stratum."
      )
    )
  }


  list(
    identifiers =
      dataset_ids,

    stratum_check =
      stratum_check,

    n_observations =
      nrow(
        experimental_data
      ),

    n_zones =
      n_distinct(
        experimental_data$zone
      ),

    n_n_rates =
      n_distinct(
        experimental_data$n_rate
      )
  )
}


# ------------------------------------------------------------
# 4. Run one complete bootstrap replicate
# ------------------------------------------------------------

run_one_bootstrap_replicate <- function(
    original_dataset,
    bootstrap_replicate,
    bootstrap_seed,
    retain_full_objects =
      retain_full_bootstrap_objects,
    fail_fast =
      bootstrap_fail_fast
) {

  original_validation <-
    validate_original_bootstrap_dataset(
      original_dataset
    )


  identifiers <-
    original_validation$
      identifiers %>%

    mutate(
      bootstrap_replicate =
        as.integer(
          bootstrap_replicate
        ),

      bootstrap_seed =
        as.integer(
          bootstrap_seed
        )
    )


  result <- tryCatch(
    {

      # Stratified resampling

      bootstrap_sample <-
        resample_experimental_dataset(
          experimental_data =
            original_dataset,

          bootstrap_replicate =
            bootstrap_replicate,

          bootstrap_seed =
            bootstrap_seed
        )


      sample_validation <-
        validate_bootstrap_sample(
          original_data =
            original_dataset,

          bootstrap_data =
            bootstrap_sample
        )


      if (
        !isTRUE(
          sample_validation$valid
        )
      ) {
        stop(
          "The generated bootstrap sample failed structural validation."
        )
      }


      # Candidate-model refitting and model averaging

      refit_result <-
        refit_one_bootstrap_sample(
          bootstrap_data =
            bootstrap_sample
        )


      if (
        !isTRUE(
          refit_result$success
        )
      ) {
        return(
          list(
            success = FALSE,
            stage =
              refit_result$stage,
            message =
              refit_result$message,
            identifiers =
              identifiers,

            sample_validation =
              sample_validation,

            economic_validation =
              NULL,

            refit_status =
              summarise_bootstrap_refit_status(
                refit_result
              ),

            economic_status =
              NULL,

            zone_optima =
              NULL,

            gross_benefit_result =
              NULL,

            uniform_result =
              NULL,

            full_objects =
              if (
                retain_full_objects
              ) {
                list(
                  bootstrap_sample =
                    bootstrap_sample,

                  refit_result =
                    refit_result
                )
              } else {
                NULL
              }
          )
        )
      }


      # Economic evaluation across N-price scenarios

      economic_result <-
        evaluate_one_bootstrap_refit(
          refit_result
        )


      if (
        !isTRUE(
          economic_result$success
        )
      ) {
        return(
          list(
            success = FALSE,
            stage =
              economic_result$stage,
            message =
              economic_result$message,
            identifiers =
              identifiers,

            sample_validation =
              sample_validation,

            economic_validation =
              NULL,

            refit_status =
              summarise_bootstrap_refit_status(
                refit_result
              ),

            economic_status =
              summarise_bootstrap_economic_status(
                economic_result
              ),

            zone_optima =
              NULL,

            gross_benefit_result =
              NULL,

            uniform_result =
              NULL,

            full_objects =
              if (
                retain_full_objects
              ) {
                list(
                  bootstrap_sample =
                    bootstrap_sample,

                  refit_result =
                    refit_result,

                  economic_result =
                    economic_result
                )
              } else {
                NULL
              }
          )
        )
      }


      # Validate successful economic result

      economic_validation <-
        validate_bootstrap_economic_result(
          economic_result
        )


      if (
        !isTRUE(
          economic_validation$valid
        )
      ) {
        stop(
          "The bootstrap economic result failed validation."
        )
      }


      # Successful bootstrap replicate

      list(
        success = TRUE,
        stage = "completed",
        message = NA_character_,
        identifiers =
          identifiers,

        sample_validation =
          sample_validation,

        economic_validation =
          economic_validation,

        refit_status =
          summarise_bootstrap_refit_status(
            refit_result
          ),

        economic_status =
          summarise_bootstrap_economic_status(
            economic_result
          ),

        zone_optima =
          economic_result$
            zone_optima,

        gross_benefit_result =
          economic_result$
            gross_benefit_result,

        uniform_result =
          economic_result$
            uniform_result,

        full_objects =
          if (
            retain_full_objects
          ) {
            list(
              bootstrap_sample =
                bootstrap_sample,

              refit_result =
                refit_result,

              economic_result =
                economic_result
            )
          } else {
            NULL
          }
      )
    },

    error = function(e) {

      if (
        isTRUE(
          fail_fast
        )
      ) {
        stop(e)
      }


      list(
        success = FALSE,
        stage = "unexpected_error",
        message =
          conditionMessage(e),
        identifiers =
          identifiers,
        sample_validation =
          NULL,
        economic_validation =
          NULL,
        refit_status =
          NULL,
        economic_status =
          NULL,
        zone_optima =
          NULL,
        gross_benefit_result =
          NULL,
        uniform_result =
          NULL,
        full_objects =
          NULL
      )
    }
  )


  result
}


# ------------------------------------------------------------
# 5. Create one status row per bootstrap replicate
# ------------------------------------------------------------

summarise_complete_bootstrap_status <- function(
    replicate_result
) {

  status <-
    replicate_result$
      identifiers %>%

    mutate(
      success =
        isTRUE(
          replicate_result$success
        ),

      completion_stage =
        replicate_result$stage,

      failure_message =
        if_else(
          isTRUE(
            replicate_result$success
          ),
          NA_character_,
          replicate_result$message
        )
    )


  if (
    !is.null(
      replicate_result$
        refit_status
    )
  ) {

    status <- status %>%

      mutate(
        n_converged_models =
          replicate_result$
            refit_status$
            n_converged_models,

        n_eligible_models =
          replicate_result$
            refit_status$
            n_eligible_models,

        minimum_eligible_models_per_zone =
          replicate_result$
            refit_status$
            minimum_eligible_models_per_zone
      )

  } else {

    status <- status %>%

      mutate(
        n_converged_models =
          NA_integer_,

        n_eligible_models =
          NA_integer_,

        minimum_eligible_models_per_zone =
          NA_integer_
      )
  }


  status
}


# ------------------------------------------------------------
# 6. Run all bootstrap replicates for one dataset
# ------------------------------------------------------------

run_bootstrap_dataset <- function(
    experimental_dataset,
    n_bootstrap_value =
      n_bootstrap,
    minimum_success_rate =
      minimum_bootstrap_success_rate,
    retain_full_objects =
      retain_full_bootstrap_objects,
    fail_fast =
      bootstrap_fail_fast,
    progress = TRUE
) {

  original_validation <-
    validate_original_bootstrap_dataset(
      experimental_dataset
    )


  identifiers <-
    original_validation$
      identifiers


  if (
    !is.numeric(
      n_bootstrap_value
    ) ||
      length(
        n_bootstrap_value
      ) != 1L ||
      !is.finite(
        n_bootstrap_value
      ) ||
      n_bootstrap_value < 1 ||
      n_bootstrap_value !=
        as.integer(
          n_bootstrap_value
        )
  ) {
    stop(
      "n_bootstrap_value must be a positive integer."
    )
  }


  if (
    !is.numeric(
      minimum_success_rate
    ) ||
      length(
        minimum_success_rate
      ) != 1L ||
      !is.finite(
        minimum_success_rate
      ) ||
      minimum_success_rate <= 0 ||
      minimum_success_rate > 1
  ) {
    stop(
      "minimum_success_rate must lie in (0, 1]."
    )
  }


  seed_table <-
    create_bootstrap_seed_table(
      experimental_dataset_id =
        identifiers$
          experimental_dataset_id,

      study_component =
        identifiers$
          study_component,

      environment_id =
        identifiers$
          environment_id,

      replicates_per_rate =
        identifiers$
          replicates_per_rate,

      simulation_repetition =
        identifiers$
          simulation_repetition,

      simulation_seed =
        identifiers$
          simulation_seed,

      n_bootstrap_value =
        as.integer(
          n_bootstrap_value
        )
    )


  if (
    isTRUE(
      progress
    )
  ) {
    cat(
      "\nRunning ",
      n_bootstrap_value,
      " bootstrap replicates for ",
      identifiers$
        experimental_dataset_id,
      " (",
      identifiers$
        environment_id,
      ", replication ",
      identifiers$
        replicates_per_rate,
      ", simulation repetition ",
      identifiers$
        simulation_repetition,
      ") ...\n",
      sep = ""
    )
  }


  replicate_results <- vector(
    mode = "list",
    length =
      nrow(
        seed_table
      )
  )


  for (
    i in seq_len(
      nrow(
        seed_table
      )
    )
  ) {

    replicate_results[[i]] <-
      run_one_bootstrap_replicate(
        original_dataset =
          experimental_dataset,

        bootstrap_replicate =
          seed_table$
            bootstrap_replicate[i],

        bootstrap_seed =
          seed_table$
            bootstrap_seed[i],

        retain_full_objects =
          retain_full_objects,

        fail_fast =
          fail_fast
      )


    if (
      isTRUE(
        progress
      ) &&
      (
        i == 1L ||
        i ==
          nrow(
            seed_table
          ) ||
        i %%
          max(
            1L,
            floor(
              nrow(
                seed_table
              ) / 10L
            )
          ) ==
          0L
      )
    ) {
      cat(
        "  Completed ",
        i,
        " of ",
        nrow(
          seed_table
        ),
        " replicates\n",
        sep = ""
      )
    }
  }


  status_table <-
    map_dfr(
      replicate_results,
      summarise_complete_bootstrap_status
    )


  successful_results <-
    keep(
      replicate_results,
      ~ isTRUE(
        .x$success
      )
    )


  failed_results <-
    discard(
      replicate_results,
      ~ isTRUE(
        .x$success
      )
    )


  zone_optima <-
    map_dfr(
      successful_results,
      "zone_optima"
    )


  gross_benefit_results <-
    map_dfr(
      successful_results,
      "gross_benefit_result"
    )


  uniform_results <-
    map_dfr(
      successful_results,
      "uniform_result"
    )


  refit_status <-
    map_dfr(
      successful_results,
      "refit_status"
    )


  economic_status <-
    map_dfr(
      successful_results,
      "economic_status"
    )


  n_requested <-
    nrow(
      seed_table
    )

  n_successful <-
    length(
      successful_results
    )

  n_failed <-
    length(
      failed_results
    )

  success_rate <-
    n_successful /
    n_requested


  run_summary <-
    identifiers %>%

    mutate(
      n_bootstrap_requested =
        n_requested,

      n_bootstrap_successful =
        n_successful,

      n_bootstrap_failed =
        n_failed,

      bootstrap_success_rate =
        success_rate,

      minimum_required_success_rate =
        minimum_success_rate,

      accepted_success_rate =
        success_rate >=
        minimum_success_rate
    )


  if (
    success_rate <
      minimum_success_rate
  ) {
    warning(
      paste0(
        "Bootstrap success rate was ",
        round(
          100 * success_rate,
          1
        ),
        "%, below the required ",
        round(
          100 * minimum_success_rate,
          1
        ),
        "%. The resulting distribution should not be used ",
        "for final inference until the failures are investigated."
      )
    )
  }


  if (
    n_successful == 0L
  ) {
    stop(
      paste0(
        "All bootstrap replicates failed. ",
        "No bootstrap distribution is available."
      )
    )
  }


  expected_gross_rows <-
    n_successful *
    length(
      nitrogen_price_values
    )


  if (
    nrow(
      gross_benefit_results
    ) !=
    expected_gross_rows
  ) {
    stop(
      paste0(
        "The combined gross-benefit results contain ",
        nrow(
          gross_benefit_results
        ),
        " rows, but ",
        expected_gross_rows,
        " were expected from ",
        n_successful,
        " successful bootstrap replicates and ",
        length(
          nitrogen_price_values
        ),
        " nitrogen-price scenarios."
      )
    )
  }


  replicate_price_check <-
    gross_benefit_results %>%

    count(
      bootstrap_replicate,
      nitrogen_price,
      name = "n_rows"
    )


  if (
    any(
      replicate_price_check$
        n_rows != 1L
    )
  ) {
    stop(
      paste0(
        "Each successful bootstrap replicate must contain ",
        "exactly one gross-benefit result per N-price scenario."
      )
    )
  }


  price_coverage_check <-
    gross_benefit_results %>%

    group_by(
      bootstrap_replicate
    ) %>%

    summarise(
      n_prices =
        n_distinct(
          nitrogen_price
        ),

      correct_prices =
        setequal(
          nitrogen_price,
          nitrogen_price_values
        ),

      .groups = "drop"
    )


  if (
    any(
      price_coverage_check$
        n_prices !=
        length(
          nitrogen_price_values
        )
    ) ||
    any(
      !price_coverage_check$
        correct_prices
    )
  ) {
    stop(
      paste0(
        "At least one successful bootstrap replicate ",
        "does not contain the complete configured ",
        "N-price grid."
      )
    )
  }


  list(
    identifiers =
      identifiers,

    original_validation =
      original_validation,

    seed_table =
      seed_table,

    replicate_results =
      if (
        retain_full_objects
      ) {
        replicate_results
      } else {
        NULL
      },

    status_table =
      status_table,

    run_summary =
      run_summary,

    successful_results =
      if (
        retain_full_objects
      ) {
        successful_results
      } else {
        NULL
      },

    failed_results =
      failed_results,

    zone_optima =
      zone_optima,

    gross_benefit_results =
      gross_benefit_results,

    uniform_results =
      uniform_results,

    refit_status =
      refit_status,

    economic_status =
      economic_status
  )
}


# ------------------------------------------------------------
# 7. Summarise bootstrap gross-benefit distributions
# ------------------------------------------------------------

summarise_bootstrap_distribution <- function(
    bootstrap_gross_benefit_results,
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
    "bootstrap_replicate",
    "nitrogen_price",
    "bootstrap_delta_profit",
    "bootstrap_delta_n"
  )


  missing_columns <- setdiff(
    required_columns,
    names(
      bootstrap_gross_benefit_results
    )
  )


  if (
    length(
      missing_columns
    ) > 0L
  ) {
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


  if (
    lower_probability < 0 ||
      upper_probability > 1 ||
      lower_probability >=
        upper_probability
  ) {
    stop(
      "Invalid bootstrap interval probabilities."
    )
  }


  bootstrap_gross_benefit_results %>%

    group_by(
      experimental_dataset_id,
      study_component,
      environment_id,
      replicates_per_rate,
      simulation_repetition,
      nitrogen_price
    ) %>%

    summarise(
      n_successful_bootstrap =
        n_distinct(
          bootstrap_replicate
        ),

      mean_delta_profit =
        mean(
          bootstrap_delta_profit
        ),

      median_delta_profit =
        median(
          bootstrap_delta_profit
        ),

      sd_delta_profit =
        sd(
          bootstrap_delta_profit
        ),

      lower_delta_profit =
        quantile(
          bootstrap_delta_profit,
          probs =
            lower_probability,
          names = FALSE,
          type = 8
        ),

      upper_delta_profit =
        quantile(
          bootstrap_delta_profit,
          probs =
            upper_probability,
          names = FALSE,
          type = 8
        ),

      probability_delta_profit_positive =
        mean(
          bootstrap_delta_profit >
            0
        ),

      mean_delta_n =
        mean(
          bootstrap_delta_n
        ),

      median_delta_n =
        median(
          bootstrap_delta_n
        ),

      lower_delta_n =
        quantile(
          bootstrap_delta_n,
          probs =
            lower_probability,
          names = FALSE,
          type = 8
        ),

      upper_delta_n =
        quantile(
          bootstrap_delta_n,
          probs =
            upper_probability,
          names = FALSE,
          type = 8
        ),

      .groups = "drop"
    )
}


# ------------------------------------------------------------
# 8. Summarise bootstrap zone-EONR distributions
# ------------------------------------------------------------

summarise_bootstrap_zone_optima <- function(
    bootstrap_zone_optima,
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
    "bootstrap_replicate",
    "nitrogen_price",
    "zone",
    "bootstrap_zone_eonr",
    "bootstrap_zone_eonr_at_lower_boundary",
    "bootstrap_zone_eonr_at_upper_boundary"
  )


  missing_columns <- setdiff(
    required_columns,
    names(
      bootstrap_zone_optima
    )
  )


  if (
    length(
      missing_columns
    ) > 0L
  ) {
    stop(
      paste0(
        "Bootstrap zone-optimum results are missing: ",
        paste(
          missing_columns,
          collapse = ", "
        )
      )
    )
  }


  bootstrap_zone_optima %>%

    group_by(
      experimental_dataset_id,
      study_component,
      environment_id,
      replicates_per_rate,
      simulation_repetition,
      nitrogen_price,
      zone
    ) %>%

    summarise(
      n_successful_bootstrap =
        n_distinct(
          bootstrap_replicate
        ),

      mean_zone_eonr =
        mean(
          bootstrap_zone_eonr
        ),

      median_zone_eonr =
        median(
          bootstrap_zone_eonr
        ),

      sd_zone_eonr =
        sd(
          bootstrap_zone_eonr
        ),

      lower_zone_eonr =
        quantile(
          bootstrap_zone_eonr,
          probs =
            lower_probability,
          names = FALSE,
          type = 8
        ),

      upper_zone_eonr =
        quantile(
          bootstrap_zone_eonr,
          probs =
            upper_probability,
          names = FALSE,
          type = 8
        ),

      proportion_lower_boundary =
        mean(
          bootstrap_zone_eonr_at_lower_boundary
        ),

      proportion_upper_boundary =
        mean(
          bootstrap_zone_eonr_at_upper_boundary
        ),

      .groups = "drop"
    )
}


# ------------------------------------------------------------
# 9. Validate Section 04 interface
# ------------------------------------------------------------

required_section_04_functions <- c(
  "validate_original_bootstrap_dataset",
  "run_one_bootstrap_replicate",
  "summarise_complete_bootstrap_status",
  "run_bootstrap_dataset",
  "summarise_bootstrap_distribution",
  "summarise_bootstrap_zone_optima"
)


missing_section_04_functions <-
  required_section_04_functions[
    !vapply(
      required_section_04_functions,
      exists,
      logical(1),
      inherits = TRUE
    )
  ]


if (
  length(
    missing_section_04_functions
  ) > 0L
) {
  stop(
    paste0(
      "Bootstrap Section 04 did not create: ",
      paste(
        missing_section_04_functions,
        collapse = ", "
      )
    )
  )
}


cat(
  "\nBootstrap Section 04 loaded successfully.\n"
)