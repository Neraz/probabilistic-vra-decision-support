# ============================================================
# 05_bootstrap_section_02.R
#
# BOOTSTRAP MODEL REFITTING AND MODEL AVERAGING
# ============================================================
#
# Refits the candidate nitrogen-response models to one bootstrap
# sample and reconstructs the corresponding model-averaged
# response curves.
#
# The same fitting and model-averaging functions used for the
# original experimental datasets are applied to every bootstrap
# replicate. Candidate-model failures are therefore handled
# consistently in the original and bootstrap analyses.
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
  "fit_one_experimental_dataset",
  "model_average_one_dataset",
  "prediction_grid"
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
      ". Source Modules 02 and 03 before ",
      "Bootstrap Section 02."
    )
  )
}


# ------------------------------------------------------------
# 2. Extract bootstrap identifiers
# ------------------------------------------------------------

extract_bootstrap_identifiers <- function(
    bootstrap_data
) {

  required_identifier_columns <- c(
    "experimental_dataset_id",
    "study_component",
    "environment_id",
    "replicates_per_rate",
    "simulation_repetition",
    "simulation_seed",
    "bootstrap_replicate",
    "bootstrap_seed"
  )


  missing_identifier_columns <- setdiff(
    required_identifier_columns,
    names(
      bootstrap_data
    )
  )


  if (
    length(
      missing_identifier_columns
    ) > 0L
  ) {
    stop(
      paste0(
        "Bootstrap identifiers are missing: ",
        paste(
          missing_identifier_columns,
          collapse = ", "
        )
      )
    )
  }


  identifiers <- bootstrap_data %>%
    distinct(
      across(
        all_of(
          required_identifier_columns
        )
      )
    )


  if (nrow(identifiers) != 1L) {
    stop(
      paste0(
        "The supplied data must contain exactly ",
        "one bootstrap sample."
      )
    )
  }


  identifiers
}


# ------------------------------------------------------------
# 3. Prepare bootstrap data for model fitting
# ------------------------------------------------------------

# Bootstrap-specific bookkeeping columns are removed before
# calling the same fitting function used for the original
# experimental datasets. Bootstrap identifiers are restored
# after model averaging.

prepare_bootstrap_data_for_fitting <- function(
    bootstrap_data
) {

  bootstrap_data %>%
    select(
      -any_of(
        c(
          "bootstrap_replicate",
          "bootstrap_seed",
          "original_replicate",
          "bootstrap_sample_position"
        )
      )
    )
}


# ------------------------------------------------------------
# 4. Attach bootstrap identifiers to result tables
# ------------------------------------------------------------

attach_bootstrap_identifiers <- function(
    result_table,
    bootstrap_identifiers
) {

  if (!is.data.frame(result_table)) {
    stop(
      "result_table must be a data frame."
    )
  }


  if (
    nrow(
      bootstrap_identifiers
    ) != 1L
  ) {
    stop(
      paste0(
        "Exactly one row of bootstrap ",
        "identifiers is required."
      )
    )
  }


  result_table %>%
    mutate(
      bootstrap_replicate =
        bootstrap_identifiers$
          bootstrap_replicate,

      bootstrap_seed =
        bootstrap_identifiers$
          bootstrap_seed
    ) %>%
    relocate(
      experimental_dataset_id,
      study_component,
      environment_id,
      replicates_per_rate,
      simulation_repetition,
      simulation_seed,
      bootstrap_replicate,
      bootstrap_seed
    )
}


# ------------------------------------------------------------
# 5. Refit and model-average one bootstrap sample
# ------------------------------------------------------------

refit_one_bootstrap_sample <- function(
    bootstrap_data,
    new_n_rate = prediction_grid
) {

  bootstrap_identifiers <-
    extract_bootstrap_identifiers(
      bootstrap_data
    )


  fitting_data <-
    prepare_bootstrap_data_for_fitting(
      bootstrap_data
    )


  # Candidate-model fitting failures are handled within the
  # fitting functions. This outer error handler is reserved for
  # failures that prevent the dataset-level fitting procedure
  # from completing.

  fitted_dataset <- tryCatch(
    fit_one_experimental_dataset(
      fitting_data
    ),

    error = function(e) {
      e
    }
  )


  if (
    inherits(
      fitted_dataset,
      "error"
    )
  ) {
    return(
      list(
        success = FALSE,
        stage = "model_fitting",

        message =
          conditionMessage(
            fitted_dataset
          ),

        identifiers =
          bootstrap_identifiers,

        fitted_dataset = NULL,
        model_average = NULL,
        candidate_predictions = NULL,
        averaged_predictions = NULL,
        weighted_diagnostics = NULL
      )
    )
  }


  # Model averaging recalculates eligibility and AICc weights
  # for this bootstrap replicate. Failed or invalid candidate
  # models are excluded and weights are renormalized among the
  # remaining eligible models.

  model_average_result <- tryCatch(
    model_average_one_dataset(
      fitted_dataset =
        fitted_dataset,

      new_n_rate =
        new_n_rate
    ),

    error = function(e) {
      e
    }
  )


  if (
    inherits(
      model_average_result,
      "error"
    )
  ) {
    return(
      list(
        success = FALSE,
        stage = "model_averaging",

        message =
          conditionMessage(
            model_average_result
          ),

        identifiers =
          bootstrap_identifiers,

        fitted_dataset =
          fitted_dataset,

        model_average = NULL,
        candidate_predictions = NULL,
        averaged_predictions = NULL,
        weighted_diagnostics = NULL
      )
    )
  }


  candidate_predictions <-
    attach_bootstrap_identifiers(
      result_table =
        model_average_result$
          candidate_predictions,

      bootstrap_identifiers =
        bootstrap_identifiers
    )


  averaged_predictions <-
    attach_bootstrap_identifiers(
      result_table =
        model_average_result$
          averaged_predictions,

      bootstrap_identifiers =
        bootstrap_identifiers
    )


  weighted_diagnostics <-
    attach_bootstrap_identifiers(
      result_table =
        model_average_result$
          weighted_diagnostics,

      bootstrap_identifiers =
        bootstrap_identifiers
    )


  list(
    success = TRUE,
    stage = "completed",
    message = NA_character_,

    identifiers =
      bootstrap_identifiers,

    fitted_dataset =
      fitted_dataset,

    model_average =
      model_average_result,

    candidate_predictions =
      candidate_predictions,

    averaged_predictions =
      averaged_predictions,

    weighted_diagnostics =
      weighted_diagnostics
  )
}


# ------------------------------------------------------------
# 6. Summarize bootstrap-refit status
# ------------------------------------------------------------

summarise_bootstrap_refit_status <- function(
    bootstrap_result
) {

  bootstrap_result$identifiers %>%

    mutate(
      success =
        bootstrap_result$success,

      failure_stage =
        if_else(
          bootstrap_result$success,
          NA_character_,
          bootstrap_result$stage
        ),

      failure_message =
        if_else(
          bootstrap_result$success,
          NA_character_,
          bootstrap_result$message
        ),

      n_converged_models =
        if (
          bootstrap_result$success
        ) {
          sum(
            bootstrap_result$
              weighted_diagnostics$
              converged
          )
        } else {
          NA_integer_
        },

      n_eligible_models =
        if (
          bootstrap_result$success
        ) {
          sum(
            bootstrap_result$
              weighted_diagnostics$
              eligible
          )
        } else {
          NA_integer_
        },

      minimum_eligible_models_per_zone =
        if (
          bootstrap_result$success
        ) {

          bootstrap_result$
            weighted_diagnostics %>%

            group_by(
              zone
            ) %>%

            summarise(
              n_eligible =
                sum(
                  eligible
                ),

              .groups = "drop"
            ) %>%

            summarise(
              minimum =
                min(
                  n_eligible
                )
            ) %>%

            pull(
              minimum
            )

        } else {

          NA_integer_
        }
    )
}


# ------------------------------------------------------------
# 7. Validate one successful bootstrap refit
# ------------------------------------------------------------

validate_bootstrap_refit <- function(
    bootstrap_result,
    expected_n_grid = prediction_grid
) {

  if (
    !bootstrap_result$success
  ) {
    return(
      list(
        valid = FALSE,
        message =
          bootstrap_result$message
      )
    )
  }


  diagnostics <-
    bootstrap_result$
      weighted_diagnostics

  averaged_curves <-
    bootstrap_result$
      averaged_predictions

  candidate_predictions <-
    bootstrap_result$
      candidate_predictions


  weight_check <- diagnostics %>%
    group_by(
      zone
    ) %>%
    summarise(
      weight_sum =
        sum(
          akaike_weight
        ),

      n_eligible =
        sum(
          eligible
        ),

      excluded_weight =
        sum(
          akaike_weight[
            !eligible
          ]
        ),

      .groups = "drop"
    )


  curve_check <- averaged_curves %>%
    group_by(
      zone
    ) %>%
    summarise(
      n_grid_values =
        n_distinct(
          n_rate
        ),

      minimum_n =
        min(
          n_rate
        ),

      maximum_n =
        max(
          n_rate
        ),

      all_predictions_finite =
        all(
          is.finite(
            model_averaged_yield
          )
        ),

      minimum_models_available =
        min(
          n_models_available
        ),

      minimum_available_weight =
        min(
          available_weight
        ),

      .groups = "drop"
    )


  identifier_columns <- c(
    "bootstrap_replicate",
    "bootstrap_seed"
  )


  identifiers_present <-
    all(
      identifier_columns %in%
        names(
          diagnostics
        )
    ) &&
    all(
      identifier_columns %in%
        names(
          averaged_curves
        )
    ) &&
    all(
      identifier_columns %in%
        names(
          candidate_predictions
        )
    )


  valid_weights <-
    all(
      abs(
        weight_check$
          weight_sum - 1
      ) < 1e-8
    ) &&
    all(
      abs(
        weight_check$
          excluded_weight
      ) < 1e-12
    )


  valid_model_support <-
    all(
      weight_check$
        n_eligible >= 1L
    )


  valid_grid <-
    all(
      curve_check$
        n_grid_values ==
        length(
          expected_n_grid
        )
    ) &&
    all(
      curve_check$
        minimum_n ==
        min(
          expected_n_grid
        )
    ) &&
    all(
      curve_check$
        maximum_n ==
        max(
          expected_n_grid
        )
    )


  valid_predictions <-
    all(
      curve_check$
        all_predictions_finite
    ) &&
    all(
      curve_check$
        minimum_models_available >=
        1L
    ) &&
    all(
      curve_check$
        minimum_available_weight >
        0
    )


  list(
    valid =
      identifiers_present &&
      valid_weights &&
      valid_model_support &&
      valid_grid &&
      valid_predictions,

    identifiers_present =
      identifiers_present,

    valid_weights =
      valid_weights,

    valid_model_support =
      valid_model_support,

    valid_grid =
      valid_grid,

    valid_predictions =
      valid_predictions,

    weight_check =
      weight_check,

    curve_check =
      curve_check
  )
}


# ------------------------------------------------------------
# 8. Validate Section 02 interface
# ------------------------------------------------------------

required_section_02_functions <- c(
  "extract_bootstrap_identifiers",
  "prepare_bootstrap_data_for_fitting",
  "attach_bootstrap_identifiers",
  "refit_one_bootstrap_sample",
  "summarise_bootstrap_refit_status",
  "validate_bootstrap_refit"
)


missing_section_02_functions <-
  required_section_02_functions[
    !vapply(
      required_section_02_functions,
      exists,
      logical(1),
      inherits = TRUE
    )
  ]


if (
  length(
    missing_section_02_functions
  ) > 0L
) {
  stop(
    paste0(
      "Bootstrap Section 02 did not create: ",
      paste(
        missing_section_02_functions,
        collapse = ", "
      )
    )
  )
}


cat(
  "\nBootstrap Section 02 loaded successfully.\n"
)