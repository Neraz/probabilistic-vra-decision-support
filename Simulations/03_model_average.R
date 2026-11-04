# ============================================================
# 03_model_average.R
#
# AICC-BASED MODEL AVERAGING OF NITROGEN-RESPONSE CURVES
# ============================================================
#
# Constructs model-averaged nitrogen-response curves from the
# candidate models fitted in 02_fit_models.R.
#
# Candidate models are included in model averaging only when they:
#
#   1. converged successfully,
#   2. have a finite AICc value, and
#   3. satisfy the biological-plausibility criteria.
#
# Akaike weights are recalculated among eligible models. If an
# eligible model has no finite prediction at a particular N rate,
# the available weights are renormalized locally at that N rate.
# ============================================================


# ------------------------------------------------------------
# 1. Required packages and objects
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

if (length(missing_packages) > 0L) {
  stop(
    paste0(
      "Required packages are not installed: ",
      paste(missing_packages, collapse = ", ")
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
  "model_fits",
  "model_diagnostics",
  "predict_candidate_model",
  "optimization_bounds",
  "data_dir"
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
      paste(missing_objects, collapse = ", "),
      ". Source 00_config.R, 01_generate_data.R, and ",
      "02_fit_models.R before 03_model_average.R."
    )
  )
}


# ------------------------------------------------------------
# 2. Prediction grid
# ------------------------------------------------------------

# Candidate and model-averaged response curves are evaluated over
# the same N range used for subsequent economic optimization.

prediction_grid <- seq(
  optimization_bounds[1],
  optimization_bounds[2],
  by = 1
)


# ------------------------------------------------------------
# 3. Biological-plausibility assessment
# ------------------------------------------------------------

# A candidate model is eligible for model averaging only when its
# fitted response remains biologically plausible over the complete
# optimization range.
#
# All candidate models must produce finite, non-negative yields.
# Quadratic models must additionally be concave. The plateau and
# Mitscherlich models already have shape constraints imposed during
# fitting in Module 02.

assess_biological_plausibility <- function(
    fit_result,
    model_key,
    n_grid = prediction_grid
) {

  if (
    !isTRUE(fit_result$converged) ||
      is.null(fit_result$model)
  ) {
    return(FALSE)
  }


  predictions <- predict_candidate_model(
    fit_result = fit_result,
    new_n_rate = n_grid
  )


  if (
    any(!is.finite(predictions)) ||
      any(predictions < 0)
  ) {
    return(FALSE)
  }


  if (model_key == "quadratic") {

    model_coefficients <- coef(
      fit_result$model
    )

    quadratic_coefficient <-
      model_coefficients[["I(n_rate^2)"]]

    if (
      is.null(quadratic_coefficient) ||
        !is.finite(quadratic_coefficient) ||
        quadratic_coefficient >= 0
    ) {
      return(FALSE)
    }
  }


  TRUE
}


# ------------------------------------------------------------
# 4. Calculate eligible-model AICc weights
# ------------------------------------------------------------

# Failed, statistically invalid, or biologically implausible
# candidate models receive zero weight. Akaike weights are
# recalculated among the remaining eligible models.
#
# At least one eligible model is required for each dataset-zone
# combination. A single eligible model therefore receives weight 1.

calculate_model_weights <- function(
    diagnostics,
    fits,
    plausibility_grid = prediction_grid
) {

  required_columns <- c(
    "model_key",
    "model_name",
    "converged",
    "AICc"
  )

  missing_columns <- setdiff(
    required_columns,
    names(diagnostics)
  )

  if (length(missing_columns) > 0L) {
    stop(
      paste0(
        "Missing diagnostic columns: ",
        paste(
          missing_columns,
          collapse = ", "
        )
      )
    )
  }


  plausibility_table <- imap_dfr(
    fits,

    function(
        fit_result,
        model_key
    ) {

      tibble(
        model_key = model_key,

        biologically_plausible =
          assess_biological_plausibility(
            fit_result = fit_result,
            model_key = model_key,
            n_grid = plausibility_grid
          )
      )
    }
  )


  diagnostics <- diagnostics %>%
    select(
      -any_of(
        c(
          "biologically_plausible",
          "eligible",
          "delta_aicc",
          "relative_likelihood",
          "akaike_weight"
        )
      )
    ) %>%
    left_join(
      plausibility_table,
      by = "model_key"
    ) %>%
    mutate(
      biologically_plausible =
        replace_na(
          biologically_plausible,
          FALSE
        ),

      eligible =
        converged &
        is.finite(AICc) &
        biologically_plausible
    )


  if (!any(diagnostics$eligible)) {
    stop(
      paste0(
        "No candidate model satisfied convergence, finite AICc, ",
        "and biological-plausibility requirements."
      )
    )
  }


  minimum_aicc <- min(
    diagnostics$AICc[
      diagnostics$eligible
    ]
  )


  diagnostics %>%
    mutate(
      delta_aicc = if_else(
        eligible,
        AICc - minimum_aicc,
        Inf
      ),

      relative_likelihood = if_else(
        eligible,
        exp(
          -0.5 * delta_aicc
        ),
        0
      )
    ) %>%
    mutate(
      akaike_weight =
        relative_likelihood /
        sum(relative_likelihood)
    )
}


# ------------------------------------------------------------
# 5. Predict candidate models for one zone
# ------------------------------------------------------------

predict_zone_candidates <- function(
    zone_result,
    new_n_rate = prediction_grid
) {

  fits <- zone_result$fits
  diagnostics <- zone_result$diagnostics


  weighted_diagnostics <-
    calculate_model_weights(
      diagnostics = diagnostics,
      fits = fits,
      plausibility_grid = new_n_rate
    )


  candidate_predictions <- imap_dfr(
    fits,

    function(
        fit_result,
        model_key
    ) {

      model_information <-
        weighted_diagnostics %>%
        filter(
          .data$model_key ==
            .env$model_key
        )


      if (nrow(model_information) != 1L) {
        stop(
          paste(
            "Expected one diagnostic row for model:",
            model_key
          )
        )
      }


      tibble(
        model_key = model_key,
        model_name =
          fit_result$model_name,
        n_rate = new_n_rate,

        predicted_yield =
          predict_candidate_model(
            fit_result = fit_result,
            new_n_rate = new_n_rate
          ),

        converged =
          isTRUE(
            fit_result$converged
          ),

        biologically_plausible =
          model_information$
            biologically_plausible,

        eligible =
          model_information$eligible,

        AICc =
          model_information$AICc,

        delta_aicc =
          model_information$delta_aicc,

        akaike_weight =
          model_information$
            akaike_weight
      )
    }
  )


  candidate_predictions
}


# ------------------------------------------------------------
# 6. Build model-averaged response for one zone
# ------------------------------------------------------------

# Akaike weights are defined for the complete candidate models.
# If an eligible model has no finite prediction at an individual
# N rate, the weights of the models with available predictions are
# renormalized locally. The original Akaike weights remain unchanged
# in the candidate-prediction output.

average_zone_predictions <- function(
    candidate_predictions
) {

  candidate_predictions %>%
    mutate(
      prediction_available =
        eligible &
        is.finite(predicted_yield) &
        akaike_weight > 0,

      local_weight_numerator =
        if_else(
          prediction_available,
          akaike_weight,
          0
        )
    ) %>%
    group_by(
      n_rate
    ) %>%
    mutate(
      available_weight =
        sum(
          local_weight_numerator
        ),

      local_weight =
        if_else(
          available_weight > 0,
          local_weight_numerator /
            available_weight,
          0
        )
    ) %>%
    summarise(
      model_averaged_yield =
        if (
          first(
            available_weight
          ) > 0
        ) {
          sum(
            local_weight *
              predicted_yield,
            na.rm = TRUE
          )
        } else {
          NA_real_
        },

      available_weight =
        first(
          available_weight
        ),

      n_models_available =
        sum(
          prediction_available
        ),

      .groups = "drop"
    )
}


# ------------------------------------------------------------
# 7. Model-average one experimental dataset
# ------------------------------------------------------------

model_average_one_dataset <- function(
    fitted_dataset,
    new_n_rate = prediction_grid
) {

  identifiers <-
    fitted_dataset$identifiers


  if (nrow(identifiers) != 1L) {
    stop(
      paste0(
        "The fitted object contains invalid ",
        "dataset identifiers."
      )
    )
  }


  zone_outputs <- imap(
    fitted_dataset$zones,

    function(
        zone_result,
        zone_name
    ) {

      candidate_predictions <-
        predict_zone_candidates(
          zone_result = zone_result,
          new_n_rate = new_n_rate
        ) %>%
        mutate(
          zone = zone_name,
          .before = model_key
        )


      averaged_predictions <-
        average_zone_predictions(
          candidate_predictions
        ) %>%
        mutate(
          zone = zone_name,
          .before = n_rate
        )


      weighted_diagnostics <-
        calculate_model_weights(
          diagnostics =
            zone_result$diagnostics,
          fits =
            zone_result$fits,
          plausibility_grid =
            new_n_rate
        ) %>%
        mutate(
          zone = zone_name,
          .before = model_key
        )


      list(
        candidate_predictions =
          candidate_predictions,

        averaged_predictions =
          averaged_predictions,

        weighted_diagnostics =
          weighted_diagnostics
      )
    }
  )


  candidate_predictions <- map_dfr(
    zone_outputs,
    "candidate_predictions"
  )


  candidate_predictions <- bind_cols(
    identifiers[
      rep(
        1L,
        nrow(candidate_predictions)
      ),
    ],
    candidate_predictions
  ) %>%
    relocate(
      experimental_dataset_id,
      study_component,
      environment_id,
      replicates_per_rate,
      simulation_repetition,
      simulation_seed,
      zone
    )


  averaged_predictions <- map_dfr(
    zone_outputs,
    "averaged_predictions"
  )


  averaged_predictions <- bind_cols(
    identifiers[
      rep(
        1L,
        nrow(averaged_predictions)
      ),
    ],
    averaged_predictions
  ) %>%
    relocate(
      experimental_dataset_id,
      study_component,
      environment_id,
      replicates_per_rate,
      simulation_repetition,
      simulation_seed,
      zone
    )


  weighted_diagnostics <- map_dfr(
    zone_outputs,
    "weighted_diagnostics"
  )


  weighted_diagnostics <- bind_cols(
    identifiers[
      rep(
        1L,
        nrow(weighted_diagnostics)
      ),
    ],
    weighted_diagnostics
  ) %>%
    relocate(
      experimental_dataset_id,
      study_component,
      environment_id,
      replicates_per_rate,
      simulation_repetition,
      simulation_seed,
      zone
    )


  list(
    identifiers =
      identifiers,

    candidate_predictions =
      candidate_predictions,

    averaged_predictions =
      averaged_predictions,

    weighted_diagnostics =
      weighted_diagnostics
  )
}


# ------------------------------------------------------------
# 8. Apply model averaging to all fitted datasets
# ------------------------------------------------------------

model_average_objects <- map(
  model_fits,
  model_average_one_dataset,
  new_n_rate = prediction_grid
)


candidate_model_predictions <- map_dfr(
  model_average_objects,
  "candidate_predictions"
)


model_averaged_curves <- map_dfr(
  model_average_objects,
  "averaged_predictions"
)


model_weight_summary <- map_dfr(
  model_average_objects,
  "weighted_diagnostics"
)


# ------------------------------------------------------------
# 9. Model-support summaries
# ------------------------------------------------------------

best_model_summary <- model_weight_summary %>%
  filter(
    eligible
  ) %>%
  group_by(
    experimental_dataset_id,
    study_component,
    environment_id,
    replicates_per_rate,
    simulation_repetition,
    simulation_seed,
    zone
  ) %>%
  slice_max(
    order_by = akaike_weight,
    n = 1L,
    with_ties = FALSE
  ) %>%
  ungroup() %>%
  transmute(
    experimental_dataset_id,
    study_component,
    environment_id,
    replicates_per_rate,
    simulation_repetition,
    simulation_seed,
    zone,
    best_model_key =
      model_key,
    best_model_name =
      model_name,
    best_model_AICc =
      AICc,
    best_model_weight =
      akaike_weight
  )


model_support_summary <-
  model_weight_summary %>%
  group_by(
    model_key,
    model_name
  ) %>%
  summarise(
    mean_weight =
      mean(akaike_weight),

    median_weight =
      median(akaike_weight),

    maximum_weight =
      max(akaike_weight),

    .groups = "drop"
  )


best_model_frequency <-
  best_model_summary %>%
  count(
    best_model_key,
    best_model_name,
    name = "n_best"
  ) %>%
  mutate(
    proportion_best =
      n_best /
      nrow(best_model_summary)
  ) %>%
  rename(
    model_key =
      best_model_key,
    model_name =
      best_model_name
  )


model_support_summary <-
  model_support_summary %>%
  left_join(
    best_model_frequency,
    by = c(
      "model_key",
      "model_name"
    )
  ) %>%
  mutate(
    n_best =
      replace_na(
        n_best,
        0L
      ),

    proportion_best =
      replace_na(
        proportion_best,
        0
      )
  ) %>%
  arrange(
    desc(mean_weight)
  )


model_support_by_replication <-
  model_weight_summary %>%
  group_by(
    replicates_per_rate,
    model_key,
    model_name
  ) %>%
  summarise(
    mean_weight =
      mean(akaike_weight),

    median_weight =
      median(akaike_weight),

    mean_eligible =
      mean(eligible),

    .groups = "drop"
  ) %>%
  arrange(
    replicates_per_rate,
    desc(mean_weight)
  )


# ------------------------------------------------------------
# 10. Prediction and plausibility summaries
# ------------------------------------------------------------

prediction_availability <-
  model_averaged_curves %>%
  group_by(
    experimental_dataset_id,
    study_component,
    environment_id,
    replicates_per_rate,
    simulation_repetition,
    simulation_seed,
    zone
  ) %>%
  summarise(
    minimum_available_weight =
      min(available_weight),

    mean_available_weight =
      mean(available_weight),

    minimum_models_available =
      min(n_models_available),

    missing_model_average_predictions =
      sum(
        !is.finite(
          model_averaged_yield
        )
      ),

    .groups = "drop"
  )


plausibility_summary <-
  model_weight_summary %>%
  group_by(
    model_name
  ) %>%
  summarise(
    fitted_models =
      n(),

    converged_models =
      sum(converged),

    plausible_models =
      sum(
        biologically_plausible
      ),

    eligible_models =
      sum(eligible),

    excluded_for_plausibility =
      sum(
        converged &
          is.finite(AICc) &
          !biologically_plausible
      ),

    .groups = "drop"
  )


# ------------------------------------------------------------
# 11. Validation
# ------------------------------------------------------------

n_zones <- n_distinct(
  model_averaged_curves$zone
)

n_candidate_models <- n_distinct(
  model_weight_summary$model_key
)


expected_curve_rows <-
  length(model_fits) *
  n_zones *
  length(prediction_grid)


expected_candidate_rows <-
  expected_curve_rows *
  n_candidate_models


stopifnot(
  n_zones == 2L,
  n_candidate_models == 4L,

  nrow(model_averaged_curves) ==
    expected_curve_rows,

  nrow(candidate_model_predictions) ==
    expected_candidate_rows,

  all(
    is.finite(
      model_averaged_curves$
        model_averaged_yield
    )
  ),

  all(
    model_averaged_curves$
      available_weight > 0
  ),

  all(
    model_averaged_curves$
      n_models_available >= 1L
  )
)


weight_checks <- model_weight_summary %>%
  group_by(
    experimental_dataset_id,
    zone
  ) %>%
  summarise(
    n_eligible =
      sum(eligible),

    weight_sum =
      sum(akaike_weight),

    excluded_weight =
      sum(
        akaike_weight[
          !eligible
        ]
      ),

    .groups = "drop"
  )


stopifnot(
  all(
    weight_checks$n_eligible >= 1L
  ),

  all(
    abs(
      weight_checks$weight_sum -
        1
    ) < 1e-8
  ),

  all(
    abs(
      weight_checks$excluded_weight
    ) < 1e-12
  )
)


# ------------------------------------------------------------
# 12. Save Module 03 outputs
# ------------------------------------------------------------

saveRDS(
  model_average_objects,
  file.path(
    data_dir,
    "model_average_objects.rds"
  )
)


write_csv(
  candidate_model_predictions,
  file.path(
    data_dir,
    "candidate_model_predictions.csv"
  )
)


write_csv(
  model_averaged_curves,
  file.path(
    data_dir,
    "model_averaged_curves.csv"
  )
)


write_csv(
  model_support_by_replication,
  file.path(
    data_dir,
    "model_support_by_replication.csv"
  )
)


write_csv(
  model_weight_summary,
  file.path(
    data_dir,
    "model_weight_summary.csv"
  )
)


write_csv(
  best_model_summary,
  file.path(
    data_dir,
    "best_model_summary.csv"
  )
)


write_csv(
  model_support_summary,
  file.path(
    data_dir,
    "model_support_summary.csv"
  )
)


write_csv(
  prediction_availability,
  file.path(
    data_dir,
    "prediction_availability.csv"
  )
)


write_csv(
  plausibility_summary,
  file.path(
    data_dir,
    "plausibility_summary.csv"
  )
)


saveRDS(
  list(
    model_average_objects =
      model_average_objects,

    candidate_model_predictions =
      candidate_model_predictions,

    model_averaged_curves =
      model_averaged_curves,

    model_weight_summary =
      model_weight_summary,

    model_support_by_replication =
      model_support_by_replication,

    best_model_summary =
      best_model_summary,

    model_support_summary =
      model_support_summary,

    prediction_availability =
      prediction_availability,

    plausibility_summary =
      plausibility_summary
  ),

  file.path(
    data_dir,
    "module_03_results.rds"
  )
)


# ------------------------------------------------------------
# 13. Console summary
# ------------------------------------------------------------

cat(
  "\n============================================================\n",
  "Module 03 completed successfully.\n",
  "============================================================\n",
  "Experimental datasets model-averaged: ",
  length(model_average_objects),
  "\n",
  "Model-averaged zone curves: ",
  n_distinct(
    interaction(
      model_averaged_curves$
        experimental_dataset_id,
      model_averaged_curves$zone,
      drop = TRUE
    )
  ),
  "\n",
  "Candidate prediction rows: ",
  nrow(candidate_model_predictions),
  "\n",
  "Model-averaged prediction rows: ",
  nrow(model_averaged_curves),
  "\n",
  "Missing model-averaged predictions: ",
  sum(
    !is.finite(
      model_averaged_curves$
        model_averaged_yield
    )
  ),
  "\n",
  "============================================================\n\n",
  sep = ""
)


print(
  model_support_summary,
  n = nrow(
    model_support_summary
  )
)


cat(
  "\nBiological plausibility summary:\n"
)


print(
  plausibility_summary,
  n = nrow(
    plausibility_summary
  )
)