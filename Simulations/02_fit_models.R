# ============================================================
# 02_fit_models.R
#
# CANDIDATE NITROGEN-RESPONSE MODEL FITTING
# ============================================================
#
# Fits four candidate nitrogen-response models separately to each
# management zone within every simulated experimental dataset:
#
#   1. Quadratic
#   2. Linear plateau
#   3. Quadratic plateau
#   4. Mitscherlich
#
# The module retains fitted model objects and fit diagnostics for
# subsequent model averaging and economic analysis.
# ============================================================


# ------------------------------------------------------------
# 1. Required packages and objects
# ------------------------------------------------------------

required_packages <- c(
  "dplyr",
  "tidyr",
  "purrr",
  "tibble",
  "readr",
  "minpack.lm"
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
  "simulated_data",
  "nitrogen_rates",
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
      ". Source 00_config.R and 01_generate_data.R ",
      "before 02_fit_models.R."
    )
  )
}


# ------------------------------------------------------------
# 2. Fitting controls
# ------------------------------------------------------------

minimum_unique_n_rates <- 4L

nls_control <- minpack.lm::nls.lm.control(
  maxiter = 1000,
  ftol = 1e-10,
  ptol = 1e-10,
  gtol = 1e-10
)

lower_n_bound <- optimization_bounds[1]
upper_n_bound <- optimization_bounds[2]


# ------------------------------------------------------------
# 3. Helper functions
# ------------------------------------------------------------

clamp <- function(
    x,
    lower,
    upper
) {

  pmax(
    lower,
    pmin(
      upper,
      x
    )
  )
}


safe_loglik <- function(model) {

  tryCatch(
    logLik(model),
    error = function(e) NULL
  )
}


calculate_aicc <- function(model) {

  ll <- safe_loglik(model)

  if (is.null(ll)) {
    return(
      tibble(
        log_likelihood = NA_real_,
        n_parameters = NA_integer_,
        AIC = NA_real_,
        AICc = NA_real_
      )
    )
  }

  n <- stats::nobs(model)
  k <- attr(ll, "df")
  aic <- stats::AIC(model)

  correction_denominator <- n - k - 1

  aicc <- if (
    is.finite(correction_denominator) &&
      correction_denominator > 0
  ) {
    aic +
      (2 * k * (k + 1)) /
      correction_denominator
  } else {
    Inf
  }

  tibble(
    log_likelihood = as.numeric(ll),
    n_parameters = as.integer(k),
    AIC = as.numeric(aic),
    AICc = as.numeric(aicc)
  )
}


extract_fit_statistics <- function(
    model,
    observed,
    predicted
) {

  residuals <- observed - predicted

  tibble(
    n_observations = length(observed),
    residual_df = stats::df.residual(model),
    RSS = sum(residuals^2),
    RMSE = sqrt(mean(residuals^2)),
    MAE = mean(abs(residuals))
  )
}


make_failed_fit <- function(
    model_name,
    message
) {

  list(
    model_name = model_name,
    converged = FALSE,
    model = NULL,
    message = message
  )
}


make_successful_fit <- function(
    model_name,
    model,
    message = NA_character_
) {

  list(
    model_name = model_name,
    converged = TRUE,
    model = model,
    message = message
  )
}


# ------------------------------------------------------------
# 4. Candidate-model response functions
# ------------------------------------------------------------

linear_plateau_response <- function(
    n_rate,
    intercept,
    slope,
    plateau_n
) {

  intercept +
    slope * pmin(
      n_rate,
      plateau_n
    )
}


quadratic_plateau_response <- function(
    n_rate,
    plateau_yield,
    plateau_n,
    curvature
) {

  n_below_plateau <- pmin(
    n_rate,
    plateau_n
  )

  plateau_yield +
    curvature *
    (
      n_below_plateau -
        plateau_n
    )^2
}


mitscherlich_response <- function(
    n_rate,
    asymptote,
    amplitude,
    rate_constant
) {

  asymptote -
    amplitude *
    exp(
      -rate_constant * n_rate
    )
}


# ------------------------------------------------------------
# 5. Starting-value helper
# ------------------------------------------------------------

derive_starting_values <- function(dat) {

  dat_summary <- dat %>%
    group_by(n_rate) %>%
    summarise(
      mean_yield = mean(observed_yield),
      .groups = "drop"
    ) %>%
    arrange(n_rate)

  min_n <- min(dat_summary$n_rate)
  max_n <- max(dat_summary$n_rate)

  yield_at_min_n <- dat_summary$mean_yield[
    which.min(dat_summary$n_rate)
  ]

  maximum_mean_yield <- max(
    dat_summary$mean_yield
  )

  minimum_mean_yield <- min(
    dat_summary$mean_yield
  )

  yield_range <-
    maximum_mean_yield -
    minimum_mean_yield

  if (
    !is.finite(yield_range) ||
      yield_range <= 0
  ) {

    yield_range <- max(
      stats::sd(
        dat$observed_yield
      ),
      0.1,
      na.rm = TRUE
    )
  }

  approximate_slope <- (
    dat_summary$mean_yield[
      which.max(dat_summary$n_rate)
    ] -
      yield_at_min_n
  ) /
    max(
      max_n - min_n,
      1
    )

  approximate_slope <- max(
    approximate_slope,
    1e-4
  )

  plateau_candidates <- unique(
    clamp(
      c(
        dat_summary$n_rate[
          dat_summary$n_rate >
            lower_n_bound &
            dat_summary$n_rate <
            upper_n_bound
        ],
        dat_summary$n_rate[
          which.max(
            dat_summary$mean_yield
          )
        ]
      ),
      lower_n_bound + 1,
      upper_n_bound - 1
    )
  )

  list(
    intercept = yield_at_min_n,
    maximum_mean_yield =
      maximum_mean_yield,
    yield_range = yield_range,
    slope = approximate_slope,
    plateau_candidates =
      plateau_candidates
  )
}


# ------------------------------------------------------------
# 6. Quadratic model
# ------------------------------------------------------------

fit_quadratic_model <- function(dat) {

  fit <- tryCatch(
    lm(
      observed_yield ~
        n_rate +
        I(n_rate^2),
      data = dat
    ),
    error = function(e) e
  )

  if (inherits(fit, "error")) {
    return(
      make_failed_fit(
        model_name = "Quadratic",
        message = conditionMessage(fit)
      )
    )
  }

  coefficients <- coef(fit)

  if (
    any(!is.finite(coefficients)) ||
      length(coefficients) != 3L
  ) {

    return(
      make_failed_fit(
        model_name = "Quadratic",
        message =
          "Quadratic coefficients were not finite."
      )
    )
  }

  make_successful_fit(
    model_name = "Quadratic",
    model = fit
  )
}


# ------------------------------------------------------------
# 7. Linear-plateau model
# ------------------------------------------------------------

fit_linear_plateau_model <- function(dat) {

  starts <- derive_starting_values(dat)

  start_grid <- expand_grid(
    intercept_start = c(
      starts$intercept,
      starts$intercept - 0.25,
      starts$intercept + 0.25
    ),

    slope_start = c(
      starts$slope,
      max(
        starts$slope * 0.5,
        1e-4
      ),
      starts$slope * 1.5
    ),

    plateau_n_start =
      starts$plateau_candidates
  )

  candidate_fits <- pmap(
    start_grid,

    function(
        intercept_start,
        slope_start,
        plateau_n_start
    ) {

      tryCatch(
        minpack.lm::nlsLM(
          observed_yield ~
            intercept +
            slope *
            pmin(
              n_rate,
              plateau_n
            ),

          data = dat,

          start = list(
            intercept =
              intercept_start,
            slope =
              slope_start,
            plateau_n =
              plateau_n_start
          ),

          lower = c(
            intercept = -Inf,
            slope = 0,
            plateau_n =
              lower_n_bound
          ),

          upper = c(
            intercept = Inf,
            slope = Inf,
            plateau_n =
              upper_n_bound
          ),

          control = nls_control
        ),

        error = function(e) NULL
      )
    }
  )

  candidate_fits <- compact(
    candidate_fits
  )

  if (length(candidate_fits) == 0L) {
    return(
      make_failed_fit(
        model_name =
          "Linear plateau",
        message =
          paste0(
            "All linear-plateau ",
            "starting values failed."
          )
      )
    )
  }

  candidate_aic <- map_dbl(
    candidate_fits,

    function(x) {

      out <- tryCatch(
        AIC(x),
        error = function(e) Inf
      )

      ifelse(
        is.finite(out),
        out,
        Inf
      )
    }
  )

  best_fit <- candidate_fits[[which.min(candidate_aic)]]

  make_successful_fit(
    model_name = "Linear plateau",
    model = best_fit
  )
}


# ------------------------------------------------------------
# 8. Quadratic-plateau model
# ------------------------------------------------------------

fit_quadratic_plateau_model <- function(dat) {

  starts <- derive_starting_values(dat)

  curvature_starts <- c(
    -0.00003,
    -0.00006,
    -0.00012,
    -0.00020,
    -0.00035
  )

  start_grid <- expand_grid(
    plateau_yield_start = c(
      starts$maximum_mean_yield,
      starts$maximum_mean_yield +
        0.25
    ),

    plateau_n_start =
      starts$plateau_candidates,

    curvature_start =
      curvature_starts
  )

  candidate_fits <- pmap(
    start_grid,

    function(
        plateau_yield_start,
        plateau_n_start,
        curvature_start
    ) {

      tryCatch(
        minpack.lm::nlsLM(
          observed_yield ~
            plateau_yield +
            curvature *
            (
              pmin(
                n_rate,
                plateau_n
              ) -
                plateau_n
            )^2,

          data = dat,

          start = list(
            plateau_yield =
              plateau_yield_start,
            plateau_n =
              plateau_n_start,
            curvature =
              curvature_start
          ),

          lower = c(
            plateau_yield = -Inf,
            plateau_n =
              lower_n_bound,
            curvature = -Inf
          ),

          upper = c(
            plateau_yield = Inf,
            plateau_n =
              upper_n_bound,
            curvature = -1e-10
          ),

          control = nls_control
        ),

        error = function(e) NULL
      )
    }
  )

  candidate_fits <- compact(
    candidate_fits
  )

  if (length(candidate_fits) == 0L) {
    return(
      make_failed_fit(
        model_name =
          "Quadratic plateau",
        message =
          paste0(
            "All quadratic-plateau ",
            "starting values failed."
          )
      )
    )
  }

  candidate_aic <- map_dbl(
    candidate_fits,

    function(x) {

      out <- tryCatch(
        AIC(x),
        error = function(e) Inf
      )

      ifelse(
        is.finite(out),
        out,
        Inf
      )
    }
  )

  best_fit <- candidate_fits[[which.min(candidate_aic)]]

  make_successful_fit(
    model_name =
      "Quadratic plateau",
    model = best_fit
  )
}


# ------------------------------------------------------------
# 9. Mitscherlich model
# ------------------------------------------------------------

fit_mitscherlich_model <- function(dat) {

  starts <- derive_starting_values(dat)

  asymptote_starts <- c(
    starts$maximum_mean_yield,
    starts$maximum_mean_yield +
      0.25,
    starts$maximum_mean_yield +
      0.75
  )

  amplitude_starts <- c(
    max(
      starts$yield_range,
      0.25
    ),
    max(
      starts$yield_range * 1.5,
      0.25
    ),
    max(
      starts$maximum_mean_yield -
        starts$intercept,
      0.25
    )
  )

  rate_starts <- c(
    0.003,
    0.0075,
    0.015,
    0.030
  )

  start_grid <- expand_grid(
    asymptote_start =
      asymptote_starts,
    amplitude_start =
      amplitude_starts,
    rate_start =
      rate_starts
  )

  candidate_fits <- pmap(
    start_grid,

    function(
        asymptote_start,
        amplitude_start,
        rate_start
    ) {

      tryCatch(
        minpack.lm::nlsLM(
          observed_yield ~
            asymptote -
            amplitude *
            exp(
              -rate_constant *
                n_rate
            ),

          data = dat,

          start = list(
            asymptote =
              asymptote_start,
            amplitude =
              amplitude_start,
            rate_constant =
              rate_start
          ),

          lower = c(
            asymptote = -Inf,
            amplitude = 0,
            rate_constant = 1e-6
          ),

          upper = c(
            asymptote = Inf,
            amplitude = Inf,
            rate_constant = 1
          ),

          control = nls_control
        ),

        error = function(e) NULL
      )
    }
  )

  candidate_fits <- compact(
    candidate_fits
  )

  if (length(candidate_fits) == 0L) {
    return(
      make_failed_fit(
        model_name = "Mitscherlich",
        message =
          paste0(
            "All Mitscherlich ",
            "starting values failed."
          )
      )
    )
  }

  candidate_aic <- map_dbl(
    candidate_fits,

    function(x) {

      out <- tryCatch(
        AIC(x),
        error = function(e) Inf
      )

      ifelse(
        is.finite(out),
        out,
        Inf
      )
    }
  )

  best_fit <- candidate_fits[[which.min(candidate_aic)]]

  make_successful_fit(
    model_name = "Mitscherlich",
    model = best_fit
  )
}


# ------------------------------------------------------------
# 10. Fit all candidate models to one zone
# ------------------------------------------------------------

fit_candidate_models <- function(dat) {

  required_columns <- c(
    "n_rate",
    "observed_yield"
  )

  missing_columns <- setdiff(
    required_columns,
    names(dat)
  )

  if (length(missing_columns) > 0L) {
    stop(
      paste0(
        "Missing required columns: ",
        paste(
          missing_columns,
          collapse = ", "
        )
      )
    )
  }

  dat <- dat %>%
    filter(
      is.finite(n_rate),
      is.finite(observed_yield)
    ) %>%
    arrange(n_rate)

  if (
    n_distinct(dat$n_rate) <
      minimum_unique_n_rates
  ) {

    stop(
      paste0(
        "At least ",
        minimum_unique_n_rates,
        " unique N rates are required."
      )
    )
  }

  list(
    quadratic =
      fit_quadratic_model(dat),

    linear_plateau =
      fit_linear_plateau_model(dat),

    quadratic_plateau =
      fit_quadratic_plateau_model(dat),

    mitscherlich =
      fit_mitscherlich_model(dat)
  )
}


# ------------------------------------------------------------
# 11. Prediction from fitted candidates
# ------------------------------------------------------------

predict_candidate_model <- function(
    fit_result,
    new_n_rate
) {

  if (
    !isTRUE(fit_result$converged) ||
      is.null(fit_result$model)
  ) {

    return(
      rep(
        NA_real_,
        length(new_n_rate)
      )
    )
  }

  predictions <- tryCatch(
    predict(
      fit_result$model,
      newdata = data.frame(
        n_rate = new_n_rate
      )
    ),

    error = function(e) {
      rep(
        NA_real_,
        length(new_n_rate)
      )
    }
  )

  as.numeric(predictions)
}


# ------------------------------------------------------------
# 12. Candidate-model diagnostics
# ------------------------------------------------------------

summarise_candidate_fit <- function(
    fit_result,
    dat
) {

  if (
    !isTRUE(fit_result$converged) ||
      is.null(fit_result$model)
  ) {

    return(
      tibble(
        model_name =
          fit_result$model_name,
        converged = FALSE,
        convergence_message =
          fit_result$message,
        n_observations =
          nrow(dat),
        residual_df =
          NA_integer_,
        RSS = NA_real_,
        RMSE = NA_real_,
        MAE = NA_real_,
        log_likelihood =
          NA_real_,
        n_parameters =
          NA_integer_,
        AIC = Inf,
        AICc = Inf
      )
    )
  }

  fitted_values <-
    predict_candidate_model(
      fit_result = fit_result,
      new_n_rate = dat$n_rate
    )

  fit_statistics <-
    extract_fit_statistics(
      model = fit_result$model,
      observed =
        dat$observed_yield,
      predicted =
        fitted_values
    )

  information_criteria <-
    calculate_aicc(
      fit_result$model
    )

  bind_cols(
    tibble(
      model_name =
        fit_result$model_name,
      converged = TRUE,
      convergence_message =
        fit_result$message
    ),
    fit_statistics,
    information_criteria
  )
}


# ------------------------------------------------------------
# 13. Fit one experimental dataset
# ------------------------------------------------------------

fit_one_experimental_dataset <- function(dat) {

  required_identifier_columns <- c(
    "experimental_dataset_id",
    "study_component",
    "environment_id",
    "replicates_per_rate",
    "simulation_repetition",
    "simulation_seed"
  )

  missing_identifier_columns <-
    setdiff(
      required_identifier_columns,
      names(dat)
    )

  if (
    length(
      missing_identifier_columns
    ) > 0L
  ) {

    stop(
      paste0(
        "Experimental dataset is missing identifiers: ",
        paste(
          missing_identifier_columns,
          collapse = ", "
        )
      )
    )
  }

  dataset_identifiers <- dat %>%
    distinct(
      experimental_dataset_id,
      study_component,
      environment_id,
      replicates_per_rate,
      simulation_repetition,
      simulation_seed
    )

  if (
    nrow(dataset_identifiers) != 1L
  ) {

    stop(
      paste0(
        "The supplied data must contain exactly ",
        "one experimental dataset."
      )
    )
  }

  zone_fits <- dat %>%
    group_by(zone) %>%
    group_split() %>%
    set_names(
      map_chr(
        .,
        ~ unique(.x$zone)
      )
    ) %>%
    map(
      function(zone_data) {

        fits <-
          fit_candidate_models(
            zone_data
          )

        diagnostics <-
          imap_dfr(
            fits,

            function(
                fit_result,
                model_key
            ) {

              summarise_candidate_fit(
                fit_result =
                  fit_result,
                dat =
                  zone_data
              ) %>%
                mutate(
                  model_key =
                    model_key,
                  .before =
                    model_name
                )
            }
          )

        list(
          fits = fits,
          diagnostics =
            diagnostics
        )
      }
    )

  list(
    identifiers =
      dataset_identifiers,
    zones =
      zone_fits
  )
}


# ------------------------------------------------------------
# 14. Fit all simulated experimental datasets
# ------------------------------------------------------------

dataset_list <- simulated_data %>%
  group_by(
    experimental_dataset_id
  ) %>%
  group_split()


model_fits <- map(
  dataset_list,
  fit_one_experimental_dataset
)


# ------------------------------------------------------------
# 15. Extract model diagnostics
# ------------------------------------------------------------

extract_dataset_diagnostics <- function(
    fitted_dataset
) {

  identifiers <-
    fitted_dataset$identifiers

  imap_dfr(
    fitted_dataset$zones,

    function(
        zone_result,
        zone_name
    ) {

      diagnostic_rows <-
        zone_result$diagnostics %>%
        mutate(
          zone = zone_name,
          .before = model_key
        )

      bind_cols(
        identifiers[
          rep(
            1,
            nrow(diagnostic_rows)
          ),
        ],
        diagnostic_rows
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
    }
  )
}


model_diagnostics <- map_dfr(
  model_fits,
  extract_dataset_diagnostics
)


# ------------------------------------------------------------
# 16. AICc differences and Akaike weights
# ------------------------------------------------------------

# These weights describe support for the candidate models fitted
# to the original simulated datasets. Model weights are recomputed
# whenever candidate models are refitted to resampled data.

model_diagnostics <- model_diagnostics %>%
  group_by(
    experimental_dataset_id,
    study_component,
    environment_id,
    replicates_per_rate,
    simulation_repetition,
    simulation_seed,
    zone
  ) %>%
  mutate(
    finite_aicc =
      converged &
      is.finite(AICc),

    minimum_aicc =
      if (any(finite_aicc)) {
        min(
          AICc[finite_aicc]
        )
      } else {
        Inf
      },

    delta_aicc =
      if_else(
        finite_aicc,
        AICc - minimum_aicc,
        Inf
      ),

    relative_likelihood =
      if_else(
        is.finite(delta_aicc),
        exp(
          -0.5 * delta_aicc
        ),
        0
      ),

    akaike_weight =
      if (
        sum(
          relative_likelihood
        ) > 0
      ) {
        relative_likelihood /
          sum(
            relative_likelihood
          )
      } else {
        0
      }
  ) %>%
  ungroup()


# ------------------------------------------------------------
# 17. Validation
# ------------------------------------------------------------

n_candidate_models <- 4L

expected_number_of_zone_model_fits <-
  n_distinct(
    simulated_data$
      experimental_dataset_id
  ) *
  n_distinct(
    simulated_data$zone
  ) *
  n_candidate_models


stopifnot(
  nrow(model_diagnostics) ==
    expected_number_of_zone_model_fits
)


weight_checks <- model_diagnostics %>%
  group_by(
    experimental_dataset_id,
    zone
  ) %>%
  summarise(
    n_converged =
      sum(converged),

    weight_sum =
      sum(akaike_weight),

    .groups = "drop"
  )


stopifnot(
  all(
    weight_checks$n_converged >= 1L
  ),

  all(
    abs(
      weight_checks$weight_sum -
        1
    ) < 1e-8
  )
)


dataset_structure_check <-
  model_diagnostics %>%
  group_by(
    experimental_dataset_id
  ) %>%
  summarise(
    n_zones =
      n_distinct(zone),

    n_zone_model_rows =
      n(),

    .groups = "drop"
  )


stopifnot(
  all(
    dataset_structure_check$
      n_zones == 2L
  ),

  all(
    dataset_structure_check$
      n_zone_model_rows ==
      2L * n_candidate_models
  )
)


# ------------------------------------------------------------
# 18. Convergence summaries
# ------------------------------------------------------------

convergence_summary <-
  model_diagnostics %>%
  group_by(
    model_name
  ) %>%
  summarise(
    attempted_fits =
      n(),

    converged_fits =
      sum(converged),

    failed_fits =
      sum(!converged),

    convergence_rate =
      mean(converged),

    median_AICc =
      if (
        any(
          is.finite(AICc)
        )
      ) {
        median(
          AICc[
            is.finite(AICc)
          ]
        )
      } else {
        NA_real_
      },

    .groups = "drop"
  ) %>%
  arrange(
    desc(
      convergence_rate
    ),
    model_name
  )


convergence_by_replication <-
  model_diagnostics %>%
  group_by(
    replicates_per_rate,
    model_name
  ) %>%
  summarise(
    attempted_fits =
      n(),

    converged_fits =
      sum(converged),

    failed_fits =
      sum(!converged),

    convergence_rate =
      mean(converged),

    .groups = "drop"
  ) %>%
  arrange(
    replicates_per_rate,
    model_name
  )


# ------------------------------------------------------------
# 19. Save Module 02 outputs
# ------------------------------------------------------------

saveRDS(
  model_fits,
  file.path(
    data_dir,
    "model_fits.rds"
  )
)


write_csv(
  model_diagnostics,
  file.path(
    data_dir,
    "model_diagnostics.csv"
  )
)


write_csv(
  convergence_summary,
  file.path(
    data_dir,
    "model_convergence_summary.csv"
  )
)


write_csv(
  convergence_by_replication,
  file.path(
    data_dir,
    "model_convergence_by_replication.csv"
  )
)


saveRDS(
  list(
    model_fits =
      model_fits,

    model_diagnostics =
      model_diagnostics,

    convergence_summary =
      convergence_summary,

    convergence_by_replication =
      convergence_by_replication
  ),

  file.path(
    data_dir,
    "module_02_results.rds"
  )
)


# ------------------------------------------------------------
# 20. Console summary
# ------------------------------------------------------------

cat(
  "\n============================================================\n",
  "Module 02 completed successfully.\n",
  "============================================================\n",
  "Experimental datasets fitted: ",
  length(model_fits),
  "\n",
  "Zone-model combinations attempted: ",
  nrow(model_diagnostics),
  "\n",
  "Successful model fits: ",
  sum(
    model_diagnostics$converged
  ),
  "\n",
  "Failed model fits: ",
  sum(
    !model_diagnostics$converged
  ),
  "\n",
  "============================================================\n\n",
  sep = ""
)


print(
  convergence_summary,
  n = nrow(
    convergence_summary
  )
)