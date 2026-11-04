# ============================================================
# 05_bootstrap_section_03.R
#
# BOOTSTRAP ECONOMIC OPTIMIZATION
# ============================================================
#
# Converts each successful bootstrap model-average into economic
# results across the configured nitrogen-price scenarios.
#
# For every N-price scenario, this section estimates:
#
#   - zone-specific economically optimal N rates,
#   - whole-field VRA profit and N application,
#   - jointly optimized uniform N rate and profit,
#   - gross economic benefit of VRA, and
#   - the difference in N application between uniform and VRA.
#
# VRA implementation cost and MERB are applied later to the
# bootstrap gross-benefit distribution.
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
  "select_grid_optimum",
  "calculate_model_averaged_profit",
  "zone_area_table",
  "crop_price",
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
      ". Source Module 04 before Bootstrap Section 03."
    )
  )
}


# ------------------------------------------------------------
# 2. Create zone profit curves for one N-price scenario
# ------------------------------------------------------------

create_bootstrap_zone_profit_curves <- function(
    averaged_predictions,
    nitrogen_price_value
) {

  required_columns <- c(
    "experimental_dataset_id",
    "study_component",
    "environment_id",
    "replicates_per_rate",
    "simulation_repetition",
    "simulation_seed",
    "bootstrap_replicate",
    "bootstrap_seed",
    "zone",
    "n_rate",
    "model_averaged_yield"
  )


  missing_columns <- setdiff(
    required_columns,
    names(
      averaged_predictions
    )
  )


  if (length(missing_columns) > 0L) {
    stop(
      paste0(
        "Model-averaged bootstrap curves are missing: ",
        paste(
          missing_columns,
          collapse = ", "
        )
      )
    )
  }


  if (
    length(nitrogen_price_value) != 1L ||
      !is.finite(nitrogen_price_value) ||
      nitrogen_price_value < 0
  ) {
    stop(
      "nitrogen_price_value must be a single non-negative finite value."
    )
  }


  result <- averaged_predictions %>%

    left_join(
      zone_area_table,
      by = "zone"
    ) %>%

    mutate(
      nitrogen_price =
        nitrogen_price_value,

      zone_profit =
        calculate_model_averaged_profit(
          predicted_yield =
            model_averaged_yield,

          n_rate =
            n_rate,

          crop_price_value =
            crop_price,

          nitrogen_price_value =
            nitrogen_price_value
        )
    )


  if (
    anyNA(
      result$area_share
    )
  ) {
    stop(
      "At least one bootstrap zone has no area share."
    )
  }


  if (
    any(
      !is.finite(
        result$zone_profit
      )
    )
  ) {
    stop(
      "Bootstrap zone-profit curves contain non-finite values."
    )
  }


  result
}


# ------------------------------------------------------------
# 3. Estimate zone-specific bootstrap optima
# ------------------------------------------------------------

estimate_bootstrap_zone_optima <- function(
    zone_profit_curves
) {

  zone_profit_curves %>%

    group_by(
      experimental_dataset_id,
      study_component,
      environment_id,
      replicates_per_rate,
      simulation_repetition,
      simulation_seed,
      bootstrap_replicate,
      bootstrap_seed,
      nitrogen_price,
      zone
    ) %>%

    group_modify(
      ~ {

        optimum <- select_grid_optimum(
          curve = .x,
          profit_column = "zone_profit",
          n_column = "n_rate"
        )


        tibble(
          bootstrap_zone_eonr =
            optimum$n_rate,

          bootstrap_zone_profit =
            optimum$zone_profit,

          bootstrap_zone_yield =
            optimum$model_averaged_yield,

          area_share =
            optimum$area_share,

          bootstrap_zone_eonr_at_lower_boundary =
            optimum$n_rate ==
            min(.x$n_rate),

          bootstrap_zone_eonr_at_upper_boundary =
            optimum$n_rate ==
            max(.x$n_rate)
        )
      }
    ) %>%

    ungroup()
}


# ------------------------------------------------------------
# 4. Calculate whole-field bootstrap VRA result
# ------------------------------------------------------------

calculate_bootstrap_vra_result <- function(
    zone_optima
) {

  zone_optima %>%

    group_by(
      experimental_dataset_id,
      study_component,
      environment_id,
      replicates_per_rate,
      simulation_repetition,
      simulation_seed,
      bootstrap_replicate,
      bootstrap_seed,
      nitrogen_price
    ) %>%

    summarise(
      bootstrap_vra_profit =
        sum(
          area_share *
            bootstrap_zone_profit
        ),

      bootstrap_vra_n_rate =
        sum(
          area_share *
            bootstrap_zone_eonr
        ),

      bootstrap_minimum_zone_eonr =
        min(
          bootstrap_zone_eonr
        ),

      bootstrap_maximum_zone_eonr =
        max(
          bootstrap_zone_eonr
        ),

      bootstrap_eonr_range =
        bootstrap_maximum_zone_eonr -
        bootstrap_minimum_zone_eonr,

      .groups = "drop"
    )
}


# ------------------------------------------------------------
# 5. Calculate whole-field uniform profit curve
# ------------------------------------------------------------

calculate_bootstrap_uniform_profit_curve <- function(
    zone_profit_curves
) {

  zone_profit_curves %>%

    group_by(
      experimental_dataset_id,
      study_component,
      environment_id,
      replicates_per_rate,
      simulation_repetition,
      simulation_seed,
      bootstrap_replicate,
      bootstrap_seed,
      nitrogen_price,
      n_rate
    ) %>%

    summarise(
      bootstrap_uniform_profit =
        sum(
          area_share *
            zone_profit
        ),

      .groups = "drop"
    )
}


# ------------------------------------------------------------
# 6. Estimate jointly optimized uniform N rate
# ------------------------------------------------------------

estimate_bootstrap_uniform_optimum <- function(
    uniform_profit_curve
) {

  uniform_profit_curve %>%

    group_by(
      experimental_dataset_id,
      study_component,
      environment_id,
      replicates_per_rate,
      simulation_repetition,
      simulation_seed,
      bootstrap_replicate,
      bootstrap_seed,
      nitrogen_price
    ) %>%

    group_modify(
      ~ {

        optimum <- select_grid_optimum(
          curve = .x,
          profit_column =
            "bootstrap_uniform_profit",
          n_column =
            "n_rate"
        )


        tibble(
          bootstrap_uniform_eonr =
            optimum$n_rate,

          bootstrap_uniform_profit =
            optimum$
              bootstrap_uniform_profit,

          bootstrap_uniform_eonr_at_lower_boundary =
            optimum$n_rate ==
            min(.x$n_rate),

          bootstrap_uniform_eonr_at_upper_boundary =
            optimum$n_rate ==
            max(.x$n_rate)
        )
      }
    ) %>%

    ungroup()
}


# ------------------------------------------------------------
# 7. Evaluate one bootstrap refit at one N price
# ------------------------------------------------------------

evaluate_bootstrap_refit_one_nitrogen_price <- function(
    bootstrap_refit,
    nitrogen_price_value
) {

  identifiers <-
    bootstrap_refit$identifiers


  if (
    !isTRUE(
      bootstrap_refit$success
    )
  ) {
    return(
      list(
        success = FALSE,
        stage =
          bootstrap_refit$stage,
        message =
          bootstrap_refit$message,
        identifiers =
          identifiers,
        nitrogen_price =
          nitrogen_price_value,
        zone_profit_curves = NULL,
        zone_optima = NULL,
        vra_result = NULL,
        uniform_profit_curve = NULL,
        uniform_result = NULL,
        gross_benefit_result = NULL
      )
    )
  }


  economic_result <- tryCatch(
    {

      zone_profit_curves <-
        create_bootstrap_zone_profit_curves(
          averaged_predictions =
            bootstrap_refit$
              averaged_predictions,

          nitrogen_price_value =
            nitrogen_price_value
        )


      zone_optima <-
        estimate_bootstrap_zone_optima(
          zone_profit_curves
        )


      vra_result <-
        calculate_bootstrap_vra_result(
          zone_optima
        )


      uniform_profit_curve <-
        calculate_bootstrap_uniform_profit_curve(
          zone_profit_curves
        )


      uniform_result <-
        estimate_bootstrap_uniform_optimum(
          uniform_profit_curve
        )


      gross_benefit_result <-
        vra_result %>%

        left_join(
          uniform_result,

          by = c(
            "experimental_dataset_id",
            "study_component",
            "environment_id",
            "replicates_per_rate",
            "simulation_repetition",
            "simulation_seed",
            "bootstrap_replicate",
            "bootstrap_seed",
            "nitrogen_price"
          )
        ) %>%

        mutate(
          bootstrap_delta_n =
            bootstrap_uniform_eonr -
            bootstrap_vra_n_rate,

          bootstrap_delta_profit =
            bootstrap_vra_profit -
            bootstrap_uniform_profit
        )


      list(
        zone_profit_curves =
          zone_profit_curves,

        zone_optima =
          zone_optima,

        vra_result =
          vra_result,

        uniform_profit_curve =
          uniform_profit_curve,

        uniform_result =
          uniform_result,

        gross_benefit_result =
          gross_benefit_result
      )
    },

    error = function(e) {
      e
    }
  )


  if (
    inherits(
      economic_result,
      "error"
    )
  ) {
    return(
      list(
        success = FALSE,
        stage = "economic_analysis",

        message =
          conditionMessage(
            economic_result
          ),

        identifiers =
          identifiers,

        nitrogen_price =
          nitrogen_price_value,

        zone_profit_curves = NULL,
        zone_optima = NULL,
        vra_result = NULL,
        uniform_profit_curve = NULL,
        uniform_result = NULL,
        gross_benefit_result = NULL
      )
    )
  }


  c(
    list(
      success = TRUE,
      stage = "completed",
      message = NA_character_,
      identifiers = identifiers,
      nitrogen_price =
        nitrogen_price_value
    ),
    economic_result
  )
}


# ------------------------------------------------------------
# 8. Evaluate one bootstrap refit across all N prices
# ------------------------------------------------------------

evaluate_one_bootstrap_refit <- function(
    bootstrap_refit,
    nitrogen_prices =
      nitrogen_price_values
) {

  identifiers <-
    bootstrap_refit$identifiers


  if (
    !isTRUE(
      bootstrap_refit$success
    )
  ) {
    return(
      list(
        success = FALSE,
        stage =
          bootstrap_refit$stage,
        message =
          bootstrap_refit$message,
        identifiers =
          identifiers,
        scenario_results = NULL,
        zone_optima = NULL,
        vra_result = NULL,
        uniform_result = NULL,
        gross_benefit_result = NULL
      )
    )
  }


  scenario_results <- map(
    nitrogen_prices,

    ~ evaluate_bootstrap_refit_one_nitrogen_price(
      bootstrap_refit =
        bootstrap_refit,
      nitrogen_price_value =
        .x
    )
  )


  scenario_success <- map_lgl(
    scenario_results,
    "success"
  )


  if (
    !all(
      scenario_success
    )
  ) {

    first_failure <-
      scenario_results[[
          which(
            !scenario_success
          )[1]
        ]]


    return(
      list(
        success = FALSE,
        stage =
          first_failure$stage,

        message =
          paste0(
            "N price ",
            first_failure$
              nitrogen_price,
            ": ",
            first_failure$message
          ),

        identifiers =
          identifiers,

        scenario_results =
          scenario_results,

        zone_optima = NULL,
        vra_result = NULL,
        uniform_result = NULL,
        gross_benefit_result = NULL
      )
    )
  }


  list(
    success = TRUE,
    stage = "completed",
    message = NA_character_,
    identifiers = identifiers,

    scenario_results =
      scenario_results,

    zone_optima =
      map_dfr(
        scenario_results,
        "zone_optima"
      ),

    vra_result =
      map_dfr(
        scenario_results,
        "vra_result"
      ),

    uniform_result =
      map_dfr(
        scenario_results,
        "uniform_result"
      ),

    gross_benefit_result =
      map_dfr(
        scenario_results,
        "gross_benefit_result"
      )
  )
}


# ------------------------------------------------------------
# 9. Compact economic status for one bootstrap replicate
# ------------------------------------------------------------

summarise_bootstrap_economic_status <- function(
    bootstrap_economic_result
) {

  identifiers <-
    bootstrap_economic_result$
      identifiers


  if (
    bootstrap_economic_result$
      success
  ) {

    gross_benefit <-
      bootstrap_economic_result$
        gross_benefit_result


    identifiers %>%

      crossing(
        nitrogen_price =
          gross_benefit$
            nitrogen_price
      ) %>%

      left_join(
        gross_benefit %>%

          select(
            nitrogen_price,
            bootstrap_delta_profit,
            bootstrap_delta_n
          ),

        by = "nitrogen_price"
      ) %>%

      mutate(
        success = TRUE,
        failure_stage =
          NA_character_,
        failure_message =
          NA_character_
      )

  } else {

    identifiers %>%

      mutate(
        nitrogen_price =
          NA_real_,
        bootstrap_delta_profit =
          NA_real_,
        bootstrap_delta_n =
          NA_real_,
        success = FALSE,
        failure_stage =
          bootstrap_economic_result$
            stage,
        failure_message =
          bootstrap_economic_result$
            message
      )
  }
}


# ------------------------------------------------------------
# 10. Validate one successful bootstrap economic result
# ------------------------------------------------------------

validate_bootstrap_economic_result <- function(
    bootstrap_economic_result,
    expected_nitrogen_prices =
      nitrogen_price_values
) {

  if (
    !bootstrap_economic_result$
      success
  ) {
    return(
      list(
        valid = FALSE,
        message =
          bootstrap_economic_result$
            message
      )
    )
  }


  zone_optima <-
    bootstrap_economic_result$
      zone_optima

  gross_benefit <-
    bootstrap_economic_result$
      gross_benefit_result


  valid_zone_count <-
    zone_optima %>%
    count(
      nitrogen_price,
      name = "n_zone_rows"
    ) %>%
    summarise(
      valid =
        all(
          n_zone_rows ==
            nrow(
              zone_area_table
            )
        )
    ) %>%
    pull(
      valid
    )


  area_share_check <-
    zone_optima %>%

    distinct(
      nitrogen_price,
      zone,
      area_share
    ) %>%

    group_by(
      nitrogen_price
    ) %>%

    summarise(
      area_share_sum =
        sum(
          area_share
        ),

      .groups = "drop"
    )


  valid_area_shares <-
    all(
      abs(
        area_share_check$
          area_share_sum - 1
      ) < 1e-8
    )


  valid_nitrogen_prices <-
    nrow(
      gross_benefit
    ) ==
    length(
      expected_nitrogen_prices
    ) &&
    setequal(
      gross_benefit$
        nitrogen_price,
      expected_nitrogen_prices
    )


  valid_nonnegative_gross_benefit <-
    all(
      gross_benefit$
        bootstrap_delta_profit >=
        -1e-8
    )


  numeric_columns <- c(
    "bootstrap_delta_profit",
    "bootstrap_delta_n",
    "bootstrap_vra_profit",
    "bootstrap_vra_n_rate",
    "bootstrap_uniform_profit",
    "bootstrap_uniform_eonr"
  )


  valid_economic_values <-
    all(
      vapply(
        gross_benefit[
          numeric_columns
        ],
        function(x) {
          all(
            is.finite(
              x
            )
          )
        },
        logical(1)
      )
    )


  valid_identifiers <-
    n_distinct(
      gross_benefit$
        experimental_dataset_id
    ) == 1L &&
    n_distinct(
      gross_benefit$
        bootstrap_replicate
    ) == 1L &&
    n_distinct(
      gross_benefit$
        bootstrap_seed
    ) == 1L


  list(
    valid =
      valid_zone_count &&
      valid_area_shares &&
      valid_nitrogen_prices &&
      valid_nonnegative_gross_benefit &&
      valid_economic_values &&
      valid_identifiers,

    valid_zone_count =
      valid_zone_count,

    valid_area_shares =
      valid_area_shares,

    valid_nitrogen_prices =
      valid_nitrogen_prices,

    valid_nonnegative_gross_benefit =
      valid_nonnegative_gross_benefit,

    valid_economic_values =
      valid_economic_values,

    valid_identifiers =
      valid_identifiers,

    area_share_check =
      area_share_check
  )
}


# ------------------------------------------------------------
# 11. Validate Section 03 interface
# ------------------------------------------------------------

required_section_03_functions <- c(
  "create_bootstrap_zone_profit_curves",
  "estimate_bootstrap_zone_optima",
  "calculate_bootstrap_vra_result",
  "calculate_bootstrap_uniform_profit_curve",
  "estimate_bootstrap_uniform_optimum",
  "evaluate_bootstrap_refit_one_nitrogen_price",
  "evaluate_one_bootstrap_refit",
  "summarise_bootstrap_economic_status",
  "validate_bootstrap_economic_result"
)


missing_section_03_functions <-
  required_section_03_functions[
    !vapply(
      required_section_03_functions,
      exists,
      logical(1),
      inherits = TRUE
    )
  ]


if (
  length(
    missing_section_03_functions
  ) > 0L
) {
  stop(
    paste0(
      "Bootstrap Section 03 did not create: ",
      paste(
        missing_section_03_functions,
        collapse = ", "
      )
    )
  )
}


cat(
  "\nBootstrap Section 03 loaded successfully.\n"
)