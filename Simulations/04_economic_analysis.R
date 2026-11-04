# ============================================================
# 04_economic_analysis.R
#
# ECONOMIC OPTIMIZATION AND MANAGEMENT DECISION ANALYSIS
# ============================================================
#
# Translates model-averaged nitrogen-response curves into:
#
#   1. zone-specific economically optimal N rates,
#   2. whole-field VRA profit,
#   3. jointly optimized uniform N rate and profit,
#   4. gross and net economic benefit of VRA, and
#   5. point-estimate management decisions.
#
# Economic optimization is repeated across the configured
# nitrogen-price scenarios while the fitted crop-response
# functions remain unchanged.
#
# Environmental valuation is not included in this module.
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
  "model_averaged_curves",
  "true_gross_benefit",
  "zone_parameters",
  "zone_area_table",
  "crop_price",
  "nitrogen_price",
  "nitrogen_price_values",
  "vra_cost_values",
  "merb_values",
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
      ". Source 00_config.R and Modules 01-03 before ",
      "04_economic_analysis.R."
    )
  )
}


# ------------------------------------------------------------
# 2. Profit function
# ------------------------------------------------------------

calculate_model_averaged_profit <- function(
    predicted_yield,
    n_rate,
    crop_price_value = crop_price,
    nitrogen_price_value = nitrogen_price
) {

  crop_price_value * predicted_yield -
    nitrogen_price_value * n_rate
}


# ------------------------------------------------------------
# 3. Select a unique optimum on the prediction grid
# ------------------------------------------------------------

# When several N rates have effectively identical profit, the
# smallest N rate is selected. This avoids additional fertilizer
# application when the economic return is indistinguishable.

select_grid_optimum <- function(
    curve,
    profit_column = "profit",
    n_column = "n_rate",
    tolerance = 1e-8
) {

  if (
    !all(
      c(
        profit_column,
        n_column
      ) %in% names(curve)
    )
  ) {
    stop(
      "The requested N-rate or profit column is missing."
    )
  }


  valid_curve <- curve %>%
    filter(
      is.finite(
        .data[[profit_column]]
      ),
      is.finite(
        .data[[n_column]]
      )
    )


  if (nrow(valid_curve) == 0L) {
    stop(
      "No finite values are available for economic optimization."
    )
  }


  maximum_profit <- max(
    valid_curve[[profit_column]]
  )


  valid_curve %>%
    filter(
      .data[[profit_column]] >=
        maximum_profit - tolerance
    ) %>%
    arrange(
      .data[[n_column]]
    ) %>%
    slice(1L)
}


# ------------------------------------------------------------
# 4. Economic optimization under one N-price scenario
# ------------------------------------------------------------

optimize_one_nitrogen_price <- function(
    nitrogen_price_value
) {

  # ----------------------------------------------------------
  # 4.1 Zone-specific profit curves
  # ----------------------------------------------------------

  zone_profit_curves_one_price <-
    model_averaged_curves %>%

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
      zone_profit_curves_one_price$
        area_share
    ) ||
      any(
        !is.finite(
          zone_profit_curves_one_price$
            zone_profit
        )
      )
  ) {
    stop(
      paste(
        "Invalid zone profit curve at N price",
        nitrogen_price_value
      )
    )
  }


  # ----------------------------------------------------------
  # 4.2 Zone-specific economic optima
  # ----------------------------------------------------------

  zone_optima_one_price <-
    zone_profit_curves_one_price %>%

    group_by(
      experimental_dataset_id,
      study_component,
      environment_id,
      replicates_per_rate,
      simulation_repetition,
      simulation_seed,
      zone
    ) %>%

    group_modify(
      ~ {

        optimum <- select_grid_optimum(
          curve = .x,
          profit_column =
            "zone_profit",
          n_column =
            "n_rate"
        )

        tibble(
          nitrogen_price =
            nitrogen_price_value,

          estimated_zone_eonr =
            optimum$n_rate,

          estimated_zone_profit =
            optimum$zone_profit,

          estimated_zone_yield =
            optimum$model_averaged_yield,

          area_share =
            optimum$area_share,

          zone_eonr_at_lower_boundary =
            optimum$n_rate ==
            min(.x$n_rate),

          zone_eonr_at_upper_boundary =
            optimum$n_rate ==
            max(.x$n_rate)
        )
      }
    ) %>%

    ungroup()


  # ----------------------------------------------------------
  # 4.3 Whole-field VRA result
  # ----------------------------------------------------------

  vra_results_one_price <-
    zone_optima_one_price %>%

    group_by(
      experimental_dataset_id,
      study_component,
      environment_id,
      replicates_per_rate,
      simulation_repetition,
      simulation_seed,
      nitrogen_price
    ) %>%

    summarise(
      estimated_vra_profit =
        sum(
          area_share *
            estimated_zone_profit
        ),

      estimated_vra_n_rate =
        sum(
          area_share *
            estimated_zone_eonr
        ),

      minimum_estimated_zone_eonr =
        min(
          estimated_zone_eonr
        ),

      maximum_estimated_zone_eonr =
        max(
          estimated_zone_eonr
        ),

      estimated_eonr_range =
        maximum_estimated_zone_eonr -
        minimum_estimated_zone_eonr,

      .groups = "drop"
    )


  # ----------------------------------------------------------
  # 4.4 Whole-field uniform profit curve
  # ----------------------------------------------------------

  uniform_profit_curves_one_price <-
    zone_profit_curves_one_price %>%

    group_by(
      experimental_dataset_id,
      study_component,
      environment_id,
      replicates_per_rate,
      simulation_repetition,
      simulation_seed,
      nitrogen_price,
      n_rate
    ) %>%

    summarise(
      estimated_uniform_profit =
        sum(
          area_share *
            zone_profit
        ),

      .groups = "drop"
    )


  # ----------------------------------------------------------
  # 4.5 Jointly optimized uniform N rate
  # ----------------------------------------------------------

  uniform_results_one_price <-
    uniform_profit_curves_one_price %>%

    group_by(
      experimental_dataset_id,
      study_component,
      environment_id,
      replicates_per_rate,
      simulation_repetition,
      simulation_seed,
      nitrogen_price
    ) %>%

    group_modify(
      ~ {

        optimum <- select_grid_optimum(
          curve = .x,
          profit_column =
            "estimated_uniform_profit",
          n_column =
            "n_rate"
        )

        tibble(
          estimated_uniform_eonr =
            optimum$n_rate,

          estimated_uniform_profit =
            optimum$
              estimated_uniform_profit,

          uniform_eonr_at_lower_boundary =
            optimum$n_rate ==
            min(.x$n_rate),

          uniform_eonr_at_upper_boundary =
            optimum$n_rate ==
            max(.x$n_rate)
        )
      }
    ) %>%

    ungroup()


  # ----------------------------------------------------------
  # 4.6 Gross VRA benefit
  # ----------------------------------------------------------

  gross_benefit_one_price <-
    vra_results_one_price %>%

    left_join(
      uniform_results_one_price,

      by = c(
        "experimental_dataset_id",
        "study_component",
        "environment_id",
        "replicates_per_rate",
        "simulation_repetition",
        "simulation_seed",
        "nitrogen_price"
      )
    ) %>%

    mutate(
      estimated_delta_n =
        estimated_uniform_eonr -
        estimated_vra_n_rate,

      estimated_delta_profit =
        estimated_vra_profit -
        estimated_uniform_profit
    )


  list(
    zone_profit_curves =
      zone_profit_curves_one_price,

    zone_optima =
      zone_optima_one_price,

    vra_results =
      vra_results_one_price,

    uniform_profit_curves =
      uniform_profit_curves_one_price,

    uniform_results =
      uniform_results_one_price,

    gross_benefit_results =
      gross_benefit_one_price
  )
}


# ------------------------------------------------------------
# 5. Optimize across all N-price scenarios
# ------------------------------------------------------------

nitrogen_price_results <- map(
  nitrogen_price_values,
  optimize_one_nitrogen_price
)


zone_profit_curves <- map_dfr(
  nitrogen_price_results,
  "zone_profit_curves"
)


zone_optima <- map_dfr(
  nitrogen_price_results,
  "zone_optima"
)


vra_results <- map_dfr(
  nitrogen_price_results,
  "vra_results"
)


uniform_profit_curves <- map_dfr(
  nitrogen_price_results,
  "uniform_profit_curves"
)


uniform_results <- map_dfr(
  nitrogen_price_results,
  "uniform_results"
)


gross_benefit_results <- map_dfr(
  nitrogen_price_results,
  "gross_benefit_results"
)


# ------------------------------------------------------------
# 6. Economic decision space
# ------------------------------------------------------------

economic_grid <- crossing(
  vra_extra_cost =
    as.numeric(
      vra_cost_values
    ),

  merb =
    as.numeric(
      merb_values
    )
)


economic_decision_results <-
  gross_benefit_results %>%

  crossing(
    economic_grid
  ) %>%

  mutate(
    estimated_net_benefit =
      estimated_delta_profit -
      vra_extra_cost,

    estimated_margin_over_merb =
      estimated_net_benefit -
      merb,

    point_estimate_vra_decision =
      estimated_net_benefit >
      merb,

    point_estimate_decision =
      if_else(
        point_estimate_vra_decision,
        "VRA",
        "Uniform"
      )
  )


# ------------------------------------------------------------
# 7. True economic outcomes across N-price scenarios
# ------------------------------------------------------------

# The biological response coefficients generated in Module 01
# remain fixed. Changing the N price therefore changes economic
# optimization without changing the underlying crop-response
# functions.

calculate_true_outcomes_one_nitrogen_price <- function(
    nitrogen_price_value
) {

  true_zone_one_price <-
    zone_parameters %>%

    mutate(
      nitrogen_price =
        nitrogen_price_value
    ) %>%

    group_by(
      study_component,
      environment_id,
      zone
    ) %>%

    group_modify(
      ~ {

        zone_row <- .x

        objective_function <- function(
            n_rate
        ) {

          predicted_yield <-
            quadratic_yield(
              n_rate =
                n_rate,

              intercept =
                zone_row$intercept,

              linear_coefficient =
                zone_row$
                  linear_coefficient,

              quadratic_coefficient =
                zone_row$
                  quadratic_coefficient
            )

          calculate_profit(
            predicted_yield =
              predicted_yield,

            n_rate =
              n_rate,

            crop_price_value =
              crop_price,

            nitrogen_price_value =
              nitrogen_price_value
          )
        }


        optimum <- optimize(
          f =
            objective_function,

          interval =
            optimization_bounds,

          maximum =
            TRUE
        )


        tibble(
          nitrogen_price =
            nitrogen_price_value,

          area_share =
            zone_row$area_share,

          true_zone_eonr =
            optimum$maximum,

          true_zone_profit =
            optimum$objective
        )
      }
    ) %>%

    ungroup()


  true_vra_one_price <-
    true_zone_one_price %>%

    group_by(
      study_component,
      environment_id,
      nitrogen_price
    ) %>%

    summarise(
      true_vra_n_rate =
        sum(
          area_share *
            true_zone_eonr
        ),

      true_vra_profit =
        sum(
          area_share *
            true_zone_profit
        ),

      .groups = "drop"
    )


  true_uniform_one_price <-
    zone_parameters %>%

    group_by(
      study_component,
      environment_id
    ) %>%

    group_modify(
      ~ {

        environment_rows <- .x


        whole_field_profit <- function(
            n_rate
        ) {

          predicted_yield <-
            quadratic_yield(
              n_rate =
                n_rate,

              intercept =
                environment_rows$
                  intercept,

              linear_coefficient =
                environment_rows$
                  linear_coefficient,

              quadratic_coefficient =
                environment_rows$
                  quadratic_coefficient
            )


          zone_profit <-
            calculate_profit(
              predicted_yield =
                predicted_yield,

              n_rate =
                n_rate,

              crop_price_value =
                crop_price,

              nitrogen_price_value =
                nitrogen_price_value
            )


          sum(
            environment_rows$
              area_share *
              zone_profit
          )
        }


        optimum <- optimize(
          f =
            whole_field_profit,

          interval =
            optimization_bounds,

          maximum =
            TRUE
        )


        tibble(
          nitrogen_price =
            nitrogen_price_value,

          true_uniform_eonr =
            optimum$maximum,

          true_uniform_profit =
            optimum$objective
        )
      }
    ) %>%

    ungroup()


  true_vra_one_price %>%

    left_join(
      true_uniform_one_price,

      by = c(
        "study_component",
        "environment_id",
        "nitrogen_price"
      )
    ) %>%

    mutate(
      true_delta_n =
        true_uniform_eonr -
        true_vra_n_rate,

      true_delta_profit =
        true_vra_profit -
        true_uniform_profit
    )
}


true_gross_benefit_by_n_price <-
  map_dfr(
    nitrogen_price_values,
    calculate_true_outcomes_one_nitrogen_price
  )


# ------------------------------------------------------------
# 8. True economic decision surface
# ------------------------------------------------------------

true_economic_surface <-
  true_gross_benefit_by_n_price %>%

  crossing(
    economic_grid
  ) %>%

  mutate(
    true_net_benefit =
      true_delta_profit -
      vra_extra_cost,

    true_margin_over_merb =
      true_net_benefit -
      merb,

    true_vra_decision =
      true_net_benefit >
      merb,

    true_decision =
      if_else(
        true_vra_decision,
        "VRA",
        "Uniform"
      )
  )


# ------------------------------------------------------------
# 9. Point-estimate validation against true outcomes
# ------------------------------------------------------------

economic_validation <-
  economic_decision_results %>%

  left_join(
    true_economic_surface %>%

      select(
        study_component,
        environment_id,
        nitrogen_price,
        vra_extra_cost,
        merb,
        true_vra_n_rate,
        true_uniform_eonr,
        true_delta_n,
        true_uniform_profit,
        true_vra_profit,
        true_delta_profit,
        true_net_benefit,
        true_margin_over_merb,
        true_vra_decision,
        true_decision
      ),

    by = c(
      "study_component",
      "environment_id",
      "nitrogen_price",
      "vra_extra_cost",
      "merb"
    )
  ) %>%

  mutate(
    delta_profit_bias =
      estimated_delta_profit -
      true_delta_profit,

    net_benefit_bias =
      estimated_net_benefit -
      true_net_benefit,

    uniform_eonr_error =
      estimated_uniform_eonr -
      true_uniform_eonr,

    point_estimate_decision_correct =
      point_estimate_vra_decision ==
      true_vra_decision,

    point_estimate_false_positive =
      point_estimate_vra_decision &
      !true_vra_decision,

    point_estimate_false_negative =
      !point_estimate_vra_decision &
      true_vra_decision
  )


# ------------------------------------------------------------
# 10. Decision-performance helper
# ------------------------------------------------------------

summarise_decision_performance <- function(
    dat
) {

  tibble(
    n_decisions =
      nrow(dat),

    true_vra_rate =
      mean(
        dat$true_vra_decision
      ),

    estimated_vra_rate =
      mean(
        dat$point_estimate_vra_decision
      ),

    correct_decision_rate =
      mean(
        dat$
          point_estimate_decision_correct
      ),

    false_positive_rate =
      if (
        any(
          !dat$true_vra_decision
        )
      ) {
        mean(
          dat$
            point_estimate_vra_decision[
              !dat$true_vra_decision
            ]
        )
      } else {
        NA_real_
      },

    false_negative_rate =
      if (
        any(
          dat$true_vra_decision
        )
      ) {
        mean(
          !dat$
            point_estimate_vra_decision[
              dat$true_vra_decision
            ]
        )
      } else {
        NA_real_
      },

    mean_delta_profit_bias =
      mean(
        dat$delta_profit_bias
      ),

    RMSE_delta_profit =
      sqrt(
        mean(
          dat$delta_profit_bias^2
        )
      )
  )
}


# ------------------------------------------------------------
# 11. Point-estimate decision summaries
# ------------------------------------------------------------

point_decision_summary <-
  economic_validation %>%

  group_by(
    study_component
  ) %>%

  group_modify(
    ~ summarise_decision_performance(
      .x
    )
  ) %>%

  ungroup()


decision_performance_by_replication <-
  economic_validation %>%

  group_by(
    study_component,
    replicates_per_rate
  ) %>%

  group_modify(
    ~ summarise_decision_performance(
      .x
    )
  ) %>%

  ungroup()


decision_performance_by_nitrogen_price <-
  economic_validation %>%

  group_by(
    study_component,
    nitrogen_price
  ) %>%

  group_modify(
    ~ summarise_decision_performance(
      .x
    )
  ) %>%

  ungroup()


decision_performance_by_vra_cost <-
  economic_validation %>%

  group_by(
    study_component,
    vra_extra_cost
  ) %>%

  group_modify(
    ~ summarise_decision_performance(
      .x
    )
  ) %>%

  ungroup()


decision_performance_by_merb <-
  economic_validation %>%

  group_by(
    study_component,
    merb
  ) %>%

  group_modify(
    ~ summarise_decision_performance(
      .x
    )
  ) %>%

  ungroup()


# ------------------------------------------------------------
# 12. Zone-specific EONR error summary
# ------------------------------------------------------------

true_zone_optima_by_n_price <-
  map_dfr(
    nitrogen_price_values,

    function(
        nitrogen_price_value
    ) {

      zone_parameters %>%

        group_by(
          study_component,
          environment_id,
          zone
        ) %>%

        group_modify(
          ~ {

            zone_row <- .x

            objective_function <- function(
                n_rate
            ) {

              predicted_yield <-
                quadratic_yield(
                  n_rate =
                    n_rate,

                  intercept =
                    zone_row$intercept,

                  linear_coefficient =
                    zone_row$
                      linear_coefficient,

                  quadratic_coefficient =
                    zone_row$
                      quadratic_coefficient
                )

              calculate_profit(
                predicted_yield =
                  predicted_yield,

                n_rate =
                  n_rate,

                crop_price_value =
                  crop_price,

                nitrogen_price_value =
                  nitrogen_price_value
              )
            }


            optimum <- optimize(
              f =
                objective_function,

              interval =
                optimization_bounds,

              maximum =
                TRUE
            )


            tibble(
              nitrogen_price =
                nitrogen_price_value,

              true_eonr =
                optimum$maximum
            )
          }
        ) %>%

        ungroup()
    }
  )


zone_eonr_summary <-
  zone_optima %>%

  left_join(
    true_zone_optima_by_n_price,

    by = c(
      "study_component",
      "environment_id",
      "zone",
      "nitrogen_price"
    )
  ) %>%

  mutate(
    zone_eonr_error =
      estimated_zone_eonr -
      true_eonr
  ) %>%

  group_by(
    study_component,
    nitrogen_price,
    replicates_per_rate,
    zone
  ) %>%

  summarise(
    mean_zone_eonr_error =
      mean(
        zone_eonr_error
      ),

    RMSE_zone_eonr =
      sqrt(
        mean(
          zone_eonr_error^2
        )
      ),

    median_absolute_zone_eonr_error =
      median(
        abs(
          zone_eonr_error
        )
      ),

    .groups = "drop"
  )


# ------------------------------------------------------------
# 13. Validation
# ------------------------------------------------------------

expected_dataset_count <-
  n_distinct(
    model_averaged_curves$
      experimental_dataset_id
  )


expected_gross_benefit_rows <-
  expected_dataset_count *
  length(
    nitrogen_price_values
  )


expected_economic_rows <-
  expected_gross_benefit_rows *
  length(
    vra_cost_values
  ) *
  length(
    merb_values
  )


expected_true_gross_rows <-
  nrow(
    true_gross_benefit
  ) *
  length(
    nitrogen_price_values
  )


expected_true_economic_rows <-
  expected_true_gross_rows *
  length(
    vra_cost_values
  ) *
  length(
    merb_values
  )


stopifnot(
  nrow(
    vra_results
  ) ==
    expected_gross_benefit_rows,

  nrow(
    uniform_results
  ) ==
    expected_gross_benefit_rows,

  nrow(
    gross_benefit_results
  ) ==
    expected_gross_benefit_rows,

  nrow(
    true_gross_benefit_by_n_price
  ) ==
    expected_true_gross_rows,

  nrow(
    economic_decision_results
  ) ==
    expected_economic_rows,

  nrow(
    economic_validation
  ) ==
    expected_economic_rows,

  nrow(
    true_economic_surface
  ) ==
    expected_true_economic_rows,

  all(
    gross_benefit_results$
      estimated_delta_profit >=
      -1e-8
  ),

  !anyNA(
    economic_validation$
      true_vra_decision
  ),

  all(
    is.finite(
      economic_validation$
        estimated_net_benefit
    )
  ),

  all(
    nitrogen_price_values %in%
      gross_benefit_results$
        nitrogen_price
  ),

  all(
    nitrogen_price_values %in%
      true_gross_benefit_by_n_price$
        nitrogen_price
  )
)


# ------------------------------------------------------------
# 14. Save Module 04 outputs
# ------------------------------------------------------------

saveRDS(
  zone_profit_curves,
  file.path(
    data_dir,
    "zone_profit_curves.rds"
  )
)


saveRDS(
  uniform_profit_curves,
  file.path(
    data_dir,
    "uniform_profit_curves.rds"
  )
)


write_csv(
  zone_optima,
  file.path(
    data_dir,
    "zone_optima.csv"
  )
)


write_csv(
  vra_results,
  file.path(
    data_dir,
    "vra_results.csv"
  )
)


write_csv(
  uniform_results,
  file.path(
    data_dir,
    "uniform_results.csv"
  )
)


write_csv(
  gross_benefit_results,
  file.path(
    data_dir,
    "gross_benefit_results.csv"
  )
)


write_csv(
  economic_grid,
  file.path(
    data_dir,
    "economic_grid.csv"
  )
)


write_csv(
  true_gross_benefit_by_n_price,
  file.path(
    data_dir,
    "true_gross_benefit_by_n_price.csv"
  )
)


write_csv(
  point_decision_summary,
  file.path(
    data_dir,
    "point_decision_summary.csv"
  )
)


write_csv(
  decision_performance_by_replication,
  file.path(
    data_dir,
    "decision_performance_by_replication.csv"
  )
)


write_csv(
  decision_performance_by_nitrogen_price,
  file.path(
    data_dir,
    "decision_performance_by_nitrogen_price.csv"
  )
)


write_csv(
  decision_performance_by_vra_cost,
  file.path(
    data_dir,
    "decision_performance_by_vra_cost.csv"
  )
)


write_csv(
  decision_performance_by_merb,
  file.path(
    data_dir,
    "decision_performance_by_merb.csv"
  )
)


write_csv(
  zone_eonr_summary,
  file.path(
    data_dir,
    "zone_eonr_summary.csv"
  )
)


# Large decision-level objects remain in the consolidated RDS
# rather than being duplicated as large CSV files.

saveRDS(
  list(
    zone_profit_curves =
      zone_profit_curves,

    zone_optima =
      zone_optima,

    vra_results =
      vra_results,

    uniform_profit_curves =
      uniform_profit_curves,

    uniform_results =
      uniform_results,

    gross_benefit_results =
      gross_benefit_results,

    economic_grid =
      economic_grid,

    economic_decision_results =
      economic_decision_results,

    true_gross_benefit_by_n_price =
      true_gross_benefit_by_n_price,

    true_economic_surface =
      true_economic_surface,

    economic_validation =
      economic_validation,

    point_decision_summary =
      point_decision_summary,

    decision_performance_by_replication =
      decision_performance_by_replication,

    decision_performance_by_nitrogen_price =
      decision_performance_by_nitrogen_price,

    decision_performance_by_vra_cost =
      decision_performance_by_vra_cost,

    decision_performance_by_merb =
      decision_performance_by_merb,

    zone_eonr_summary =
      zone_eonr_summary
  ),

  file.path(
    data_dir,
    "module_04_results.rds"
  )
)


# ------------------------------------------------------------
# 15. Console summary
# ------------------------------------------------------------

cat(
  "\n============================================================\n",
  "Module 04 completed successfully.\n",
  "============================================================\n",
  "Experimental datasets evaluated: ",
  expected_dataset_count,
  "\n",
  "N-price scenarios: ",
  length(
    nitrogen_price_values
  ),
  "\n",
  "VRA implementation-cost values: ",
  length(
    vra_cost_values
  ),
  "\n",
  "MERB values: ",
  length(
    merb_values
  ),
  "\n",
  "Gross-benefit rows: ",
  nrow(
    gross_benefit_results
  ),
  "\n",
  "Economic decision rows: ",
  nrow(
    economic_decision_results
  ),
  "\n",
  "Minimum estimated gross VRA benefit: ",
  round(
    min(
      gross_benefit_results$
        estimated_delta_profit
    ),
    3
  ),
  " Euro/ha\n",
  "Maximum estimated gross VRA benefit: ",
  round(
    max(
      gross_benefit_results$
        estimated_delta_profit
    ),
    3
  ),
  " Euro/ha\n",
  "============================================================\n\n",
  sep = ""
)


print(
  point_decision_summary,
  n = nrow(
    point_decision_summary
  )
)


cat(
  "\nZone-specific EONR error summary:\n"
)


print(
  zone_eonr_summary,
  n = nrow(
    zone_eonr_summary
  )
)