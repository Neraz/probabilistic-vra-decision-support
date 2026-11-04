# ============================================================
# 01_generate_data.R
#
# BIOLOGICAL ENVIRONMENT AND EXPERIMENT GENERATION
# ============================================================
#
# This module constructs the true crop-response environments used
# in the simulation study and generates the corresponding
# experimental datasets.
#
# The simulated field consists of two equal-area management zones.
# Main environments differ in their zone-specific N response,
# whereas null environments have identical true response functions
# in both zones.
#
# Economic optima used to parameterize the response functions are
# defined under the reference crop and nitrogen prices specified
# in 00_config.R.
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
  "master_seed",
  "crop_price",
  "nitrogen_price",
  "nitrogen_rates",
  "optimization_bounds",
  "reference_eonr",
  "baseline_yield",
  "eonr_gap_range",
  "quadratic_coefficient_range",
  "residual_sd_range",
  "replicates_per_rate_values",
  "simulation_repetitions",
  "n_main_environments",
  "n_null_environments",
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
      paste(missing_objects, collapse = ", ")
    )
  )
}


# ------------------------------------------------------------
# 2. Management-zone structure
# ------------------------------------------------------------

zone_area_table <- tribble(
  ~zone,    ~area_share,
  "Zone 1", 0.50,
  "Zone 2", 0.50
)

stopifnot(
  nrow(zone_area_table) == 2L,
  all(zone_area_table$area_share > 0),
  abs(sum(zone_area_table$area_share) - 1) < 1e-12
)


# ------------------------------------------------------------
# 3. Latin-hypercube sampling
# ------------------------------------------------------------

generate_latin_hypercube <- function(
    n,
    dimension_names,
    seed
) {

  if (length(n) != 1L || !is.finite(n) || n < 1L) {
    stop("n must be a positive integer.")
  }

  if (length(dimension_names) < 1L) {
    stop("At least one sampling dimension is required.")
  }

  set.seed(seed)

  lhs_matrix <- map_dfc(
    dimension_names,
    function(dimension_name) {

      stratum_values <- (
        seq_len(n) - runif(n)
      ) / n

      tibble(
        value = sample(
          stratum_values,
          size = n,
          replace = FALSE
        )
      ) %>%
        rename(
          !!dimension_name := value
        )
    }
  )

  as_tibble(lhs_matrix)
}


scale_to_range <- function(
    x,
    parameter_range
) {

  parameter_range[1] +
    x * (
      parameter_range[2] -
        parameter_range[1]
    )
}


# ------------------------------------------------------------
# 4. Main biological environments
# ------------------------------------------------------------

main_lhs <- generate_latin_hypercube(
  n = n_main_environments,
  dimension_names = c(
    "u_eonr_gap",
    "u_curvature",
    "u_residual_sd"
  ),
  seed = master_seed + 100L
)


main_environments <- main_lhs %>%
  transmute(
    study_component = "Main continuous",

    environment_id = sprintf(
      "E%04d",
      row_number()
    ),

    eonr_gap = scale_to_range(
      u_eonr_gap,
      eonr_gap_range
    ),

    quadratic_coefficient = scale_to_range(
      u_curvature,
      quadratic_coefficient_range
    ),

    residual_sd = scale_to_range(
      u_residual_sd,
      residual_sd_range
    )
  ) %>%
  mutate(
    zone_1_true_eonr =
      reference_eonr - eonr_gap / 2,

    zone_2_true_eonr =
      reference_eonr + eonr_gap / 2
  )


# ------------------------------------------------------------
# 5. Null biological environments
# ------------------------------------------------------------

# Null environments have identical true crop-response functions
# in both zones. Curvature and residual variability differ among
# null environments but not between zones within an environment.

null_lhs <- generate_latin_hypercube(
  n = n_null_environments,
  dimension_names = c(
    "u_curvature",
    "u_residual_sd"
  ),
  seed = master_seed + 200L
)


null_environments <- null_lhs %>%
  transmute(
    study_component = "Null benchmark",

    environment_id = sprintf(
      "N%04d",
      row_number()
    ),

    eonr_gap = 0,

    quadratic_coefficient = scale_to_range(
      u_curvature,
      quadratic_coefficient_range
    ),

    residual_sd = scale_to_range(
      u_residual_sd,
      residual_sd_range
    ),

    zone_1_true_eonr = reference_eonr,
    zone_2_true_eonr = reference_eonr
  )


biological_environments <- bind_rows(
  main_environments,
  null_environments
)


stopifnot(
  nrow(main_environments) == n_main_environments,
  nrow(null_environments) == n_null_environments,

  nrow(biological_environments) ==
    n_main_environments + n_null_environments,

  n_distinct(
    biological_environments$environment_id
  ) ==
    nrow(biological_environments),

  all(
    biological_environments$zone_1_true_eonr >=
      optimization_bounds[1]
  ),

  all(
    biological_environments$zone_2_true_eonr <=
      optimization_bounds[2]
  )
)


# ------------------------------------------------------------
# 6. Crop-response and profit functions
# ------------------------------------------------------------

quadratic_yield <- function(
    n_rate,
    intercept,
    linear_coefficient,
    quadratic_coefficient
) {

  intercept +
    linear_coefficient * n_rate +
    quadratic_coefficient * n_rate^2
}


calculate_profit <- function(
    predicted_yield,
    n_rate,
    crop_price_value = crop_price,
    nitrogen_price_value = nitrogen_price
) {

  crop_price_value * predicted_yield -
    nitrogen_price_value * n_rate
}


# For
#
#   Y(N) = beta_0 + beta_1 N + beta_2 N^2
#
# and
#
#   pi(N) = P_Y Y(N) - P_N N,
#
# the economic optimum satisfies
#
#   beta_1 + 2 beta_2 EONR = P_N / P_Y.
#
# The linear coefficient is therefore selected so that the
# specified reference EONR is obtained under the reference prices.

derive_linear_coefficient <- function(
    true_eonr,
    quadratic_coefficient,
    crop_price_value = crop_price,
    nitrogen_price_value = nitrogen_price
) {

  nitrogen_price_value / crop_price_value -
    2 * quadratic_coefficient * true_eonr
}


# ------------------------------------------------------------
# 7. True zone-specific response parameters
# ------------------------------------------------------------

zone_parameters <- biological_environments %>%
  crossing(
    zone_area_table
  ) %>%
  mutate(
    true_eonr = case_when(
      zone == "Zone 1" ~ zone_1_true_eonr,
      zone == "Zone 2" ~ zone_2_true_eonr,
      TRUE ~ NA_real_
    ),

    intercept = baseline_yield,

    linear_coefficient = derive_linear_coefficient(
      true_eonr = true_eonr,
      quadratic_coefficient = quadratic_coefficient
    )
  ) %>%
  mutate(
    recovered_eonr = (
      nitrogen_price / crop_price -
        linear_coefficient
    ) / (
      2 * quadratic_coefficient
    ),

    eonr_recovery_error =
      recovered_eonr - true_eonr
  )


stopifnot(
  nrow(zone_parameters) ==
    2L * nrow(biological_environments),

  !anyNA(
    zone_parameters[
      c(
        "true_eonr",
        "intercept",
        "linear_coefficient",
        "quadratic_coefficient"
      )
    ]
  ),

  max(
    abs(
      zone_parameters$eonr_recovery_error
    )
  ) < 1e-8
)


# ------------------------------------------------------------
# 8. True zone-specific economic optima
# ------------------------------------------------------------

calculate_true_zone_optimum <- function(
    intercept,
    linear_coefficient,
    quadratic_coefficient,
    crop_price_value = crop_price,
    nitrogen_price_value = nitrogen_price
) {

  objective_function <- function(n_rate) {

    predicted_yield <- quadratic_yield(
      n_rate = n_rate,
      intercept = intercept,
      linear_coefficient = linear_coefficient,
      quadratic_coefficient = quadratic_coefficient
    )

    calculate_profit(
      predicted_yield = predicted_yield,
      n_rate = n_rate,
      crop_price_value = crop_price_value,
      nitrogen_price_value = nitrogen_price_value
    )
  }

  optimum <- optimize(
    f = objective_function,
    interval = optimization_bounds,
    maximum = TRUE
  )

  tibble(
    numerical_true_eonr = optimum$maximum,
    true_zone_profit = optimum$objective
  )
}


true_zone_results <- zone_parameters %>%
  mutate(
    optimum = pmap(
      list(
        intercept,
        linear_coefficient,
        quadratic_coefficient
      ),
      calculate_true_zone_optimum
    )
  ) %>%
  unnest(optimum)


stopifnot(
  all(
    abs(
      true_zone_results$numerical_true_eonr -
        true_zone_results$true_eonr
    ) < 0.01
  )
)


# ------------------------------------------------------------
# 9. True VRA optimum
# ------------------------------------------------------------

true_vra_results <- true_zone_results %>%
  group_by(
    study_component,
    environment_id
  ) %>%
  summarise(
    true_vra_n_rate = sum(
      area_share * numerical_true_eonr
    ),

    true_vra_profit = sum(
      area_share * true_zone_profit
    ),

    .groups = "drop"
  )


# ------------------------------------------------------------
# 10. True optimized uniform rate
# ------------------------------------------------------------

calculate_true_uniform_optimum <- function(
    study_component_value,
    environment_id_value,
    crop_price_value = crop_price,
    nitrogen_price_value = nitrogen_price
) {

  selected_parameters <- zone_parameters %>%
    filter(
      study_component == study_component_value,
      environment_id == environment_id_value
    )

  if (nrow(selected_parameters) != 2L) {
    stop(
      paste(
        "Expected two zones for environment",
        study_component_value,
        environment_id_value
      )
    )
  }


  whole_field_profit <- function(n_rate) {

    zone_yields <- quadratic_yield(
      n_rate = n_rate,
      intercept = selected_parameters$intercept,
      linear_coefficient =
        selected_parameters$linear_coefficient,
      quadratic_coefficient =
        selected_parameters$quadratic_coefficient
    )

    zone_profits <- calculate_profit(
      predicted_yield = zone_yields,
      n_rate = n_rate,
      crop_price_value = crop_price_value,
      nitrogen_price_value = nitrogen_price_value
    )

    sum(
      selected_parameters$area_share *
        zone_profits
    )
  }


  optimum <- optimize(
    f = whole_field_profit,
    interval = optimization_bounds,
    maximum = TRUE
  )


  tibble(
    study_component = study_component_value,
    environment_id = environment_id_value,
    true_uniform_eonr = optimum$maximum,
    true_uniform_profit = optimum$objective
  )
}


true_uniform_results <- biological_environments %>%
  select(
    study_component,
    environment_id
  ) %>%
  pmap_dfr(
    function(
        study_component,
        environment_id
    ) {

      calculate_true_uniform_optimum(
        study_component_value = study_component,
        environment_id_value = environment_id
      )
    }
  )


# ------------------------------------------------------------
# 11. True gross economic value of VRA
# ------------------------------------------------------------

# Gross VRA benefit is the difference between the return obtained
# from zone-specific optimization and the return obtained from the
# jointly optimized uniform N rate. VRA implementation costs and
# decision thresholds are applied in the downstream economic
# decision analysis.

true_gross_benefit <- biological_environments %>%
  left_join(
    true_vra_results,
    by = c(
      "study_component",
      "environment_id"
    )
  ) %>%
  left_join(
    true_uniform_results,
    by = c(
      "study_component",
      "environment_id"
    )
  ) %>%
  mutate(
    true_delta_n =
      true_uniform_eonr - true_vra_n_rate,

    true_delta_profit =
      true_vra_profit - true_uniform_profit
  )


stopifnot(
  !anyNA(
    true_gross_benefit[
      c(
        "true_vra_n_rate",
        "true_uniform_eonr",
        "true_delta_n",
        "true_vra_profit",
        "true_uniform_profit",
        "true_delta_profit"
      )
    ]
  )
)


# Null environments have identical true response functions in both
# zones and therefore no true advantage from differentiated N rates.

null_true_benefits <- true_gross_benefit %>%
  filter(
    study_component == "Null benchmark"
  )


stopifnot(
  all(
    abs(
      null_true_benefits$true_delta_profit
    ) < 1e-6
  ),

  all(
    abs(
      null_true_benefits$true_delta_n
    ) < 1e-6
  )
)


# ------------------------------------------------------------
# 12. Experimental-design tasks
# ------------------------------------------------------------

# Each biological environment is evaluated across the configured
# replication levels and independent simulation repetitions.

simulation_tasks <- biological_environments %>%
  select(
    study_component,
    environment_id
  ) %>%
  crossing(
    replicates_per_rate = as.integer(
      replicates_per_rate_values
    ),

    simulation_repetition = seq_len(
      as.integer(
        simulation_repetitions
      )
    )
  ) %>%
  arrange(
    study_component,
    environment_id,
    replicates_per_rate,
    simulation_repetition
  ) %>%
  mutate(
    experimental_dataset_id = sprintf(
      "D%06d",
      row_number()
    ),

    simulation_seed = as.integer(
      master_seed +
        row_number() * 1000L
    )
  ) %>%
  relocate(
    experimental_dataset_id,
    study_component,
    environment_id,
    replicates_per_rate,
    simulation_repetition,
    simulation_seed
  )


expected_number_of_datasets <-
  nrow(biological_environments) *
  length(replicates_per_rate_values) *
  simulation_repetitions


stopifnot(
  nrow(simulation_tasks) ==
    expected_number_of_datasets,

  n_distinct(
    simulation_tasks$experimental_dataset_id
  ) ==
    expected_number_of_datasets,

  n_distinct(
    simulation_tasks$simulation_seed
  ) ==
    expected_number_of_datasets
)


# ------------------------------------------------------------
# 13. Simulate one experimental dataset
# ------------------------------------------------------------

simulate_one_experiment <- function(
    study_component_value,
    environment_id_value,
    experimental_dataset_id_value,
    replicates_per_rate_value,
    simulation_repetition_value,
    simulation_seed_value
) {

  selected_parameters <- zone_parameters %>%
    filter(
      study_component == study_component_value,
      environment_id == environment_id_value
    )


  if (nrow(selected_parameters) != 2L) {
    stop(
      paste(
        "Expected two zones for environment",
        study_component_value,
        environment_id_value
      )
    )
  }


  set.seed(
    simulation_seed_value
  )


  selected_parameters %>%
    crossing(
      n_rate = nitrogen_rates,

      replicate = seq_len(
        as.integer(
          replicates_per_rate_value
        )
      )
    ) %>%
    mutate(
      expected_yield = quadratic_yield(
        n_rate = n_rate,
        intercept = intercept,
        linear_coefficient = linear_coefficient,
        quadratic_coefficient =
          quadratic_coefficient
      ),

      residual_error = rnorm(
        n = n(),
        mean = 0,
        sd = residual_sd
      ),

      observed_yield =
        expected_yield + residual_error,

      experimental_dataset_id =
        experimental_dataset_id_value,

      replicates_per_rate =
        as.integer(
          replicates_per_rate_value
        ),

      simulation_repetition =
        as.integer(
          simulation_repetition_value
        ),

      simulation_seed =
        as.integer(
          simulation_seed_value
        )
    ) %>%
    select(
      experimental_dataset_id,
      study_component,
      environment_id,
      simulation_repetition,
      simulation_seed,
      eonr_gap,
      quadratic_coefficient,
      residual_sd,
      replicates_per_rate,
      zone,
      area_share,
      true_eonr,
      intercept,
      linear_coefficient,
      n_rate,
      replicate,
      expected_yield,
      residual_error,
      observed_yield
    )
}


# ------------------------------------------------------------
# 14. Generate simulated experimental data
# ------------------------------------------------------------

simulated_data <- pmap_dfr(
  simulation_tasks,

  function(
      experimental_dataset_id,
      study_component,
      environment_id,
      replicates_per_rate,
      simulation_repetition,
      simulation_seed
  ) {

    simulate_one_experiment(
      study_component_value = study_component,
      environment_id_value = environment_id,
      experimental_dataset_id_value =
        experimental_dataset_id,
      replicates_per_rate_value =
        replicates_per_rate,
      simulation_repetition_value =
        simulation_repetition,
      simulation_seed_value =
        simulation_seed
    )
  }
)


# ------------------------------------------------------------
# 15. Validate simulated experimental data
# ------------------------------------------------------------

dataset_size_check <- simulated_data %>%
  count(
    experimental_dataset_id,
    name = "observed_rows"
  ) %>%
  left_join(
    simulation_tasks %>%
      select(
        experimental_dataset_id,
        replicates_per_rate
      ),
    by = "experimental_dataset_id"
  ) %>%
  mutate(
    expected_rows =
      2L *
      length(nitrogen_rates) *
      replicates_per_rate
  )


stopifnot(
  n_distinct(
    simulated_data$experimental_dataset_id
  ) ==
    expected_number_of_datasets,

  all(
    dataset_size_check$observed_rows ==
      dataset_size_check$expected_rows
  ),

  !anyNA(
    simulated_data$observed_yield
  ),

  all(
    is.finite(
      simulated_data$observed_yield
    )
  )
)


# ------------------------------------------------------------
# 16. Simulation summaries
# ------------------------------------------------------------

environment_summary <- true_gross_benefit %>%
  select(
    study_component,
    environment_id,
    eonr_gap,
    quadratic_coefficient,
    residual_sd,
    zone_1_true_eonr,
    zone_2_true_eonr,
    true_vra_n_rate,
    true_uniform_eonr,
    true_delta_n,
    true_vra_profit,
    true_uniform_profit,
    true_delta_profit
  ) %>%
  arrange(
    study_component,
    environment_id
  )


simulation_design_summary <- tibble(
  metric = c(
    "Main biological environments",
    "Null biological environments",
    "Total biological environments",
    "Replication levels",
    "Simulation repetitions per environment and replication level",
    "Experimental datasets",
    "Simulated observations"
  ),

  value = c(
    nrow(main_environments),
    nrow(null_environments),
    nrow(biological_environments),
    length(replicates_per_rate_values),
    simulation_repetitions,
    nrow(simulation_tasks),
    nrow(simulated_data)
  )
)


# ------------------------------------------------------------
# 17. Save Module 01 outputs
# ------------------------------------------------------------

write_csv(
  biological_environments,
  file.path(
    data_dir,
    "biological_environments.csv"
  )
)

write_csv(
  zone_parameters,
  file.path(
    data_dir,
    "zone_true_parameters.csv"
  )
)

write_csv(
  true_gross_benefit,
  file.path(
    data_dir,
    "true_gross_vra_benefit.csv"
  )
)

write_csv(
  simulation_tasks,
  file.path(
    data_dir,
    "simulation_tasks.csv"
  )
)

write_csv(
  environment_summary,
  file.path(
    data_dir,
    "environment_summary.csv"
  )
)

write_csv(
  simulation_design_summary,
  file.path(
    data_dir,
    "simulation_design_summary.csv"
  )
)


saveRDS(
  simulated_data,
  file.path(
    data_dir,
    "simulated_data.rds"
  )
)


saveRDS(
  list(
    biological_environments =
      biological_environments,

    main_environments =
      main_environments,

    null_environments =
      null_environments,

    zone_parameters =
      zone_parameters,

    true_zone_results =
      true_zone_results,

    true_vra_results =
      true_vra_results,

    true_uniform_results =
      true_uniform_results,

    true_gross_benefit =
      true_gross_benefit,

    simulation_tasks =
      simulation_tasks,

    simulated_data =
      simulated_data,

    simulation_design_summary =
      simulation_design_summary
  ),

  file.path(
    data_dir,
    "module_01_results.rds"
  )
)


# ------------------------------------------------------------
# 18. Console summary
# ------------------------------------------------------------

cat(
  "\n============================================================\n",
  "Module 01 completed successfully.\n",
  "============================================================\n",
  "Main biological environments: ",
  nrow(main_environments),
  "\n",
  "Null biological environments: ",
  nrow(null_environments),
  "\n",
  "Total biological environments: ",
  nrow(biological_environments),
  "\n",
  "Replication levels: ",
  paste(
    replicates_per_rate_values,
    collapse = ", "
  ),
  "\n",
  "Independent simulation repetitions: ",
  simulation_repetitions,
  "\n",
  "Experimental datasets: ",
  nrow(simulation_tasks),
  "\n",
  "Total simulated observations: ",
  nrow(simulated_data),
  "\n",
  "True gross VRA benefit range: ",
  round(
    min(
      true_gross_benefit$true_delta_profit
    ),
    3
  ),
  " to ",
  round(
    max(
      true_gross_benefit$true_delta_profit
    ),
    3
  ),
  " Euro/ha\n",
  "============================================================\n\n",
  sep = ""
)

print(
  simulation_design_summary,
  n = nrow(
    simulation_design_summary
  )
)