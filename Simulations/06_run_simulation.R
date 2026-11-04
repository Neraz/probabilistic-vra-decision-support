# ============================================================
# 06_run_simulation.R
#
# MASTER SIMULATION RUNNER
# ============================================================
#
# Purpose:
#   - use the project directory established by Main.R;
#   - source 00_config.R and Modules 01-05 in the correct order;
#   - record module execution times;
#   - validate the objects and dimensions created by the
#     deterministic simulation pipeline;
#   - run the full production bootstrap analysis;
#   - capture configuration and reproducibility information;
#   - save one compact master RDS object together with
#     execution logs and validation summaries.
#
# This is the final simulation module before Main.R.
# ============================================================


# ------------------------------------------------------------
# 1. Packages required by the master runner
# ------------------------------------------------------------

required_runner_packages <- c(
  "dplyr",
  "tibble",
  "readr",
  "purrr",
  "stringr"
)

missing_runner_packages <- required_runner_packages[
  !vapply(
    required_runner_packages,
    requireNamespace,
    logical(1),
    quietly = TRUE
  )
]

if (length(missing_runner_packages) > 0L) {
  stop(
    paste0(
      "Missing required package(s): ",
      paste(
        missing_runner_packages,
        collapse = ", "
      ),
      ". Install them before running the analysis."
    )
  )
}

invisible(
  lapply(
    required_runner_packages,
    library,
    character.only = TRUE
  )
)


# ------------------------------------------------------------
# 2. Execution controls
# ------------------------------------------------------------

source_method_modules <- TRUE

run_production_bootstrap <- TRUE

simulation_overwrite_checkpoints <- FALSE

simulation_progress <- TRUE

simulation_save_bootstrap_outputs <- TRUE

simulation_require_all_datasets <- TRUE

save_master_simulation_object <- TRUE


# ------------------------------------------------------------
# 3. Resolve project directory
# ------------------------------------------------------------

if (
  !exists(
    "project_dir",
    inherits = TRUE
  )
) {
  stop(
    paste0(
      "project_dir is not available. ",
      "Run the analysis through Main.R."
    )
  )
}

simulation_directory <-
  normalizePath(
    project_dir,
    winslash = "/",
    mustWork = TRUE
  )


# ------------------------------------------------------------
# 4. Initialize output directories
# ------------------------------------------------------------

output_dir <-
  file.path(
    simulation_directory,
    "Output"
  )

data_dir <-
  file.path(
    output_dir,
    "Data"
  )

results_dir <-
  file.path(
    output_dir,
    "Results"
  )

logs_dir <-
  file.path(
    results_dir,
    "Logs"
  )

dir.create(
  output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

dir.create(
  data_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

dir.create(
  results_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

dir.create(
  logs_dir,
  recursive = TRUE,
  showWarnings = FALSE
)


# ------------------------------------------------------------
# 5. Required pipeline files
# ------------------------------------------------------------

pipeline_files <- c(
  "00_config.R",
  "01_generate_data.R",
  "02_fit_models.R",
  "03_model_average.R",
  "04_economic_analysis.R",
  "05_bootstrap.R"
)

pipeline_paths <-
  file.path(
    simulation_directory,
    pipeline_files
  )


validate_pipeline_files <- function(
    file_paths = pipeline_paths
) {

  missing_files <-
    file_paths[
      !file.exists(
        file_paths
      )
    ]

  if (length(missing_files) > 0L) {
    stop(
      paste0(
        "The following required simulation files were not found:\n",
        paste(
          missing_files,
          collapse = "\n"
        )
      )
    )
  }

  invisible(TRUE)
}


# ------------------------------------------------------------
# 6. Source complete methodological pipeline
# ------------------------------------------------------------

source_simulation_pipeline <- function(
    file_paths = pipeline_paths,
    echo_sources = simulation_progress
) {

  validate_pipeline_files(
    file_paths
  )

  source_log <-
    vector(
      mode = "list",
      length = length(file_paths)
    )

  for (
    i in seq_along(
      file_paths
    )
  ) {

    file_path <- file_paths[i]
    file_name <- basename(file_path)

    if (isTRUE(echo_sources)) {
      cat(
        "\nSourcing ",
        file_name,
        "...\n",
        sep = ""
      )
    }

    source_started <- Sys.time()

    source_result <-
      tryCatch(
        {
          source(
            file_path,
            local = FALSE,
            chdir = TRUE
          )

          list(
            success = TRUE,
            error_message = NA_character_
          )
        },

        error = function(e) {
          list(
            success = FALSE,
            error_message = conditionMessage(e)
          )
        }
      )

    source_completed <- Sys.time()

    source_log[[i]] <-
      tibble(
        module_order = i,

        module_name =
          file_name,

        module_path =
          normalizePath(
            file_path,
            winslash = "/",
            mustWork = FALSE
          ),

        source_success =
          source_result$success,

        source_started =
          as.character(
            source_started
          ),

        source_completed =
          as.character(
            source_completed
          ),

        source_elapsed_seconds =
          as.numeric(
            difftime(
              source_completed,
              source_started,
              units = "secs"
            )
          ),

        error_message =
          source_result$error_message
      )

    if (!isTRUE(source_result$success)) {
      stop(
        paste0(
          "Failed while sourcing ",
          file_name,
          ": ",
          source_result$error_message
        )
      )
    }
  }

  bind_rows(
    source_log
  )
}


# ------------------------------------------------------------
# 7. Resolve production bootstrap controls
# ------------------------------------------------------------

resolve_production_controls <- function() {

  required_config_objects <- c(
    "bootstrap_replicates",
    "minimum_bootstrap_success_rate"
  )

  missing_config_objects <-
    required_config_objects[
      !vapply(
        required_config_objects,
        exists,
        logical(1),
        inherits = TRUE
      )
    ]

  if (length(missing_config_objects) > 0L) {
    stop(
      paste0(
        "The following bootstrap settings were not created by ",
        "00_config.R: ",
        paste(
          missing_config_objects,
          collapse = ", "
        )
      )
    )
  }

  resolved_n_bootstrap <-
    as.integer(
      bootstrap_replicates
    )

  resolved_minimum_success_rate <-
    as.numeric(
      minimum_bootstrap_success_rate
    )

  if (
    length(resolved_n_bootstrap) != 1L ||
    is.na(resolved_n_bootstrap) ||
    resolved_n_bootstrap < 1L
  ) {
    stop(
      "The production bootstrap count is invalid."
    )
  }

  if (
    length(resolved_minimum_success_rate) != 1L ||
    !is.finite(resolved_minimum_success_rate) ||
    resolved_minimum_success_rate <= 0 ||
    resolved_minimum_success_rate > 1
  ) {
    stop(
      "The minimum bootstrap success rate is invalid."
    )
  }

  list(
    n_bootstrap =
      resolved_n_bootstrap,

    minimum_success_rate =
      resolved_minimum_success_rate
  )
}


# ------------------------------------------------------------
# 8. Validate core objects created by Modules 01-05
# ------------------------------------------------------------

validate_simulation_environment <- function() {

  required_objects <- c(

    # Module 01
    "simulated_data",
    "zone_parameters",
    "true_gross_benefit",

    # Module 02
    "model_fits",
    "model_diagnostics",

    # Module 03
    "candidate_model_predictions",
    "model_averaged_curves",

    # Module 04
    "zone_optima",
    "vra_results",
    "uniform_results",
    "gross_benefit_results",
    "economic_grid",
    "economic_decision_results",
    "true_gross_benefit_by_n_price",
    "true_economic_surface",
    "economic_validation",

    # Module 05
    "bootstrap_economic_grid",
    "run_bootstrap_dataset",
    "evaluate_bootstrap_economic_surface",
    "run_complete_bootstrap_analysis",
    "evaluate_aggregated_bootstrap_quality",
    "run_production_bootstrap_analysis",

    # Shared configuration/output
    "data_dir",
    "vra_cost_values",
    "merb_values",
    "nitrogen_price_values",
    "decision_probability_threshold",
    "bootstrap_replicates",
    "minimum_bootstrap_success_rate"
  )

  object_exists <-
    vapply(
      required_objects,
      exists,
      logical(1),
      inherits = TRUE
    )

  validation_table <-
    tibble(
      object_name =
        required_objects,

      object_exists =
        object_exists
    )

  missing_objects <-
    validation_table %>%
    filter(
      !object_exists
    ) %>%
    pull(
      object_name
    )

  if (length(missing_objects) > 0L) {
    stop(
      paste0(
        "The following required objects were not created: ",
        paste(
          missing_objects,
          collapse = ", "
        )
      )
    )
  }

  validation_table
}


# ------------------------------------------------------------
# 9. Validate key dimensions of deterministic workflow
# ------------------------------------------------------------

validate_simulation_dimensions <- function() {

  required_simulated_columns <- c(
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

  missing_simulated_columns <-
    setdiff(
      required_simulated_columns,
      names(
        simulated_data
      )
    )

  if (length(missing_simulated_columns) > 0L) {
    stop(
      paste0(
        "simulated_data is missing: ",
        paste(
          missing_simulated_columns,
          collapse = ", "
        )
      )
    )
  }

  n_datasets <-
    n_distinct(
      simulated_data$
        experimental_dataset_id
    )

  if (n_datasets < 1L) {
    stop(
      "No experimental datasets were generated."
    )
  }

  n_nitrogen_prices <-
    length(
      nitrogen_price_values
    )

  expected_gross_benefit_rows <-
    n_datasets *
    n_nitrogen_prices

  expected_economic_grid_rows <-
    length(vra_cost_values) *
    length(merb_values)

  expected_economic_rows <-
    n_datasets *
    n_nitrogen_prices *
    expected_economic_grid_rows

  expected_true_gross_benefit_rows <-
    n_distinct(
      simulated_data %>%
        distinct(
          study_component,
          environment_id
        )
    ) *
    n_nitrogen_prices

  expected_true_economic_rows <-
    expected_true_gross_benefit_rows *
    expected_economic_grid_rows


  # ----------------------------------------------------------
  # Gross-benefit results
  # ----------------------------------------------------------

  if (
    nrow(gross_benefit_results) !=
      expected_gross_benefit_rows
  ) {
    stop(
      paste0(
        "gross_benefit_results contains ",
        nrow(gross_benefit_results),
        " rows, but ",
        expected_gross_benefit_rows,
        " were expected."
      )
    )
  }


  # ----------------------------------------------------------
  # Economic grid
  # ----------------------------------------------------------

  if (
    nrow(economic_grid) !=
      expected_economic_grid_rows
  ) {
    stop(
      paste0(
        "economic_grid contains ",
        nrow(economic_grid),
        " rows, but ",
        expected_economic_grid_rows,
        " were expected."
      )
    )
  }


  # ----------------------------------------------------------
  # Estimated economic decision surface
  # ----------------------------------------------------------

  if (
    nrow(economic_decision_results) !=
      expected_economic_rows
  ) {
    stop(
      paste0(
        "economic_decision_results contains ",
        nrow(economic_decision_results),
        " rows, but ",
        expected_economic_rows,
        " were expected."
      )
    )
  }


  # ----------------------------------------------------------
  # True economic surface
  # ----------------------------------------------------------

  if (
    nrow(true_gross_benefit_by_n_price) !=
      expected_true_gross_benefit_rows
  ) {
    stop(
      paste0(
        "true_gross_benefit_by_n_price contains ",
        nrow(true_gross_benefit_by_n_price),
        " rows, but ",
        expected_true_gross_benefit_rows,
        " were expected."
      )
    )
  }

  if (
    nrow(true_economic_surface) !=
      expected_true_economic_rows
  ) {
    stop(
      paste0(
        "true_economic_surface contains ",
        nrow(true_economic_surface),
        " rows, but ",
        expected_true_economic_rows,
        " were expected."
      )
    )
  }


  # ----------------------------------------------------------
  # Validation surface
  # ----------------------------------------------------------

  if (
    nrow(economic_validation) !=
      expected_economic_rows
  ) {
    stop(
      paste0(
        "economic_validation contains ",
        nrow(economic_validation),
        " rows, but ",
        expected_economic_rows,
        " were expected."
      )
    )
  }


  # ----------------------------------------------------------
  # Bootstrap economic grid
  # ----------------------------------------------------------

  if (
    nrow(bootstrap_economic_grid) !=
      expected_economic_grid_rows
  ) {
    stop(
      paste0(
        "bootstrap_economic_grid contains ",
        nrow(bootstrap_economic_grid),
        " rows, but ",
        expected_economic_grid_rows,
        " were expected."
      )
    )
  }


  # ----------------------------------------------------------
  # Nitrogen-price coverage
  # ----------------------------------------------------------

  observed_nitrogen_prices <-
    sort(
      unique(
        gross_benefit_results$
          nitrogen_price
      )
    )

  expected_nitrogen_prices <-
    sort(
      nitrogen_price_values
    )

  valid_nitrogen_price_coverage <-
    length(observed_nitrogen_prices) ==
      length(expected_nitrogen_prices) &&
    isTRUE(
      all.equal(
        observed_nitrogen_prices,
        expected_nitrogen_prices,
        tolerance = 1e-12
      )
    )

  if (!valid_nitrogen_price_coverage) {
    stop(
      paste0(
        "Module 04 gross-benefit results do not contain ",
        "the expected nitrogen-price scenarios."
      )
    )
  }


  # ----------------------------------------------------------
  # Validation summary
  # ----------------------------------------------------------

  tibble(
    check = c(
      "Experimental datasets generated",
      "Module 04 gross-benefit rows",
      "Module 04 economic grid size",
      "Module 04 economic decision surface size",
      "Module 04 true gross-benefit rows",
      "Module 04 true economic surface size",
      "Module 04 validation surface size",
      "Module 04 nitrogen-price coverage",
      "Module 05 economic grid size"
    ),

    value = c(
      n_datasets,
      nrow(gross_benefit_results),
      nrow(economic_grid),
      nrow(economic_decision_results),
      nrow(true_gross_benefit_by_n_price),
      nrow(true_economic_surface),
      nrow(economic_validation),
      length(observed_nitrogen_prices),
      nrow(bootstrap_economic_grid)
    ),

    expected = c(
      n_datasets,
      expected_gross_benefit_rows,
      expected_economic_grid_rows,
      expected_economic_rows,
      expected_true_gross_benefit_rows,
      expected_true_economic_rows,
      expected_economic_rows,
      n_nitrogen_prices,
      expected_economic_grid_rows
    ),

    valid = c(
      n_datasets >= 1L,
      nrow(gross_benefit_results) ==
        expected_gross_benefit_rows,
      nrow(economic_grid) ==
        expected_economic_grid_rows,
      nrow(economic_decision_results) ==
        expected_economic_rows,
      nrow(true_gross_benefit_by_n_price) ==
        expected_true_gross_benefit_rows,
      nrow(true_economic_surface) ==
        expected_true_economic_rows,
      nrow(economic_validation) ==
        expected_economic_rows,
      valid_nitrogen_price_coverage,
      nrow(bootstrap_economic_grid) ==
        expected_economic_grid_rows
    )
  )
}


# ------------------------------------------------------------
# 10. Create master output directories
# ------------------------------------------------------------

initialize_master_output_directories <- function() {

  required_directories <- c(
    output_dir,
    data_dir,
    results_dir,
    logs_dir
  )

  invisible(
    lapply(
      required_directories,
      dir.create,
      recursive = TRUE,
      showWarnings = FALSE
    )
  )

  list(
    output_root =
      output_dir,

    data_dir =
      data_dir,

    results_dir =
      results_dir,

    logs_dir =
      logs_dir
  )
}


# ------------------------------------------------------------
# 11. Summarise deterministic simulation stages
# ------------------------------------------------------------

summarise_simulation_inputs <- function() {

  experimental_dataset_index <-
    simulated_data %>%
    distinct(
      experimental_dataset_id,
      study_component,
      environment_id,
      replicates_per_rate,
      simulation_repetition,
      simulation_seed
    )

  tibble(
    metric = c(
      "Experimental datasets",
      "Simulated observations",
      "Unique environments",
      "Replication levels",
      "Simulation repetitions",
      "Candidate model predictions",
      "Model-averaged predictions",
      "Nitrogen-price scenarios",
      "Estimated gross-benefit rows",
      "Economic decision rows",
      "True economic-surface rows",
      "VRA cost values",
      "MERB values"
    ),

    value = c(
      nrow(
        experimental_dataset_index
      ),

      nrow(
        simulated_data
      ),

      n_distinct(
        simulated_data$
          environment_id
      ),

      n_distinct(
        simulated_data$
          replicates_per_rate
      ),

      n_distinct(
        simulated_data$
          simulation_repetition
      ),

      nrow(
        candidate_model_predictions
      ),

      nrow(
        model_averaged_curves
      ),

      length(
        nitrogen_price_values
      ),

      nrow(
        gross_benefit_results
      ),

      nrow(
        economic_decision_results
      ),

      nrow(
        true_economic_surface
      ),

      length(
        vra_cost_values
      ),

      length(
        merb_values
      )
    )
  )
}


# ------------------------------------------------------------
# 12. Capture configuration used for the run
# ------------------------------------------------------------

capture_configuration_snapshot <- function(
    production_controls
) {

  config_names <- c(
    "master_seed",
    "crop_price",
    "nitrogen_price",
    "nitrogen_price_values",
    "decision_probability_threshold",
    "nitrogen_rates",
    "optimization_bounds",
    "reference_eonr",
    "eonr_gap_range",
    "quadratic_coefficient_range",
    "residual_sd_range",
    "replicates_per_rate_values",
    "simulation_repetitions",
    "vra_cost_values",
    "merb_values",
    "bootstrap_replicates",
    "minimum_bootstrap_success_rate"
  )

  available_config_names <-
    config_names[
      vapply(
        config_names,
        exists,
        logical(1),
        inherits = TRUE
      )
    ]

  config_values <-
    lapply(
      available_config_names,
      function(object_name) {
        get(
          object_name,
          inherits = TRUE
        )
      }
    )

  names(config_values) <-
    available_config_names

  config_values$
    resolved_production_bootstrap_replicates <-
    production_controls$
      n_bootstrap

  config_values$
    resolved_production_minimum_success_rate <-
    production_controls$
      minimum_success_rate

  config_values
}


# ------------------------------------------------------------
# 13. Run production bootstrap analysis
# ------------------------------------------------------------

execute_production_bootstrap <- function(
    production_controls
) {

  if (
    !isTRUE(
      run_production_bootstrap
    )
  ) {
    return(NULL)
  }

  run_production_bootstrap_analysis(
    all_simulated_data =
      simulated_data,

    n_bootstrap_value =
      production_controls$
        n_bootstrap,

    minimum_success_rate =
      production_controls$
        minimum_success_rate,

    overwrite =
      simulation_overwrite_checkpoints,

    progress =
      simulation_progress,

    save_outputs =
      simulation_save_bootstrap_outputs,

    require_all_datasets =
      simulation_require_all_datasets
  )
}


# ------------------------------------------------------------
# 14. Create compact bootstrap object for master RDS
# ------------------------------------------------------------

compact_bootstrap_result <- function(
    bootstrap_result
) {

  if (is.null(bootstrap_result)) {
    return(NULL)
  }

  list(
    run_label =
      bootstrap_result$
        run_label,

    configuration =
      bootstrap_result$
        configuration,

    metadata =
      bootstrap_result$
        metadata,

    completion_validation =
      bootstrap_result$
        completion_validation,

    aggregated =
      bootstrap_result$
        complete_results$
        aggregated,

    quality =
      bootstrap_result$
        quality_results,

    bootstrap_output_manifest =
      bootstrap_result$
        output_manifest
  )
}


# ------------------------------------------------------------
# 15. Capture deterministic results
# ------------------------------------------------------------

capture_existing_objects <- function(
    object_names
) {

  available_names <-
    object_names[
      vapply(
        object_names,
        exists,
        logical(1),
        inherits = TRUE
      )
    ]

  captured <-
    lapply(
      available_names,
      function(object_name) {
        get(
          object_name,
          inherits = TRUE
        )
      }
    )

  names(captured) <-
    available_names

  captured
}


capture_deterministic_results <- function() {

  deterministic_object_names <- c(

    # Module 01
    "biological_environments",
    "main_biological_environments",
    "null_biological_environments",
    "zone_parameters",
    "true_response_curves",
    "true_gross_benefit",
    "simulation_tasks",
    "simulated_data",

    # Module 02
    "model_diagnostics",
    "convergence_summary",
    "convergence_by_replication",

    # Module 03
    "candidate_model_predictions",
    "model_averaged_curves",
    "model_weight_summary",
    "model_support_by_replication",
    "best_model_summary",
    "model_support_summary",
    "prediction_availability",
    "plausibility_summary",

    # Module 04
    "zone_optima",
    "vra_results",
    "uniform_results",
    "gross_benefit_results",
    "economic_grid",
    "economic_decision_results",
    "true_gross_benefit_by_n_price",
    "true_economic_surface",
    "economic_validation",
    "point_decision_summary",
    "decision_performance_by_replication",
    "decision_performance_by_nitrogen_price",
    "decision_performance_by_vra_cost",
    "decision_performance_by_merb",
    "zone_eonr_summary"
  )

  capture_existing_objects(
    deterministic_object_names
  )
}


# ------------------------------------------------------------
# 16. Create final execution summary
# ------------------------------------------------------------

create_master_execution_summary <- function(
    simulation_started,
    simulation_completed,
    source_log,
    environment_validation,
    dimension_validation,
    bootstrap_result,
    production_controls
) {

  deterministic_summary <-
    summarise_simulation_inputs()

  bootstrap_completed <-
    !is.null(
      bootstrap_result
    )

  if (bootstrap_completed) {

    bootstrap_metadata <-
      bootstrap_result$
        metadata

    bootstrap_summary <-
      tibble(
        metric = c(
          "Bootstrap analysis completed",
          "Bootstrap replicates requested per dataset",
          "Minimum bootstrap success rate",
          "Nitrogen-price scenarios",
          "Economic decision contexts per dataset",
          "Successful datasets",
          "Failed datasets",
          "Acceptable economic decision points",
          "Flagged economic decision points",
          "Proportion acceptable decision points"
        ),

        value =
          as.character(
            c(
              TRUE,

              bootstrap_metadata$
                n_bootstrap_requested,

              production_controls$
                minimum_success_rate,

              bootstrap_metadata$
                n_nitrogen_price_scenarios,

              bootstrap_metadata$
                n_decision_contexts_per_dataset,

              bootstrap_metadata$
                n_successful_datasets,

              bootstrap_metadata$
                n_failed_datasets,

              bootstrap_metadata$
                n_acceptable_decisions,

              bootstrap_metadata$
                n_flagged_decisions,

              bootstrap_metadata$
                proportion_acceptable_decisions
            )
          )
      )

  } else {

    bootstrap_summary <-
      tibble(
        metric =
          "Bootstrap analysis completed",

        value =
          "FALSE"
      )
  }

  list(
    run_metadata =
      tibble(
        simulation_started =
          as.character(
            simulation_started
          ),

        simulation_completed =
          as.character(
            simulation_completed
          ),

        elapsed_minutes =
          as.numeric(
            difftime(
              simulation_completed,
              simulation_started,
              units = "mins"
            )
          ),

        simulation_directory =
          normalizePath(
            simulation_directory,
            winslash = "/",
            mustWork = FALSE
          ),

        all_pipeline_files_sourced_successfully =
          all(
            source_log$
              source_success
          ),

        all_required_objects_available =
          all(
            environment_validation$
              object_exists
          ),

        all_dimension_checks_valid =
          all(
            dimension_validation$
              valid
          ),

        bootstrap_completed =
          bootstrap_completed
      ),

    deterministic_summary =
      deterministic_summary,

    bootstrap_summary =
      bootstrap_summary
  )
}


# ------------------------------------------------------------
# 17. Save master outputs
# ------------------------------------------------------------

save_master_simulation_results <- function(
    master_result,
    output_directories
) {

  master_rds_path <-
    file.path(
      output_directories$
        results_dir,
      "complete_simulation_results.rds"
    )

  run_metadata_path <-
    file.path(
      output_directories$
        results_dir,
      "simulation_run_metadata.csv"
    )

  deterministic_summary_path <-
    file.path(
      output_directories$
        results_dir,
      "simulation_input_summary.csv"
    )

  bootstrap_summary_path <-
    file.path(
      output_directories$
        results_dir,
      "simulation_bootstrap_summary.csv"
    )

  source_log_path <-
    file.path(
      output_directories$
        logs_dir,
      "simulation_source_log.csv"
    )

  object_validation_path <-
    file.path(
      output_directories$
        logs_dir,
      "simulation_object_validation.csv"
    )

  dimension_validation_path <-
    file.path(
      output_directories$
        logs_dir,
      "simulation_dimension_validation.csv"
    )

  manifest_path <-
    file.path(
      output_directories$
        results_dir,
      "simulation_output_manifest.csv"
    )


  # ----------------------------------------------------------
  # Save tabular outputs first
  # ----------------------------------------------------------

  write_csv(
    master_result$
      execution_summary$
      run_metadata,
    run_metadata_path
  )

  write_csv(
    master_result$
      execution_summary$
      deterministic_summary,
    deterministic_summary_path
  )

  write_csv(
    master_result$
      execution_summary$
      bootstrap_summary,
    bootstrap_summary_path
  )

  write_csv(
    master_result$
      source_log,
    source_log_path
  )

  write_csv(
    master_result$
      environment_validation,
    object_validation_path
  )

  write_csv(
    master_result$
      dimension_validation,
    dimension_validation_path
  )


  # ----------------------------------------------------------
  # Create manifest before master RDS
  # ----------------------------------------------------------

  output_manifest <-
    tibble(
      output_name = c(
        "Run metadata",
        "Simulation input summary",
        "Bootstrap summary",
        "Source log",
        "Object validation",
        "Dimension validation"
      ),

      output_path = c(
        run_metadata_path,
        deterministic_summary_path,
        bootstrap_summary_path,
        source_log_path,
        object_validation_path,
        dimension_validation_path
      )
    ) %>%

    mutate(
      output_exists =
        file.exists(
          output_path
        ),

      file_size_bytes =
        if_else(
          output_exists,
          as.numeric(
            file.info(
              output_path
            )$
              size
          ),
          NA_real_
        )
    )

  write_csv(
    output_manifest,
    manifest_path
  )


  # ----------------------------------------------------------
  # Add manifest information to master result
  # ----------------------------------------------------------

  master_result$
    output_manifest <-
    bind_rows(
      output_manifest,

      tibble(
        output_name =
          "Master output manifest",

        output_path =
          manifest_path,

        output_exists =
          file.exists(
            manifest_path
          ),

        file_size_bytes =
          if (
            file.exists(
              manifest_path
            )
          ) {
            as.numeric(
              file.info(
                manifest_path
              )$
                size
            )
          } else {
            NA_real_
          }
      ),

      tibble(
        output_name =
          "Master simulation RDS",

        output_path =
          master_rds_path,

        output_exists =
          NA,

        file_size_bytes =
          NA_real_
      )
    )


  # ----------------------------------------------------------
  # Save master RDS once
  # ----------------------------------------------------------

  if (
    isTRUE(
      save_master_simulation_object
    )
  ) {
    saveRDS(
      master_result,
      master_rds_path
    )

    master_rds_row <-
      master_result$
        output_manifest$
        output_name ==
        "Master simulation RDS"

    master_result$
      output_manifest$
      output_exists[
        master_rds_row
      ] <-
      file.exists(
        master_rds_path
      )

    master_result$
      output_manifest$
      file_size_bytes[
        master_rds_row
      ] <-
      if (
        file.exists(
          master_rds_path
        )
      ) {
        as.numeric(
          file.info(
            master_rds_path
          )$
            size
        )
      } else {
        NA_real_
      }
  }

  master_result
}


# ------------------------------------------------------------
# 18. Master execution function
# ------------------------------------------------------------

run_full_simulation <- function() {

  simulation_started <- Sys.time()

  cat(
    "\n============================================================\n",
    "Starting complete VRA simulation workflow\n",
    "Simulation directory: ",
    normalizePath(
      simulation_directory,
      winslash = "/",
      mustWork = FALSE
    ),
    "\n",
    "============================================================\n",
    sep = ""
  )


  # ----------------------------------------------------------
  # Source configuration and Modules 01-05
  # ----------------------------------------------------------

  if (
    !isTRUE(
      source_method_modules
    )
  ) {
    stop(
      paste0(
        "source_method_modules must be TRUE for the ",
        "production workflow."
      )
    )
  }

  source_log <-
    source_simulation_pipeline()


  # ----------------------------------------------------------
  # Resolve production controls
  # ----------------------------------------------------------

  production_controls <-
    resolve_production_controls()

  cat(
    "\nResolved production bootstrap settings:\n",
    "Bootstrap replicates per dataset: ",
    production_controls$
      n_bootstrap,
    "\n",
    "Minimum success rate: ",
    production_controls$
      minimum_success_rate,
    "\n",
    sep = ""
  )


  # ----------------------------------------------------------
  # Validate deterministic pipeline
  # ----------------------------------------------------------

  environment_validation <-
    validate_simulation_environment()

  dimension_validation <-
    validate_simulation_dimensions()

  output_directories <-
    initialize_master_output_directories()


  # ----------------------------------------------------------
  # Run production bootstrap
  # ----------------------------------------------------------

  bootstrap_result <-
    execute_production_bootstrap(
      production_controls
    )

  compact_bootstrap <-
    compact_bootstrap_result(
      bootstrap_result
    )


  # ----------------------------------------------------------
  # Collect configuration and deterministic outputs
  # ----------------------------------------------------------

  configuration_snapshot <-
    capture_configuration_snapshot(
      production_controls
    )

  deterministic_results <-
    capture_deterministic_results()


  # ----------------------------------------------------------
  # Final timing and execution summary
  # ----------------------------------------------------------

  simulation_completed <- Sys.time()

  execution_summary <-
    create_master_execution_summary(
      simulation_started =
        simulation_started,

      simulation_completed =
        simulation_completed,

      source_log =
        source_log,

      environment_validation =
        environment_validation,

      dimension_validation =
        dimension_validation,

      bootstrap_result =
        bootstrap_result,

      production_controls =
        production_controls
    )


  # ----------------------------------------------------------
  # Construct master result
  # ----------------------------------------------------------

  master_result <-
    list(
      execution_summary =
        execution_summary,

      configuration =
        configuration_snapshot,

      source_log =
        source_log,

      environment_validation =
        environment_validation,

      dimension_validation =
        dimension_validation,

      deterministic_results =
        deterministic_results,

      bootstrap_result =
        compact_bootstrap
    )


  # ----------------------------------------------------------
  # Save master result and logs
  # ----------------------------------------------------------

  master_result <-
    save_master_simulation_results(
      master_result =
        master_result,

      output_directories =
        output_directories
    )


  cat(
    "\n============================================================\n",
    "Complete VRA simulation workflow finished successfully.\n",
    "Elapsed time: ",
    round(
      execution_summary$
        run_metadata$
        elapsed_minutes,
      2
    ),
    " minutes\n",
    "Master result file: ",
    file.path(
      output_directories$
        results_dir,
      "complete_simulation_results.rds"
    ),
    "\n",
    "============================================================\n\n",
    sep = ""
  )

  master_result
}


# ------------------------------------------------------------
# 19. Execute complete workflow
# ------------------------------------------------------------

complete_simulation_results <-
  run_full_simulation()


# ------------------------------------------------------------
# 20. Convenient top-level objects
# ------------------------------------------------------------

simulation_execution_summary <-
  complete_simulation_results$
    execution_summary

simulation_output_manifest <-
  complete_simulation_results$
    output_manifest

simulation_deterministic_results <-
  complete_simulation_results$
    deterministic_results

simulation_bootstrap_results <-
  complete_simulation_results$
    bootstrap_result


# ------------------------------------------------------------
# 21. Console summaries
# ------------------------------------------------------------

cat(
  "Simulation input summary:\n"
)

print(
  simulation_execution_summary$
    deterministic_summary,
  n =
    nrow(
      simulation_execution_summary$
        deterministic_summary
    )
)

cat(
  "\nBootstrap summary:\n"
)

print(
  simulation_execution_summary$
    bootstrap_summary,
  n =
    nrow(
      simulation_execution_summary$
        bootstrap_summary
    )
)

cat(
  "\nSaved master outputs:\n"
)

print(
  simulation_output_manifest,
  n =
    nrow(
      simulation_output_manifest
    )
)