# ============================================================
# 05_bootstrap_section_08.R
#
# Bootstrap uncertainty analysis for the probabilistic VRA
# decision framework.
#
# SECTION 8 — PRODUCTION EXECUTION, REPRODUCIBILITY, AND EXPORT
#
# Main tasks:
#   - provide one production-level entry point;
#   - validate the complete bootstrap configuration;
#   - run the full bootstrap analysis and quality assurance;
#   - validate completeness of the production run;
#   - save reproducibility metadata and session information;
#   - generate a final output manifest;
#   - create compact manuscript-ready result tables.
#
# This section must be sourced after bootstrap Sections 1-7.
# ============================================================


# ------------------------------------------------------------
# 1. Packages
# ------------------------------------------------------------

required_packages <- c(
  "dplyr",
  "tidyr",
  "purrr",
  "tibble",
  "readr",
  "stringr"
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
  "simulated_data",
  "true_economic_surface",
  "bootstrap_economic_grid",
  "run_complete_bootstrap_analysis",
  "evaluate_aggregated_bootstrap_quality",
  "save_bootstrap_quality_outputs",
  "create_experimental_dataset_index",
  "required_bootstrap_size_for_mcse",
  "bootstrap_output_dir",
  "bootstrap_aggregate_dir",
  "bootstrap_checkpoint_dir",
  "minimum_bootstrap_success_rate",
  "minimum_successful_bootstrap_replicates",
  "maximum_probability_mcse",
  "decision_probability_threshold",
  "vra_cost_values",
  "merb_values",
  "nitrogen_price_values",
  "n_bootstrap",
  "master_seed"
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
      ". Source 00_config.R, Modules 01-04, and ",
      "bootstrap Sections 1-7 before Section 8."
    )
  )
}


# ------------------------------------------------------------
# 3. Production defaults
# ------------------------------------------------------------

production_n_bootstrap <-
  as.integer(
    n_bootstrap
  )

production_minimum_success_rate <-
  minimum_bootstrap_success_rate

production_overwrite_checkpoints <-
  FALSE

production_progress <-
  TRUE

production_save_outputs <-
  TRUE

production_require_all_datasets <-
  TRUE


# ------------------------------------------------------------
# 4. Validate production configuration
# ------------------------------------------------------------

validate_production_bootstrap_configuration <- function(
    all_simulated_data = simulated_data,
    n_bootstrap_value =
      production_n_bootstrap,
    minimum_success_rate =
      production_minimum_success_rate
) {

  if (
    !is.numeric(n_bootstrap_value) ||
    length(n_bootstrap_value) != 1 ||
    !is.finite(n_bootstrap_value) ||
    n_bootstrap_value < 1 ||
    n_bootstrap_value !=
      as.integer(n_bootstrap_value)
  ) {
    stop(
      "n_bootstrap_value must be a positive integer."
    )
  }

  if (
    !is.numeric(minimum_success_rate) ||
    length(minimum_success_rate) != 1 ||
    !is.finite(minimum_success_rate) ||
    minimum_success_rate <= 0 ||
    minimum_success_rate > 1
  ) {
    stop(
      "minimum_success_rate must lie in (0, 1]."
    )
  }

  required_data_columns <- c(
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

  missing_data_columns <- setdiff(
    required_data_columns,
    names(all_simulated_data)
  )

  if (length(missing_data_columns) > 0) {
    stop(
      paste0(
        "The simulation data are missing: ",
        paste(
          missing_data_columns,
          collapse = ", "
        )
      )
    )
  }

  dataset_index <-
    create_experimental_dataset_index(
      all_simulated_data =
        all_simulated_data
    )

  if (nrow(dataset_index) < 1) {
    stop(
      "No experimental datasets were found."
    )
  }

  if (
    n_distinct(
      dataset_index$experimental_dataset_id
    ) !=
      nrow(dataset_index)
  ) {
    stop(
      "experimental_dataset_id is not unique."
    )
  }


  # ----------------------------------------------------------
  # Check biological/economic truth coverage
  # ----------------------------------------------------------

  data_environment_keys <-
    all_simulated_data %>%
    distinct(
      study_component,
      environment_id
    )

  truth_environment_keys <-
    true_economic_surface %>%
    distinct(
      study_component,
      environment_id
    )

  unmatched_data_keys <-
    anti_join(
      data_environment_keys,
      truth_environment_keys,
      by = c(
        "study_component",
        "environment_id"
      )
    )

  unmatched_truth_keys <-
    anti_join(
      truth_environment_keys,
      data_environment_keys,
      by = c(
        "study_component",
        "environment_id"
      )
    )

  if (nrow(unmatched_data_keys) > 0) {
    stop(
      paste0(
        "Some simulated environments have no matching ",
        "true economic benchmark."
      )
    )
  }

  if (nrow(unmatched_truth_keys) > 0) {
    warning(
      paste0(
        "Some true economic environments are not represented ",
        "in the supplied simulation data."
      )
    )
  }


  # ----------------------------------------------------------
  # Validate economic and nitrogen-price grids
  # ----------------------------------------------------------

  expected_economic_points_per_nitrogen_price <-
    length(vra_cost_values) *
    length(merb_values)

  if (
    nrow(bootstrap_economic_grid) !=
      expected_economic_points_per_nitrogen_price
  ) {
    stop(
      paste0(
        "bootstrap_economic_grid contains ",
        nrow(bootstrap_economic_grid),
        " rows, but ",
        expected_economic_points_per_nitrogen_price,
        " were expected."
      )
    )
  }

  if (
    length(nitrogen_price_values) < 1 ||
    anyNA(nitrogen_price_values) ||
    any(!is.finite(nitrogen_price_values)) ||
    any(nitrogen_price_values <= 0) ||
    anyDuplicated(nitrogen_price_values)
  ) {
    stop(
      paste0(
        "nitrogen_price_values must contain unique, ",
        "positive finite values."
      )
    )
  }

  n_nitrogen_price_scenarios <-
    length(
      nitrogen_price_values
    )

  expected_decision_contexts_per_dataset <-
    expected_economic_points_per_nitrogen_price *
    n_nitrogen_price_scenarios


  # ----------------------------------------------------------
  # Bootstrap-size adequacy
  # ----------------------------------------------------------

  conservative_required_n <-
    required_bootstrap_size_for_mcse(
      target_mcse =
        maximum_probability_mcse
    )

  if (
    n_bootstrap_value <
      conservative_required_n
  ) {
    warning(
      paste0(
        "The requested bootstrap size (",
        n_bootstrap_value,
        ") is smaller than the conservative size required for ",
        "probability MCSE <= ",
        maximum_probability_mcse,
        " (",
        conservative_required_n,
        ")."
      )
    )
  }

  expected_minimum_successful_replicates <-
    ceiling(
      n_bootstrap_value *
        minimum_success_rate
    )

  if (
    expected_minimum_successful_replicates <
      minimum_successful_bootstrap_replicates
  ) {
    warning(
      paste0(
        "At the requested minimum success rate, only ",
        expected_minimum_successful_replicates,
        " successful bootstrap draws are guaranteed, below ",
        "the QA target of ",
        minimum_successful_bootstrap_replicates,
        "."
      )
    )
  }

  list(
    n_experimental_datasets =
      nrow(dataset_index),

    n_environments =
      n_distinct(
        all_simulated_data$environment_id
      ),

    n_replication_levels =
      n_distinct(
        all_simulated_data$replicates_per_rate
      ),

    n_simulation_repetitions =
      n_distinct(
        all_simulated_data$simulation_repetition
      ),

    n_vra_cost_values =
      length(vra_cost_values),

    n_merb_values =
      length(merb_values),

    n_nitrogen_price_scenarios =
      n_nitrogen_price_scenarios,

    n_economic_points_per_nitrogen_price =
      nrow(bootstrap_economic_grid),

    n_decision_contexts_per_dataset =
      expected_decision_contexts_per_dataset,

    n_bootstrap_requested =
      as.integer(n_bootstrap_value),

    minimum_success_rate =
      minimum_success_rate,

    conservative_required_bootstrap_size =
      conservative_required_n,

    expected_minimum_successful_replicates =
      expected_minimum_successful_replicates,

    configuration_valid =
      TRUE
  )
}


# ------------------------------------------------------------
# 5. Create reproducibility metadata
# ------------------------------------------------------------

create_bootstrap_run_metadata <- function(
    configuration,
    run_label,
    run_started,
    run_completed =
      NA_character_
) {

  tibble(
    run_label =
      run_label,

    run_started =
      as.character(run_started),

    run_completed =
      as.character(run_completed),

    master_seed =
      master_seed,

    n_experimental_datasets =
      configuration$n_experimental_datasets,

    n_environments =
      configuration$n_environments,

    n_replication_levels =
      configuration$n_replication_levels,

    n_simulation_repetitions =
      configuration$n_simulation_repetitions,

    n_vra_cost_values =
      configuration$n_vra_cost_values,

    n_merb_values =
      configuration$n_merb_values,

    n_nitrogen_price_scenarios =
      configuration$n_nitrogen_price_scenarios,

    n_economic_points_per_nitrogen_price =
      configuration$n_economic_points_per_nitrogen_price,

    n_decision_contexts_per_dataset =
      configuration$n_decision_contexts_per_dataset,

    n_bootstrap_requested =
      configuration$n_bootstrap_requested,

    minimum_success_rate =
      configuration$minimum_success_rate,

    conservative_required_bootstrap_size =
      configuration$conservative_required_bootstrap_size,

    expected_minimum_successful_replicates =
      configuration$expected_minimum_successful_replicates,

    decision_probability_threshold =
      decision_probability_threshold,

    maximum_probability_mcse =
      maximum_probability_mcse,

    minimum_successful_bootstrap_replicates =
      minimum_successful_bootstrap_replicates,

    vra_cost_min =
      min(vra_cost_values),

    vra_cost_max =
      max(vra_cost_values),

    merb_min =
      min(merb_values),

    merb_max =
      max(merb_values),

    nitrogen_price_min =
      min(nitrogen_price_values),

    nitrogen_price_max =
      max(nitrogen_price_values),

    r_version =
      R.version.string,

    operating_system =
      paste(
        R.version$platform,
        R.version$os,
        sep = " | "
      )
  )
}


# ------------------------------------------------------------
# 6. Save session and package information
# ------------------------------------------------------------

save_bootstrap_session_information <- function(
    output_directory =
      bootstrap_aggregate_dir
) {

  dir.create(
    output_directory,
    recursive = TRUE,
    showWarnings = FALSE
  )

  session_file <-
    file.path(
      output_directory,
      "bootstrap_session_info.txt"
    )

  package_file <-
    file.path(
      output_directory,
      "bootstrap_package_versions.csv"
    )

  capture.output(
    sessionInfo(),
    file =
      session_file
  )

  attached_packages <-
    search() %>%
    stringr::str_subset(
      "^package:"
    ) %>%
    stringr::str_remove(
      "^package:"
    )

  package_versions <-
    tibble(
      package =
        attached_packages,

      version =
        map_chr(
          attached_packages,
          ~ as.character(
            packageVersion(.x)
          )
        )
    )

  write_csv(
    package_versions,
    package_file
  )

  invisible(
    list(
      session_file =
        session_file,

      package_file =
        package_file
    )
  )
}


# ------------------------------------------------------------
# 7. Build final output manifest
# ------------------------------------------------------------

create_bootstrap_output_manifest <- function(
    run_label
) {

  expected_files <- c(
    "aggregated_bootstrap_results.rds",
    "bootstrap_run_manifest.csv",
    "bootstrap_run_summaries.csv",
    "bootstrap_replicate_status.csv",
    "bootstrap_gross_benefit_results.csv",
    "bootstrap_zone_optima.csv",
    "bootstrap_uniform_results.csv",
    "bootstrap_distribution_summaries.csv",
    "bootstrap_zone_summaries.csv",
    "probabilistic_recommendations.csv",
    "validated_probabilistic_recommendations.csv",
    "probabilistic_decision_performance.csv",
    "probabilistic_overall_metrics.csv",
    "probabilistic_performance_by_replication.csv",
    "probabilistic_performance_by_nitrogen_price.csv",
    "probabilistic_performance_by_vra_cost.csv",
    "probabilistic_performance_by_merb.csv",
    "probabilistic_performance_by_true_class.csv",
    "bootstrap_probability_mcse.csv",
    "bootstrap_recommendation_stability.csv",
    "bootstrap_quality_flags.csv",
    "bootstrap_failure_summary.csv",
    "bootstrap_convergence_summary.csv",
    "bootstrap_quality_summary.csv",
    "bootstrap_quality_by_dataset.csv",
    "bootstrap_quality_by_replication.csv",
    "bootstrap_quality_by_nitrogen_price.csv",
    "bootstrap_quality_by_economic_threshold.csv",
    "bootstrap_quality_assurance.rds",
    "bootstrap_session_info.txt",
    "bootstrap_package_versions.csv",
    "bootstrap_run_metadata.csv"
  )

  file_paths <-
    file.path(
      bootstrap_aggregate_dir,
      expected_files
    )

  tibble(
    run_label =
      run_label,

    file_name =
      expected_files,

    file_path =
      normalizePath(
        file_paths,
        winslash = "/",
        mustWork = FALSE
      ),

    file_exists =
      file.exists(
        file_paths
      ),

    file_size_bytes =
      ifelse(
        file.exists(file_paths),
        file.info(file_paths)$size,
        NA_real_
      )
  )
}


# ------------------------------------------------------------
# 8. Validate completeness of production run
# ------------------------------------------------------------

validate_completed_bootstrap_run <- function(
    complete_results,
    quality_results,
    require_all_datasets =
      production_require_all_datasets
) {

  run_manifest <-
    complete_results$
      full_run$
      run_manifest

  quality_flags <-
    quality_results$
      quality_flags

  if (nrow(run_manifest) == 0) {
    stop(
      "The completed bootstrap run contains no datasets."
    )
  }

  n_failed_datasets <-
    sum(
      !run_manifest$dataset_success
    )

  if (
    isTRUE(require_all_datasets) &&
    n_failed_datasets > 0
  ) {
    stop(
      paste0(
        n_failed_datasets,
        " experimental dataset(s) failed. ",
        "The production run is incomplete."
      )
    )
  }

  if (nrow(quality_flags) == 0) {
    stop(
      "No bootstrap quality results were generated."
    )
  }

  if (
    anyNA(
      quality_flags$bootstrap_quality_status
    )
  ) {
    stop(
      paste0(
        "At least one decision has no bootstrap ",
        "quality classification."
      )
    )
  }

  expected_decision_rows <-
    sum(
      run_manifest$dataset_success
    ) *
    length(
      nitrogen_price_values
    ) *
    nrow(
      bootstrap_economic_grid
    )

  if (
    nrow(quality_flags) !=
      expected_decision_rows
  ) {
    stop(
      paste0(
        "The quality table contains ",
        nrow(quality_flags),
        " rows, but ",
        expected_decision_rows,
        " were expected."
      )
    )
  }

  observed_nitrogen_prices <-
    sort(
      unique(
        quality_flags$nitrogen_price
      )
    )

  expected_nitrogen_prices <-
    sort(
      nitrogen_price_values
    )

  if (
    length(observed_nitrogen_prices) !=
      length(expected_nitrogen_prices) ||
    !isTRUE(
      all.equal(
        observed_nitrogen_prices,
        expected_nitrogen_prices,
        tolerance = 1e-12
      )
    )
  ) {
    stop(
      paste0(
        "The completed quality table does not contain the ",
        "expected nitrogen-price scenarios."
      )
    )
  }

  dataset_success_summary <-
    run_manifest %>%
    summarise(
      n_datasets =
        n(),

      n_successful_datasets =
        sum(dataset_success),

      n_failed_datasets =
        sum(!dataset_success),

      all_datasets_successful =
        all(dataset_success)
    )

  decision_quality_summary <-
    quality_flags %>%
    summarise(
      n_decisions =
        n(),

      n_acceptable_decisions =
        sum(
          acceptable_for_final_inference
        ),

      n_flagged_decisions =
        sum(
          !acceptable_for_final_inference
        ),

      proportion_acceptable =
        mean(
          acceptable_for_final_inference
        )
    )

  list(
    dataset_success_summary =
      dataset_success_summary,

    decision_quality_summary =
      decision_quality_summary,

    production_run_complete =
      (
        !isTRUE(require_all_datasets) ||
          dataset_success_summary$
            all_datasets_successful
      )
  )
}


# ------------------------------------------------------------
# 9. Production-level wrapper
# ------------------------------------------------------------

run_production_bootstrap_analysis <- function(
    all_simulated_data =
      simulated_data,
    n_bootstrap_value =
      production_n_bootstrap,
    minimum_success_rate =
      production_minimum_success_rate,
    overwrite =
      production_overwrite_checkpoints,
    progress =
      production_progress,
    save_outputs =
      production_save_outputs,
    require_all_datasets =
      production_require_all_datasets,
    run_label =
      paste0(
        "bootstrap_",
        format(
          Sys.time(),
          "%Y%m%d_%H%M%S"
        )
      )
) {

  run_started <-
    Sys.time()

  configuration <-
    validate_production_bootstrap_configuration(
      all_simulated_data =
        all_simulated_data,

      n_bootstrap_value =
        n_bootstrap_value,

      minimum_success_rate =
        minimum_success_rate
    )

  metadata <-
    create_bootstrap_run_metadata(
      configuration =
        configuration,

      run_label =
        run_label,

      run_started =
        run_started
    )

  dir.create(
    bootstrap_aggregate_dir,
    recursive = TRUE,
    showWarnings = FALSE
  )

  if (isTRUE(save_outputs)) {
    write_csv(
      metadata,
      file.path(
        bootstrap_aggregate_dir,
        "bootstrap_run_metadata.csv"
      )
    )
  }

  cat(
    "\n============================================================\n"
  )

  cat(
    "Starting production bootstrap analysis\n"
  )

  cat(
    "Run label:",
    run_label,
    "\n"
  )

  cat(
    "Experimental datasets:",
    configuration$n_experimental_datasets,
    "\n"
  )

  cat(
    "Bootstrap replicates per dataset:",
    n_bootstrap_value,
    "\n"
  )

  cat(
    "Nitrogen-price scenarios:",
    configuration$n_nitrogen_price_scenarios,
    "\n"
  )

  cat(
    "Economic grid points per nitrogen price:",
    configuration$n_economic_points_per_nitrogen_price,
    "\n"
  )

  cat(
    "Decision contexts per dataset:",
    configuration$n_decision_contexts_per_dataset,
    "\n"
  )

  cat(
    "Minimum success rate:",
    minimum_success_rate,
    "\n"
  )

  cat(
    "============================================================\n\n"
  )

  complete_results <-
    run_complete_bootstrap_analysis(
      all_simulated_data =
        all_simulated_data,

      n_bootstrap_value =
        n_bootstrap_value,

      overwrite =
        overwrite,

      minimum_success_rate =
        minimum_success_rate,

      maximum_datasets =
        NULL,

      progress =
        progress,

      save_outputs =
        save_outputs,

      checkpoint_directory =
        bootstrap_checkpoint_dir
    )

  quality_results <-
    evaluate_aggregated_bootstrap_quality(
      complete_results$aggregated
    )

  if (isTRUE(save_outputs)) {
    save_bootstrap_quality_outputs(
      quality_results
    )
  }

  completion_validation <-
    validate_completed_bootstrap_run(
      complete_results =
        complete_results,

      quality_results =
        quality_results,

      require_all_datasets =
        require_all_datasets
    )

  run_completed <-
    Sys.time()

  final_metadata <-
    create_bootstrap_run_metadata(
      configuration =
        configuration,

      run_label =
        run_label,

      run_started =
        run_started,

      run_completed =
        run_completed
    ) %>%

    mutate(
      elapsed_minutes =
        as.numeric(
          difftime(
            run_completed,
            run_started,
            units = "mins"
          )
        ),

      n_successful_datasets =
        completion_validation$
          dataset_success_summary$
          n_successful_datasets,

      n_failed_datasets =
        completion_validation$
          dataset_success_summary$
          n_failed_datasets,

      n_acceptable_decisions =
        completion_validation$
          decision_quality_summary$
          n_acceptable_decisions,

      n_flagged_decisions =
        completion_validation$
          decision_quality_summary$
          n_flagged_decisions,

      proportion_acceptable_decisions =
        completion_validation$
          decision_quality_summary$
          proportion_acceptable
    )

  if (isTRUE(save_outputs)) {
    write_csv(
      final_metadata,
      file.path(
        bootstrap_aggregate_dir,
        "bootstrap_run_metadata.csv"
      )
    )

    save_bootstrap_session_information(
      bootstrap_aggregate_dir
    )
  }

  output_manifest <-
    create_bootstrap_output_manifest(
      run_label =
        run_label
    )

  if (isTRUE(save_outputs)) {
    write_csv(
      output_manifest,
      file.path(
        bootstrap_aggregate_dir,
        "bootstrap_output_manifest.csv"
      )
    )
  }

  cat(
    "\n============================================================\n"
  )

  cat(
    "Production bootstrap analysis completed\n"
  )

  cat(
    "Elapsed time:",
    round(
      final_metadata$elapsed_minutes,
      2
    ),
    "minutes\n"
  )

  cat(
    "Successful datasets:",
    final_metadata$n_successful_datasets,
    "\n"
  )

  cat(
    "Failed datasets:",
    final_metadata$n_failed_datasets,
    "\n"
  )

  cat(
    "Decisions acceptable for final inference:",
    final_metadata$n_acceptable_decisions,
    "\n"
  )

  cat(
    "Flagged decisions:",
    final_metadata$n_flagged_decisions,
    "\n"
  )

  cat(
    "============================================================\n\n"
  )

  list(
    run_label =
      run_label,

    configuration =
      configuration,

    metadata =
      final_metadata,

    complete_results =
      complete_results,

    quality_results =
      quality_results,

    completion_validation =
      completion_validation,

    output_manifest =
      output_manifest
  )
}


# ------------------------------------------------------------
# 10. Create manuscript-ready probabilistic decision table
# ------------------------------------------------------------

create_manuscript_bootstrap_decision_table <- function(
    production_result
) {

  validated_results <-
    production_result$
      complete_results$
      aggregated$
      validated_recommendations

  quality_flags <-
    production_result$
      quality_results$
      quality_flags %>%

    select(
      experimental_dataset_id,
      study_component,
      environment_id,
      replicates_per_rate,
      simulation_repetition,
      nitrogen_price,
      vra_extra_cost,
      merb,
      probability_mcse,
      probability_mc_lower,
      probability_mc_upper,
      recommendation_stability,
      bootstrap_quality_status,
      acceptable_for_final_inference
    )

  validated_results %>%
    left_join(
      quality_flags,

      by = c(
        "experimental_dataset_id",
        "study_component",
        "environment_id",
        "replicates_per_rate",
        "simulation_repetition",
        "nitrogen_price",
        "vra_extra_cost",
        "merb"
      )
    ) %>%

    select(
      experimental_dataset_id,
      study_component,
      environment_id,
      replicates_per_rate,
      simulation_repetition,
      nitrogen_price,
      vra_extra_cost,
      merb,
      required_gross_benefit,
      n_successful_bootstrap,
      mean_delta_profit,
      lower_delta_profit,
      upper_delta_profit,
      mean_net_benefit,
      lower_net_benefit,
      upper_net_benefit,
      probability_net_benefit_exceeds_merb,
      probability_mcse,
      probability_mc_lower,
      probability_mc_upper,
      decision_probability_threshold,
      probabilistic_recommendation,
      true_recommendation,
      decision_error_type,
      recommendation_stability,
      bootstrap_quality_status,
      acceptable_for_final_inference
    ) %>%

    arrange(
      study_component,
      environment_id,
      replicates_per_rate,
      simulation_repetition,
      nitrogen_price,
      vra_extra_cost,
      merb
    )
}


# ------------------------------------------------------------
# 11. Create compact environment-level summary
# ------------------------------------------------------------

create_manuscript_environment_summary <- function(
    production_result
) {

  decision_table <-
    create_manuscript_bootstrap_decision_table(
      production_result
    )

  decision_table %>%
    group_by(
      study_component,
      environment_id,
      replicates_per_rate,
      nitrogen_price
    ) %>%

    summarise(
      n_simulation_repetitions =
        n_distinct(
          simulation_repetition
        ),

      n_decision_points =
        n(),

      mean_probability_support_for_vra =
        mean(
          probability_net_benefit_exceeds_merb,
          na.rm = TRUE
        ),

      proportion_vra_recommended =
        mean(
          probabilistic_recommendation == "VRA",
          na.rm = TRUE
        ),

      recommendation_accuracy =
        mean(
          decision_error_type == "Correct",
          na.rm = TRUE
        ),

      proportion_acceptable_for_final_inference =
        mean(
          acceptable_for_final_inference,
          na.rm = TRUE
        ),

      .groups = "drop"
    )
}


# ------------------------------------------------------------
# 12. Section validation
# ------------------------------------------------------------

stopifnot(
  all(
    c(
      "validate_production_bootstrap_configuration",
      "create_bootstrap_run_metadata",
      "save_bootstrap_session_information",
      "create_bootstrap_output_manifest",
      "validate_completed_bootstrap_run",
      "run_production_bootstrap_analysis",
      "create_manuscript_bootstrap_decision_table",
      "create_manuscript_environment_summary"
    ) %in%
      ls()
  ),

  length(nitrogen_price_values) >= 1,

  nrow(bootstrap_economic_grid) ==
    length(vra_cost_values) *
    length(merb_values)
)


# ------------------------------------------------------------
# 13. Console summary
# ------------------------------------------------------------

cat(
  "\n============================================================\n"
)

cat(
  "Bootstrap Section 8 loaded successfully.\n"
)

cat(
  "Production bootstrap size:",
  production_n_bootstrap,
  "\n"
)

cat(
  "Production minimum success rate:",
  production_minimum_success_rate,
  "\n"
)

cat(
  "Nitrogen-price scenarios:",
  length(nitrogen_price_values),
  "\n"
)

cat(
  "VRA cost values:",
  length(vra_cost_values),
  "\n"
)

cat(
  "MERB values:",
  length(merb_values),
  "\n"
)

cat(
  "Economic grid points per nitrogen price:",
  nrow(bootstrap_economic_grid),
  "\n"
)

cat(
  "Decision contexts per dataset:",
  length(nitrogen_price_values) *
    nrow(bootstrap_economic_grid),
  "\n"
)

cat(
  "============================================================\n\n"
)