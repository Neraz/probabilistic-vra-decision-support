# ============================================================
# 05_bootstrap_section_06.R
#
# FULL-SIMULATION RUNNER, CHECKPOINTING, AND OUTPUTS
# ============================================================
#
# Runs the bootstrap uncertainty analysis across all simulated
# experimental datasets.
#
# Main tasks:
#
#   - identify every experimental dataset;
#   - run the bootstrap engine dataset by dataset;
#   - save one checkpoint after each completed dataset;
#   - resume interrupted analyses without repeating valid work;
#   - reject incompatible checkpoints automatically;
#   - aggregate bootstrap gross-benefit distributions;
#   - evaluate probabilistic decisions across nitrogen price,
#     VRA implementation cost, and MERB;
#   - validate recommendations against the known true surface;
#   - create compact analysis-ready outputs.
#
# The expensive bootstrap model fitting is performed once per
# experimental dataset. Economic decision thresholds are
# evaluated afterwards from the resulting bootstrap
# distributions.
#
# This section must be sourced after:
#
#   00_config.R
#   01_generate_data.R
#   02_fit_models.R
#   03_model_average.R
#   04_economic_analysis.R
#   05_bootstrap_section_01.R
#   05_bootstrap_section_02.R
#   05_bootstrap_section_03.R
#   05_bootstrap_section_04.R
#   05_bootstrap_section_05.R
# ============================================================


# ------------------------------------------------------------
# 1. Required packages and objects
# ------------------------------------------------------------

required_packages <- c(
  "dplyr",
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


required_previous_objects <- c(
  "simulated_data",
  "run_bootstrap_dataset",
  "summarise_bootstrap_distribution",
  "summarise_bootstrap_zone_optima",
  "evaluate_bootstrap_economic_surface",
  "validate_probabilistic_recommendations",
  "summarise_probabilistic_decision_performance",
  "calculate_overall_probabilistic_metrics",
  "summarise_performance_by_replication",
  "summarise_performance_by_nitrogen_price",
  "summarise_performance_by_vra_cost",
  "summarise_performance_by_merb",
  "summarise_performance_by_true_class",
  "bootstrap_economic_grid",
  "true_decision_benchmark",
  "decision_probability_threshold",
  "nitrogen_price_values",
  "vra_cost_values",
  "merb_values",
  "n_bootstrap",
  "minimum_bootstrap_success_rate",
  "data_dir"
)

missing_previous_objects <- required_previous_objects[
  !vapply(
    required_previous_objects,
    exists,
    logical(1),
    inherits = TRUE
  )
]

if (length(missing_previous_objects) > 0L) {
  stop(
    paste0(
      "Required objects are missing: ",
      paste(
        missing_previous_objects,
        collapse = ", "
      ),
      ". Source the configuration, Modules 01-04, and ",
      "Bootstrap Sections 01-05 before Section 06."
    )
  )
}


# ------------------------------------------------------------
# 2. Output folders
# ------------------------------------------------------------

bootstrap_output_dir <-
  file.path(
    data_dir,
    "Bootstrap"
  )

bootstrap_checkpoint_dir <-
  file.path(
    bootstrap_output_dir,
    "Checkpoints"
  )

bootstrap_aggregate_dir <-
  file.path(
    bootstrap_output_dir,
    "Aggregated"
  )

dir.create(
  bootstrap_output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

dir.create(
  bootstrap_checkpoint_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

dir.create(
  bootstrap_aggregate_dir,
  recursive = TRUE,
  showWarnings = FALSE
)


# ------------------------------------------------------------
# 3. Full-run controls
# ------------------------------------------------------------

full_bootstrap_replicates <-
  as.integer(
    n_bootstrap
  )

overwrite_existing_checkpoints <-
  FALSE

retain_full_objects_in_checkpoints <-
  FALSE

full_run_progress <-
  TRUE

maximum_datasets_to_run <-
  NULL


# ------------------------------------------------------------
# 4. Configuration signatures
# ------------------------------------------------------------

create_numeric_vector_signature <- function(x) {

  paste(
    format(
      as.numeric(x),
      scientific = FALSE,
      trim = TRUE,
      digits = 15
    ),
    collapse = "|"
  )
}


nitrogen_price_signature <-
  create_numeric_vector_signature(
    nitrogen_price_values
  )

vra_cost_signature <-
  create_numeric_vector_signature(
    vra_cost_values
  )

merb_signature <-
  create_numeric_vector_signature(
    merb_values
  )


n_economic_thresholds_per_price <-
  nrow(
    bootstrap_economic_grid
  )

n_economic_decision_points_per_dataset <-
  length(
    nitrogen_price_values
  ) *
  n_economic_thresholds_per_price


# ------------------------------------------------------------
# 5. Dataset identifiers and checkpoint names
# ------------------------------------------------------------

create_experimental_dataset_index <- function(
    all_simulated_data = simulated_data,
    checkpoint_directory =
      bootstrap_checkpoint_dir
) {

  required_columns <- c(
    "experimental_dataset_id",
    "study_component",
    "environment_id",
    "replicates_per_rate",
    "simulation_repetition",
    "simulation_seed"
  )

  missing_columns <- setdiff(
    required_columns,
    names(
      all_simulated_data
    )
  )

  if (length(missing_columns) > 0L) {
    stop(
      paste0(
        "The simulated data are missing: ",
        paste(
          missing_columns,
          collapse = ", "
        )
      )
    )
  }


  dataset_index <-
    all_simulated_data %>%

    distinct(
      experimental_dataset_id,
      study_component,
      environment_id,
      replicates_per_rate,
      simulation_repetition,
      simulation_seed
    ) %>%

    arrange(
      study_component,
      environment_id,
      replicates_per_rate,
      simulation_repetition,
      experimental_dataset_id
    ) %>%

    mutate(
      dataset_sequence =
        row_number(),

      dataset_key =
        paste(
          experimental_dataset_id,
          environment_id,
          paste0(
            "nrep",
            replicates_per_rate
          ),
          paste0(
            "sim",
            simulation_repetition
          ),
          sep = "__"
        ),

      checkpoint_file =
        file.path(
          checkpoint_directory,
          paste0(
            str_replace_all(
              dataset_key,
              "[^A-Za-z0-9_-]",
              "_"
            ),
            ".rds"
          )
        )
    ) %>%

    relocate(
      dataset_sequence,
      dataset_key,
      experimental_dataset_id,
      study_component,
      environment_id,
      replicates_per_rate,
      simulation_repetition,
      simulation_seed,
      checkpoint_file
    )


  duplicate_check <-
    dataset_index %>%

    count(
      experimental_dataset_id,
      name = "n"
    ) %>%

    filter(
      n > 1L
    )


  if (nrow(duplicate_check) > 0L) {
    stop(
      "experimental_dataset_id is not unique in the dataset index."
    )
  }


  dataset_index
}


# ------------------------------------------------------------
# 6. Extract one experimental dataset
# ------------------------------------------------------------

extract_experimental_dataset <- function(
    all_simulated_data,
    dataset_index_row
) {

  if (nrow(dataset_index_row) != 1L) {
    stop(
      "dataset_index_row must contain exactly one row."
    )
  }


  selected_data <-
    all_simulated_data %>%

    filter(
      experimental_dataset_id ==
        dataset_index_row$
          experimental_dataset_id
    )


  if (nrow(selected_data) == 0L) {
    stop(
      paste(
        "No observations were found for",
        dataset_index_row$dataset_key
      )
    )
  }


  selected_identifiers <-
    selected_data %>%

    distinct(
      experimental_dataset_id,
      study_component,
      environment_id,
      replicates_per_rate,
      simulation_repetition,
      simulation_seed
    )


  if (nrow(selected_identifiers) != 1L) {
    stop(
      paste0(
        "The selected experimental_dataset_id does not ",
        "correspond to exactly one experimental dataset."
      )
    )
  }


  selected_data
}


# ------------------------------------------------------------
# 7. Create one dataset-level checkpoint
# ------------------------------------------------------------

create_bootstrap_checkpoint <- function(
    dataset_index_row,
    bootstrap_engine_result,
    n_bootstrap_value,
    minimum_success_rate =
      minimum_bootstrap_success_rate
) {

  if (nrow(dataset_index_row) != 1L) {
    stop(
      "dataset_index_row must contain exactly one row."
    )
  }


  distribution_summary <-
    summarise_bootstrap_distribution(
      bootstrap_engine_result$
        gross_benefit_results
    )


  zone_summary <-
    summarise_bootstrap_zone_optima(
      bootstrap_engine_result$
        zone_optima
    )


  probabilistic_recommendations <-
    evaluate_bootstrap_economic_surface(
      bootstrap_gross_benefit_results =
        bootstrap_engine_result$
          gross_benefit_results,

      economic_grid =
        bootstrap_economic_grid,

      probability_threshold =
        decision_probability_threshold
    )


  validated_recommendations <-
    validate_probabilistic_recommendations(
      probabilistic_results =
        probabilistic_recommendations,

      benchmark_source =
        true_decision_benchmark
    )


  if (
    nrow(
      probabilistic_recommendations
    ) !=
      n_economic_decision_points_per_dataset
  ) {
    stop(
      paste0(
        "The probabilistic decision surface contains ",
        nrow(
          probabilistic_recommendations
        ),
        " rows, but ",
        n_economic_decision_points_per_dataset,
        " were expected for one experimental dataset."
      )
    )
  }


  if (
    nrow(
      validated_recommendations
    ) !=
      n_economic_decision_points_per_dataset
  ) {
    stop(
      paste0(
        "The validated probabilistic decision surface contains ",
        nrow(
          validated_recommendations
        ),
        " rows, but ",
        n_economic_decision_points_per_dataset,
        " were expected for one experimental dataset."
      )
    )
  }


  list(
    metadata =
      dataset_index_row %>%

      mutate(
        n_bootstrap_requested =
          as.integer(
            n_bootstrap_value
          ),

        minimum_bootstrap_success_rate_used =
          minimum_success_rate,

        decision_probability_threshold_used =
          decision_probability_threshold,

        nitrogen_price_signature_used =
          nitrogen_price_signature,

        vra_cost_signature_used =
          vra_cost_signature,

        merb_signature_used =
          merb_signature,

        n_nitrogen_price_values =
          length(
            nitrogen_price_values
          ),

        n_vra_cost_values =
          length(
            vra_cost_values
          ),

        n_merb_values =
          length(
            merb_values
          ),

        n_economic_thresholds_per_price =
          n_economic_thresholds_per_price,

        n_economic_decision_points =
          n_economic_decision_points_per_dataset,

        checkpoint_created =
          as.character(
            Sys.time()
          )
      ),

    run_summary =
      bootstrap_engine_result$
        run_summary,

    status_table =
      bootstrap_engine_result$
        status_table,

    gross_benefit_results =
      bootstrap_engine_result$
        gross_benefit_results,

    zone_optima =
      bootstrap_engine_result$
        zone_optima,

    uniform_results =
      bootstrap_engine_result$
        uniform_results,

    distribution_summary =
      distribution_summary,

    zone_summary =
      zone_summary,

    probabilistic_recommendations =
      probabilistic_recommendations,

    validated_recommendations =
      validated_recommendations,

    failed_results =
      bootstrap_engine_result$
        failed_results
  )
}


# ------------------------------------------------------------
# 8. Validate an existing checkpoint before reuse
# ------------------------------------------------------------

validate_existing_checkpoint <- function(
    checkpoint,
    dataset_index_row,
    n_bootstrap_value,
    minimum_success_rate =
      minimum_bootstrap_success_rate
) {

  required_elements <- c(
    "metadata",
    "run_summary",
    "status_table",
    "gross_benefit_results",
    "zone_optima",
    "uniform_results",
    "distribution_summary",
    "zone_summary",
    "probabilistic_recommendations",
    "validated_recommendations",
    "failed_results"
  )


  if (
    !is.list(checkpoint) ||
      !all(
        required_elements %in%
          names(checkpoint)
      )
  ) {
    return(FALSE)
  }


  required_metadata_columns <- c(
    "experimental_dataset_id",
    "study_component",
    "environment_id",
    "replicates_per_rate",
    "simulation_repetition",
    "simulation_seed",
    "n_bootstrap_requested",
    "minimum_bootstrap_success_rate_used",
    "decision_probability_threshold_used",
    "nitrogen_price_signature_used",
    "vra_cost_signature_used",
    "merb_signature_used",
    "n_nitrogen_price_values",
    "n_vra_cost_values",
    "n_merb_values",
    "n_economic_thresholds_per_price",
    "n_economic_decision_points"
  )


  if (
    !all(
      required_metadata_columns %in%
        names(
          checkpoint$metadata
        )
    )
  ) {
    return(FALSE)
  }


  if (
    nrow(
      checkpoint$metadata
    ) != 1L
  ) {
    return(FALSE)
  }


  metadata_match <-
    identical(
      as.character(
        checkpoint$metadata$
          experimental_dataset_id
      ),
      as.character(
        dataset_index_row$
          experimental_dataset_id
      )
    ) &&

    identical(
      as.character(
        checkpoint$metadata$
          study_component
      ),
      as.character(
        dataset_index_row$
          study_component
      )
    ) &&

    identical(
      as.character(
        checkpoint$metadata$
          environment_id
      ),
      as.character(
        dataset_index_row$
          environment_id
      )
    ) &&

    identical(
      as.integer(
        checkpoint$metadata$
          replicates_per_rate
      ),
      as.integer(
        dataset_index_row$
          replicates_per_rate
      )
    ) &&

    identical(
      as.integer(
        checkpoint$metadata$
          simulation_repetition
      ),
      as.integer(
        dataset_index_row$
          simulation_repetition
      )
    ) &&

    identical(
      as.integer(
        checkpoint$metadata$
          simulation_seed
      ),
      as.integer(
        dataset_index_row$
          simulation_seed
      )
    ) &&

    identical(
      as.integer(
        checkpoint$metadata$
          n_bootstrap_requested
      ),
      as.integer(
        n_bootstrap_value
      )
    ) &&

    isTRUE(
      all.equal(
        as.numeric(
          checkpoint$metadata$
            minimum_bootstrap_success_rate_used
        ),
        as.numeric(
          minimum_success_rate
        ),
        tolerance = 1e-12
      )
    ) &&

    isTRUE(
      all.equal(
        as.numeric(
          checkpoint$metadata$
            decision_probability_threshold_used
        ),
        as.numeric(
          decision_probability_threshold
        ),
        tolerance = 1e-12
      )
    ) &&

    identical(
      as.character(
        checkpoint$metadata$
          nitrogen_price_signature_used
      ),
      as.character(
        nitrogen_price_signature
      )
    ) &&

    identical(
      as.character(
        checkpoint$metadata$
          vra_cost_signature_used
      ),
      as.character(
        vra_cost_signature
      )
    ) &&

    identical(
      as.character(
        checkpoint$metadata$
          merb_signature_used
      ),
      as.character(
        merb_signature
      )
    ) &&

    identical(
      as.integer(
        checkpoint$metadata$
          n_nitrogen_price_values
      ),
      as.integer(
        length(
          nitrogen_price_values
        )
      )
    ) &&

    identical(
      as.integer(
        checkpoint$metadata$
          n_vra_cost_values
      ),
      as.integer(
        length(
          vra_cost_values
        )
      )
    ) &&

    identical(
      as.integer(
        checkpoint$metadata$
          n_merb_values
      ),
      as.integer(
        length(
          merb_values
        )
      )
    ) &&

    identical(
      as.integer(
        checkpoint$metadata$
          n_economic_thresholds_per_price
      ),
      as.integer(
        n_economic_thresholds_per_price
      )
    ) &&

    identical(
      as.integer(
        checkpoint$metadata$
          n_economic_decision_points
      ),
      as.integer(
        n_economic_decision_points_per_dataset
      )
    )


  if (!isTRUE(metadata_match)) {
    return(FALSE)
  }


  if (
    nrow(
      checkpoint$status_table
    ) !=
      as.integer(
        n_bootstrap_value
      )
  ) {
    return(FALSE)
  }


  if (
    nrow(
      checkpoint$
        probabilistic_recommendations
    ) !=
      n_economic_decision_points_per_dataset
  ) {
    return(FALSE)
  }


  if (
    nrow(
      checkpoint$
        validated_recommendations
    ) !=
      n_economic_decision_points_per_dataset
  ) {
    return(FALSE)
  }


  expected_prices <-
    sort(
      unique(
        as.numeric(
          nitrogen_price_values
        )
      )
    )

  checkpoint_prices <-
    sort(
      unique(
        as.numeric(
          checkpoint$
            probabilistic_recommendations$
            nitrogen_price
        )
      )
    )


  if (
    !isTRUE(
      all.equal(
        checkpoint_prices,
        expected_prices,
        tolerance = 1e-12
      )
    )
  ) {
    return(FALSE)
  }


  TRUE
}


# ------------------------------------------------------------
# 9. Run or reuse one dataset checkpoint
# ------------------------------------------------------------

run_or_load_bootstrap_dataset <- function(
    all_simulated_data,
    dataset_index_row,
    n_bootstrap_value =
      full_bootstrap_replicates,
    overwrite =
      overwrite_existing_checkpoints,
    minimum_success_rate =
      minimum_bootstrap_success_rate,
    progress =
      full_run_progress
) {

  checkpoint_path <-
    dataset_index_row$
      checkpoint_file


  if (
    file.exists(
      checkpoint_path
    ) &&
      !isTRUE(
        overwrite
      )
  ) {

    existing_checkpoint <-
      tryCatch(
        readRDS(
          checkpoint_path
        ),
        error = function(e) {
          NULL
        }
      )


    if (
      !is.null(
        existing_checkpoint
      ) &&
        validate_existing_checkpoint(
          checkpoint =
            existing_checkpoint,

          dataset_index_row =
            dataset_index_row,

          n_bootstrap_value =
            n_bootstrap_value,

          minimum_success_rate =
            minimum_success_rate
        )
    ) {

      if (isTRUE(progress)) {
        cat(
          "Reusing checkpoint:",
          dataset_index_row$
            dataset_key,
          "\n"
        )
      }


      return(
        list(
          checkpoint =
            existing_checkpoint,

          source =
            "existing_checkpoint",

          checkpoint_file =
            checkpoint_path
        )
      )
    }


    warning(
      paste0(
        "The existing checkpoint for ",
        dataset_index_row$
          dataset_key,
        " is incompatible and will be replaced."
      )
    )
  }


  if (isTRUE(progress)) {
    cat(
      "\nRunning dataset:",
      dataset_index_row$
        dataset_key,
      "\n"
    )
  }


  experimental_dataset <-
    extract_experimental_dataset(
      all_simulated_data =
        all_simulated_data,

      dataset_index_row =
        dataset_index_row
    )


  engine_result <-
    run_bootstrap_dataset(
      experimental_dataset =
        experimental_dataset,

      n_bootstrap_value =
        n_bootstrap_value,

      minimum_success_rate =
        minimum_success_rate,

      retain_full_objects =
        retain_full_objects_in_checkpoints,

      fail_fast =
        FALSE,

      progress =
        progress
    )


  checkpoint <-
    create_bootstrap_checkpoint(
      dataset_index_row =
        dataset_index_row,

      bootstrap_engine_result =
        engine_result,

      n_bootstrap_value =
        n_bootstrap_value,

      minimum_success_rate =
        minimum_success_rate
    )


  # Write the new checkpoint completely before replacing an
  # existing file.

  temporary_path <-
    paste0(
      checkpoint_path,
      ".tmp"
    )


  saveRDS(
    checkpoint,
    temporary_path
  )


  if (
    !file.exists(
      temporary_path
    )
  ) {
    stop(
      paste(
        "Temporary checkpoint could not be created:",
        temporary_path
      )
    )
  }


  if (
    file.exists(
      checkpoint_path
    )
  ) {

    removal_success <-
      file.remove(
        checkpoint_path
      )

    if (!isTRUE(removal_success)) {
      stop(
        paste(
          "Existing checkpoint could not be replaced:",
          checkpoint_path
        )
      )
    }
  }


  rename_success <-
    file.rename(
      temporary_path,
      checkpoint_path
    )


  if (!isTRUE(rename_success)) {
    stop(
      paste(
        "Temporary checkpoint could not be renamed to:",
        checkpoint_path
      )
    )
  }


  list(
    checkpoint =
      checkpoint,

    source =
      "new_run",

    checkpoint_file =
      checkpoint_path
  )
}


# ------------------------------------------------------------
# 10. Run all experimental datasets
# ------------------------------------------------------------

run_all_bootstrap_datasets <- function(
    all_simulated_data = simulated_data,
    n_bootstrap_value =
      full_bootstrap_replicates,
    overwrite =
      overwrite_existing_checkpoints,
    minimum_success_rate =
      minimum_bootstrap_success_rate,
    maximum_datasets =
      maximum_datasets_to_run,
    progress =
      full_run_progress,
    checkpoint_directory =
      bootstrap_checkpoint_dir
) {

  dataset_index <-
    create_experimental_dataset_index(
      all_simulated_data =
        all_simulated_data,

      checkpoint_directory =
        checkpoint_directory
    )


  if (
    !is.null(
      maximum_datasets
    )
  ) {

    if (
      !is.numeric(
        maximum_datasets
      ) ||
        length(
          maximum_datasets
        ) != 1L ||
        !is.finite(
          maximum_datasets
        ) ||
        maximum_datasets < 1 ||
        maximum_datasets !=
          as.integer(
            maximum_datasets
          )
    ) {
      stop(
        "maximum_datasets must be NULL or a positive integer."
      )
    }


    dataset_index <-
      dataset_index %>%

      slice_head(
        n =
          as.integer(
            maximum_datasets
          )
      )
  }


  if (
    nrow(
      dataset_index
    ) == 0L
  ) {
    stop(
      "No experimental datasets are available for bootstrap analysis."
    )
  }


  run_records <-
    vector(
      mode = "list",
      length =
        nrow(
          dataset_index
        )
    )


  for (
    i in seq_len(
      nrow(
        dataset_index
      )
    )
  ) {

    if (isTRUE(progress)) {
      cat(
        "\n============================================================\n"
      )

      cat(
        "Dataset",
        i,
        "of",
        nrow(
          dataset_index
        ),
        "\n"
      )

      cat(
        "============================================================\n"
      )
    }


    index_row <-
      dataset_index[
        i,
        ,
        drop = FALSE
      ]


    run_records[[i]] <-
      tryCatch(
        run_or_load_bootstrap_dataset(
          all_simulated_data =
            all_simulated_data,

          dataset_index_row =
            index_row,

          n_bootstrap_value =
            n_bootstrap_value,

          overwrite =
            overwrite,

          minimum_success_rate =
            minimum_success_rate,

          progress =
            progress
        ),

        error = function(e) {

          list(
            checkpoint =
              NULL,

            source =
              "failed_dataset",

            checkpoint_file =
              index_row$
                checkpoint_file,

            error_message =
              conditionMessage(
                e
              ),

            dataset_index_row =
              index_row
          )
        }
      )
  }


  run_manifest <-
    map2_dfr(
      run_records,
      seq_along(
        run_records
      ),

      function(
          record,
          i
      ) {

        index_row <-
          dataset_index[
            i,
            ,
            drop = FALSE
          ]


        if (
          identical(
            record$source,
            "failed_dataset"
          )
        ) {

          return(
            index_row %>%

              transmute(
                dataset_sequence,
                dataset_key,
                experimental_dataset_id,
                study_component,
                environment_id,
                replicates_per_rate,
                simulation_repetition,
                simulation_seed,
                checkpoint_file,

                run_source =
                  record$source,

                dataset_success =
                  FALSE,

                error_message =
                  record$
                    error_message,

                bootstrap_success_rate =
                  NA_real_,

                accepted_bootstrap_success_rate =
                  FALSE
              )
          )
        }


        index_row %>%

          transmute(
            dataset_sequence,
            dataset_key,
            experimental_dataset_id,
            study_component,
            environment_id,
            replicates_per_rate,
            simulation_repetition,
            simulation_seed,
            checkpoint_file,

            run_source =
              record$source,

            dataset_success =
              TRUE,

            error_message =
              NA_character_,

            bootstrap_success_rate =
              record$
                checkpoint$
                run_summary$
                bootstrap_success_rate,

            accepted_bootstrap_success_rate =
              record$
                checkpoint$
                run_summary$
                accepted_success_rate
          )
      }
    )


  successful_checkpoints <-
    run_records %>%

    keep(
      ~ !is.null(
        .x$checkpoint
      )
    ) %>%

    map(
      "checkpoint"
    )


  list(
    dataset_index =
      dataset_index,

    run_records =
      run_records,

    run_manifest =
      run_manifest,

    checkpoints =
      successful_checkpoints
  )
}


# ------------------------------------------------------------
# 11. Aggregate successful checkpoints
# ------------------------------------------------------------

aggregate_bootstrap_checkpoints <- function(
    full_run_result
) {

  checkpoints <-
    full_run_result$
      checkpoints


  if (
    length(
      checkpoints
    ) == 0L
  ) {
    stop(
      "No successful checkpoints are available for aggregation."
    )
  }


  run_summaries <-
    map_dfr(
      checkpoints,
      "run_summary"
    )

  replicate_status <-
    map_dfr(
      checkpoints,
      "status_table"
    )

  gross_benefit_results <-
    map_dfr(
      checkpoints,
      "gross_benefit_results"
    )

  zone_optima <-
    map_dfr(
      checkpoints,
      "zone_optima"
    )

  uniform_results <-
    map_dfr(
      checkpoints,
      "uniform_results"
    )

  distribution_summaries <-
    map_dfr(
      checkpoints,
      "distribution_summary"
    )

  zone_summaries <-
    map_dfr(
      checkpoints,
      "zone_summary"
    )

  probabilistic_recommendations <-
    map_dfr(
      checkpoints,
      "probabilistic_recommendations"
    )

  validated_recommendations <-
    map_dfr(
      checkpoints,
      "validated_recommendations"
    )


  n_checkpoint_datasets <-
    length(
      checkpoints
    )


  expected_distribution_rows <-
    n_checkpoint_datasets *
    length(
      nitrogen_price_values
    )


  if (
    nrow(
      distribution_summaries
    ) !=
      expected_distribution_rows
  ) {
    stop(
      paste0(
        "Expected ",
        expected_distribution_rows,
        " bootstrap distribution summaries but found ",
        nrow(
          distribution_summaries
        ),
        "."
      )
    )
  }


  expected_probabilistic_rows <-
    n_checkpoint_datasets *
    n_economic_decision_points_per_dataset


  if (
    nrow(
      probabilistic_recommendations
    ) !=
      expected_probabilistic_rows
  ) {
    stop(
      paste0(
        "Expected ",
        expected_probabilistic_rows,
        " probabilistic decision rows but found ",
        nrow(
          probabilistic_recommendations
        ),
        "."
      )
    )
  }


  if (
    nrow(
      validated_recommendations
    ) !=
      expected_probabilistic_rows
  ) {
    stop(
      paste0(
        "Validated probabilistic recommendation count ",
        "does not match the expected decision surface."
      )
    )
  }


  decision_performance <-
    summarise_probabilistic_decision_performance(
      validated_recommendations
    )

  overall_metrics <-
    calculate_overall_probabilistic_metrics(
      validated_recommendations
    )

  performance_by_replication <-
    summarise_performance_by_replication(
      validated_recommendations
    )

  performance_by_nitrogen_price <-
    summarise_performance_by_nitrogen_price(
      validated_recommendations
    )

  performance_by_vra_cost <-
    summarise_performance_by_vra_cost(
      validated_recommendations
    )

  performance_by_merb <-
    summarise_performance_by_merb(
      validated_recommendations
    )

  performance_by_true_class <-
    summarise_performance_by_true_class(
      validated_recommendations
    )


  list(
    run_manifest =
      full_run_result$
        run_manifest,

    run_summaries =
      run_summaries,

    replicate_status =
      replicate_status,

    gross_benefit_results =
      gross_benefit_results,

    zone_optima =
      zone_optima,

    uniform_results =
      uniform_results,

    distribution_summaries =
      distribution_summaries,

    zone_summaries =
      zone_summaries,

    probabilistic_recommendations =
      probabilistic_recommendations,

    validated_recommendations =
      validated_recommendations,

    decision_performance =
      decision_performance,

    overall_metrics =
      overall_metrics,

    performance_by_replication =
      performance_by_replication,

    performance_by_nitrogen_price =
      performance_by_nitrogen_price,

    performance_by_vra_cost =
      performance_by_vra_cost,

    performance_by_merb =
      performance_by_merb,

    performance_by_true_class =
      performance_by_true_class
  )
}


# ------------------------------------------------------------
# 12. Save compact aggregate outputs
# ------------------------------------------------------------

save_aggregated_bootstrap_outputs <- function(
    aggregated_results
) {

  output_mapping <- list(
    "bootstrap_run_manifest.csv" =
      aggregated_results$
        run_manifest,

    "bootstrap_run_summaries.csv" =
      aggregated_results$
        run_summaries,

    "bootstrap_distribution_summaries.csv" =
      aggregated_results$
        distribution_summaries,

    "bootstrap_zone_summaries.csv" =
      aggregated_results$
        zone_summaries,

    "probabilistic_decision_performance.csv" =
      aggregated_results$
        decision_performance,

    "probabilistic_overall_metrics.csv" =
      aggregated_results$
        overall_metrics,

    "probabilistic_performance_by_replication.csv" =
      aggregated_results$
        performance_by_replication,

    "probabilistic_performance_by_nitrogen_price.csv" =
      aggregated_results$
        performance_by_nitrogen_price,

    "probabilistic_performance_by_vra_cost.csv" =
      aggregated_results$
        performance_by_vra_cost,

    "probabilistic_performance_by_merb.csv" =
      aggregated_results$
        performance_by_merb,

    "probabilistic_performance_by_true_class.csv" =
      aggregated_results$
        performance_by_true_class
  )


  iwalk(
    output_mapping,

    function(
        table,
        file_name
    ) {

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
    aggregated_results,
    file.path(
      bootstrap_aggregate_dir,
      "aggregated_bootstrap_results.rds"
    )
  )


  invisible(
    output_mapping
  )
}


# ------------------------------------------------------------
# 13. Complete bootstrap analysis
# ------------------------------------------------------------

run_complete_bootstrap_analysis <- function(
    all_simulated_data = simulated_data,
    n_bootstrap_value =
      full_bootstrap_replicates,
    overwrite =
      overwrite_existing_checkpoints,
    minimum_success_rate =
      minimum_bootstrap_success_rate,
    maximum_datasets =
      maximum_datasets_to_run,
    progress =
      full_run_progress,
    save_outputs =
      TRUE,
    checkpoint_directory =
      bootstrap_checkpoint_dir
) {

  run_start_time <-
    Sys.time()


  full_run <-
    run_all_bootstrap_datasets(
      all_simulated_data =
        all_simulated_data,

      n_bootstrap_value =
        n_bootstrap_value,

      overwrite =
        overwrite,

      minimum_success_rate =
        minimum_success_rate,

      maximum_datasets =
        maximum_datasets,

      progress =
        progress,

      checkpoint_directory =
        checkpoint_directory
    )


  aggregated_results <-
    aggregate_bootstrap_checkpoints(
      full_run
    )


  if (
    isTRUE(
      save_outputs
    )
  ) {
    save_aggregated_bootstrap_outputs(
      aggregated_results
    )
  }


  run_end_time <-
    Sys.time()


  run_metadata <-
    tibble(
      bootstrap_run_start =
        as.character(
          run_start_time
        ),

      bootstrap_run_end =
        as.character(
          run_end_time
        ),

      bootstrap_elapsed_seconds =
        as.numeric(
          difftime(
            run_end_time,
            run_start_time,
            units = "secs"
          )
        ),

      n_datasets_requested =
        nrow(
          full_run$
            dataset_index
        ),

      n_datasets_completed =
        sum(
          full_run$
            run_manifest$
            dataset_success
        ),

      n_datasets_failed =
        sum(
          !full_run$
            run_manifest$
            dataset_success
        ),

      n_bootstrap_requested_per_dataset =
        as.integer(
          n_bootstrap_value
        ),

      n_nitrogen_price_values =
        length(
          nitrogen_price_values
        ),

      n_vra_cost_values =
        length(
          vra_cost_values
        ),

      n_merb_values =
        length(
          merb_values
        ),

      decision_probability_threshold =
        decision_probability_threshold
    )


  list(
    full_run =
      full_run,

    aggregated =
      aggregated_results,

    metadata =
      run_metadata
  )
}


# ------------------------------------------------------------
# 14. Interface validation
# ------------------------------------------------------------

required_section_06_functions <- c(
  "create_numeric_vector_signature",
  "create_experimental_dataset_index",
  "extract_experimental_dataset",
  "create_bootstrap_checkpoint",
  "validate_existing_checkpoint",
  "run_or_load_bootstrap_dataset",
  "run_all_bootstrap_datasets",
  "aggregate_bootstrap_checkpoints",
  "save_aggregated_bootstrap_outputs",
  "run_complete_bootstrap_analysis"
)

missing_section_06_functions <-
  required_section_06_functions[
    !vapply(
      required_section_06_functions,
      exists,
      logical(1),
      inherits = TRUE
    )
  ]

if (
  length(
    missing_section_06_functions
  ) > 0L
) {
  stop(
    paste0(
      "Bootstrap Section 06 did not create: ",
      paste(
        missing_section_06_functions,
        collapse = ", "
      )
    )
  )
}


expected_economic_thresholds_per_price <-
  length(
    vra_cost_values
  ) *
  length(
    merb_values
  )

if (
  n_economic_thresholds_per_price !=
    expected_economic_thresholds_per_price
) {
  stop(
    "The economic threshold grid has an unexpected size."
  )
}


cat(
  "\nBootstrap Section 06 loaded successfully.\n",
  "Bootstrap replicates per dataset: ",
  full_bootstrap_replicates,
  "\n",
  "N-price scenarios: ",
  length(
    nitrogen_price_values
  ),
  "\n",
  "Economic thresholds per N-price scenario: ",
  n_economic_thresholds_per_price,
  "\n",
  "Decision contexts per experimental dataset: ",
  n_economic_decision_points_per_dataset,
  "\n",
  sep = ""
)