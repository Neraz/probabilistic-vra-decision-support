# ============================================================
# 06_bayesian_production_runner.R
#
# BAYESIAN MODULE 6
#
# PRODUCTION RUNNER, CHECKPOINTING, RESUME, AND AGGREGATION
#
# Purpose:
#   - connect Bayesian Modules 2-5 into one production pipeline;
#   - compile candidate Stan models only once;
#   - run Bayesian analysis dataset by dataset;
#   - save a compact checkpoint after every successful dataset;
#   - preserve warnings and failures;
#   - allow interrupted production runs to resume safely;
#   - avoid retaining unnecessary CmdStan fit objects after
#     each dataset is completed;
#   - aggregate completed results for manuscript analysis.
#
# Pipeline:
#
#   simulated dataset
#       |
#       v
#   Module 2: four Bayesian candidate models x two zones
#       |
#       v
#   Module 3: PSIS-LOO + stacking + posterior model averaging
#       |
#       v
#   Module 4: posterior VRA economic analysis
#       |
#       v
#   Module 5: decision-performance analysis
#       |
#       v
#   compact dataset-level production result
#
# IMPORTANT:
#
#   Full production is controlled by the
#   run_full_bayesian_production setting defined in
#   00_bayesian_config.R.
#
#   Dataset-level checkpoints allow interrupted runs to resume
#   without refitting successfully completed datasets.
#
# ============================================================


# ------------------------------------------------------------
# 1. Required packages
# ------------------------------------------------------------

required_bayesian_module_6_packages <- c(
  "dplyr",
  "tibble",
  "tidyr"
)


missing_bayesian_module_6_packages <-
  required_bayesian_module_6_packages[
    !vapply(
      required_bayesian_module_6_packages,
      requireNamespace,
      logical(1),
      quietly = TRUE
    )
  ]


if (
  length(
    missing_bayesian_module_6_packages
  ) > 0
) {

  stop(
    paste0(
      "Bayesian Module 6 requires: ",
      paste(
        missing_bayesian_module_6_packages,
        collapse = ", "
      )
    )
  )
}


# ------------------------------------------------------------
# 2. Required framework objects
# ------------------------------------------------------------

required_bayesian_module_6_objects <- c(
  "bayesian_simulated_data",
  "bayesian_output_directory",
  "expected_posterior_draws",
  "decision_probability_threshold",
  "vra_cost_values",
  "merb_values",
  "bayesian_nitrogen_price_values",
  "bayesian_candidate_models",
  "stan_adapt_delta",
  "stan_sampling",
  "stan_retry_adapt_delta",
  "stan_retry_sampling",
  "minimum_acceptable_models_for_averaging",
  "run_full_bayesian_production"
)

missing_bayesian_module_6_objects <-
  required_bayesian_module_6_objects[
    !vapply(
      required_bayesian_module_6_objects,
      exists,
      logical(1),
      inherits = TRUE
    )
  ]


if (
  length(
    missing_bayesian_module_6_objects
  ) > 0
) {

  stop(
    paste0(
      "Missing Bayesian framework objects: ",
      paste(
        missing_bayesian_module_6_objects,
        collapse = ", "
      )
    )
  )
}


# ------------------------------------------------------------
# 3. Required framework functions
# ------------------------------------------------------------

required_bayesian_module_6_functions <- c(
  "compile_bayesian_candidate_models",
  "fit_bayesian_dataset",
  "run_bayesian_model_averaging",
  "run_bayesian_economic_analysis",
  "run_bayesian_decision_performance",
  "summarise_bayesian_classification_performance",
  "summarise_bayesian_performance_by_replication",
  "summarise_bayesian_performance_by_vra_cost",
  "summarise_bayesian_performance_by_merb",
  "summarise_bayesian_performance_by_nitrogen_price",
  "summarise_bayesian_performance_by_true_margin",
  "summarise_bayesian_performance_by_loo_reliability",
  "create_bayesian_threshold_tradeoff_table",
  "summarise_bayesian_false_negatives",
  "summarise_bayesian_false_positives",
  "create_true_margin_band"
)


missing_bayesian_module_6_functions <-
  required_bayesian_module_6_functions[
    !vapply(
      required_bayesian_module_6_functions,
      exists,
      logical(1),
      mode = "function",
      inherits = TRUE
    )
  ]


if (
  length(
    missing_bayesian_module_6_functions
  ) > 0
) {

  stop(
    paste0(
      "Missing Bayesian framework functions: ",
      paste(
        missing_bayesian_module_6_functions,
        collapse = ", "
      ),
      ". Source Modules 2-5 before Module 6."
    )
  )
}


# ------------------------------------------------------------
# 4. Production directories
# ------------------------------------------------------------

bayesian_production_dir <-
  file.path(
    bayesian_output_directory,
    "Production"
  )

bayesian_dataset_result_dir <-
  file.path(
    bayesian_production_dir,
    "Dataset_Results"
  )


bayesian_production_log_dir <-
  file.path(
    bayesian_production_dir,
    "Logs"
  )


bayesian_aggregate_dir <-
  file.path(
    bayesian_production_dir,
    "Aggregated"
  )


dir.create(
  bayesian_production_dir,
  recursive = TRUE,
  showWarnings = FALSE
)


dir.create(
  bayesian_dataset_result_dir,
  recursive = TRUE,
  showWarnings = FALSE
)


dir.create(
  bayesian_production_log_dir,
  recursive = TRUE,
  showWarnings = FALSE
)


dir.create(
  bayesian_aggregate_dir,
  recursive = TRUE,
  showWarnings = FALSE
)


# ------------------------------------------------------------
# 5. Production file paths
# ------------------------------------------------------------

bayesian_production_manifest_file <-
  file.path(
    bayesian_production_log_dir,
    "bayesian_production_manifest.rds"
  )


bayesian_production_manifest_csv <-
  file.path(
    bayesian_production_log_dir,
    "bayesian_production_manifest.csv"
  )


bayesian_aggregate_result_file <-
  file.path(
    bayesian_aggregate_dir,
    "bayesian_production_aggregate.rds"
  )


# ------------------------------------------------------------
# 6. Available experimental datasets
# ------------------------------------------------------------

get_bayesian_production_dataset_ids <-
  function(
    all_simulated_data =
      bayesian_simulated_data
  ) {

    sort(
      unique(
        all_simulated_data$
          experimental_dataset_id
      )
    )
  }


# ------------------------------------------------------------
# 7. Dataset-level result path
# ------------------------------------------------------------

get_bayesian_dataset_result_path <-
  function(
    experimental_dataset_id
  ) {

    file.path(
      bayesian_dataset_result_dir,
      paste0(
        experimental_dataset_id,
        "__bayesian_result.rds"
      )
    )
  }



# ------------------------------------------------------------
# 8. Validate a saved dataset checkpoint before resuming
# ------------------------------------------------------------
# A checkpoint is reusable only when its scientific inputs, source
# files, dataset data and complete economic decision grid match.
# A row count alone is not evidence of a valid result.
# ------------------------------------------------------------

bayesian_provenance_cache <- NULL

get_bayesian_production_provenance <- function(refresh = FALSE) {
  if (refresh || is.null(bayesian_provenance_cache)) {
    bayesian_provenance_cache <<- create_bayesian_run_provenance()
  }
  bayesian_provenance_cache
}

bayesian_object_md5 <- function(object) {
  path <- tempfile("bayesian_data_", fileext = ".rds")
  on.exit(unlink(path), add = TRUE)
  saveRDS(object, path, version = 3)
  unname(tools::md5sum(path))
}

bayesian_dataset_data_hash <- function(all_simulated_data, experimental_dataset_id) {
  rows <- all_simulated_data[
    as.character(all_simulated_data$experimental_dataset_id) ==
      as.character(experimental_dataset_id), , drop = FALSE
  ]
  if (nrow(rows) == 0L) stop("Cannot fingerprint an absent dataset.")
  bayesian_object_md5(rows)
}

bayesian_grid_is_complete <- function(surface, experimental_dataset_id) {
  keys <- c("experimental_dataset_id", "nitrogen_price", "vra_extra_cost", "merb")
  if (!is.data.frame(surface) || !all(keys %in% names(surface))) return(FALSE)
  expected <- expand.grid(
    nitrogen_price = bayesian_nitrogen_price_values,
    vra_extra_cost = vra_cost_values,
    merb = merb_values,
    KEEP.OUT.ATTRS = FALSE
  )
  if (nrow(surface) != nrow(expected) || anyNA(surface[keys]) ||
      anyDuplicated(surface[keys]) ||
      !all(as.character(surface$experimental_dataset_id) ==
           as.character(experimental_dataset_id))) return(FALSE)
  observed_key <- paste(surface$nitrogen_price, surface$vra_extra_cost,
                        surface$merb, sep = "|")
  expected_key <- paste(expected$nitrogen_price, expected$vra_extra_cost,
                        expected$merb, sep = "|")
  setequal(observed_key, expected_key)
}

validate_bayesian_dataset_checkpoint <- function(
    path, experimental_dataset_id,
    all_simulated_data = bayesian_simulated_data,
    provenance = get_bayesian_production_provenance()) {
  if (!file.exists(path)) return(FALSE)
  result <- tryCatch(readRDS(path), error = function(e) NULL)
  if (!is.list(result)) return(FALSE)
  required <- c("experimental_dataset_id", "dataset_summary", "fit_diagnostics",
                "production_decisions", "model_averaging_validation_pass",
                "economic_validation_pass", "performance_validation_pass",
                "provenance", "dataset_data_hash", "fit_attempt_history")
  if (!all(required %in% names(result))) return(FALSE)
  if (!identical(as.character(result$experimental_dataset_id),
                 as.character(experimental_dataset_id))) return(FALSE)
  if (!identical(result$provenance$fingerprint, provenance$fingerprint)) return(FALSE)
  if (!identical(result$dataset_data_hash,
                 bayesian_dataset_data_hash(all_simulated_data,
                                            experimental_dataset_id))) return(FALSE)
  if (!is.data.frame(result$dataset_summary) ||
      !is.data.frame(result$fit_diagnostics) ||
      !is.data.frame(result$fit_attempt_history)) return(FALSE)
  if (nrow(result$dataset_summary) != length(bayesian_nitrogen_price_values) ||
      nrow(result$fit_diagnostics) != 2L * length(bayesian_candidate_models) ||
      nrow(result$fit_attempt_history) == 0L) return(FALSE)
  if (!all(as.character(result$dataset_summary$experimental_dataset_id) ==
           as.character(experimental_dataset_id))) return(FALSE)
  if (!setequal(result$dataset_summary$nitrogen_price,
                bayesian_nitrogen_price_values) ||
      anyDuplicated(result$dataset_summary$nitrogen_price)) return(FALSE)
  if (!bayesian_grid_is_complete(result$production_decisions,
                                 experimental_dataset_id)) return(FALSE)
  d <- result$production_decisions
  required_decision <- c("posterior_support", "true_vra", "recommend_vra",
                         "true_economic_margin", "probability_threshold")
  if (!all(required_decision %in% names(d))) return(FALSE)
  if (anyNA(d[required_decision]) ||
      any(!is.finite(d$posterior_support)) ||
      any(d$posterior_support < 0 | d$posterior_support > 1) ||
      any(d$true_vra != (d$true_economic_margin > 0)) ||
      any(d$recommend_vra != (d$posterior_support >=
                              decision_probability_threshold)) ||
      any(d$probability_threshold != decision_probability_threshold)) return(FALSE)
  isTRUE(result$model_averaging_validation_pass) &&
    isTRUE(result$economic_validation_pass) &&
    isTRUE(result$performance_validation_pass)
}

quarantine_bayesian_checkpoint <- function(path) {
  if (!file.exists(path)) return(invisible(NULL))
  directory <- file.path(bayesian_production_log_dir, "Quarantined_Checkpoints")
  dir.create(directory, recursive = TRUE, showWarnings = FALSE)
  destination <- tempfile(paste0(basename(path), "__invalid__"), tmpdir = directory)
  if (!file.rename(path, destination)) stop("Could not quarantine invalid checkpoint: ", path)
  message("Invalid checkpoint preserved at: ", destination)
  invisible(destination)
}

# ------------------------------------------------------------

# 9. Collect warnings without interrupting production
# ------------------------------------------------------------


# Permanent stage-specific errors and conservative dataset retry policy.
bayesian_production_stage <- function(stage, expression) {
  tryCatch(force(expression), error = function(e)
    stop(sprintf("Bayesian production [%s]: %s", stage,
                 conditionMessage(e)), call. = FALSE))
}
bayesian_retryable_dataset_error <- function(message) {
  is.character(message) && length(message) == 1L &&
    grepl("transient-retryable", message, fixed = TRUE)
}

capture_bayesian_warnings <-
  function(
    expression
  ) {

    warning_messages <-
      character()


    value <-
      withCallingHandlers(

        expression,

        warning =
          function(w) {

            warning_messages <<-
              c(
                warning_messages,
                conditionMessage(
                  w
                )
              )


            invokeRestart(
              "muffleWarning"
            )
          }
      )


    list(

      value =
        value,

      warnings =
        unique(
          warning_messages
        )
    )
  }


# ------------------------------------------------------------
# 10. Create one compact dataset summary
# ------------------------------------------------------------

create_bayesian_dataset_summary <-
  function(
    model_averaging_result,
    economic_result,
    performance_result
  ) {

    production_decisions <-
      performance_result$
        production_decisions


    first_decision <-
      production_decisions[
        1,
        ,
        drop = FALSE
      ]


    # Price-specific true and posterior benefits are aligned by price.
    gross_summary <- economic_result$gross_benefit_summary
    truth_values <- vapply(
      economic_result$true_economics,
      function(x) as.numeric(x$true_gross_vra_benefit),
      numeric(1)
    )
    truth_prices <- vapply(
      economic_result$true_economics,
      function(x) as.numeric(x$nitrogen_price),
      numeric(1)
    )
    truth_index <- match(gross_summary$nitrogen_price, truth_prices)
    if (anyNA(truth_index) || anyDuplicated(truth_prices)) {
      stop("Price-specific simulation truth does not match posterior summaries.")
    }
    true_gross_benefit <- truth_values[truth_index]

    price_performance <- performance_result$performance_by_nitrogen_price
    performance_index <- match(gross_summary$nitrogen_price,
                               price_performance$nitrogen_price)
    if (anyNA(performance_index)) {
      stop("Missing nitrogen-price-specific decision performance.")
    }
    overall_performance <- price_performance[performance_index, , drop = FALSE]

    tibble::tibble(

      experimental_dataset_id =
        economic_result$
          experimental_dataset_id,

      nitrogen_price = gross_summary$nitrogen_price,

      study_component =
        first_decision$
          study_component,

      environment_id =
        first_decision$
          environment_id,

      replicates_per_rate =
        first_decision$
          replicates_per_rate,

      simulation_repetition =
        first_decision$
          simulation_repetition,

      eonr_gap =
        first_decision$
          eonr_gap,

      quadratic_coefficient =
        first_decision$
          quadratic_coefficient,

      residual_sd =
        first_decision$
          residual_sd,

      true_gross_vra_benefit =
        true_gross_benefit,

      posterior_mean_gross_vra_benefit =
        gross_summary$
          posterior_mean_gross_benefit,

      posterior_median_gross_vra_benefit =
        gross_summary$
          posterior_median_gross_benefit,

      posterior_sd_gross_vra_benefit =
        gross_summary$
          posterior_sd_gross_benefit,

      lower_95_gross_vra_benefit =
        gross_summary$
          lower_95_gross_benefit,

      upper_95_gross_vra_benefit =
        gross_summary$
          upper_95_gross_benefit,

      gross_benefit_bias =
        posterior_mean_gross_vra_benefit -
        true_gross_vra_benefit,

      absolute_gross_benefit_error =
        abs(
          gross_benefit_bias
        ),

      loo_reliability =
        model_averaging_result$
          overall_loo_reliability,

      loo_acceptable_for_current_inference =
        model_averaging_result$
          loo_acceptable_for_current_inference,

      model_averaging_validation_pass =
        model_averaging_result$
          overall_validation_pass,

      economic_validation_pass =
        economic_result$
          overall_economic_validation_pass,

      decision_validation_pass =
        performance_result$
          overall_validation_pass,

      true_vra_rate =
        overall_performance$
          true_vra_rate,

      recommended_vra_rate =
        overall_performance$
          recommended_vra_rate,

      decision_accuracy =
        overall_performance$
          accuracy,

      sensitivity =
        overall_performance$
          sensitivity,

      specificity =
        overall_performance$
          specificity,

      false_positive_rate =
        overall_performance$
          false_positive_rate,

      false_negative_rate =
        overall_performance$
          false_negative_rate,

      balanced_accuracy =
        overall_performance$
          balanced_accuracy
    )
  }


# ------------------------------------------------------------
# 11. Create compact production result
#
# Raw CmdStan fit objects and posterior response matrices are
# deliberately omitted.
#
# This keeps each dataset checkpoint reasonably small while
# preserving everything needed for final performance analysis.
# ------------------------------------------------------------

create_compact_bayesian_production_result <-
  function(
    dataset_fit,
    model_averaging_result,
    economic_result,
    performance_result,
    warnings,
    runtime
  ) {

    dataset_summary <-
      create_bayesian_dataset_summary(

        model_averaging_result =
          model_averaging_result,

        economic_result =
          economic_result,

        performance_result =
          performance_result
      )


    list(

      experimental_dataset_id =
        economic_result$
          experimental_dataset_id,

      dataset_summary =
        dataset_summary,

      fit_diagnostics =
        dataset_fit$
          diagnostics,

      fit_attempt_history = dataset_fit$attempt_history,

      fit_all_models_acceptable =
        dataset_fit$
          all_models_acceptable,

      loo_summary =
        model_averaging_result$
          loo_summary,

      stacking_weights =
        model_averaging_result$
          stacking_weights,

      eonr_summary =
        model_averaging_result$
          eonr_summary,

      model_averaging_validation =
        model_averaging_result$
          validation,

      model_averaging_validation_pass =
        model_averaging_result$
          overall_validation_pass,

      loo_reliability =
        model_averaging_result$
          overall_loo_reliability,

      loo_acceptable_for_current_inference =
        model_averaging_result$
          loo_acceptable_for_current_inference,

      zone_area_shares =
        economic_result$
          zone_area_shares,

      gross_benefit_summary =
        economic_result$
          gross_benefit_summary,

      n_optima_summary =
        economic_result$
          n_optima_summary,

      true_economics =
        economic_result$
          true_economics,

      economic_validation =
        economic_result$
          economic_validation,

      economic_validation_pass =
        economic_result$
          overall_economic_validation_pass,

      production_decisions =
        performance_result$
          production_decisions,

      overall_performance =
        performance_result$
          overall_performance,

      performance_by_nitrogen_price =
        performance_result$performance_by_nitrogen_price,

      performance_by_price_and_threshold =
        performance_result$performance_by_price_and_threshold,

      performance_by_true_margin =
        performance_result$
          performance_by_true_margin,

      performance_by_vra_cost =
        performance_result$
          performance_by_vra_cost,

      performance_by_merb =
        performance_result$
          performance_by_merb,

      false_negative_summary =
        performance_result$
          false_negative_summary,

      false_positive_summary =
        performance_result$
          false_positive_summary,

      performance_by_threshold =
        performance_result$
          performance_by_threshold,

      threshold_tradeoff =
        performance_result$
          threshold_tradeoff,

      performance_validation =
        performance_result$
          validation,

      performance_validation_pass =
        performance_result$
          overall_validation_pass,

      warnings =
        warnings,

      runtime =
        runtime
    )
  }


# ------------------------------------------------------------
# 12. Run one complete Bayesian dataset
# ------------------------------------------------------------

run_one_bayesian_production_dataset <-
  function(
    experimental_dataset_id,
    compiled_models,
    all_simulated_data =
      bayesian_simulated_data,
    n_model_average_draws =
      expected_posterior_draws,
    refresh =
      0,
    overwrite =
      FALSE,
    continue_with_problematic_loo =
      TRUE
  ) {

    output_file <-
      get_bayesian_dataset_result_path(
        experimental_dataset_id
      )


    # --------------------------------------------------------
    # Resume support
    # --------------------------------------------------------

    if (
      file.exists(
        output_file
      ) &&
      !overwrite &&
      validate_bayesian_dataset_checkpoint(output_file, experimental_dataset_id,
                                             all_simulated_data)
    ) {

      cat(
        "Skipping existing dataset:",
        experimental_dataset_id,
        "\n"
      )


      return(
        list(

          experimental_dataset_id =
            experimental_dataset_id,

          status =
            "skipped_existing",

          output_file =
            output_file,

          elapsed_minutes =
            0,

          warning_count =
            NA_integer_,

          warnings =
            character(),

          error_message =
            NA_character_
        )
      )
    }


    cat(
      "\n============================================================\n"
    )

    cat(
      "Bayesian production dataset:",
      experimental_dataset_id,
      "\n"
    )

    cat(
      "============================================================\n"
    )


    if (file.exists(output_file) && !overwrite) {
      if (!isTRUE(bayesian_quarantine_invalid_checkpoints)) {
        stop("Invalid checkpoint found and quarantine is disabled: ", output_file)
      }
      quarantine_bayesian_checkpoint(output_file)
    }
    bayesian_production_stage("provenance preflight",
      get_bayesian_production_provenance())



    dataset_start_time <-
      Sys.time()


    warning_log <-
      character()


    # --------------------------------------------------------
    # Module 2
    #
    # Candidate-model fitting with adaptive production retry:
    #
    #   Attempt 1:
    #     production settings from 00_bayesian_config.R
    #
    #   Attempt 2, only if needed:
    #     adapt_delta = 0.99
    #     same number of sampling iterations as production
    #
    #   Attempt 3, only if still needed:
    #     adapt_delta = 0.99
    #     sampling = 2000
    #
    # Candidate models, priors, warmup, diagnostic thresholds,
    # and all other settings remain unchanged.
    # --------------------------------------------------------

    module_2_start <-
      Sys.time()


    # Module 2 owns candidate-level retries. Each model is fitted
    # independently using the explicit schedule from Module 00.
    # No global sampling parameters are modified here.
    module_2_capture <- bayesian_production_stage("Module 2 fitting", capture_bayesian_warnings(
      fit_bayesian_dataset(
        all_simulated_data = all_simulated_data,
        experimental_dataset_id = experimental_dataset_id,
        compiled_models = compiled_models,
        refresh = refresh
      )
    ))
    dataset_fit <- module_2_capture$value
    warning_log <- c(warning_log, module_2_capture$warnings)
    if (!is.data.frame(dataset_fit$attempt_history) ||
        nrow(dataset_fit$attempt_history) == 0L) {
      stop("Module 2 did not return its candidate-level attempt history.")
    }



    # --------------------------------------------------------
    # Final diagnostic eligibility after the retry protocol
    #
    # Every candidate has received the predefined retry protocol
    # within Module 2.
    #
    # Models that remain diagnostically unacceptable may be
    # excluded from Module 3, provided that each management
    # zone retains at least the configured minimum number of
    # acceptable candidate models.
    # --------------------------------------------------------

    acceptable_models_by_zone <-
      lapply(
        dataset_fit$
          zone_results,
        function(zone_result) {

          zone_result$
            diagnostics$
            model[
              zone_result$
                diagnostics$
                fit_acceptable
            ]
        }
      )


    n_acceptable_models_by_zone <-
      vapply(
        acceptable_models_by_zone,
        length,
        integer(1)
      )


    minimum_model_count_pass_by_zone <-
      n_acceptable_models_by_zone >=
      minimum_acceptable_models_for_averaging


    if (
      !all(
        minimum_model_count_pass_by_zone
      )
    ) {

      failed_module_2_file <-
        file.path(

          bayesian_production_log_dir,

          paste0(
            experimental_dataset_id,
            "__failed_module2_diagnostics.rds"
          )
        )


      saveRDS(

        list(

          experimental_dataset_id =
            experimental_dataset_id,

          fit_attempt_history = dataset_fit$attempt_history,

          minimum_acceptable_models_for_averaging =
            minimum_acceptable_models_for_averaging,

          n_acceptable_models_by_zone =
            n_acceptable_models_by_zone,

          acceptable_models_by_zone =
            acceptable_models_by_zone,

          diagnostics =
            dataset_fit$
              diagnostics

        ),

        failed_module_2_file
      )


      stop(
        paste0(
          "Insufficient diagnostically acceptable candidate models after ",
          "the complete production retry protocol for ",
          experimental_dataset_id,
          ". Required at least ",
          minimum_acceptable_models_for_averaging,
          " acceptable models per zone. Final diagnostics saved to: ",
          failed_module_2_file
        )
      )
    }

    cat(
      "Module 2 diagnostic eligibility satisfied for",
      experimental_dataset_id,
      "after candidate-level retries. Acceptable models by zone:",
      paste(
        names(
          n_acceptable_models_by_zone
        ),
        n_acceptable_models_by_zone,
        sep = "=",
        collapse = ", "
      ),
      "\n"
    )

    module_2_minutes <-
      as.numeric(
        difftime(
          Sys.time(),
          module_2_start,
          units = "mins"
        )
      )    
    # --------------------------------------------------------
    # Module 3
    # --------------------------------------------------------

    module_3_start <-
      Sys.time()


    module_3_capture <-
      bayesian_production_stage("Module 3 model averaging", capture_bayesian_warnings(

        run_bayesian_model_averaging(

          dataset_fit =
            dataset_fit,

          n_model_average_draws =
            n_model_average_draws
        )
      ))


    model_averaging_result <-
      module_3_capture$
        value


    warning_log <-
      c(
        warning_log,
        module_3_capture$
          warnings
      )


    module_3_minutes <-
      as.numeric(
        difftime(
          Sys.time(),
          module_3_start,
          units = "mins"
        )
      )


    # --------------------------------------------------------
    # Module 4
    #
    # Problematic LOO cases can optionally continue so that
    # their frequency and behavior remain available for
    # diagnostics.
    # --------------------------------------------------------

    module_4_start <-
      Sys.time()


    module_4_capture <-
      bayesian_production_stage("Module 4 economic analysis", capture_bayesian_warnings(

        run_bayesian_economic_analysis(

          model_averaging_result =
            model_averaging_result,

          all_simulated_data =
            all_simulated_data,

          include_simulation_truth =
            TRUE,

          require_valid_model_averaging =
            TRUE,

          require_loo_acceptable =
            !continue_with_problematic_loo
        )
      ))


    economic_result <-
      module_4_capture$
        value


    warning_log <-
      c(
        warning_log,
        module_4_capture$
          warnings
      )


    module_4_minutes <-
      as.numeric(
        difftime(
          Sys.time(),
          module_4_start,
          units = "mins"
        )
      )


    # --------------------------------------------------------
    # Module 5
    # --------------------------------------------------------

    module_5_start <-
      Sys.time()


    module_5_capture <-
      bayesian_production_stage("Module 5 decision performance", capture_bayesian_warnings(

        run_bayesian_decision_performance(

          economic_result =
            economic_result,

          all_simulated_data =
            all_simulated_data
        )
      ))


    performance_result <-
      module_5_capture$
        value


    warning_log <-
      c(
        warning_log,
        module_5_capture$
          warnings
      )


    module_5_minutes <-
      as.numeric(
        difftime(
          Sys.time(),
          module_5_start,
          units = "mins"
        )
      )


    # --------------------------------------------------------
    # Runtime
    # --------------------------------------------------------

    total_minutes <-
      as.numeric(
        difftime(
          Sys.time(),
          dataset_start_time,
          units = "mins"
        )
      )


    runtime <-
      tibble::tibble(

        module_2_minutes =
          module_2_minutes,

        module_3_minutes =
          module_3_minutes,

        module_4_minutes =
          module_4_minutes,

        module_5_minutes =
          module_5_minutes,

        total_minutes =
          total_minutes
      )


    # --------------------------------------------------------
    # Compact result
    # --------------------------------------------------------

    compact_result <-
      bayesian_production_stage("compact result and summary", create_compact_bayesian_production_result(

        dataset_fit =
          dataset_fit,

        model_averaging_result =
          model_averaging_result,

        economic_result =
          economic_result,

        performance_result =
          performance_result,

        warnings =
          unique(
            warning_log
          ),

        runtime =
          runtime
      ))


    compact_result$provenance <- get_bayesian_production_provenance()
    compact_result$dataset_data_hash <- bayesian_dataset_data_hash(
      all_simulated_data, experimental_dataset_id
    )

    # --------------------------------------------------------
    # Checkpoint replacement: write and validate a temporary file,
    # then preserve any previous checkpoint until replacement succeeds.
    # --------------------------------------------------------

    temporary_file <- tempfile(
      pattern = paste0(experimental_dataset_id, "__"),
      tmpdir = bayesian_dataset_result_dir,
      fileext = ".tmp"
    )
    on.exit(unlink(temporary_file), add = TRUE)
    saveRDS(compact_result, temporary_file)

    if (!validate_bayesian_dataset_checkpoint(temporary_file,
                                              experimental_dataset_id)) {
      stop("New Bayesian checkpoint failed validation; existing result preserved.")
    }

    if (file.exists(output_file)) {
      backup_file <- paste0(output_file, ".backup")
      if (file.exists(backup_file)) {
        stop(paste0("Previous checkpoint backup already exists: ", backup_file))
      }
      if (!file.rename(output_file, backup_file)) {
        stop("Could not preserve existing checkpoint before replacement.")
      }
      if (!file.rename(temporary_file, output_file)) {
        file.rename(backup_file, output_file)
        stop("Could not finalize checkpoint; attempted to restore previous result.")
      }
      if (!file.remove(backup_file)) {
        warning("New checkpoint saved, but previous backup could not be removed: ",
                backup_file)
      }
    } else if (!file.rename(temporary_file, output_file)) {
      stop("Could not finalize new Bayesian checkpoint.")
    }


    # --------------------------------------------------------
    # Remove large intermediate objects
    # --------------------------------------------------------

    rm(
      dataset_fit,
      model_averaging_result,
      economic_result,
      performance_result,
      compact_result
    )


    invisible(
      gc()
    )


    cat(
      "Completed:",
      experimental_dataset_id,
      "\n"
    )

    cat(
      "Elapsed:",
      round(
        total_minutes,
        2
      ),
      "minutes\n"
    )


    list(

      experimental_dataset_id =
        experimental_dataset_id,

      status =
        "success",

      output_file =
        output_file,

      elapsed_minutes =
        total_minutes,

      warning_count =
        length(
          unique(
            warning_log
          )
        ),

      warnings =
        unique(
          warning_log
        ),

      error_message =
        NA_character_
    )
  }


# ------------------------------------------------------------
# 13. Convert run result to manifest row
# ------------------------------------------------------------

create_bayesian_manifest_row <-
  function(
    run_result
  ) {

    warning_text <-
      if (
        length(
          run_result$
            warnings
        ) == 0
      ) {

        NA_character_

      } else {

        paste(
          run_result$
            warnings,
          collapse =
            " | "
        )
      }


    tibble::tibble(

      experimental_dataset_id =
        run_result$
          experimental_dataset_id,

      status =
        run_result$
          status,

      dataset_attempt = if (is.null(run_result$dataset_attempt))
        1L else run_result$dataset_attempt,

      output_file =
        run_result$
          output_file,

      elapsed_minutes =
        run_result$
          elapsed_minutes,

      warning_count =
        run_result$
          warning_count,

      warning_messages =
        warning_text,

      error_message =
        run_result$
          error_message,

      completed_at =
        format(
          Sys.time(),
          "%Y-%m-%d %H:%M:%S"
        )
    )
  }


# ------------------------------------------------------------
# 14. Save production manifest
# ------------------------------------------------------------

save_bayesian_production_manifest <- function(manifest) {
  # Every dataset attempt is retained, including recovered failures.
  # Publish the authoritative RDS using a same-directory temporary file.
  if (!is.data.frame(manifest) || nrow(manifest) < 1L) {
    stop("Manifest update must contain at least one attempt row.")
  }
  previous <- if (file.exists(bayesian_production_manifest_file)) {
    tryCatch(readRDS(bayesian_production_manifest_file),
             error = function(e) stop("Existing manifest is unreadable: ",
                                      conditionMessage(e)))
  } else tibble::tibble()
  if (!is.data.frame(previous)) stop("Existing manifest is not a data frame.")
  combined <- dplyr::bind_rows(previous, manifest)
  temp_rds <- tempfile("manifest_", tmpdir = bayesian_production_log_dir)
  temp_csv <- tempfile("manifest_", tmpdir = bayesian_production_log_dir)
  on.exit(unlink(c(temp_rds, temp_csv)), add = TRUE)
  saveRDS(combined, temp_rds)
  if (!identical(readRDS(temp_rds), combined)) {
    stop("Manifest RDS failed read-back verification.")
  }
  utils::write.csv(combined, temp_csv, row.names = FALSE)

  # Keep the previous RDS recoverable until the replacement is ready.
  backup <- paste0(bayesian_production_manifest_file, ".backup")
  if (file.exists(backup)) {
    stop("Unresolved manifest backup exists: ", backup)
  }
  had_previous <- file.exists(bayesian_production_manifest_file)
  if (had_previous && !file.rename(bayesian_production_manifest_file, backup)) {
    stop("Could not preserve the existing manifest.")
  }
  if (!file.rename(temp_rds, bayesian_production_manifest_file)) {
    if (had_previous) file.rename(backup, bayesian_production_manifest_file)
    stop("Could not publish the updated manifest RDS.")
  }
  if (had_previous && !file.remove(backup)) {
    warning("Manifest published; old backup remains at: ", backup)
  }

  # CSV is a human-readable derivative. The RDS remains authoritative.
  if (!file.copy(temp_csv, bayesian_production_manifest_csv, overwrite = TRUE)) {
    warning("Manifest RDS published, but CSV export failed.")
  }
  invisible(combined)
}



# ------------------------------------------------------------
# 15. Run production batch
# ------------------------------------------------------------

run_bayesian_production_batch <-
  function(
    dataset_ids,
    compiled_models,
    all_simulated_data =
      bayesian_simulated_data,
    n_model_average_draws =
      expected_posterior_draws,
    refresh =
      0,
    overwrite =
      FALSE,
    stop_on_error =
      FALSE,
    continue_with_problematic_loo =
      TRUE,
    allow_full_production =
      run_full_bayesian_production
  ) {
    bayesian_production_stage("batch provenance preflight",
      get_bayesian_production_provenance())


    all_dataset_ids <-
      get_bayesian_production_dataset_ids(
        all_simulated_data
      )


    dataset_ids <-
      unique(
        as.character(
          dataset_ids
        )
      )


    unknown_dataset_ids <-
      setdiff(
        dataset_ids,
        all_dataset_ids
      )


    if (
      length(
        unknown_dataset_ids
      ) > 0
    ) {

      stop(
        paste0(
          "Unknown dataset IDs: ",
          paste(
            unknown_dataset_ids,
            collapse = ", "
          )
        )
      )
    }


    # --------------------------------------------------------
    # Explicit full-production protection
    # --------------------------------------------------------

    running_all_datasets <-
      length(
        dataset_ids
      ) ==
      length(
        all_dataset_ids
      ) &&
      setequal(
        dataset_ids,
        all_dataset_ids
      )


    if (
      running_all_datasets &&
      !allow_full_production
    ) {

      stop(
        paste0(
          "Full Bayesian production was requested for all ",
          length(
            all_dataset_ids
          ),
          " datasets, but allow_full_production = FALSE. ",
          "Set ",
          "allow_full_production = TRUE."
        )
      )
    }


    cat(
      "\n============================================================\n"
    )

    cat(
      "Bayesian production batch\n"
    )

    cat(
      "============================================================\n"
    )

    cat(
      "Datasets requested:",
      length(
        dataset_ids
      ),
      "\n"
    )

    cat(
      "Overwrite existing:",
      overwrite,
      "\n"
    )

    cat(
      "Continue with problematic LOO:",
      continue_with_problematic_loo,
      "\n"
    )

    cat(
      "============================================================\n\n"
    )


    batch_start_time <-
      Sys.time()


    manifest_rows <-
      vector(
        mode = "list",
        length =
          length(
            dataset_ids
          )
      )


    for (
      i in seq_along(
        dataset_ids
      )
    ) {

      experimental_dataset_id <-
        dataset_ids[i]


      cat(
        "\n============================================================\n"
      )

      cat(
        "Dataset",
        i,
        "of",
        length(
          dataset_ids
        ),
        ":",
        experimental_dataset_id,
        "\n"
      )

      cat(
        "============================================================\n"
      )


      # Retry a failed dataset without interrupting other datasets.
      # Candidate-level retries are already handled inside Module 2.
      run_result <- NULL
      for (dataset_attempt in seq_len(bayesian_max_dataset_retries + 1L)) {
        run_result <- tryCatch(
          run_one_bayesian_production_dataset(
            experimental_dataset_id = experimental_dataset_id,
            compiled_models = compiled_models,
            all_simulated_data = all_simulated_data,
            n_model_average_draws = n_model_average_draws,
            refresh = refresh,
            overwrite = overwrite,
            continue_with_problematic_loo = continue_with_problematic_loo
          ),
          error = function(e) list(
            experimental_dataset_id = experimental_dataset_id,
            status = "failed",
            output_file = get_bayesian_dataset_result_path(experimental_dataset_id),
            elapsed_minutes = NA_real_, warning_count = NA_integer_,
            warnings = character(), error_message = conditionMessage(e)
          )
        )
        run_result$dataset_attempt <- dataset_attempt
        # Save EACH attempt exactly once, including recovered failures.
        # Do not append the final result again after this loop.
        attempt_row <- create_bayesian_manifest_row(run_result)
        save_bayesian_production_manifest(attempt_row)
        if (!identical(run_result$status, "failed")) break
        if (!bayesian_retryable_dataset_error(run_result$error_message)) {
          cat("Non-retryable failure: no automatic Stan refit.\n")
          break
        }
      }

      # The batch return contains one final status per dataset.
      # The on-disk manifest contains the complete attempt history.
      manifest_rows[[i]] <- create_bayesian_manifest_row(run_result)


      if (
        identical(
          run_result$
            status,
          "failed"
        )
      ) {

        cat(
          "FAILED:",
          experimental_dataset_id,
          "\n"
        )

        cat(
          "Reason:",
          run_result$
            error_message,
          "\n"
        )


        if (
          stop_on_error
        ) {

          stop(
            paste0(
              "Production stopped after failure in ",
              experimental_dataset_id,
              "."
            )
          )
        }
      }
    }


    manifest <-
      dplyr::bind_rows(
        manifest_rows
      )


    total_elapsed_minutes <-
      as.numeric(
        difftime(
          Sys.time(),
          batch_start_time,
          units = "mins"
        )
      )


    cat(
      "\n============================================================\n"
    )

    cat(
      "Bayesian production batch completed\n"
    )

    cat(
      "============================================================\n"
    )

    cat(
      "Successful:",
      sum(
        manifest$status ==
          "success"
      ),
      "\n"
    )

    cat(
      "Skipped existing:",
      sum(
        manifest$status ==
          "skipped_existing"
      ),
      "\n"
    )

    cat(
      "Failed:",
      sum(
        manifest$status ==
          "failed"
      ),
      "\n"
    )

    cat(
      "Elapsed:",
      round(
        total_elapsed_minutes,
        2
      ),
      "minutes\n"
    )

    cat(
      "============================================================\n"
    )


    manifest
  }


# ------------------------------------------------------------
# 16. List completed production result files
# ------------------------------------------------------------

list_completed_bayesian_result_files <-
  function() {

    list.files(
      bayesian_dataset_result_dir,
      pattern =
        "__bayesian_result\\.rds$",
      full.names =
        TRUE
    )
  }


# ------------------------------------------------------------
# 17. Load completed compact results
# ------------------------------------------------------------

load_completed_bayesian_results <-
  function(
    result_files =
      list_completed_bayesian_result_files()
  ) {

    if (
      length(
        result_files
      ) == 0
    ) {

      stop(
        "No completed Bayesian production results were found."
      )
    }


    for (path in result_files) {
      id <- sub("__bayesian_result\\.rds$", "", basename(path))
      if (!validate_bayesian_dataset_checkpoint(path, id)) {
        stop("Cannot aggregate invalid or mismatched checkpoint: ", path)
      }
    }
    lapply(result_files, readRDS)
  }


# ------------------------------------------------------------
# 18. Aggregate threshold counts
#
# We aggregate confusion-matrix counts rather than retaining
# millions of threshold-specific decision rows.
# ------------------------------------------------------------

aggregate_bayesian_threshold_performance <-
  function(
    performance_tables,
    group_columns = "probability_threshold"
  ) {

    combined <-
      dplyr::bind_rows(
        performance_tables
      ) %>%

      # Calculate the weighted-support contribution BEFORE
      # summarise(), so the original dataset-level n_decisions
      # remains available.
      dplyr::mutate(

        posterior_support_weighted_sum =
          mean_posterior_support *
          n_decisions
      )


    combined %>%

      dplyr::group_by(dplyr::across(dplyr::all_of(group_columns))) %>%

      dplyr::summarise(

        n_decisions =
          sum(
            n_decisions
          ),

        n_true_vra =
          sum(
            n_true_vra
          ),

        n_true_no_vra =
          sum(
            n_true_no_vra
          ),

        n_true_positive =
          sum(
            n_true_positive
          ),

        n_true_negative =
          sum(
            n_true_negative
          ),

        n_false_positive =
          sum(
            n_false_positive
          ),

        n_false_negative =
          sum(
            n_false_negative
          ),

        posterior_support_weighted_sum =
          sum(
            posterior_support_weighted_sum
          ),

        .groups =
          "drop"
      ) %>%

      dplyr::mutate(

        mean_posterior_support =
          posterior_support_weighted_sum /
          n_decisions,

        true_vra_rate =
          n_true_vra /
          n_decisions,

        recommended_vra_rate =
          (
            n_true_positive +
            n_false_positive
          ) /
          n_decisions,

        accuracy =
          (
            n_true_positive +
            n_true_negative
          ) /
          n_decisions,

        sensitivity =
          dplyr::if_else(
            n_true_vra >
              0,
            n_true_positive /
              n_true_vra,
            NA_real_
          ),

        specificity =
          dplyr::if_else(
            n_true_no_vra >
              0,
            n_true_negative /
              n_true_no_vra,
            NA_real_
          ),

        false_positive_rate =
          dplyr::if_else(
            n_true_no_vra >
              0,
            n_false_positive /
              n_true_no_vra,
            NA_real_
          ),

        false_negative_rate =
          dplyr::if_else(
            n_true_vra >
              0,
            n_false_negative /
              n_true_vra,
            NA_real_
          ),

        positive_predictive_value =
          dplyr::if_else(
            (
              n_true_positive +
              n_false_positive
            ) >
              0,
            n_true_positive /
              (
                n_true_positive +
                n_false_positive
              ),
            NA_real_
          ),

        negative_predictive_value =
          dplyr::if_else(
            (
              n_true_negative +
              n_false_negative
            ) >
              0,
            n_true_negative /
              (
                n_true_negative +
                n_false_negative
              ),
            NA_real_
          ),

        balanced_accuracy =
          dplyr::if_else(
            is.finite(
              sensitivity
            ) &
            is.finite(
              specificity
            ),
            (
              sensitivity +
              specificity
            ) /
              2,
            NA_real_
          )
      ) %>%

      dplyr::select(
        -posterior_support_weighted_sum
      )
  }
# ------------------------------------------------------------
# 19. Aggregate all completed Bayesian results
# ------------------------------------------------------------

aggregate_completed_bayesian_results <-
  function(
    completed_results =
      load_completed_bayesian_results()
  ) {

    if (
      length(
        completed_results
      ) == 0
    ) {

      stop(
        "No completed Bayesian results supplied."
      )
    }


    ids <- vapply(completed_results, function(x) as.character(x$experimental_dataset_id),
                  character(1))
    if (anyDuplicated(ids)) stop("Duplicate dataset IDs supplied for aggregation.")
    if (!all(vapply(completed_results, function(x) {
      isTRUE(x$model_averaging_validation_pass) &&
        isTRUE(x$economic_validation_pass) &&
        isTRUE(x$performance_validation_pass) &&
        identical(x$provenance$fingerprint,
                  get_bayesian_production_provenance()$fingerprint) &&
        bayesian_grid_is_complete(x$production_decisions, x$experimental_dataset_id)
    }, logical(1)))) stop("Invalid or incompatible results supplied for aggregation.")

    # --------------------------------------------------------
    # Dataset summaries
    # --------------------------------------------------------

    dataset_summary <-
      dplyr::bind_rows(

        lapply(
          completed_results,
          function(x) {
            x$dataset_summary
          }
        )
      )


    # --------------------------------------------------------
    # Fit diagnostics
    # --------------------------------------------------------

    fit_diagnostics <-
      dplyr::bind_rows(

        lapply(
          completed_results,
          function(x) {
            x$fit_diagnostics
          }
        )
      )

    # --------------------------------------------------------
    # Model-averaging eligibility and validation
    # --------------------------------------------------------

    model_averaging_validation <-
      dplyr::bind_rows(

        lapply(
          completed_results,
          function(x) {
            x$model_averaging_validation
          }
        )
      )    

    # --------------------------------------------------------
    # LOO summaries
    # --------------------------------------------------------

    loo_summary <-
      dplyr::bind_rows(

        lapply(
          completed_results,
          function(x) {
            x$loo_summary
          }
        )
      )


    # --------------------------------------------------------
    # Stacking weights
    # --------------------------------------------------------

    stacking_weights <-
      dplyr::bind_rows(

        lapply(
          completed_results,
          function(x) {
            x$stacking_weights
          }
        )
      )


    # --------------------------------------------------------
    # EONR summaries
    # --------------------------------------------------------

    eonr_summary <-
      dplyr::bind_rows(

        lapply(
          completed_results,
          function(x) {
            x$eonr_summary
          }
        )
      )


    # --------------------------------------------------------
    # Production decision surface
    #
    # 15,810 rows per dataset (10 nitrogen prices x 31 costs x 51 MERB).
    # 900 datasets -> 14,229,000 rows.
    # --------------------------------------------------------

    production_decisions <-
      dplyr::bind_rows(

        lapply(
          completed_results,
          function(x) {
            x$production_decisions
          }
        )
      )


    # --------------------------------------------------------
    # Aggregate performance at production threshold
    # --------------------------------------------------------

    overall_performance <-
      summarise_bayesian_classification_performance(
        production_decisions
      )


    performance_by_replication <-
      summarise_bayesian_performance_by_replication(
        production_decisions
      )


    performance_by_vra_cost <-
      summarise_bayesian_performance_by_vra_cost(
        production_decisions
      )


    performance_by_merb <-
      summarise_bayesian_performance_by_merb(
        production_decisions
      )

    performance_by_nitrogen_price <-
      summarise_bayesian_performance_by_nitrogen_price(
        production_decisions
      )


    performance_by_true_margin <-
      summarise_bayesian_performance_by_true_margin(
        production_decisions
      )


    performance_by_loo_reliability <-
      summarise_bayesian_performance_by_loo_reliability(
        production_decisions
      )


    # --------------------------------------------------------
    # Replication x true-margin interaction
    # --------------------------------------------------------

    performance_by_replication_and_margin <-
      production_decisions %>%

      dplyr::mutate(

        true_margin_band =
          create_true_margin_band(
            true_economic_margin
          )
      ) %>%

      dplyr::group_by(
        replicates_per_rate,
        true_margin_band
      ) %>%

      dplyr::summarise(

        n_decisions =
          dplyr::n(),

        accuracy =
          mean(
            decision_correct
          ),

        false_positive_rate =
          if (
            any(
              !true_vra
            )
          ) {

            mean(
              recommend_vra[
                !true_vra
              ]
            )

          } else {

            NA_real_
          },

        false_negative_rate =
          if (
            any(
              true_vra
            )
          ) {

            mean(
              !recommend_vra[
                true_vra
              ]
            )

          } else {

            NA_real_
          },

        mean_posterior_support =
          mean(
            posterior_support
          ),

        .groups =
          "drop"
      )


    # --------------------------------------------------------
    # Performance by biological environment
    # --------------------------------------------------------

    performance_by_environment <-
      production_decisions %>%

      dplyr::group_by(
        study_component,
        environment_id,
        eonr_gap,
        quadratic_coefficient,
        residual_sd
      ) %>%

      dplyr::group_modify(
        ~ summarise_bayesian_classification_performance(
          .x
        )
      ) %>%

      dplyr::ungroup()


    # --------------------------------------------------------
    # Probability-threshold sensitivity
    #
    # Aggregate per-dataset counts rather than storing all
    # threshold-specific decision rows.
    # --------------------------------------------------------

    threshold_performance <-
      aggregate_bayesian_threshold_performance(

        lapply(
          completed_results,
          function(x) {
            x$performance_by_threshold
          }
        )
      )


    threshold_tradeoff <-
      create_bayesian_threshold_tradeoff_table(
        threshold_performance
      )

    threshold_performance_by_nitrogen_price <-
      aggregate_bayesian_threshold_performance(
        lapply(completed_results, function(x) x$performance_by_price_and_threshold),
        group_columns = c("nitrogen_price", "probability_threshold")
      )


    # --------------------------------------------------------
    # False-negative / false-positive summaries
    # --------------------------------------------------------

    false_negative_summary <-
      summarise_bayesian_false_negatives(
        production_decisions
      )


    false_positive_summary <-
      summarise_bayesian_false_positives(
        production_decisions
      )


    # --------------------------------------------------------
    # Gross-benefit recovery
    # --------------------------------------------------------

    gross_benefit_recovery <-
      dataset_summary %>%

      dplyr::summarise(

        n_datasets =
          dplyr::n_distinct(experimental_dataset_id),

        n_price_scenarios = dplyr::n(),

        mean_true_benefit =
          mean(
            true_gross_vra_benefit
          ),

        mean_estimated_benefit =
          mean(
            posterior_mean_gross_vra_benefit
          ),

        mean_bias =
          mean(
            gross_benefit_bias
          ),

        median_bias =
          median(
            gross_benefit_bias
          ),

        MAE =
          mean(
            absolute_gross_benefit_error
          ),

        RMSE =
          sqrt(
            mean(
              gross_benefit_bias^2
            )
          ),

        correlation =
          if (
            dplyr::n() >= 2 &&
            is.finite(
              stats::sd(
                true_gross_vra_benefit
              )
            ) &&
            is.finite(
              stats::sd(
                posterior_mean_gross_vra_benefit
              )
            ) &&
            stats::sd(
              true_gross_vra_benefit
            ) >
            0 &&
            stats::sd(
              posterior_mean_gross_vra_benefit
            ) >
            0
          ) {

            stats::cor(
              true_gross_vra_benefit,
              posterior_mean_gross_vra_benefit,
              use = "complete.obs"
            )

          } else {

            NA_real_
          }          
      )


    # --------------------------------------------------------
    # Gross-benefit recovery by replication
    # --------------------------------------------------------
    gross_benefit_recovery_by_replication <-
      dataset_summary %>%

      dplyr::group_by(
        study_component,
        replicates_per_rate,
        nitrogen_price
      ) %>%

      dplyr::summarise(

        n_datasets =
          dplyr::n_distinct(experimental_dataset_id),

        mean_bias =
          mean(
            gross_benefit_bias
          ),

        MAE =
          mean(
            absolute_gross_benefit_error
          ),

        RMSE =
          sqrt(
            mean(
              gross_benefit_bias^2
            )
          ),

        correlation =
          if (
            dplyr::n() >= 2 &&
            is.finite(
              stats::sd(
                true_gross_vra_benefit
              )
            ) &&
            is.finite(
              stats::sd(
                posterior_mean_gross_vra_benefit
              )
            ) &&
            stats::sd(
              true_gross_vra_benefit
            ) >
            0 &&
            stats::sd(
              posterior_mean_gross_vra_benefit
            ) >
            0
          ) {

            stats::cor(
              true_gross_vra_benefit,
              posterior_mean_gross_vra_benefit,
              use = "complete.obs"
            )

          } else {

            NA_real_
          },

        .groups =
          "drop"
      )

    # --------------------------------------------------------
    # LOO reliability summary
    # --------------------------------------------------------

    loo_reliability_summary <-
      dataset_summary %>%
      dplyr::distinct(experimental_dataset_id, .keep_all = TRUE) %>%
      dplyr::count(
        loo_reliability,
        name =
          "n_datasets"
      ) %>%

      dplyr::mutate(

        proportion =
          n_datasets /
          sum(
            n_datasets
          )
      )


    # --------------------------------------------------------
    # Final aggregate object
    # --------------------------------------------------------

    aggregate_result <-
      list(

        n_completed_datasets =
          length(
            completed_results
          ),

        dataset_summary =
          dataset_summary,

        fit_diagnostics =
          fit_diagnostics,

        model_averaging_validation =
          model_averaging_validation,

        loo_summary =
          loo_summary,

        stacking_weights =
          stacking_weights,

        eonr_summary =
          eonr_summary,

        production_decisions =
          production_decisions,

        overall_performance =
          overall_performance,

        performance_by_replication =
          performance_by_replication,

        performance_by_vra_cost =
          performance_by_vra_cost,

        performance_by_merb =
          performance_by_merb,

        performance_by_nitrogen_price =
          performance_by_nitrogen_price,

        performance_by_true_margin =
          performance_by_true_margin,

        performance_by_replication_and_margin =
          performance_by_replication_and_margin,

        performance_by_environment =
          performance_by_environment,

        performance_by_loo_reliability =
          performance_by_loo_reliability,

        threshold_performance =
          threshold_performance,

        threshold_performance_by_nitrogen_price =
          threshold_performance_by_nitrogen_price,

        threshold_tradeoff =
          threshold_tradeoff,

        false_negative_summary =
          false_negative_summary,

        false_positive_summary =
          false_positive_summary,

        gross_benefit_recovery =
          gross_benefit_recovery,

        gross_benefit_recovery_by_replication =
          gross_benefit_recovery_by_replication,

        loo_reliability_summary =
          loo_reliability_summary
      )


    aggregate_result
  }


# ------------------------------------------------------------
# 20. Save aggregate result and key CSV summaries
# ------------------------------------------------------------

save_bayesian_aggregate_result <-
  function(aggregate_result) {

    # Validate the entire production before touching published files.
    validation <- validate_bayesian_production_dimensions(aggregate_result)
    if (!isTRUE(validation$overall_validation_pass)) {
      stop("Aggregate failed production dimension validation; nothing published.")
    }

    # The RDS is the authoritative aggregate. CSV files are derived exports.
    # Prepare ALL files in a private staging directory on the same filesystem.
    # Never write directly into an existing published file.
    export_tables <- list(
      bayesian_dataset_summary.csv = aggregate_result$dataset_summary,
      bayesian_model_averaging_validation.csv =
        aggregate_result$model_averaging_validation,
      bayesian_gross_benefit_recovery_by_replication.csv =
        aggregate_result$gross_benefit_recovery_by_replication,
      bayesian_performance_by_nitrogen_price.csv =
        aggregate_result$performance_by_nitrogen_price,
      bayesian_threshold_performance_by_nitrogen_price.csv =
        aggregate_result$threshold_performance_by_nitrogen_price,
      bayesian_performance_by_replication.csv =
        aggregate_result$performance_by_replication,
      bayesian_performance_by_true_margin.csv =
        aggregate_result$performance_by_true_margin,
      bayesian_threshold_tradeoff.csv = aggregate_result$threshold_tradeoff,
      bayesian_loo_reliability_summary.csv =
        aggregate_result$loo_reliability_summary
    )
    if (!all(vapply(export_tables, is.data.frame, logical(1)))) {
      stop("Aggregate CSV exports must all be data frames; nothing published.")
    }

    staging_dir <- tempfile("aggregate_staging_", tmpdir = bayesian_aggregate_dir)
    if (!dir.create(staging_dir)) stop("Could not create aggregate staging directory.")
    on.exit(unlink(staging_dir, recursive = TRUE), add = TRUE)

    staged_rds <- file.path(staging_dir, basename(bayesian_aggregate_result_file))
    saveRDS(aggregate_result, staged_rds)
    verified <- tryCatch(readRDS(staged_rds), error = function(e) NULL)
    if (!is.list(verified) ||
        !isTRUE(validate_bayesian_production_dimensions(verified)$overall_validation_pass)) {
      stop("Staged aggregate failed read-back validation; nothing published.")
    }
    rm(verified)

    for (filename in names(export_tables)) {
      staged_csv <- file.path(staging_dir, filename)
      utils::write.csv(export_tables[[filename]], staged_csv, row.names = FALSE)
      if (!file.exists(staged_csv)) {
        stop("Failed to stage aggregate CSV: ", filename)
      }
    }

    # Preserve all previously published outputs before publishing any new one.
    # An unresolved backup indicates a previous interrupted publication;
    # refuse to overwrite it until it has been reviewed or recovered.
    destinations <- c(
      bayesian_aggregate_result_file,
      file.path(bayesian_aggregate_dir, names(export_tables))
    )
    staged_files <- c(staged_rds, file.path(staging_dir, names(export_tables)))
    backups <- paste0(destinations, ".backup")
    if (any(file.exists(backups))) {
      stop("Unresolved aggregate backup exists: ",
           paste(backups[file.exists(backups)], collapse = ", "))
    }

    existed <- file.exists(destinations)
    moved_to_backup <- rep(FALSE, length(destinations))
    published <- rep(FALSE, length(destinations))
    committed <- FALSE

    # On an ordinary R error, restore the exact previously published files.
    # If R or the machine crashes, .backup files remain for manual recovery.
    on.exit({
      if (!committed) {
        for (i in rev(seq_along(destinations))) {
          if (published[[i]] && file.exists(destinations[[i]])) {
            unlink(destinations[[i]])
          }
          if (moved_to_backup[[i]] && file.exists(backups[[i]])) {
            if (!file.rename(backups[[i]], destinations[[i]])) {
              warning("Manual recovery required for: ", backups[[i]])
            }
          }
        }
      }
    }, add = TRUE)

    for (i in seq_along(destinations)) {
      if (existed[[i]]) {
        if (!file.rename(destinations[[i]], backups[[i]])) {
          stop("Could not preserve existing aggregate output: ", destinations[[i]])
        }
        moved_to_backup[[i]] <- TRUE
      }
      if (!file.rename(staged_files[[i]], destinations[[i]])) {
        stop("Could not publish staged aggregate output: ", destinations[[i]])
      }
      published[[i]] <- TRUE
    }

    # The complete publication succeeded. Keep backups until this point.
    committed <- TRUE
    for (i in which(moved_to_backup)) {
      if (!file.remove(backups[[i]])) {
        warning("Aggregate published; previous backup remains at: ", backups[[i]])
      }
    }

    invisible(bayesian_aggregate_result_file)
  }


# ------------------------------------------------------------
# 21. Validate aggregate production dimensions
# ------------------------------------------------------------

validate_bayesian_production_dimensions <-
  function(
    aggregate_result,
    all_simulated_data =
      bayesian_simulated_data
  ) {

    expected_dataset_ids <-
      sort(
        unique(
          all_simulated_data$
            experimental_dataset_id
        )
      )


    observed_dataset_ids <-
      sort(
        unique(
          aggregate_result$
            dataset_summary$
            experimental_dataset_id
        )
      )


    expected_n_datasets <-
      length(
        expected_dataset_ids
      )


    observed_n_datasets <-
      length(
        observed_dataset_ids
      )


    missing_dataset_ids <-
      setdiff(
        expected_dataset_ids,
        observed_dataset_ids
      )


    unexpected_dataset_ids <-
      setdiff(
        observed_dataset_ids,
        expected_dataset_ids
      )


    expected_decisions <-
      expected_n_datasets *
      length(bayesian_nitrogen_price_values) *
      length(
        vra_cost_values
      ) *
      length(
        merb_values
      )


    decision_keys <- c("experimental_dataset_id", "nitrogen_price",
                       "vra_extra_cost", "merb")
    price_grid_valid <-
      !anyDuplicated(aggregate_result$production_decisions[decision_keys]) &&
      setequal(unique(aggregate_result$production_decisions$nitrogen_price),
               bayesian_nitrogen_price_values)

    expected_fit_diagnostics <-
      expected_n_datasets *
      2L *
      length(
        bayesian_candidate_models
      )


    validation_table <-
      tibble::tibble(

        check =
          c(
            "Completed datasets",
            "Production economic decisions",
            "Candidate model diagnostics",
            "Price-specific decision keys",
            "Missing dataset IDs",
            "Unexpected dataset IDs"
          ),

        value =
          c(
            observed_n_datasets,
            nrow(
              aggregate_result$
                production_decisions
            ),
            nrow(
              aggregate_result$
                fit_diagnostics
            ),
            as.integer(price_grid_valid),
            length(
              missing_dataset_ids
            ),
            length(
              unexpected_dataset_ids
            )
          ),

        expected =
          c(
            expected_n_datasets,
            expected_decisions,
            expected_fit_diagnostics,
            1L,
            0L,
            0L
          ),

        valid =
          value ==
          expected
      )


    list(

      validation =
        validation_table,

      expected_dataset_ids =
        expected_dataset_ids,

      observed_dataset_ids =
        observed_dataset_ids,

      missing_dataset_ids =
        missing_dataset_ids,

      unexpected_dataset_ids =
        unexpected_dataset_ids,

      overall_validation_pass =
        all(
          validation_table$
            valid
        )
    )
  }


# ------------------------------------------------------------
# 22. Production completion summary
# ------------------------------------------------------------

summarise_bayesian_production <-
  function(
    aggregate_result
  ) {

    cat(
      "\n============================================================\n"
    )

    cat(
      "BAYESIAN PRODUCTION SUMMARY\n"
    )

    cat(
      "============================================================\n"
    )

    cat(
      "Completed datasets:",
      aggregate_result$
        n_completed_datasets,
      "\n"
    )

    cat(
      "Production decision rows:",
      nrow(
        aggregate_result$
          production_decisions
      ),
      "\n"
    )

    cat(
      "\nLOO reliability:\n"
    )


    print(
      aggregate_result$
        loo_reliability_summary
    )


    cat(
      "\nGross-benefit recovery:\n"
    )


    print(
      aggregate_result$
        gross_benefit_recovery
    )


    cat(
      "\nDecision performance:\n"
    )


    print(
      aggregate_result$
        overall_performance
    )


    cat(
      "\n============================================================\n"
    )


    invisible(
      aggregate_result
    )
  }


# ------------------------------------------------------------
# 23. Module completion
# ------------------------------------------------------------

cat(
  "\n============================================================\n"
)

cat(
  "Bayesian Module 6 completed successfully.\n"
)

cat(
  "============================================================\n"
)

cat(
  "Available interfaces:\n"
)

cat(
  "  get_bayesian_production_dataset_ids()\n"
)

cat(
  "  run_one_bayesian_production_dataset()\n"
)

cat(
  "  run_bayesian_production_batch()\n"
)

cat(
  "  load_completed_bayesian_results()\n"
)

cat(
  "  aggregate_completed_bayesian_results()\n"
)

cat(
  "  validate_bayesian_production_dimensions()\n"
)

cat(
  "  save_bayesian_aggregate_result()\n"
)

cat(
  "  summarise_bayesian_production()\n"
)

cat(
  "============================================================\n\n"
)