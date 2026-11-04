# ============================================================
# 07_run_full_bayesian_production.R
#
# FINAL BAYESIAN PRODUCTION RUN
#
# Purpose:
#   - locate the existing simulation input without regenerating it;
#   - load and verify the complete Bayesian analysis framework;
#   - compile the four candidate Stan models once;
#   - resume or fit all 900 simulated datasets;
#   - require a valid checkpoint for EVERY expected dataset;
#   - aggregate only validated, compatible checkpoints;
#   - publish manuscript-ready results ONLY after validation.
#
# IMPORTANT:
#   Run from a fresh R session with source(".../07_run_full_bayesian_production.R").
#   Existing Bayesian outputs are NOT automatically archived or deleted.
#   There are no run IDs: outputs live under Output/Bayesian_Final.
#   Module 02 manages candidate-level retries; Module 06 manages
#   dataset-level retries, checkpoint quarantine and attempt logging.
# ============================================================


# ------------------------------------------------------------
# 1. Locate the project from the sourced script
# ------------------------------------------------------------

runner_source_files <- lapply(sys.frames(), function(frame) frame$ofile)
runner_source_files <- Filter(function(x) !is.null(x), runner_source_files)
if (length(runner_source_files) == 0L) {
  stop("Cannot determine this script's location. Run it using source().")
}
runner_file <- normalizePath(tail(runner_source_files, 1L)[[1L]],
                             mustWork = TRUE)

bayesian_dir <- dirname(runner_file)
project_dir <- dirname(bayesian_dir)

simulation_dir <- file.path(project_dir, "Simulations")
output_dir <- file.path(simulation_dir, "Output")
data_dir <- file.path(output_dir, "Data")

simulation_input_file <- file.path(
  data_dir,
  "module_01_results.rds"
)

if (!file.exists(simulation_input_file)) {
  stop("Existing simulation input not found: ", simulation_input_file,
       ". The Bayesian runner does not regenerate simulated datasets.")
}


# ------------------------------------------------------------
# 2. Source the parent configuration and Bayesian Modules 00-06
#
# All sources must be present before any Stan compilation begins.
# The Module 00 scientific fingerprint also includes THIS script.
# ------------------------------------------------------------

parent_config_file <- file.path(simulation_dir, "00_config.R")
bayesian_module_files <- c(
  "00_bayesian_config.R",
  "01_bayesian_helpers.R",
  "02_fit_candidate_models.R",
  "03_model_averaging.R",
  "04_bayesian_economic_analysis.R",
  "05_bayesian_decision_performance.R",
  "06_bayesian_production_runner.R"
)
required_source_files <- c(parent_config_file,
                           file.path(bayesian_dir, bayesian_module_files))
missing_source_files <- required_source_files[!file.exists(required_source_files)]
if (length(missing_source_files)) {
  stop("Required source files are missing: ",
       paste(missing_source_files, collapse = ", "))
}

source(parent_config_file, chdir = TRUE)
for (module_file in bayesian_module_files) {
  source(file.path(bayesian_dir, module_file), chdir = TRUE)
}


# ------------------------------------------------------------
# 3. Full-production authorization and source/input provenance
#
# The same fingerprint is required when validating checkpoints.
# Do not change any scientific configuration or source file while
# this production run is active; doing so invalidates resumption.
# ------------------------------------------------------------

if (!isTRUE(run_full_bayesian_production)) {
  stop("Full Bayesian production is disabled. Set ",
       "run_full_bayesian_production = TRUE in 00_bayesian_config.R.")
}

if (!identical(normalizePath(bayesian_directory, mustWork = TRUE),
               normalizePath(bayesian_dir, mustWork = TRUE))) {
  stop("The Bayesian directory in Module 00 differs from the runner location.")
}
expected_bayesian_output_directory <-
  file.path(output_dir, "Bayesian_Final_Corrected")

if (!identical(
  normalizePath(bayesian_output_directory, mustWork = FALSE),
  normalizePath(expected_bayesian_output_directory, mustWork = FALSE)
)) {
  stop("Bayesian output directory does not match the corrected production destination.")
}
# Module 06 caches the same source/configuration fingerprint for all
# checkpoints; the input dataset content is also checked per dataset.
bayesian_production_provenance <-
  get_bayesian_production_provenance(refresh = TRUE)
if (!is.list(bayesian_production_provenance) ||
    !is.character(bayesian_production_provenance$fingerprint) ||
    length(bayesian_production_provenance$fingerprint) != 1L ||
    is.na(bayesian_production_provenance$fingerprint)) {
  stop("Could not establish Bayesian production provenance.")
}


# ------------------------------------------------------------
# 4. Verify the complete 900-dataset simulation design
# ------------------------------------------------------------

expected_full_dataset_count <- 900L
bayesian_full_dataset_ids <-
  get_bayesian_production_dataset_ids(bayesian_simulated_data)

if (!is.data.frame(bayesian_simulation_tasks) ||
    nrow(bayesian_simulation_tasks) != expected_full_dataset_count ||
    length(bayesian_full_dataset_ids) != expected_full_dataset_count ||
    anyNA(bayesian_full_dataset_ids) ||
    anyDuplicated(bayesian_full_dataset_ids)) {
  stop("The simulation inputs do not contain exactly 900 unique datasets.")
}
if (!"experimental_dataset_id" %in% names(bayesian_simulation_tasks) ||
    !setequal(as.character(bayesian_simulation_tasks$experimental_dataset_id),
              as.character(bayesian_full_dataset_ids))) {
  stop("Simulation task IDs and simulated-data IDs do not agree.")
}

# Validate the original simulation structure before fitting, where the
# Module 01 validator is available. Do not infer validity from row counts.
if (exists("validate_bayesian_simulation_inputs", mode = "function")) {
  input_validation <- validate_bayesian_simulation_inputs()
  if (!is.data.frame(input_validation) ||
      !"valid" %in% names(input_validation) ||
      !all(input_validation$valid)) {
    print(input_validation)
    stop("Simulation input validation failed; production has not started.")
  }
}


# ------------------------------------------------------------
# 4a. Verify the fixed economic scenario grid
# ------------------------------------------------------------

expected_price_values <- seq(0.75, 3.00, by = 0.25)
expected_decisions_per_dataset <- 15810L
if (length(bayesian_candidate_models) != 4L ||
    length(bayesian_nitrogen_price_values) != 10L ||
    anyDuplicated(bayesian_nitrogen_price_values) ||
    !setequal(as.numeric(bayesian_nitrogen_price_values),
              expected_price_values) ||
    length(vra_cost_values) != 31L ||
    anyDuplicated(vra_cost_values) ||
    length(merb_values) != 51L ||
    anyDuplicated(merb_values) ||
    length(bayesian_probability_threshold_values) < 1L ||
    anyDuplicated(bayesian_probability_threshold_values) ||
    !identical(as.integer(expected_bayesian_economic_decision_points),
               expected_decisions_per_dataset) ||
    length(bayesian_nitrogen_price_values) *
      length(vra_cost_values) * length(merb_values) !=
      expected_decisions_per_dataset) {
  stop("The configured Bayesian scientific/economic grid differs from ",
       "the intended four-model, 10 x 31 x 51 design.")
}

cat("\n============================================================\n")
cat("FINAL BAYESIAN PRODUCTION RUN\n")
cat("============================================================\n")
cat("Datasets:", length(bayesian_full_dataset_ids), "\n")
cat("Candidate models per zone:", length(bayesian_candidate_models), "\n")
cat("Zones per dataset: 2\n")
cat("Stacked posterior draws per zone:", expected_posterior_draws, "\n")
cat("Economic decisions per dataset:", expected_decisions_per_dataset, "\n")
cat("Total production decision rows:",
    expected_full_dataset_count * expected_decisions_per_dataset, "\n")
cat("Primary probability threshold:",
    bayesian_decision_probability_threshold, "\n")
cat("Minimum acceptable models per zone:",
    minimum_acceptable_models_for_averaging, "\n")
cat("Output directory:", bayesian_output_directory, "\n")
cat("============================================================\n\n")


# ------------------------------------------------------------
# 5. Compile the four Stan candidate models once
# ------------------------------------------------------------

compiled_bayesian_models <- compile_bayesian_candidate_models()


# ------------------------------------------------------------
# 6. Run or resume the complete Bayesian production batch
#
# Module 06 handles dataset retries and appends attempt records.
# A failed dataset is not silently accepted; final publication is
# blocked unless all expected checkpoints pass validation.
# ------------------------------------------------------------

bayesian_full_production_manifest <- run_bayesian_production_batch(
  dataset_ids = bayesian_full_dataset_ids,
  compiled_models = compiled_bayesian_models,
  all_simulated_data = bayesian_simulated_data,
  n_model_average_draws = expected_posterior_draws,
  refresh = 0,
  overwrite = FALSE,
  stop_on_error = FALSE,
  continue_with_problematic_loo = TRUE,
  allow_full_production = run_full_bayesian_production
)


# ------------------------------------------------------------
# 7. Require successful final status for every dataset
#
# A manifest may contain historical failed attempts followed by
# successful retries. The last recorded status per dataset matters.
# Even successful statuses cannot replace checkpoint validation.
# ------------------------------------------------------------

if (!is.data.frame(bayesian_full_production_manifest) ||
    !all(c("experimental_dataset_id", "status") %in%
         names(bayesian_full_production_manifest))) {
  stop("Production did not return a usable manifest; aggregate not published.")
}

manifest_ids <- as.character(
  bayesian_full_production_manifest$experimental_dataset_id
)
last_manifest_row <- !duplicated(manifest_ids, fromLast = TRUE)
final_manifest <- bayesian_full_production_manifest[last_manifest_row, , drop = FALSE]

missing_manifest_ids <- setdiff(bayesian_full_dataset_ids,
                                final_manifest$experimental_dataset_id)
failed_final_status <- final_manifest[
  !final_manifest$status %in% c("success", "skipped_existing"), , drop = FALSE
]
if (length(missing_manifest_ids) || nrow(failed_final_status)) {
  if (nrow(failed_final_status)) print(failed_final_status)
  stop("Bayesian production is incomplete: ", length(missing_manifest_ids),
       " datasets missing from the manifest and ",
       nrow(failed_final_status), " without successful final status. ",
       "Checkpoint and attempt logs have been preserved; ",
       "NO aggregate has been published.")
}


# ------------------------------------------------------------
# 8. Independently validate ALL 900 dataset checkpoints
#
# Enumerate exact expected paths rather than aggregating arbitrary
# files in Dataset_Results. This prevents missing/extra files or
# stale checkpoints from entering the manuscript aggregate.
# ------------------------------------------------------------

expected_checkpoint_files <- vapply(
  bayesian_full_dataset_ids,
  get_bayesian_dataset_result_path,
  character(1)
)
checkpoint_valid <- vapply(seq_along(expected_checkpoint_files), function(i) {
  isTRUE(validate_bayesian_dataset_checkpoint(
    expected_checkpoint_files[[i]], bayesian_full_dataset_ids[[i]]
  ))
}, logical(1))

if (!all(checkpoint_valid)) {
  stop("Invalid or missing Bayesian checkpoints for ",
       paste(bayesian_full_dataset_ids[!checkpoint_valid], collapse = ", "),
       ". No aggregate has been published.")
}

# Refuse unexpected result files as a precaution against mixed runs.
actual_checkpoint_files <- list_completed_bayesian_result_files()
extra_checkpoint_files <- setdiff(
  basename(actual_checkpoint_files), basename(expected_checkpoint_files)
)
if (length(extra_checkpoint_files)) {
  stop("Unexpected dataset checkpoint files in the production directory: ",
       paste(extra_checkpoint_files, collapse = ", "),
       ". Inspect or archive them manually; no aggregate published.")
}


# ------------------------------------------------------------
# 9. Aggregate only the validated expected checkpoints
# ------------------------------------------------------------

bayesian_completed_results <- load_completed_bayesian_results(
  result_files = expected_checkpoint_files
)
bayesian_production_aggregate <- aggregate_completed_bayesian_results(
  completed_results = bayesian_completed_results
)
rm(bayesian_completed_results)
invisible(gc())


# ------------------------------------------------------------
# 10. Validate the COMPLETE aggregate BEFORE saving anything
# ------------------------------------------------------------

bayesian_production_validation <- validate_bayesian_production_dimensions(
  aggregate_result = bayesian_production_aggregate,
  all_simulated_data = bayesian_simulated_data
)
print(bayesian_production_validation$validation)

if (!isTRUE(bayesian_production_validation$overall_validation_pass) ||
    !identical(as.integer(bayesian_production_aggregate$n_completed_datasets),
               expected_full_dataset_count) ||
    nrow(bayesian_production_aggregate$production_decisions) !=
      expected_full_dataset_count * expected_decisions_per_dataset ||
    nrow(bayesian_production_aggregate$fit_diagnostics) !=
      expected_full_dataset_count * 2L * length(bayesian_candidate_models)) {
  stop("Final aggregate failed completeness validation. ",
       "No aggregate has been published; inspect checkpoint logs.")
}


# ------------------------------------------------------------
# 11. Publish the validated manuscript-ready aggregate
#
# Module 06 performs its own validation before writing the RDS
# and summary CSVs. Nothing is saved here before the checks above.
# ------------------------------------------------------------

save_bayesian_aggregate_result(bayesian_production_aggregate)


# ------------------------------------------------------------
# 12. Report final production completion
# ------------------------------------------------------------

summarise_bayesian_production(bayesian_production_aggregate)
cat("\n============================================================\n")
cat("FINAL BAYESIAN PRODUCTION COMPLETED SUCCESSFULLY\n")
cat("============================================================\n")
cat("Datasets completed:",
    bayesian_production_aggregate$n_completed_datasets, "\n")
cat("Aggregate result:", bayesian_aggregate_result_file, "\n")
cat("============================================================\n\n")
