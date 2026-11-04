# ============================================================
# 08_validate_and_aggregate_bayesian_production.R
#
# BAYESIAN MODULE 8: INDEPENDENT POST-PRODUCTION AUDIT
#
# Purpose:
#   - independently inventory and validate all 900 checkpoints;
#   - aggregate previously completed results without Stan fitting;
#   - validate the full production dimensions before publication;
#   - preserve any existing aggregate before replacing it.
#
# This script is OPTIONAL: Module 07 already validates and saves
# the complete production aggregate. Run Module 08 to re-audit
# checkpoints or rebuild outputs after a completed production.
#
# Run from a fresh R session using source() on this script.
# Keep the repository structure: project/00_config.R and
# project/Bayesian/00_bayesian_config.R through Module 08.
# No machine-specific directories, run IDs, or Stan fitting.
# ============================================================

# ------------------------------------------------------------
# 1. Locate this script and the repository root
# ------------------------------------------------------------
source_frames <- lapply(sys.frames(), function(frame) frame$ofile)
source_frames <- Filter(Negate(is.null), source_frames)
if (length(source_frames) == 0L) {
  stop("Cannot determine the script path. Launch Module 08 with source().")
}
script_file <- normalizePath(tail(source_frames, 1L)[[1L]], mustWork = TRUE)
bayesian_dir <- dirname(script_file)
project_dir <- dirname(bayesian_dir)
simulation_dir <- file.path(project_dir, "Simulations")
output_dir <- file.path(simulation_dir, "Output")
data_dir <- file.path(output_dir, "Data")

# ------------------------------------------------------------
# 2. Load the exact production framework
# ------------------------------------------------------------
module_files <- c(
  "00_bayesian_config.R",
  "01_bayesian_helpers.R",
  "02_fit_candidate_models.R",
  "03_model_averaging.R",
  "04_bayesian_economic_analysis.R",
  "05_bayesian_decision_performance.R",
  "06_bayesian_production_runner.R"
)
required_files <- c(file.path(simulation_dir, "00_config.R"),
                    file.path(bayesian_dir, module_files),
                    file.path(data_dir, "module_01_results.rds"))
missing_files <- required_files[!file.exists(required_files)]
if (length(missing_files)) {
  stop("Missing required project files:\n", paste(missing_files, collapse = "\n"))
}
source(file.path(simulation_dir, "00_config.R"), chdir = TRUE)
for (module_file in module_files) {
  source(file.path(bayesian_dir, module_file), chdir = TRUE)
}

# Confirm that the configuration points to this repository's output.
expected_output <- normalizePath(
  file.path(output_dir, "Bayesian_Final_Corrected"),
  winslash = "/",
  mustWork = FALSE
)
actual_output <- normalizePath(bayesian_output_directory,
                               winslash = "/", mustWork = FALSE)
if (!identical(expected_output, actual_output)) {
  stop("Bayesian output directory is inconsistent with the project root: ",
       actual_output)
}

# ------------------------------------------------------------
# 3. Audit the expected dataset IDs and checkpoint inventory
#
# This stage reads checkpoints only. It never quarantines,
# deletes, renames or replaces any checkpoint.
# ------------------------------------------------------------
expected_ids <- as.character(get_bayesian_production_dataset_ids(
  bayesian_simulated_data
))
if (length(expected_ids) != 900L || anyNA(expected_ids) ||
    anyDuplicated(expected_ids)) {
  stop("Expected exactly 900 distinct, non-missing simulation dataset IDs.")
}

checkpoint_files <- list_completed_bayesian_result_files()
observed_ids <- sub("__bayesian_result\\.rds$", "", basename(checkpoint_files))
missing_ids <- setdiff(expected_ids, observed_ids)
unexpected_ids <- setdiff(observed_ids, expected_ids)
if (length(checkpoint_files) != 900L || anyDuplicated(observed_ids) ||
    length(missing_ids) || length(unexpected_ids)) {
  if (length(missing_ids)) message("Missing checkpoints: ", paste(missing_ids, collapse = ", "))
  if (length(unexpected_ids)) message("Unexpected checkpoints: ", paste(unexpected_ids, collapse = ", "))
  stop("Checkpoint inventory does not exactly match the 900 expected datasets.")
}

# Compute the provenance once for consistent checkpoint validation.
production_provenance <- get_bayesian_production_provenance()
checkpoint_paths <- vapply(expected_ids, get_bayesian_dataset_result_path,
                           character(1))
checkpoint_audit <- data.frame(
  experimental_dataset_id = expected_ids,
  valid = vapply(seq_along(expected_ids), function(i) {
    tryCatch(
      isTRUE(validate_bayesian_dataset_checkpoint(
        path = checkpoint_paths[[i]],
        experimental_dataset_id = expected_ids[[i]],
        all_simulated_data = bayesian_simulated_data,
        provenance = production_provenance
      )),
      error = function(e) {
        message("Checkpoint audit error for ", expected_ids[[i]], ": ",
                conditionMessage(e))
        FALSE
      }
    )
  }, logical(1)),
  stringsAsFactors = FALSE
)
print(table(checkpoint_audit$valid))
if (!all(checkpoint_audit$valid)) {
  print(checkpoint_audit[!checkpoint_audit$valid, , drop = FALSE])
  stop("Checkpoint audit failed; no aggregate was modified.")
}
cat("\nAll 900 checkpoints passed the Module 06 validation.\n")

# ------------------------------------------------------------
# 4. Load and aggregate only the validated checkpoints
#
# No model compilation or fitting is performed in this script.
# ------------------------------------------------------------
completed_results <- load_completed_bayesian_results(checkpoint_paths)
if (length(completed_results) != length(expected_ids)) {
  stop("The number of loaded checkpoints changed during aggregation.")
}

bayesian_production_aggregate <- aggregate_completed_bayesian_results(
  completed_results = completed_results
)

# ------------------------------------------------------------
# 5. Validate completeness BEFORE publishing any result
# ------------------------------------------------------------
bayesian_production_validation <- validate_bayesian_production_dimensions(
  aggregate_result = bayesian_production_aggregate,
  all_simulated_data = bayesian_simulated_data
)
print(bayesian_production_validation$validation)
if (!isTRUE(bayesian_production_validation$overall_validation_pass)) {
  stop("Aggregate validation failed; existing outputs were not modified.")
}
if (!identical(as.integer(bayesian_production_aggregate$n_completed_datasets), 900L) ||
    nrow(bayesian_production_aggregate$production_decisions) != 14229000L ||
    nrow(bayesian_production_aggregate$fit_diagnostics) != 7200L) {
  stop("Unexpected aggregate dimensions; existing outputs were not modified.")
}
cat("\nComplete production aggregate passed validation.\n")

# ------------------------------------------------------------
# 6. Preserve an existing aggregate, then publish
#
# Module 06 handles writing the RDS and CSV outputs. Preserve
# the old aggregate under a neutral, timestamped filename,
# without using historical dataset counts or overwriting backups.
# Note: Module 06's save function still uses file.copy() to
# publish the RDS and writes CSVs separately; truly atomic
# multi-file publication requires a separate Module 06 change.
# ------------------------------------------------------------
if (file.exists(bayesian_aggregate_result_file)) {
  backup_directory <- file.path(bayesian_aggregate_dir, "Previous_Aggregates")
  dir.create(backup_directory, recursive = TRUE, showWarnings = FALSE)
  backup_file <- tempfile(
    pattern = paste0("bayesian_production_aggregate_",
                     format(Sys.time(), "%Y%m%d_%H%M%S"), "_"),
    tmpdir = backup_directory,
    fileext = ".rds"
  )
  if (!file.copy(bayesian_aggregate_result_file, backup_file,
                 overwrite = FALSE)) {
    stop("Could not preserve the existing aggregate; publication cancelled.")
  }
  cat("Previous aggregate preserved: ", backup_file, "\n", sep = "")
}

save_bayesian_aggregate_result(bayesian_production_aggregate)
cat("\nValidated aggregate saved: ", bayesian_aggregate_result_file,
    "\n", sep = "")

# ------------------------------------------------------------
# 7. Final production summary
# ------------------------------------------------------------
summarise_bayesian_production(bayesian_production_aggregate)
cat("\nPOST-PRODUCTION AUDIT AND AGGREGATION COMPLETED SUCCESSFULLY\n")
