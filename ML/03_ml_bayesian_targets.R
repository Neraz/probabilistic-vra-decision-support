# ============================================================
# 03_ml_bayesian_targets_final.R
# Standalone ML Bayesian target runner; frozen Bayesian files READ ONLY.
# Default: 3-dataset compatibility pilot. Full run requires explicit opt-in.
# ============================================================

source_frames <- lapply(sys.frames(), function(frame) frame$ofile)
source_frames <- Filter(Negate(is.null), source_frames)

if (length(source_frames) == 0L) {
  stop("Run this script using source().")
}

script_file <- normalizePath(
  tail(source_frames, 1L)[[1L]],
  mustWork = TRUE
)

ml_dir <- dirname(script_file)
project_dir <- dirname(ml_dir)
simulation_dir <- file.path(project_dir, "Simulations")

run_mode <- "full"                 # "pilot" or "full"
confirm_full_production <- TRUE    # MUST be TRUE to run full 1200
pilot_rate_counts <- c(4L, 6L, 8L)

stopifnot(run_mode %in% c("pilot", "full"))
if (run_mode == "full" && !isTRUE(confirm_full_production)) {
  stop("Full production is locked. Set confirm_full_production <- TRUE explicitly.")
}

required_packages <- c("dplyr", "tibble", "cmdstanr", "posterior", "loo", "digest")
missing_packages <- required_packages[!vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_packages)) stop("Missing packages: ", paste(missing_packages, collapse = ", "))

ml_root <- file.path(simulation_dir, "Output", "ML_Surrogate")

module_02_file <- file.path(
  ml_root, "Biological_Simulation",
  "ml_biological_simulation_results.rds"
)

bayes_dir <- file.path(project_dir, "Bayesian")

source_files <- c(
  file.path(simulation_dir, "00_config.R"),
  file.path(
    bayes_dir,
    c(
      "00_bayesian_config.R",
      "01_bayesian_helpers.R",
      "02_fit_candidate_models.R",
      "03_model_averaging.R"
    )
  )
)
if (!all(file.exists(c(module_02_file, source_files)))) {
  stop("Missing input file(s): ", paste(c(module_02_file, source_files)[!file.exists(c(module_02_file, source_files))], collapse = ", "))
}

# Keep the complete finalized fitting engine in a private environment.
# Sourcing the original helpers also reads and validates frozen Module 01;
# it does not modify its data or results.
engine <- new.env(parent = globalenv())
for (f in source_files) sys.source(f, envir = engine)

# The original helper enforces six fixed rates. Only override this
# experimental-design validator IN MEMORY inside the private ML engine.
engine$validate_bayesian_zone_data <- function(zone_data) {
  required <- c("n_rate", "observed_yield", "replicate", "replicates_per_rate")
  if (!all(required %in% names(zone_data)) || nrow(zone_data) == 0L) {
    return(list(valid = FALSE, n_observations = nrow(zone_data), n_unique_n_rates = 0L))
  }
  rates <- sort(unique(zone_data$n_rate))
  r <- unique(zone_data$replicates_per_rate)
  valid <- !anyNA(zone_data[, required, drop = FALSE]) &&
    all(is.finite(zone_data$n_rate)) && all(is.finite(zone_data$observed_yield)) &&
    length(r) == 1L && is.finite(r) && r %in% 3:8 &&
    length(rates) %in% 4:8 && all(diff(rates) >= 15) &&
    nrow(zone_data) == length(rates) * r &&
    all(vapply(rates, function(rate) {
      reps <- zone_data$replicate[zone_data$n_rate == rate]
      length(reps) == r && !anyDuplicated(reps) && setequal(reps, seq_len(r))
    }, logical(1)))
  list(valid = isTRUE(valid), n_observations = nrow(zone_data),
       n_unique_n_rates = length(rates))
}

# ML-only seed adapter: frozen helper accepts D000001 IDs, while ML uses MLD00001.
# Map the ML identifier to the corresponding numeric D identifier in memory.
# Do not modify the frozen helper file or any Bayesian production outputs.
frozen_create_seed <- engine$create_bayesian_model_seed
engine$create_bayesian_model_seed <- function(experimental_dataset_id, zone_name,
                                               model_key, base_seed = engine$bayesian_master_seed) {
  if (!grepl("^MLD[0-9]{5}$", experimental_dataset_id)) {
    stop("Expected an ML dataset ID such as MLD00001.")
  }
  numeric_id <- sub("^MLD", "", experimental_dataset_id)
  frozen_create_seed(paste0("D", numeric_id), zone_name, model_key, base_seed)
}

module_02 <- readRDS(module_02_file)
ml_data <- module_02$simulated_data
stopifnot(is.data.frame(ml_data), "ml_dataset_id" %in% names(ml_data),
          "ml_environment_id" %in% names(ml_data),
          "simulation_seed" %in% names(ml_data))
ml_data$experimental_dataset_id <- ml_data$ml_dataset_id
ml_data$environment_id <- ml_data$ml_environment_id
ml_data$study_component <- "ML surrogate"
ml_data$simulation_repetition <- ml_data$realization_within_environment
ml_data$true_eonr <- ml_data$reference_eonr
ml_data$area_share <- 0.5

all_ids <- sort(unique(ml_data$experimental_dataset_id))
if (length(all_ids) != 1200L) stop("Expected 1200 ML datasets from Module 03.")

# All dataset-zone designs must be complete BEFORE any Stan compilation.
for (id in all_ids) {
  dat <- ml_data[ml_data$experimental_dataset_id == id, , drop = FALSE]
  if (!setequal(unique(dat$zone), c("Zone 1", "Zone 2"))) stop("Invalid zones: ", id)
  for (zone_name in c("Zone 1", "Zone 2")) {
    z <- dat[dat$zone == zone_name, , drop = FALSE]
    if (!isTRUE(engine$validate_bayesian_zone_data(z)$valid)) {
      stop("Invalid N-rate/replicate design: ", id, " / ", zone_name)
    }
  }
  if (!setequal(unique(dat$n_rate[dat$zone == "Zone 1"]),
                unique(dat$n_rate[dat$zone == "Zone 2"]))) {
    stop("Zone N-rate mismatch: ", id)
  }
}

if (run_mode == "pilot") {
  design_counts <- vapply(all_ids, function(id) {
    length(unique(ml_data$n_rate[ml_data$experimental_dataset_id == id]))
  }, integer(1))
  selected_ids <- vapply(pilot_rate_counts, function(k) {
    candidates <- all_ids[design_counts == k]
    if (!length(candidates)) stop("No dataset with ", k, " N rates")
    candidates[[1L]]
  }, character(1))
} else {
  selected_ids <- all_ids
}

# Fingerprint protects against accepting stale checkpoints when inputs,
# source code, scientific settings or runner itself have changed.
adapter_version <- "ML12-adapter-v2-seed-fix-20261018"
fingerprint <- digest::digest(list(
  module_02_md5 = unname(tools::md5sum(module_02_file)),
  source_md5 = unname(tools::md5sum(source_files)),
  adapter_version = adapter_version,
  model_keys = engine$bayesian_candidate_models,
  attempts = engine$stan_sampling_attempts,
  grid = engine$bayesian_prediction_n_grid,
  posterior_draws = engine$expected_posterior_draws,
  mode = run_mode
), algo = "sha256")

output_dir <- file.path(ml_root, "Bayesian_Targets", if (run_mode == "pilot") "Pilot" else "Production")
checkpoint_dir <- file.path(output_dir, "Dataset_Results")
dir.create(checkpoint_dir, recursive = TRUE, showWarnings = FALSE)
manifest_path <- file.path(output_dir, "ml_bayesian_manifest.rds")

valid_checkpoint <- function(path, id) {
  if (!file.exists(path)) return(FALSE)
  x <- tryCatch(readRDS(path), error = function(e) NULL)
  if (is.null(x) || !identical(x$fingerprint, fingerprint) ||
      !identical(x$experimental_dataset_id, id) ||
      !setequal(names(x$zone_results), c("Zone 1", "Zone 2"))) return(FALSE)
  all(vapply(x$zone_results, function(z) {
    is.matrix(z$response_draws) &&
      identical(dim(z$response_draws), c(as.integer(engine$expected_posterior_draws),
                                          as.integer(length(engine$bayesian_prediction_n_grid)))) &&
      all(is.finite(z$response_draws)) &&
      length(z$eligible_models) >= engine$minimum_acceptable_models_for_averaging &&
      identical(as.numeric(z$prediction_n_grid), as.numeric(engine$bayesian_prediction_n_grid))
  }, logical(1)))
}

manifest <- tibble::tibble(experimental_dataset_id = selected_ids,
                           status = "pending", elapsed_minutes = NA_real_,
                           error_message = NA_character_)
cat("Mode:", run_mode, "| datasets:", length(selected_ids), "\n")
compiled_models <- NULL
for (i in seq_along(selected_ids)) {
  id <- selected_ids[[i]]
  path <- file.path(checkpoint_dir, paste0(id, "_bayesian_target.rds"))
  if (valid_checkpoint(path, id)) {
    manifest$status[i] <- "completed"
    next
  }
  # Never silently reuse or overwrite a stale result.
  if (file.exists(path)) stop("Invalid or stale checkpoint: ", path,
                              ". Inspect/move it manually before retrying.")
  if (is.null(compiled_models)) compiled_models <- engine$compile_bayesian_candidate_models()
  t0 <- Sys.time()
  outcome <- tryCatch({
    zones <- list()
    for (zone_name in c("Zone 1", "Zone 2")) {
      z <- ml_data[ml_data$experimental_dataset_id == id & ml_data$zone == zone_name, , drop = FALSE]
      z <- z[order(z$n_rate, z$replicate), , drop = FALSE]
      fit <- engine$fit_all_bayesian_candidates_to_zone(
        zone_data = z, experimental_dataset_id = id,
        zone_name = zone_name, compiled_models = compiled_models, refresh = 0)
      if (!isTRUE(fit$enough_models_acceptable)) {
        diagnostic_path <- file.path(output_dir, paste0(id, "_", gsub(" ", "_", zone_name), "_failure_diagnostics.rds"))
        saveRDS(list(dataset_id = id, zone = zone_name,
                     diagnostics = fit$diagnostics,
                     attempt_history = fit$attempt_history), diagnostic_path)
        stop("Fewer than two acceptable candidate models for ", id, " / ", zone_name,
             ". Inspect diagnostics: ", diagnostic_path)
      }
      avg <- engine$run_zone_model_averaging(fit, n_model_average_draws = engine$expected_posterior_draws)
      draws <- avg$stacked_posterior$response_draws
      zones[[zone_name]] <- list(
        candidate_diagnostics = fit$diagnostics,
        attempt_history = fit$attempt_history,
        eligible_models = avg$eligible_models,
        excluded_models = avg$excluded_models,
        loo_summary = avg$loo_summary,
        loo_comparison = avg$loo_comparison,
        stacking_weights = avg$stacking_weights,
        prediction_n_grid = engine$bayesian_prediction_n_grid,
        response_draws = draws,
        validation = avg$validation)
      rm(fit, avg, draws)
      invisible(gc())
    }
    result <- list(fingerprint = fingerprint, experimental_dataset_id = id,
                   ml_environment_id = unique(ml_data$ml_environment_id[ml_data$experimental_dataset_id == id]),
                   completed = Sys.time(), zone_results = zones)
    tmp <- tempfile(pattern = paste0(id, "_"), tmpdir = checkpoint_dir, fileext = ".rds")
    saveRDS(result, tmp)
    if (!valid_checkpoint(tmp, id)) stop("New checkpoint failed validation: ", id)
    if (!file.rename(tmp, path)) stop("Could not commit checkpoint: ", id)
    TRUE
  }, error = function(e) conditionMessage(e))
  manifest$elapsed_minutes[i] <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
  if (isTRUE(outcome)) {
    manifest$status[i] <- "completed"
  } else {
    manifest$status[i] <- "failed"
    manifest$error_message[i] <- outcome
    warning("Dataset ", id, " failed: ", outcome)
  }
  saveRDS(list(fingerprint = fingerprint, run_mode = run_mode,
               manifest = manifest), manifest_path)
  utils::write.csv(manifest, file.path(output_dir, "ml_bayesian_manifest.csv"), row.names = FALSE)
  cat(id, " -> ", manifest$status[i], "\n", sep = "")
}

saveRDS(list(fingerprint = fingerprint, run_mode = run_mode, manifest = manifest), manifest_path)
utils::write.csv(manifest, file.path(output_dir, "ml_bayesian_manifest.csv"), row.names = FALSE)
cat("Completed:", sum(manifest$status == "completed"),
    "| Failed:", sum(manifest$status == "failed"), "\n")
if (any(manifest$status != "completed")) stop("Bayesian target run incomplete; inspect manifest.")
cat("All selected datasets completed and checkpoint-validated.\n")
