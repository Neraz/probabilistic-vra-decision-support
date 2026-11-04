# ================================================================
# Module 04 — READ-ONLY production-wide Bayesian quality audit
# Reads checkpoints one by one; does not fit models or alter inputs.
# ================================================================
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

root <- file.path(
  project_dir, "Simulations", "Output", "ML_Surrogate"
)

prod_dir <- file.path(root, "Bayesian_Targets", "Production")
check_dir <- file.path(prod_dir, "Dataset_Results")
audit_dir <- file.path(prod_dir, "Quality_Audit")

input_02 <- file.path(
  root, "Biological_Simulation",
  "ml_biological_simulation_results.rds"
)

manifest_file <- file.path(
  prod_dir, "ml_bayesian_manifest.rds"
)

if (!file.exists(manifest_file) || !file.exists(input_02)) {
  stop("Missing Module 02 input or Module 03 production manifest.")
}
manifest_obj <- readRDS(manifest_file)
manifest <- manifest_obj$manifest
if (!is.data.frame(manifest) || !all(c("experimental_dataset_id", "status") %in% names(manifest))) stop("Unexpected manifest structure.")
ids <- as.character(manifest$experimental_dataset_id)
if (length(ids) != 1200L || anyDuplicated(ids) || any(manifest$status != "completed")) stop("Manifest does not confirm 1200 unique completed datasets.")
mod02 <- readRDS(input_02)
envs <- mod02$biological_environments
assignments <- mod02$environment_assignment
if (!all(c("ml_environment_id", "eonr_gap") %in% names(envs))) stop("Missing environment metadata.")
if (!all(c("ml_dataset_id", "ml_environment_id") %in% names(assignments))) stop("Missing dataset-environment assignment metadata.")
expected_env <- setNames(as.character(assignments$ml_environment_id), as.character(assignments$ml_dataset_id))
if (anyDuplicated(names(expected_env))) stop("Duplicate dataset IDs in environment assignment.")
expected_fingerprint <- as.character(manifest_obj$fingerprint)
expected_grid <- 0:300
expected_models <- c("quadratic", "quadratic_plateau", "linear_plateau", "mitscherlich")

safe_scalar <- function(x, name, default = NA) {
  if (!is.data.frame(x) || !(name %in% names(x)) || !length(x[[name]])) return(default)
  x[[name]][1]
}
all_rows <- vector("list", length(ids) * 2L)
all_candidates <- vector("list", length(ids) * 2L)
all_loo <- vector("list", length(ids) * 2L)
issues <- character()
add_issue <- function(id, zone, message) issues <<- c(issues, paste(id, zone, message, sep = " | "))
idx <- 0L
for (i in seq_along(ids)) {
  id <- ids[i]
  file <- file.path(check_dir, paste0(id, "_bayesian_target.rds"))
  x <- tryCatch(readRDS(file), error = function(e) e)
  if (inherits(x, "error")) { add_issue(id, "checkpoint", conditionMessage(x)); next }
  if (!identical(x$experimental_dataset_id, id)) add_issue(id, "checkpoint", "Dataset ID mismatch")
  if (!identical(as.character(x$fingerprint), expected_fingerprint)) add_issue(id, "checkpoint", "Manifest fingerprint mismatch")
  if (!identical(as.character(x$ml_environment_id), expected_env[[id]])) add_issue(id, "checkpoint", "Environment assignment mismatch")
  if (!setequal(names(x$zone_results), c("Zone 1", "Zone 2"))) { add_issue(id, "checkpoint", "Missing or extra zones"); next }
  for (zone in c("Zone 1", "Zone 2")) {
    idx <- idx + 1L
    z <- x$zone_results[[zone]]
    d <- z$candidate_diagnostics
    l <- z$loo_summary
    v <- z$validation
    w <- z$stacking_weights
    mat <- z$response_draws
    grid_ok <- isTRUE(all.equal(as.numeric(z$prediction_n_grid), as.numeric(expected_grid), check.attributes = FALSE))
    draws_ok <- is.matrix(mat) && identical(dim(mat), c(4000L, 301L)) && all(is.finite(mat))
    models_ok <- is.data.frame(d) && nrow(d) == 4L && setequal(as.character(d$model), expected_models)
    accepted <- if (models_ok) sum(d$fit_acceptable %in% TRUE) else NA_integer_
    eligible <- as.character(z$eligible_models)
    eligible_ok <- models_ok && length(eligible) == accepted && setequal(eligible, as.character(d$model[d$fit_acceptable %in% TRUE]))
    weights <- if (is.data.frame(w) && "stacking_weight" %in% names(w)) as.numeric(w$stacking_weight) else numeric()
    weights_ok <- length(weights) == length(eligible) && all(is.finite(weights)) && all(weights >= -1e-8) && abs(sum(weights) - 1) < 1e-5
    if (!draws_ok) add_issue(id, zone, "Invalid posterior dimensions or non-finite draws")
    if (!grid_ok) add_issue(id, zone, "Incorrect nitrogen prediction grid")
    if (!models_ok) add_issue(id, zone, "Candidate-model set invalid")
    if (!eligible_ok) add_issue(id, zone, "Eligible models inconsistent with diagnostics")
    if (!weights_ok) add_issue(id, zone, "Invalid stacking weights")
    if (is.na(accepted) || accepted < 2L) add_issue(id, zone, "Fewer than two acceptable models")
    if (models_ok) {
      pass <- d[d$fit_acceptable %in% TRUE, , drop = FALSE]
      if (nrow(pass) && (any(!is.finite(pass$maximum_rhat)) || any(pass$maximum_rhat > 1.01 + 1e-8) ||
                         any(!is.finite(pass$minimum_bulk_ess)) || any(pass$minimum_bulk_ess < 400) ||
                         any(!is.finite(pass$minimum_tail_ess)) || any(pass$minimum_tail_ess < 400) ||
                         any(pass$n_divergent != 0) || any(pass$n_treedepth_hits != 0)))
        add_issue(id, zone, "Accepted model violates convergence/sampler thresholds")
      d$experimental_dataset_id <- id
      d$zone <- zone
      all_candidates[[idx]] <- d
    }
    max_k <- if (is.data.frame(l) && "maximum_pareto_k" %in% names(l) && nrow(l)) max(l$maximum_pareto_k, na.rm = TRUE) else NA_real_
    if (!is.finite(max_k)) max_k <- NA_real_
    loo_status <- as.character(safe_scalar(v, "loo_reliability_status", "Unknown"))
    if (is.data.frame(l)) { l$experimental_dataset_id <- id; l$zone <- zone; all_loo[[idx]] <- l }
    all_rows[[idx]] <- data.frame(
      experimental_dataset_id = id, zone = zone,
      ml_environment_id = as.character(x$ml_environment_id),
      n_accepted = accepted, n_excluded = if (models_ok) 4L - accepted else NA_integer_,
      maximum_pareto_k = max_k, loo_status = loo_status,
      posterior_valid = draws_ok, grid_valid = grid_ok,
      eligible_consistent = eligible_ok, weights_valid = weights_ok,
      eonr_grid_check_pass = as.logical(safe_scalar(v, "grid_eonr_check_pass", NA)),
      stringsAsFactors = FALSE)
  }
  rm(x)
  if (i %% 100L == 0L) cat("Audited", i, "of", length(ids), "datasets\n")
}
combine <- function(x) { x <- Filter(Negate(is.null), x); if (length(x)) do.call(rbind, x) else data.frame() }
zones <- combine(all_rows)
candidates <- combine(all_candidates)
loo <- combine(all_loo)
if (nrow(zones) != 2400L) issues <- c(issues, paste("Expected 2400 zone rows; found", nrow(zones)))
if (nrow(candidates) != 9600L) issues <- c(issues, paste("Expected 9600 candidate rows; found", nrow(candidates)))
if (length(unique(envs$ml_environment_id)) != 200L || sum(envs$eonr_gap == 0, na.rm = TRUE) != 20L)
  issues <- c(issues, "Biological environment count or exact-null count differs from 200/20")
if (nrow(zones)) {
  tab <- table(zones$ml_environment_id)
  if (length(tab) != 200L || any(tab != 12L)) issues <- c(issues, "Not all environments have 6 datasets x 2 zones")
  if (any(!zones$eonr_grid_check_pass %in% TRUE)) issues <- c(issues, "One or more zone grid-EONR validations did not pass or were missing")
}
# Only audit outputs are created. Original checkpoints, manifest and input are untouched.
dir.create(audit_dir, recursive = TRUE, showWarnings = FALSE)
write.csv(zones, file.path(audit_dir, "zone_quality_summary.csv"), row.names = FALSE)
write.csv(candidates, file.path(audit_dir, "candidate_model_diagnostics.csv"), row.names = FALSE)
write.csv(loo, file.path(audit_dir, "loo_model_diagnostics.csv"), row.names = FALSE)
writeLines(if (length(issues)) issues else "No structural or configured convergence-threshold violations detected.", file.path(audit_dir, "audit_issues.txt"))
status_table <- if (nrow(zones)) capture.output(print(table(zones$loo_status, useNA = "ifany"))) else "No zones read"
accepted_table <- if (nrow(zones)) capture.output(print(table(zones$n_accepted, useNA = "ifany"))) else "No zones read"
report <- c(
  "MODULE 04 — FULL PRODUCTION BAYESIAN QUALITY AUDIT",
  paste("Audit date:", Sys.time()),
  paste("Completed datasets in manifest:", sum(manifest$status == "completed")),
  paste("Checkpoints inspected:", length(ids)),
  paste("Zone records:", nrow(zones), "(expected 2400)"),
  paste("Candidate model records:", nrow(candidates), "(expected 9600)"),
  paste("Acceptable candidate fits:", if (nrow(candidates)) sum(candidates$fit_acceptable %in% TRUE) else 0),
  paste("Excluded candidate fits:", if (nrow(candidates)) sum(candidates$fit_acceptable %in% FALSE) else 0),
  paste("Zones with <2 accepted models:", if (nrow(zones)) sum(zones$n_accepted < 2, na.rm = TRUE) else NA),
  paste("Invalid posterior matrices:", if (nrow(zones)) sum(!zones$posterior_valid) else NA),
  paste("Invalid stacking weights:", if (nrow(zones)) sum(!zones$weights_valid) else NA),
  paste("Grid EONR checks not TRUE:", if (nrow(zones)) sum(!zones$eonr_grid_check_pass %in% TRUE) else NA),
  paste("Biological environments:", nrow(envs)),
  paste("Exact-null biological environments:", sum(envs$eonr_gap == 0, na.rm = TRUE)),
  "", "Accepted models per zone:", accepted_table,
  "", "LOO reliability classification:", status_table,
  "", paste("Zones with max Pareto-k > 0.7:", if (nrow(zones)) sum(zones$maximum_pareto_k > 0.7, na.rm = TRUE) else NA),
  paste("Zones with max Pareto-k > 1:", if (nrow(zones)) sum(zones$maximum_pareto_k > 1, na.rm = TRUE) else NA),
  "", paste("Audit issues:", length(issues)),
  if (length(issues)) head(issues, 40L) else "None detected by implemented checks.",
  "", "Interpretation: LOO caution/problematic zones require scientific review even when structural checks pass."
)
writeLines(report, file.path(audit_dir, "production_quality_report.txt"))
cat(paste(report, collapse = "\n"), "\n")
cat("\nSaved audit files to:", audit_dir, "\n")
