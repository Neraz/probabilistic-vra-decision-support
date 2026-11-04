# ============================================================
# 00_bayesian_config.R
#
# GLOBAL CONFIGURATION FOR BAYESIAN VRA ANALYSIS
#
# FINAL PRODUCTION SPECIFICATION
#
# Purpose:
#   - define the Bayesian analysis specification;
#   - inherit experimental and economic assumptions from the
#     completed VRA simulation framework;
#   - define candidate response models and prior distributions;
#   - define Stan sampling and diagnostic requirements;
#   - define posterior model weighting;
#   - define Bayesian economic-decision settings;
#   - define reproducible production directories and seeds.
#
# This file contains configuration only.
# It does NOT fit any Bayesian models.
#
# Bayesian workflow:
#
#   posterior candidate-model fitting
#       -> PSIS-LOO predictive evaluation
#       -> stacking weights
#       -> posterior model averaging
#       -> posterior VRA economic uncertainty
#       -> probabilistic VRA decision
#
# The Bayesian analysis uses the same:
#
#   - simulated datasets;
#   - N-rate design;
#   - economic assumptions;
#   - VRA costs;
#   - MERB values;
#
# as the bootstrap/frequentist simulation framework.
# ============================================================


# ------------------------------------------------------------
# 1. Required parent-simulation configuration
# ------------------------------------------------------------

required_parent_objects <- c(
  "project_dir",
  "output_dir",
  "master_seed",
  "reference_eonr",
  "baseline_yield",
  "crop_price",
  "nitrogen_price",
  "nitrogen_price_values",
  "decision_probability_threshold",
  "nitrogen_rates",
  "optimization_bounds",
  "eonr_gap_range",
  "quadratic_coefficient_range",
  "residual_sd_range",
  "replicates_per_rate_values",
  "simulation_repetitions",
  "vra_cost_values",
  "merb_values"
)


missing_parent_objects <-
  required_parent_objects[
    !vapply(
      required_parent_objects,
      exists,
      logical(1),
      inherits = TRUE
    )
  ]


if (
  length(
    missing_parent_objects
  ) > 0
) {

  stop(
    paste0(
      "The following required parent-simulation objects ",
      "are missing:\n",
      paste(
        missing_parent_objects,
        collapse = ", "
      ),
      "\n\nSource 00_config.R before sourcing ",
      "Bayesian/00_bayesian_config.R."
    )
  )
}


# ------------------------------------------------------------
# 2. Bayesian project directories
# ------------------------------------------------------------

bayesian_directory <-
  file.path(
    project_dir,
    "Bayesian"
  )


bayesian_stan_directory <-
  file.path(
    bayesian_directory,
    "Stan"
  )

bayesian_output_directory <-
  file.path(
    output_dir,
    "Bayesian_Final_Corrected"
  )


bayesian_fit_directory <-
  file.path(
    bayesian_output_directory,
    "Fits"
  )


bayesian_results_directory <-
  file.path(
    bayesian_output_directory,
    "Results"
  )


bayesian_diagnostics_directory <-
  file.path(
    bayesian_output_directory,
    "Diagnostics"
  )


bayesian_checkpoint_directory <-
  file.path(
    bayesian_output_directory,
    "Checkpoints"
  )


# The source directories must already exist; do not create empty
# Bayesian/Stan folders that could conceal an incorrect project path.
if (!dir.exists(bayesian_directory) ||
    !dir.exists(bayesian_stan_directory)) {
  stop("Bayesian source directory or Stan directory is missing.")
}

bayesian_directories <-
  c(
    bayesian_output_directory,
    bayesian_fit_directory,
    bayesian_results_directory,
    bayesian_diagnostics_directory,
    bayesian_checkpoint_directory
  )


invisible(
  lapply(
    bayesian_directories,
    dir.create,
    recursive = TRUE,
    showWarnings = FALSE
  )
)


# ------------------------------------------------------------
# 3. Bayesian reproducibility
# ------------------------------------------------------------

bayesian_master_seed <-
  as.integer(
    master_seed +
      100000L
  )


# Candidate-model-specific deterministic offsets.
bayesian_model_seed_offsets <-
  c(
    quadratic = 1000L,
    quadratic_plateau = 2000L,
    linear_plateau = 3000L,
    mitscherlich = 4000L
  )


# ------------------------------------------------------------
# 4. Candidate Bayesian response models
# ------------------------------------------------------------

bayesian_candidate_models <-
  c(
    "quadratic",
    "quadratic_plateau",
    "linear_plateau",
    "mitscherlich"
  )


bayesian_model_labels <-
  c(
    quadratic = "Quadratic",
    quadratic_plateau = "Quadratic plateau",
    linear_plateau = "Linear plateau",
    mitscherlich = "Mitscherlich"
  )


# ------------------------------------------------------------
# 5. Bayesian response distribution
# ------------------------------------------------------------

# Corresponds to the Gaussian residual structure used in the
# simulation-generating process.

bayesian_response_distribution <-
  "gaussian"


# ------------------------------------------------------------
# 6. Prior philosophy
# ------------------------------------------------------------

# Priors are weakly informative and agronomically constrained.
#
# The simulation-generating parameter ranges are used only to
# ensure that the prior distributions comfortably cover the
# simulated biological space.
#
# Environment-specific true parameter values are never used
# when fitting the Bayesian models.


# ------------------------------------------------------------
# 7. Common residual-SD prior
# ------------------------------------------------------------

# sigma ~ Half-Normal(0, 1.5)
#
# Simulated residual SD:
#
#   0.25 to 1.00 t/ha

prior_sigma_scale <-
  1.5


# ------------------------------------------------------------
# 8. Quadratic-model priors
# ------------------------------------------------------------

# Response:
#
#   Y(N) = Y0 + b*N + c*N^2
#
# with
#
#   b = nitrogen_price / crop_price - 2*c*E
#
# where E is the economically optimal N rate.

prior_quadratic_y0_mean <-
  baseline_yield

prior_quadratic_y0_sd <-
  2.0


prior_quadratic_eonr_lower <-
  optimization_bounds[1]

prior_quadratic_eonr_upper <-
  optimization_bounds[2]


# Deliberately broader than the simulation-generating range.

prior_quadratic_curvature_lower <-
  -0.00030

prior_quadratic_curvature_upper <-
  -0.00001


# ------------------------------------------------------------
# 9. Quadratic-plateau priors
# ------------------------------------------------------------

# Response (equivalent plateau form):
#
#   Y(N) = YP + c * [min(N, NP) - NP]^2
#
# IMPORTANT: the current quadratic-plateau Stan model is fitted using
# baseline yield, reference-price EONR and curvature, as in the
# quadratic model. The plateau yield and location are derived from
# those parameters; they are NOT independently assigned the legacy
# plateau priors below. The names below remain for compatibility
# with scripts that may inspect this configuration. Do not use them
# as evidence that Stan directly places priors on YP or NP.

prior_qp_plateau_yield_mean <-
  13.0

prior_qp_plateau_yield_sd <-
  4.0


prior_qp_plateau_n_lower <-
  optimization_bounds[1]

prior_qp_plateau_n_upper <-
  optimization_bounds[2]


prior_qp_curvature_lower <-
  -0.00030

prior_qp_curvature_upper <-
  -0.00001


# ------------------------------------------------------------
# 10. Linear-plateau priors
# ------------------------------------------------------------

# Response:
#
#   Y(N) =
#     intercept +
#     slope * min(N, NP)

prior_lp_intercept_mean <-
  baseline_yield

prior_lp_intercept_sd <-
  2.0


# slope ~ Half-Normal(0, 0.05)

prior_lp_slope_scale <-
  0.05


prior_lp_plateau_n_lower <-
  optimization_bounds[1]

prior_lp_plateau_n_upper <-
  optimization_bounds[2]


# ------------------------------------------------------------
# 11. Mitscherlich priors
# ------------------------------------------------------------

# Response:
#
#   Y(N) =
#     Ymax -
#     A * exp(-k*N)

prior_mitscherlich_ymax_mean <-
  14.0

prior_mitscherlich_ymax_sd <-
  4.0


prior_mitscherlich_amplitude_scale <-
  6.0


# log(k) ~ Normal(log(0.01), 1)

prior_mitscherlich_log_k_mean <-
  log(
    0.01
  )

prior_mitscherlich_log_k_sd <-
  1.0


# ------------------------------------------------------------
# 12. Stan production sampling configuration
# ------------------------------------------------------------

stan_chains <-
  4L

stan_parallel_chains <-
  4L


stan_warmup <-
  1000L

stan_sampling <-
  1000L


stan_total_iterations <-
  stan_warmup +
  stan_sampling


stan_adapt_delta <-
  0.95


# Adaptive production retry settings.
#
# Fits that do not satisfy the predefined convergence and
# sampler diagnostic requirements are automatically refitted
# using stronger sampling settings before being classified as
# production failures.

stan_retry_adapt_delta <-
  0.99


stan_retry_sampling <-
  2000L


# A documented schedule for future candidate-level retries.
# The production runner must pass these values explicitly to the
# fitting functions; it must not change global settings with <<-.
# The original scientific sampling settings are unchanged.
stan_sampling_attempts <- list(
  list(label = "initial", adapt_delta = 0.95,
       warmup = 1000L, sampling = 1000L),
  list(label = "higher_adapt_delta", adapt_delta = 0.99,
       warmup = 1000L, sampling = 1000L),
  list(label = "longer_sampling", adapt_delta = 0.99,
       warmup = 1000L, sampling = 2000L)
)

# Maximum additional dataset-level attempts after a failed attempt.
# This is a policy setting; Module 06 must implement and log retries.
bayesian_max_dataset_retries <- 2L

# Invalid checkpoints should never be silently accepted. The revised
# runner will quarantine them before retrying, retaining an audit trail.
bayesian_quarantine_invalid_checkpoints <- TRUE
# Every completed checkpoint must match the scientific configuration,
# source files and simulation inputs used by the fresh production run.
bayesian_require_checkpoint_fingerprint <- TRUE


stan_max_treedepth <-
  12L


expected_posterior_draws <-
  stan_chains *
  stan_sampling

# ------------------------------------------------------------
# 13. Bayesian convergence requirements
# ------------------------------------------------------------

maximum_acceptable_rhat <-
  1.01


minimum_bulk_ess <-
  400


minimum_tail_ess <-
  400


maximum_acceptable_divergences <-
  0L


maximum_acceptable_treedepth_hits <-
  0L


# ------------------------------------------------------------
# 14. Posterior interval specification
# ------------------------------------------------------------

posterior_interval_level <-
  0.95


posterior_interval_alpha <-
  1 -
  posterior_interval_level


# ------------------------------------------------------------
# 15. Posterior prediction and optimization grid
# ------------------------------------------------------------

bayesian_prediction_n_grid <-
  seq(
    optimization_bounds[1],
    optimization_bounds[2],
    by = 1
  )


# ------------------------------------------------------------
# 16. Bayesian economic-decision specification
# ------------------------------------------------------------

# Posterior decision quantity:
#
#   P(
#     gross VRA benefit
#       - VRA implementation cost
#       > MERB
#     | data
#   )
#
# Primary production decision:
#
#   recommend VRA when posterior probability >= 0.80
#
# The threshold is inherited directly from the parent
# simulation configuration.

bayesian_decision_probability_threshold <-
  decision_probability_threshold


bayesian_vra_cost_values <-
  vra_cost_values


bayesian_merb_values <-
  merb_values


bayesian_nitrogen_price_values <-
  nitrogen_price_values


# Include nitrogen price as an explicit economic dimension.
# Crop-response models are fitted once per dataset; economic
# optimization is repeated for each nitrogen price.
bayesian_economic_grid <-
  expand.grid(

    nitrogen_price =
      bayesian_nitrogen_price_values,

    vra_extra_cost =
      bayesian_vra_cost_values,

    merb =
      bayesian_merb_values,

    KEEP.OUT.ATTRS =
      FALSE,

    stringsAsFactors =
      FALSE
  )


expected_bayesian_economic_decision_points <-
  nrow(
    bayesian_economic_grid
  )


# ------------------------------------------------------------
# 17. Evidential-threshold sensitivity
# ------------------------------------------------------------

# Primary inference remains based on 0.80.
#
# The wider range is retained only for evaluating the trade-off
# between false adoption and missed profitable opportunities.

bayesian_probability_threshold_values <-
  sort(
    unique(
      c(
        seq(
          0.05,
          0.95,
          by = 0.05
        ),
        bayesian_decision_probability_threshold
      )
    )
  )


# ------------------------------------------------------------
# 18. Bayesian model weighting
# ------------------------------------------------------------

# Primary predictive model-combination strategy:
#
#   PSIS-LOO
#     +
#   predictive stacking.

bayesian_model_weighting_method <-
  "loo_stacking"


# Minimum number of diagnostically acceptable candidate models
# required within each management zone for posterior model
# averaging to proceed.
#
# All four candidate models are always attempted. Models that
# remain diagnostically unacceptable after the predefined
# production retry protocol are excluded from model averaging
# for that dataset-zone combination.

minimum_acceptable_models_for_averaging <-
  2L


bayesian_require_loo_diagnostics <-
  TRUE

# Pareto-k interpretation.

loo_pareto_k_good <-
  0.50

loo_pareto_k_ok <-
  0.70

loo_pareto_k_bad <-
  1.00


# ------------------------------------------------------------
# 19. Production-analysis controls
# ------------------------------------------------------------

# Controls execution of the complete Bayesian production analysis
# across all simulated experimental datasets.
#
# Dataset-level checkpointing supports resumption of interrupted runs.

run_full_bayesian_production <- TRUE


# Dataset-level Module 6 checkpoints provide restart/resume
# support. Existing completed production datasets are normally
# not overwritten.

overwrite_existing_bayesian_fits <-
  FALSE


# Full CmdStan fit objects are not retained during the
# 900-dataset production run.
#
# Module 6 retains compact dataset-level results including:
#
#   - fit diagnostics;
#   - LOO diagnostics;
#   - stacking weights;
#   - EONR summaries;
#   - economic recovery;
#   - production decisions;
#   - threshold performance.
#
# If a run is interrupted while one dataset is being fitted,
# only that current dataset needs to be rerun.

save_individual_bayesian_fits <-
  FALSE


# ------------------------------------------------------------
# 20. Prior-sensitivity analysis
# ------------------------------------------------------------

# Prior sensitivity is not part of the primary 900-dataset
# production run.
#
# It may be conducted separately after the primary results
# have been obtained.

run_prior_sensitivity <-
  FALSE


prior_sensitivity_scale_multiplier <-
  2.0


# ------------------------------------------------------------
# 21. Reproducibility and provenance helpers
# ------------------------------------------------------------

# A scientific snapshot records the assumptions that determine results.
# Directory locations and execution timestamps are intentionally excluded
# from the scientific fingerprint, allowing a run to be resumed elsewhere.
# The runner should save this snapshot and its fingerprint with the
# production metadata and associate it with every completed checkpoint.
create_bayesian_scientific_snapshot <- function() {
  list(
    master_seed = bayesian_master_seed,
    model_seed_offsets = bayesian_model_seed_offsets,
    candidate_models = bayesian_candidate_models,
    response_distribution = bayesian_response_distribution,
    prior_parameters = list(
      sigma_scale = prior_sigma_scale,
      quadratic_y0_mean = prior_quadratic_y0_mean,
      quadratic_y0_sd = prior_quadratic_y0_sd,
      quadratic_eonr_bounds = c(prior_quadratic_eonr_lower,
                                prior_quadratic_eonr_upper),
      quadratic_curvature_bounds = c(prior_quadratic_curvature_lower,
                                     prior_quadratic_curvature_upper),
      qp_legacy_plateau_yield = c(prior_qp_plateau_yield_mean,
                                  prior_qp_plateau_yield_sd),
      qp_legacy_plateau_bounds = c(prior_qp_plateau_n_lower,
                                   prior_qp_plateau_n_upper),
      qp_curvature_bounds = c(prior_qp_curvature_lower,
                              prior_qp_curvature_upper),
      lp_intercept = c(prior_lp_intercept_mean, prior_lp_intercept_sd),
      lp_slope_scale = prior_lp_slope_scale,
      lp_plateau_bounds = c(prior_lp_plateau_n_lower,
                            prior_lp_plateau_n_upper),
      mitscherlich_ymax = c(prior_mitscherlich_ymax_mean,
                            prior_mitscherlich_ymax_sd),
      mitscherlich_amplitude_scale = prior_mitscherlich_amplitude_scale,
      mitscherlich_log_k = c(prior_mitscherlich_log_k_mean,
                             prior_mitscherlich_log_k_sd)
    ),
    sampling = list(chains = stan_chains,
                    warmup = stan_warmup, sampling = stan_sampling,
                    adapt_delta = stan_adapt_delta,
                    max_treedepth = stan_max_treedepth,
                    attempts = stan_sampling_attempts),
    convergence = c(max_rhat = maximum_acceptable_rhat,
                    min_bulk_ess = minimum_bulk_ess,
                    min_tail_ess = minimum_tail_ess,
                    max_divergences = maximum_acceptable_divergences,
                    max_treedepth_hits = maximum_acceptable_treedepth_hits),
    design = list(nitrogen_rates = nitrogen_rates,
                  optimization_bounds = optimization_bounds,
                  prediction_n_grid = bayesian_prediction_n_grid,
                  reference_eonr = reference_eonr,
                  baseline_yield = baseline_yield,
                  crop_price = crop_price,
                  reference_nitrogen_price = nitrogen_price,
                  nitrogen_prices = bayesian_nitrogen_price_values,
                  vra_costs = bayesian_vra_cost_values,
                  merb = bayesian_merb_values,
                  decision_threshold = bayesian_decision_probability_threshold,
                  sensitivity_thresholds = bayesian_probability_threshold_values,
                  simulation_repetitions = simulation_repetitions,
                  replicates_per_rate = replicates_per_rate_values,
                  eonr_gap_range = eonr_gap_range,
                  curvature_range = quadratic_coefficient_range,
                  residual_sd_range = residual_sd_range),
    averaging = list(method = bayesian_model_weighting_method,
                     minimum_models = minimum_acceptable_models_for_averaging,
                     require_loo = bayesian_require_loo_diagnostics,
                     pareto_k = c(loo_pareto_k_good, loo_pareto_k_ok,
                                  loo_pareto_k_bad))
  )
}

# Base-R fingerprinting avoids introducing another package dependency.
# Source hashes protect against mixing checkpoints created by different
# versions of the R and Stan code. The input-data hash must be supplied
# by the runner when the simulation data file is known.
create_bayesian_run_provenance <- function(input_files = character()) {
  source_files <- c(
    file.path(project_dir, "Simulations", "00_config.R"),
    file.path(bayesian_directory, c(
      "00_bayesian_config.R", "01_bayesian_helpers.R",
      "02_fit_candidate_models.R", "03_model_averaging.R",
      "04_bayesian_economic_analysis.R",
      "05_bayesian_decision_performance.R",
      "06_bayesian_production_runner.R",
      "07_run_full_bayesian_production.R")),
    file.path(bayesian_stan_directory, paste0(bayesian_candidate_models, ".stan")),
    input_files
  )
  missing_files <- source_files[!file.exists(source_files)]
  if (length(missing_files)) {
    stop("Cannot fingerprint missing files: ", paste(missing_files, collapse = ", "))
  }
  source_hashes <- unname(tools::md5sum(source_files))
  # Stable labels (rather than absolute paths) keep the fingerprint
  # identical when the same project is moved to another computer.
  names(source_hashes) <- c(
    "parent/00_config.R",
    paste0("Bayesian/", c(
      "00_bayesian_config.R", "01_bayesian_helpers.R",
      "02_fit_candidate_models.R", "03_model_averaging.R",
      "04_bayesian_economic_analysis.R",
      "05_bayesian_decision_performance.R",
      "06_bayesian_production_runner.R",
      "07_run_full_bayesian_production.R")),
    paste0("Bayesian/Stan/", bayesian_candidate_models, ".stan"),
    if (length(input_files) > 0L) {
      paste0("input/", seq_along(input_files), "/", basename(input_files))
    } else {
      character(0)
    }
  )
  payload <- list(scientific_config = create_bayesian_scientific_snapshot(),
                  file_hashes = source_hashes)
  temporary_file <- tempfile("bayesian_fingerprint_", fileext = ".rds")
  on.exit(unlink(temporary_file), add = TRUE)
  saveRDS(payload, temporary_file, version = 3)
  list(fingerprint = unname(tools::md5sum(temporary_file)),
       scientific_config = payload$scientific_config,
       file_hashes = source_hashes,
       r_version = R.version.string)
}


# ------------------------------------------------------------
# 22. Configuration validation
# ------------------------------------------------------------

stopifnot(

  length(
    bayesian_candidate_models
  ) == 4L,

  all(
    bayesian_candidate_models %in%
      names(
        bayesian_model_labels
      )
  ),

  minimum_acceptable_models_for_averaging >=
    2L,

  minimum_acceptable_models_for_averaging <=
    length(
      bayesian_candidate_models
    ),

  prior_sigma_scale >
    0,

  prior_quadratic_y0_sd >
    0,

  prior_quadratic_eonr_lower >=
    0,

  prior_quadratic_eonr_upper >
    prior_quadratic_eonr_lower,

  prior_quadratic_curvature_lower <
    0,

  prior_quadratic_curvature_upper <
    0,

  prior_quadratic_curvature_lower <
    prior_quadratic_curvature_upper,

  prior_qp_plateau_yield_sd >
    0,

  prior_qp_plateau_n_lower >=
    0,

  prior_qp_plateau_n_upper >
    prior_qp_plateau_n_lower,

  prior_qp_curvature_lower <
    0,

  prior_qp_curvature_upper <
    0,

  prior_qp_curvature_lower <
    prior_qp_curvature_upper,

  prior_lp_intercept_sd >
    0,

  prior_lp_slope_scale >
    0,

  prior_lp_plateau_n_lower >=
    0,

  prior_lp_plateau_n_upper >
    prior_lp_plateau_n_lower,

  prior_mitscherlich_ymax_sd >
    0,

  prior_mitscherlich_amplitude_scale >
    0,

  prior_mitscherlich_log_k_sd >
    0,

  stan_chains >=
    2L,

  stan_parallel_chains >=
    1L,

  stan_parallel_chains <=
    stan_chains,

  stan_warmup >=
    1L,

  stan_sampling >=
    1L,

  stan_adapt_delta >
    0,

  stan_adapt_delta <
    1,

  stan_retry_adapt_delta >
    stan_adapt_delta,

  stan_retry_adapt_delta <
    1,

  stan_retry_sampling >=
    stan_sampling,

  stan_max_treedepth >=
    10L,

  maximum_acceptable_rhat >=
    1,

  minimum_bulk_ess >
    0,

  minimum_tail_ess >
    0,

  maximum_acceptable_divergences >=
    0,

  maximum_acceptable_treedepth_hits >=
    0,

  posterior_interval_level >
    0,

  posterior_interval_level <
    1,

  bayesian_decision_probability_threshold >
    0,

  bayesian_decision_probability_threshold <=
    1,

  all(
    bayesian_probability_threshold_values >
      0
  ),

  all(
    bayesian_probability_threshold_values <=
      1
  ),

  bayesian_decision_probability_threshold %in%
    bayesian_probability_threshold_values,

  length(bayesian_nitrogen_price_values) == 10L,

  all(is.finite(bayesian_nitrogen_price_values)),

  nitrogen_price %in% bayesian_nitrogen_price_values,

  expected_bayesian_economic_decision_points ==
    length(bayesian_nitrogen_price_values) *
    length(
      bayesian_vra_cost_values
    ) *
    length(
      bayesian_merb_values
    ),

  prior_sensitivity_scale_multiplier >
    1,

  is.finite(bayesian_master_seed),
  bayesian_master_seed > 0L,
  length(bayesian_prediction_n_grid) >= 2L,
  all(is.finite(bayesian_prediction_n_grid)),
  all(diff(bayesian_prediction_n_grid) > 0),
  length(bayesian_vra_cost_values) == 31L,
  length(bayesian_merb_values) == 51L,
  all(is.finite(bayesian_vra_cost_values)),
  all(is.finite(bayesian_merb_values)),
  all(is.finite(bayesian_nitrogen_price_values)),
  !anyDuplicated(bayesian_nitrogen_price_values),
  !anyDuplicated(bayesian_vra_cost_values),
  !anyDuplicated(bayesian_merb_values),
  !anyDuplicated(bayesian_probability_threshold_values),
  length(stan_sampling_attempts) >= 1L,
  all(vapply(stan_sampling_attempts, function(a) {
    is.list(a) && is.character(a$label) && length(a$label) == 1L &&
      is.finite(a$adapt_delta) && a$adapt_delta > 0 && a$adapt_delta < 1 &&
      is.finite(a$warmup) && a$warmup >= 1 &&
      is.finite(a$sampling) && a$sampling >= 1
  }, logical(1))),
  bayesian_max_dataset_retries >= 0L,
  length(bayesian_max_dataset_retries) == 1L,
  is.finite(bayesian_max_dataset_retries),
  length(crop_price) == 1L,
  is.finite(crop_price),
  crop_price > 0,
  length(nitrogen_price) == 1L,
  is.finite(nitrogen_price),
  nitrogen_price > 0,
  all(bayesian_nitrogen_price_values > 0),
  all(bayesian_vra_cost_values >= 0),
  all(bayesian_merb_values >= 0),
  length(optimization_bounds) == 2L,
  all(is.finite(optimization_bounds)),
  optimization_bounds[1] >= 0,
  optimization_bounds[2] > optimization_bounds[1],
  isTRUE(bayesian_require_checkpoint_fingerprint),
  is.logical(bayesian_quarantine_invalid_checkpoints),
  length(bayesian_quarantine_invalid_checkpoints) == 1L,
  !is.na(bayesian_quarantine_invalid_checkpoints)
)


# ------------------------------------------------------------
# 23. Production configuration summary
# ------------------------------------------------------------

bayesian_configuration_summary <-
  list(

    analysis =
      list(

        candidate_models =
          bayesian_candidate_models,

        model_weighting =
          bayesian_model_weighting_method,

        minimum_acceptable_models_for_averaging =
          minimum_acceptable_models_for_averaging,

        posterior_interval =
          posterior_interval_level,    

        primary_decision_probability_threshold =
          bayesian_decision_probability_threshold,

        threshold_sensitivity_values =
          bayesian_probability_threshold_values
      ),

    sampling =
      list(

        chains =
          stan_chains,

        parallel_chains =
          stan_parallel_chains,

        warmup =
          stan_warmup,

        sampling =
          stan_sampling,

        expected_posterior_draws =
          expected_posterior_draws,

        adapt_delta =
          stan_adapt_delta,

        retry_adapt_delta =
          stan_retry_adapt_delta,

        retry_sampling =
          stan_retry_sampling,

        max_treedepth =
          stan_max_treedepth
      ),      

    diagnostics =
      list(

        maximum_rhat =
          maximum_acceptable_rhat,

        minimum_bulk_ess =
          minimum_bulk_ess,

        minimum_tail_ess =
          minimum_tail_ess,

        maximum_divergences =
          maximum_acceptable_divergences,

        maximum_treedepth_hits =
          maximum_acceptable_treedepth_hits,

        pareto_k_reliable =
          loo_pareto_k_ok,

        pareto_k_problematic =
          loo_pareto_k_bad
      ),

    economic_design =
      list(

        n_nitrogen_price_values =
          length(bayesian_nitrogen_price_values),

        n_vra_cost_values =
          length(
            bayesian_vra_cost_values
          ),

        n_merb_values =
          length(
            bayesian_merb_values
          ),

        economic_decision_points =
          expected_bayesian_economic_decision_points
      ),

    production =
      list(

        output_directory = bayesian_output_directory,
        max_dataset_retries = bayesian_max_dataset_retries,
        quarantine_invalid_checkpoints = bayesian_quarantine_invalid_checkpoints,
        require_checkpoint_fingerprint = bayesian_require_checkpoint_fingerprint,

        full_production_enabled =
          run_full_bayesian_production,

        save_individual_fits =
          save_individual_bayesian_fits,

        overwrite_existing =
          overwrite_existing_bayesian_fits
      )
  )


# ------------------------------------------------------------
# 24. Completion message
# ------------------------------------------------------------

cat(
  "\n============================================================\n"
)

cat(
  "Bayesian production configuration loaded successfully.\n"
)

cat(
  "============================================================\n"
)

cat(
  "Candidate models:",
  paste(
    bayesian_model_labels[
      bayesian_candidate_models
    ],
    collapse = ", "
  ),
  "\n"
)

cat(
  "Stan chains:",
  stan_chains,
  "\n"
)

cat(
  "Warmup iterations per chain:",
  stan_warmup,
  "\n"
)

cat(
  "Sampling iterations per chain:",
  stan_sampling,
  "\n"
)

cat(
  "Posterior draws per fitted model:",
  expected_posterior_draws,
  "\n"
)

cat(
  "Primary decision probability threshold:",
  bayesian_decision_probability_threshold,
  "\n"
)

cat(
  "Threshold-sensitivity values:",
  length(
    bayesian_probability_threshold_values
  ),
  "\n"
)

cat(
  "Nitrogen-price scenarios:",
  length(bayesian_nitrogen_price_values),
  "\n"
)

cat(
  "Economic decision points per dataset:",
  expected_bayesian_economic_decision_points,
  "\n"
)

cat(
  "Save individual CmdStan fits:",
  save_individual_bayesian_fits,
  "\n"
)

cat(
  "Full Bayesian production enabled:",
  run_full_bayesian_production,
  "\n"
)

cat(
  "Bayesian output directory:",
  bayesian_output_directory,
  "\n"
)

cat(
  "============================================================\n\n"
)