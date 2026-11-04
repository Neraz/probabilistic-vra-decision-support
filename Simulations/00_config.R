# ============================================================
# 00_config.R
#
# GLOBAL CONFIGURATION FOR VRA SIMULATION FRAMEWORK
# ============================================================
#
# This file defines the scientific and computational parameters
# used throughout the simulation framework. File-system paths,
# directory creation, runtime logging, and other execution-specific
# settings are handled by the main workflow runner.
# ============================================================


# ------------------------------------------------------------
# 1. Reproducibility
# ------------------------------------------------------------

# Master seed used to derive deterministic seeds throughout the
# simulation and resampling workflow.
master_seed <- 2026L


# ------------------------------------------------------------
# 2. General crop-response assumptions
# ------------------------------------------------------------

# Reference economically optimal N rate used to parameterize
# simulated crop-response functions under the reference crop
# and nitrogen prices, kg N/ha.
reference_eonr <- 150

# Baseline yield intercept used in simulated crop-response
# functions, t/ha.
baseline_yield <- 8.0


# ------------------------------------------------------------
# 3. Economic assumptions
# ------------------------------------------------------------

# Reference crop price, Euro per tonne of crop yield.
crop_price <- 180

# Reference mineral-N price, Euro per kg N.
nitrogen_price <- 1.25

# Mineral-N price scenarios used for economic sensitivity analysis,
# Euro per kg N.
nitrogen_price_values <- seq(
  0.75,
  3.00,
  by = 0.25
)

# Evidence threshold for recommending VRA.
# VRA is recommended when the estimated probability that its net
# economic benefit exceeds the minimum economically relevant
# benefit (MERB) is at least this value.
decision_probability_threshold <- 0.80


# ------------------------------------------------------------
# 4. Experimental nitrogen design
# ------------------------------------------------------------

# Experimental N treatments, kg N/ha.
nitrogen_rates <- c(
  0,
  50,
  100,
  150,
  200,
  250
)

# Bounds used when optimizing fitted crop-response functions.
# The upper bound allows estimated economic optima to occur
# moderately beyond the highest experimental N treatment.
optimization_bounds <- c(
  0,
  300
)


# ------------------------------------------------------------
# 5. Continuous biological environment ranges
# ------------------------------------------------------------

# Difference between zone-specific economically optimal N rates
# under the reference crop and nitrogen prices, kg N/ha.
# Zero is represented separately by the null environments.
eonr_gap_range <- c(
  10,
  110
)

# Quadratic yield-response coefficient.
# More negative values imply stronger response curvature.
quadratic_coefficient_range <- c(
  -0.00020,
  -0.00005
)

# Residual standard deviation of simulated crop yield, t/ha.
residual_sd_range <- c(
  0.25,
  1.00
)


# ------------------------------------------------------------
# 6. Environment sampling
# ------------------------------------------------------------

# Biological environments with heterogeneous zone-specific
# crop N responses.
n_main_environments <- 20L

# Null environments with no true between-zone difference in crop
# N response.
n_null_environments <- 10L


# ------------------------------------------------------------
# 7. Experimental design
# ------------------------------------------------------------

# Number of observations per N treatment and management zone.
replicates_per_rate_values <- 3:8

# Independently simulated experiments for each combination of
# biological environment and replication level.
simulation_repetitions <- 5L


# ------------------------------------------------------------
# 8. Economic decision space
# ------------------------------------------------------------

# Incremental implementation cost of VRA relative to optimized
# uniform N management, Euro/ha.
#
# Zero represents the case in which VRA imposes no additional
# implementation cost relative to uniform management. Positive
# values represent increasing additional implementation costs.
vra_cost_values <- seq(
  0,
  30,
  by = 1
)

# Minimum economically relevant benefit (MERB), Euro/ha.
#
# MERB represents the additional net economic benefit required
# before VRA is considered preferable to optimized uniform N
# management. At MERB = 0, covering the incremental implementation
# cost of VRA is sufficient. Positive values represent increasingly
# demanding economic decision thresholds.
merb_values <- seq(
  0,
  50,
  by = 1
)


# ------------------------------------------------------------
# 9. Environmental valuation
# ------------------------------------------------------------

# Environmental cost assigned to fertilizer N application,
# Euro per kg N applied.
#
# Zero represents the private-economic case in which environmental
# externalities are not monetized. Positive values represent
# increasing valuations of environmental costs associated with
# fertilizer N use.
#
# Environmental valuation affects the comparison between VRA and
# optimized uniform management according to their difference in
# total N application. It does not represent a direct estimate of
# nitrate leaching, N2O emissions, or any other individual
# environmental outcome.
environmental_cost_values <- seq(
  0,
  7,
  by = 0.5
)


# ------------------------------------------------------------
# 10. Bootstrap inference
# ------------------------------------------------------------

# Number of stratified bootstrap replicates per simulated dataset.
bootstrap_replicates <- 500L

# Minimum proportion of successful bootstrap replicates required
# for a dataset to be retained for inferential decision analysis.
minimum_bootstrap_success_rate <- 0.90


# ------------------------------------------------------------
# 11. Basic configuration validation
# ------------------------------------------------------------

stopifnot(
  # General economic assumptions
  is.finite(crop_price),
  crop_price > 0,

  is.finite(nitrogen_price),
  nitrogen_price > 0,

  all(is.finite(nitrogen_price_values)),
  all(nitrogen_price_values > 0),
  nitrogen_price %in% nitrogen_price_values,
  !anyDuplicated(nitrogen_price_values),

  # Experimental N design
  length(nitrogen_rates) >= 3L,
  all(is.finite(nitrogen_rates)),
  all(nitrogen_rates >= 0),
  !anyDuplicated(nitrogen_rates),

  length(optimization_bounds) == 2,
  all(is.finite(optimization_bounds)),
  optimization_bounds[1] >= 0,
  optimization_bounds[1] < optimization_bounds[2],
  optimization_bounds[1] <= min(nitrogen_rates),
  optimization_bounds[2] >= max(nitrogen_rates),

  # Biological environment ranges
  length(eonr_gap_range) == 2,
  all(is.finite(eonr_gap_range)),
  eonr_gap_range[1] > 0,
  eonr_gap_range[2] > eonr_gap_range[1],

  length(quadratic_coefficient_range) == 2,
  all(is.finite(quadratic_coefficient_range)),
  all(quadratic_coefficient_range < 0),
  quadratic_coefficient_range[1] < quadratic_coefficient_range[2],

  length(residual_sd_range) == 2,
  all(is.finite(residual_sd_range)),
  residual_sd_range[1] > 0,
  residual_sd_range[2] > residual_sd_range[1],

  # Environment and experimental design
  n_main_environments >= 1L,
  n_null_environments >= 1L,

  length(replicates_per_rate_values) >= 1L,
  all(replicates_per_rate_values >= 1L),
  all(replicates_per_rate_values == as.integer(replicates_per_rate_values)),
  !anyDuplicated(replicates_per_rate_values),

  simulation_repetitions >= 1L,

  # Economic decision space
  all(is.finite(vra_cost_values)),
  all(vra_cost_values >= 0),
  0 %in% vra_cost_values,
  !anyDuplicated(vra_cost_values),

  all(is.finite(merb_values)),
  all(merb_values >= 0),
  0 %in% merb_values,
  !anyDuplicated(merb_values),

  # Environmental valuation
  all(is.finite(environmental_cost_values)),
  all(environmental_cost_values >= 0),
  0 %in% environmental_cost_values,
  !anyDuplicated(environmental_cost_values),

  # Decision rule
  is.finite(decision_probability_threshold),
  decision_probability_threshold > 0,
  decision_probability_threshold <= 1,

  # Bootstrap inference
  bootstrap_replicates >= 1L,

  is.finite(minimum_bootstrap_success_rate),
  minimum_bootstrap_success_rate > 0,
  minimum_bootstrap_success_rate <= 1
)