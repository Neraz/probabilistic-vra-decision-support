# ==============================================================================
# 05_ml_context_expansion.R
#
# Memory-safe / checkpointed production version
#
# Purpose:
#   Expand the frozen Bayesian posterior response targets from Module 03 across
#   100 prespecified spatial/economic contexts.
#
# IMPORTANT:
#   - NO Bayesian models are fitted here.
#   - Module 03 aggregate RDS is NOT loaded.
#   - One Module 03 dataset checkpoint is loaded at a time.
#   - Each dataset's 100 context results are immediately checkpointed.
#   - Completed Module 05 datasets are skipped on rerun.
#   - Biological response curves remain fixed when economic conditions change.
#
# Frozen context design:
#
#   Crop price:          140-260 EUR/t
#   Nitrogen price:      0.80-2.00 EUR/kg N
#   Zone 1 area share:   0.20-0.80
#   VRA cost:            0-30 EUR/ha
#   MERB:                0-60 EUR/ha
#
#   100 Latin-hypercube contexts:
#       80 development
#       20 held-out
#
# Primary Bayesian target:
#
#   p_VRA = P(net benefit of fixed posterior-expected-profit N choices > MERB | data)
#
# Decision:
#
#   p_VRA >= 0.80  -> recommend VRA
#
# Truth:
#
#   realized net benefit of fixed recommended rates > MERB
#   Oracle true-optimal benefit is retained separately
#
# ==============================================================================


# ==============================================================================
# 1. CLEAN SESSION
# ==============================================================================

rm(list = ls())
gc()

options(
  stringsAsFactors = FALSE,
  dplyr.summarise.inform = FALSE
)


# ==============================================================================
# 2. PACKAGES
# ==============================================================================

required_packages <- c(
  "dplyr",
  "tidyr",
  "purrr",
  "tibble",
  "readr"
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
    "Missing required package(s): ",
    paste(missing_packages, collapse = ", ")
  )
}

library(dplyr)
library(tidyr)
library(purrr)
library(tibble)
library(readr)


# ==============================================================================
# 3. PATHS
# ==============================================================================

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

ml_root <- file.path(
  project_dir, "Simulations", "Output", "ML_Surrogate"
)

# Safety gate: run three datasets first; review outputs before full production.
run_mode <- "full"                 # "pilot" or "full"
confirm_full_production <- TRUE    # set TRUE only after reviewing pilot
if (!run_mode %in% c("pilot", "full")) stop("Unknown run_mode")
if (run_mode == "full" && !isTRUE(confirm_full_production))
  stop("Full production requires confirm_full_production <- TRUE")


# ------------------------------------------------------------------------------
# Frozen Module 02
# ------------------------------------------------------------------------------

module_02_file <- file.path(
  ml_root,
  "Biological_Simulation",
  "ml_biological_simulation_results.rds"
)


# ------------------------------------------------------------------------------
# Frozen Module 03 individual dataset checkpoints
# ------------------------------------------------------------------------------

module_03_checkpoint_dir <- file.path(
  ml_root,
  "Bayesian_Targets",
  "Production",
  "Dataset_Results"
)

output_dir <- file.path(
  ml_root,
  "Context_Expansion_Implementable",
  if (run_mode == "pilot") "Pilot" else "Production"
)

module_05_checkpoint_dir <- file.path(
  output_dir,
  "Dataset_Results"
)

dir.create(
  output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

dir.create(
  module_05_checkpoint_dir,
  recursive = TRUE,
  showWarnings = FALSE
)


output_file <- file.path(
  output_dir,
  "ml_context_expansion_results.rds"
)

context_csv_file <- file.path(
  output_dir,
  "ml_context_design.csv"
)

expanded_summary_csv_file <- file.path(
  output_dir,
  "ml_context_expansion_summary.csv"
)

manifest_file <- file.path(
  output_dir,
  "ml_context_expansion_manifest.rds"
)

manifest_csv_file <- file.path(
  output_dir,
  "ml_context_expansion_manifest.csv"
)


# ==============================================================================
# 4. FROZEN MODULE 05 CONFIGURATION
# ==============================================================================

module_05_master_seed <- 20260903L

n_contexts <- 100L

n_development_contexts <- 80L
n_heldout_contexts <- 20L

stopifnot(
  n_development_contexts +
    n_heldout_contexts ==
    n_contexts
)


# ------------------------------------------------------------------------------
# Frozen context ranges
# ------------------------------------------------------------------------------

crop_price_range <- c(
  140,
  260
)

nitrogen_price_range <- c(
  0.80,
  2.00
)

zone_1_share_range <- c(
  0.20,
  0.80
)

vra_cost_range <- c(
  5,
  30
)

merb_range <- c(
  0,
  60
)


# ------------------------------------------------------------------------------
# Frozen decision threshold
# ------------------------------------------------------------------------------

decision_probability_threshold <- 0.80


# ------------------------------------------------------------------------------
# Expected structures inherited from frozen Module 03
# ------------------------------------------------------------------------------

expected_n_datasets <- 1200L
expected_n_zones <- 2L

expected_posterior_draws <- 4000L
expected_prediction_grid_points <- 301L

expected_n_context_rows <-
  expected_n_datasets *
  n_contexts


# ==============================================================================
# 5. GENERAL HELPERS
# ==============================================================================

scale_to_range <- function(
  x,
  lower,
  upper
) {

  lower +
    x * (
      upper - lower
    )
}


# ------------------------------------------------------------------------------
# Latin hypercube generator
# ------------------------------------------------------------------------------

generate_latin_hypercube <- function(
  n,
  d,
  seed
) {

  set.seed(seed)

  lhs <- matrix(
    NA_real_,
    nrow = n,
    ncol = d
  )

  for (j in seq_len(d)) {

    interval_order <- sample.int(
      n,
      size = n,
      replace = FALSE
    )

    within_interval <- runif(n)

    lhs[, j] <-
      (
        interval_order -
          1 +
          within_interval
      ) / n
  }

  lhs
}


# ------------------------------------------------------------------------------
# Row-specific optimum over frozen N grid
# ------------------------------------------------------------------------------

row_grid_optimum <- function(
  profit_matrix,
  n_grid
) {

  if (!is.matrix(profit_matrix)) {

    profit_matrix <-
      as.matrix(
        profit_matrix
      )
  }

  if (
    ncol(profit_matrix) !=
      length(n_grid)
  ) {

    stop(
      "Profit matrix and N grid have incompatible dimensions."
    )
  }

  optimum_index <-
    max.col(
      profit_matrix,
      ties.method = "first"
    )

  optimum_profit <-
    profit_matrix[
      cbind(
        seq_len(
          nrow(profit_matrix)
        ),
        optimum_index
      )
    ]

  list(
    index = optimum_index,
    n = n_grid[
      optimum_index
    ],
    profit = optimum_profit
  )
}


# ------------------------------------------------------------------------------
# True quadratic biological response
# ------------------------------------------------------------------------------

true_yield_response <- function(
  n_rate,
  intercept,
  linear_coefficient,
  quadratic_coefficient
) {

  intercept +
    linear_coefficient *
      n_rate +
    quadratic_coefficient *
      n_rate^2
}


# ==============================================================================
# 6. MODULE 03 CHECKPOINT EXTRACTION
# ==============================================================================

# Frozen Module 03 checkpoint structure:
#
# checkpoint$zone_results[["Zone 1"]]$prediction_n_grid
# checkpoint$zone_results[["Zone 1"]]$response_draws
#
# checkpoint$zone_results[["Zone 2"]]$prediction_n_grid
# checkpoint$zone_results[["Zone 2"]]$response_draws


extract_zone_targets_from_checkpoint <- function(
  checkpoint,
  dataset_id
) {

  # ---------------------------------------------------------------------------
  # Validate top-level structure
  # ---------------------------------------------------------------------------

  if (
    !"zone_results" %in%
      names(checkpoint)
  ) {

    stop(
      dataset_id,
      ": checkpoint does not contain `zone_results`."
    )
  }


  if (
    !all(
      c(
        "Zone 1",
        "Zone 2"
      ) %in%
        names(
          checkpoint$zone_results
        )
    )
  ) {

    stop(
      dataset_id,
      ": checkpoint does not contain both Zone 1 and Zone 2."
    )
  }


  # ---------------------------------------------------------------------------
  # Extract frozen zone objects directly
  # ---------------------------------------------------------------------------

  zone_1_object <-
    checkpoint$
      zone_results[["Zone 1"]]


  zone_2_object <-
    checkpoint$
      zone_results[["Zone 2"]]


  required_zone_objects <- c(
    "prediction_n_grid",
    "response_draws"
  )


  missing_zone_1 <-
    setdiff(
      required_zone_objects,
      names(
        zone_1_object
      )
    )


  missing_zone_2 <-
    setdiff(
      required_zone_objects,
      names(
        zone_2_object
      )
    )


  if (
    length(
      missing_zone_1
    ) > 0L
  ) {

    stop(
      dataset_id,
      ": Zone 1 is missing: ",
      paste(
        missing_zone_1,
        collapse = ", "
      )
    )
  }


  if (
    length(
      missing_zone_2
    ) > 0L
  ) {

    stop(
      dataset_id,
      ": Zone 2 is missing: ",
      paste(
        missing_zone_2,
        collapse = ", "
      )
    )
  }


  # ---------------------------------------------------------------------------
  # Extract posterior response matrices and common N grid
  # ---------------------------------------------------------------------------

  response_zone_1 <-
    as.matrix(
      zone_1_object$
        response_draws
    )


  response_zone_2 <-
    as.matrix(
      zone_2_object$
        response_draws
    )


  grid_zone_1 <-
    as.numeric(
      zone_1_object$
        prediction_n_grid
    )


  grid_zone_2 <-
    as.numeric(
      zone_2_object$
        prediction_n_grid
    )


  # ---------------------------------------------------------------------------
  # Validate posterior dimensions
  # ---------------------------------------------------------------------------

  if (
    nrow(
      response_zone_1
    ) !=
      expected_posterior_draws
  ) {

    stop(
      dataset_id,
      ": Zone 1 has ",
      nrow(
        response_zone_1
      ),
      " posterior draws; expected ",
      expected_posterior_draws,
      "."
    )
  }


  if (
    nrow(
      response_zone_2
    ) !=
      expected_posterior_draws
  ) {

    stop(
      dataset_id,
      ": Zone 2 has ",
      nrow(
        response_zone_2
      ),
      " posterior draws; expected ",
      expected_posterior_draws,
      "."
    )
  }


  if (
    ncol(
      response_zone_1
    ) !=
      expected_prediction_grid_points
  ) {

    stop(
      dataset_id,
      ": Zone 1 has ",
      ncol(
        response_zone_1
      ),
      " prediction-grid points; expected ",
      expected_prediction_grid_points,
      "."
    )
  }


  if (
    ncol(
      response_zone_2
    ) !=
      expected_prediction_grid_points
  ) {

    stop(
      dataset_id,
      ": Zone 2 has ",
      ncol(
        response_zone_2
      ),
      " prediction-grid points; expected ",
      expected_prediction_grid_points,
      "."
    )
  }


  if (
    length(
      grid_zone_1
    ) !=
      expected_prediction_grid_points ||
      length(
        grid_zone_2
      ) !=
      expected_prediction_grid_points
  ) {

    stop(
      dataset_id,
      ": unexpected prediction-grid length."
    )
  }


  # ---------------------------------------------------------------------------
  # Both zones MUST use the identical N grid
  # ---------------------------------------------------------------------------

  if (
    !isTRUE(
      all.equal(
        grid_zone_1,
        grid_zone_2,
        tolerance = 0
      )
    )
  ) {

    stop(
      dataset_id,
      ": Zone 1 and Zone 2 prediction grids differ."
    )
  }


  # ---------------------------------------------------------------------------
  # Check finite posterior response values
  # ---------------------------------------------------------------------------

  if (
    any(
      !is.finite(
        response_zone_1
      )
    )
  ) {

    stop(
      dataset_id,
      ": Zone 1 posterior response matrix contains non-finite values."
    )
  }


  if (
    any(
      !is.finite(
        response_zone_2
      )
    )
  ) {

    stop(
      dataset_id,
      ": Zone 2 posterior response matrix contains non-finite values."
    )
  }


  # ---------------------------------------------------------------------------
  # Return standardized compact interface for Module 05
  # ---------------------------------------------------------------------------

  list(

    zone_1 =
      list(

        response_draws =
          response_zone_1,

        prediction_grid =
          grid_zone_1
      ),

    zone_2 =
      list(

        response_draws =
          response_zone_2,

        prediction_grid =
          grid_zone_2
      )
  )
}

# ==============================================================================
# 7. LOAD MODULE 02 ONLY
# ==============================================================================

if (
  !file.exists(
    module_02_file
  )
) {

  stop(
    "Module 02 output not found:\n",
    module_02_file
  )
}


cat(
  "Loading frozen Module 02 biological simulation...\n"
)

module_02 <-
  readRDS(
    module_02_file
  )


if (
  !"simulated_data" %in%
    names(module_02)
) {

  stop(
    "Module 02 does not contain `simulated_data`."
  )
}


simulated_data <-
  module_02$simulated_data


cat(
  "Module 02 loaded successfully.\n"
)


# ==============================================================================
# 8. PREPARE TRUE BIOLOGICAL PARAMETERS
# ==============================================================================

required_truth_columns <- c(
  "ml_dataset_id",
  "zone",
  "intercept",
  "linear_coefficient",
  "quadratic_coefficient"
)


missing_truth_columns <-
  setdiff(
    required_truth_columns,
    names(simulated_data)
  )


if (
  length(
    missing_truth_columns
  ) > 0L
) {

  stop(
    paste0(
      "Module 02 simulated_data is missing required truth column(s): ",
      paste(
        missing_truth_columns,
        collapse = ", "
      ),
      "\nAvailable columns:\n",
      paste(
        names(simulated_data),
        collapse = ", "
      )
    )
  )
}


truth_parameters <-
  simulated_data %>%
  select(
    ml_dataset_id,
    zone,
    intercept,
    linear_coefficient,
    quadratic_coefficient
  ) %>%
  distinct()


truth_check <-
  truth_parameters %>%
  count(
    ml_dataset_id,
    zone,
    name =
      "n_parameter_rows"
  )


if (
  !all(
    truth_check$
      n_parameter_rows ==
      1L
  )
) {

  stop(
    "Truth parameters are not unique by dataset and zone."
  )
}


dataset_ids <-
  sort(
    unique(
      truth_parameters$
        ml_dataset_id
    )
  )


if (
  length(
    dataset_ids
  ) !=
    expected_n_datasets
) {

  stop(
    "Expected ",
    expected_n_datasets,
    " Module 02 datasets but found ",
    length(dataset_ids),
    "."
  )
}


# ==============================================================================
# 9. DATASET-ENVIRONMENT CROSSWALK
# ==============================================================================

environment_id_candidates <- c(
  "ml_environment_id",
  "environment_id"
)


environment_id_column <-
  environment_id_candidates[
    environment_id_candidates %in%
      names(simulated_data)
  ][1]


if (
  length(
    environment_id_column
  ) == 0L ||
    is.na(
      environment_id_column
    )
) {

  stop(
    "Could not identify the Module 02 biological-environment ID column."
  )
}


dataset_environment_crosswalk <-
  simulated_data %>%
  select(
    ml_dataset_id,
    all_of(
      environment_id_column
    )
  ) %>%
  distinct()


names(
  dataset_environment_crosswalk
)[
  names(
    dataset_environment_crosswalk
  ) ==
    environment_id_column
] <- "ml_environment_id"


crosswalk_check <-
  dataset_environment_crosswalk %>%
  count(
    ml_dataset_id,
    name =
      "n_environment_ids"
  )


if (
  !all(
    crosswalk_check$
      n_environment_ids ==
      1L
  )
) {

  stop(
    "Dataset-to-environment mapping is not unique."
  )
}


# ==============================================================================
# 10. INDEX MODULE 03 CHECKPOINT FILES
# ==============================================================================

if (
  !dir.exists(
    module_03_checkpoint_dir
  )
) {

  stop(
    "Module 03 checkpoint directory not found:\n",
    module_03_checkpoint_dir
  )
}


module_03_files <-
  list.files(
    module_03_checkpoint_dir,
    pattern = "\\.rds$",
    full.names = TRUE
  )


if (
  length(
    module_03_files
  ) == 0L
) {

  stop(
    "No Module 03 dataset checkpoint RDS files were found."
  )
}


checkpoint_basenames <-
  basename(
    module_03_files
  )


has_dataset_id <-
  grepl(
    "MLD[0-9]{5}",
    checkpoint_basenames
  )


module_03_checkpoint_map <-
  tibble(
    checkpoint_file =
      module_03_files[
        has_dataset_id
      ],

    experimental_dataset_id =
      sub(
        ".*(MLD[0-9]{5}).*",
        "\\1",
        checkpoint_basenames[
          has_dataset_id
        ]
      )
  )


checkpoint_duplicate_check <-
  module_03_checkpoint_map %>%
  count(
    experimental_dataset_id,
    name =
      "n_files"
  )


if (
  any(
    checkpoint_duplicate_check$
      n_files !=
      1L
  )
) {

  print(
    checkpoint_duplicate_check %>%
      filter(
        n_files !=
          1L
      )
  )

  stop(
    "One or more Module 03 datasets have multiple checkpoint files."
  )
}


missing_module_03_ids <-
  setdiff(
    dataset_ids,
    module_03_checkpoint_map$
      experimental_dataset_id
  )


if (
  length(
    missing_module_03_ids
  ) > 0L
) {

  stop(
    "Missing Module 03 checkpoint(s) for: ",
    paste(
      missing_module_03_ids,
      collapse = ", "
    )
  )
}


cat(
  "Module 03 checkpoint files indexed:",
  nrow(
    module_03_checkpoint_map
  ),
  "\n"
)


# Read-only join to the completed Module 03 production audit.
audit_file <- file.path(
  ml_root,
  "Bayesian_Targets",
  "Production",
  "Quality_Audit",
  "zone_quality_summary.csv"
)
if (!file.exists(audit_file)) stop("Required Module 03 quality audit missing: ", audit_file)
zone_quality <- readr::read_csv(audit_file, show_col_types = FALSE)
needed_audit <- c("experimental_dataset_id", "zone", "loo_status",
                  "maximum_pareto_k", "n_accepted")
if (!all(needed_audit %in% names(zone_quality)))
  stop("Unexpected Module 03 audit column names")
if (nrow(zone_quality) != 2400L ||
    anyDuplicated(zone_quality[c("experimental_dataset_id", "zone")]))
  stop("Module 03 audit must contain 2400 unique dataset-zone records")

# ==============================================================================
# 11. GENERATE THE FROZEN 100-CONTEXT DESIGN
# ==============================================================================

cat(
  "Generating frozen 100-context Latin hypercube design...\n"
)


lhs_raw <-
  generate_latin_hypercube(
    n =
      n_contexts,

    d =
      5L,

    seed =
      module_05_master_seed
  )


context_design <-
  tibble(

    context_id =
      sprintf(
        "CTX%03d",
        seq_len(
          n_contexts
        )
      ),

    crop_price =
      scale_to_range(
        lhs_raw[, 1],
        crop_price_range[1],
        crop_price_range[2]
      ),

    nitrogen_price =
      scale_to_range(
        lhs_raw[, 2],
        nitrogen_price_range[1],
        nitrogen_price_range[2]
      ),

    zone_1_share =
      scale_to_range(
        lhs_raw[, 3],
        zone_1_share_range[1],
        zone_1_share_range[2]
      ),

    vra_cost =
      scale_to_range(
        lhs_raw[, 4],
        vra_cost_range[1],
        vra_cost_range[2]
      ),

    merb =
      scale_to_range(
        lhs_raw[, 5],
        merb_range[1],
        merb_range[2]
      )
  ) %>%

  mutate(

    zone_2_share =
      1 -
      zone_1_share
  )


# ------------------------------------------------------------------------------
# Prespecify 20 completely held-out contexts
# ------------------------------------------------------------------------------

set.seed(
  module_05_master_seed +
    1L
)


heldout_context_ids <-
  sample(
    context_design$
      context_id,

    size =
      n_heldout_contexts,

    replace =
      FALSE
  )


context_design <-
  context_design %>%

  mutate(

    context_partition =
      if_else(
        context_id %in%
          heldout_context_ids,

        "held_out",
        "development"
      )
  ) %>%

  arrange(
    context_id
  )


# ==============================================================================
# 12. VALIDATE CONTEXT DESIGN
# ==============================================================================

context_validation <-
  tribble(

    ~check,
    ~valid,

    "Exactly 100 contexts",
    nrow(context_design) ==
      n_contexts,

    "Exactly 80 development contexts",
    sum(
      context_design$
        context_partition ==
        "development"
    ) ==
      n_development_contexts,

    "Exactly 20 held-out contexts",
    sum(
      context_design$
        context_partition ==
        "held_out"
    ) ==
      n_heldout_contexts,

    "Crop price within frozen range",
    all(
      context_design$
        crop_price >=
        crop_price_range[1] &
        context_design$
          crop_price <=
        crop_price_range[2]
    ),

    "Nitrogen price within frozen range",
    all(
      context_design$
        nitrogen_price >=
        nitrogen_price_range[1] &
        context_design$
          nitrogen_price <=
        nitrogen_price_range[2]
    ),

    "Zone 1 share within frozen range",
    all(
      context_design$
        zone_1_share >=
        zone_1_share_range[1] &
        context_design$
          zone_1_share <=
        zone_1_share_range[2]
    ),

    "Zone shares sum to one",
    all(
      abs(
        context_design$
          zone_1_share +
          context_design$
            zone_2_share -
          1
      ) <
        1e-12
    ),

    "VRA cost within frozen range",
    all(
      context_design$
        vra_cost >=
        vra_cost_range[1] &
        context_design$
          vra_cost <=
        vra_cost_range[2]
    ),

    "MERB within frozen range",
    all(
      context_design$
        merb >=
        merb_range[1] &
        context_design$
          merb <=
        merb_range[2]
    )
  )


print(
  context_validation,
  n = Inf
)


if (
  !all(
    context_validation$
      valid
  )
) {

  stop(
    "Context-design validation failed."
  )
}


write_csv(
  context_design,
  context_csv_file
)


# ==============================================================================
# 13. TRUE ECONOMIC OPTIMIZATION FOR ONE CONTEXT
# ==============================================================================

calculate_true_context <- function(
  truth_zone_1,
  truth_zone_2,
  n_grid,
  context_row
) {

  true_yield_zone_1 <-
    true_yield_response(
      n_rate =
        n_grid,

      intercept =
        truth_zone_1$
          intercept,

      linear_coefficient =
        truth_zone_1$
          linear_coefficient,

      quadratic_coefficient =
        truth_zone_1$
          quadratic_coefficient
    )


  true_yield_zone_2 <-
    true_yield_response(
      n_rate =
        n_grid,

      intercept =
        truth_zone_2$
          intercept,

      linear_coefficient =
        truth_zone_2$
          linear_coefficient,

      quadratic_coefficient =
        truth_zone_2$
          quadratic_coefficient
    )


  true_profit_zone_1 <-
    context_row$
      crop_price *
      true_yield_zone_1 -
    context_row$
      nitrogen_price *
      n_grid


  true_profit_zone_2 <-
    context_row$
      crop_price *
      true_yield_zone_2 -
    context_row$
      nitrogen_price *
      n_grid


  zone_1_index <-
    which.max(
      true_profit_zone_1
    )


  zone_2_index <-
    which.max(
      true_profit_zone_2
    )


  true_vra_profit <-
    context_row$
      zone_1_share *
      true_profit_zone_1[
        zone_1_index
      ] +
    context_row$
      zone_2_share *
      true_profit_zone_2[
        zone_2_index
      ]


  true_uniform_profit_surface <-
    context_row$
      zone_1_share *
      true_profit_zone_1 +
    context_row$
      zone_2_share *
      true_profit_zone_2


  uniform_index <-
    which.max(
      true_uniform_profit_surface
    )


  true_uniform_profit <-
    true_uniform_profit_surface[
      uniform_index
    ]


  true_gross_benefit <-
    true_vra_profit -
    true_uniform_profit


  true_net_benefit <-
    true_gross_benefit -
    context_row$
      vra_cost


  true_vra_worthwhile <-
    true_net_benefit >
    context_row$
      merb


  list(

    true_zone_1_eonr =
      n_grid[
        zone_1_index
      ],

    true_zone_2_eonr =
      n_grid[
        zone_2_index
      ],

    true_uniform_eonr =
      n_grid[
        uniform_index
      ],

    true_vra_profit =
      true_vra_profit,

    true_uniform_profit =
      true_uniform_profit,

    true_gross_benefit =
      true_gross_benefit,

    true_net_benefit =
      true_net_benefit,

    true_vra_worthwhile =
      true_vra_worthwhile
  )
}


# ==============================================================================
# 14. EXPAND ONE DATASET ACROSS 100 CONTEXTS
# ==============================================================================

expand_one_dataset <- function(
  dataset_id,
  dataset_index,
  module_03_checkpoint_file
) {

  # ---------------------------------------------------------------------------
  # Load ONLY this one Bayesian checkpoint
  # ---------------------------------------------------------------------------

  checkpoint <-
    readRDS(
      module_03_checkpoint_file
    )


  zone_targets <-
    extract_zone_targets_from_checkpoint(
      checkpoint =
        checkpoint,

      dataset_id =
        dataset_id
    )


  response_zone_1 <-
    zone_targets$
      zone_1$
      response_draws


  response_zone_2 <-
    zone_targets$
      zone_2$
      response_draws


  n_grid <-
    zone_targets$
      zone_1$
      prediction_grid


  # ---------------------------------------------------------------------------
  # Reproducibly pair independently fitted zone posterior draws ONCE per dataset
  #
  # This pairing remains fixed across all 100 contexts.
  # ---------------------------------------------------------------------------

  pairing_seed <-
    as.integer(
      module_05_master_seed +
        dataset_index *
        1000L
    )


  set.seed(
    pairing_seed
  )


  zone_2_order <-
    sample.int(
      n =
        nrow(
          response_zone_2
        ),

      size =
        nrow(
          response_zone_2
        ),

      replace =
        FALSE
    )


  response_zone_2 <-
    response_zone_2[
      zone_2_order,
      ,
      drop = FALSE
    ]


  # ---------------------------------------------------------------------------
  # True biological parameters
  # ---------------------------------------------------------------------------

  dataset_truth <-
    truth_parameters %>%
    filter(
      ml_dataset_id ==
        dataset_id
    )


  truth_zone_1 <-
    dataset_truth %>%
    filter(
      zone ==
        "Zone 1"
    )


  truth_zone_2 <-
    dataset_truth %>%
    filter(
      zone ==
        "Zone 2"
    )


  if (
    nrow(truth_zone_1) !=
      1L ||
      nrow(truth_zone_2) !=
      1L
  ) {

    stop(
      dataset_id,
      ": truth parameters could not be uniquely identified."
    )
  }


  ml_environment_id <-
    dataset_environment_crosswalk %>%
    filter(
      ml_dataset_id ==
        dataset_id
    ) %>%
    pull(
      ml_environment_id
    )


  # ---------------------------------------------------------------------------
  # Static dimensions
  # ---------------------------------------------------------------------------

  n_draws <-
    nrow(
      response_zone_1
    )


  n_grid_points <-
    length(
      n_grid
    )


  # ---------------------------------------------------------------------------
  # Results container: only 100 compact rows
  # ---------------------------------------------------------------------------

  context_results <-
    vector(
      mode =
        "list",

      length =
        n_contexts
    )


  # ===========================================================================
  # CONTEXT LOOP
  # ===========================================================================

  for (
    context_index in
      seq_len(
        n_contexts
      )
  ) {

    context_row <-
      context_design[
        context_index,
        ,
        drop = FALSE
      ]


    crop_price <-
      context_row$
        crop_price


    nitrogen_price <-
      context_row$
        nitrogen_price


    w1 <-
      context_row$
        zone_1_share


    w2 <-
      context_row$
        zone_2_share


    vra_cost <-
      context_row$
        vra_cost


    merb <-
      context_row$
        merb


    # -------------------------------------------------------------------------
    # N-cost row vector
    # -------------------------------------------------------------------------

    nitrogen_cost <-
      nitrogen_price *
      n_grid


    # -------------------------------------------------------------------------
    # Posterior zone profit surfaces
    #
    # Dimensions:
    #     4000 posterior draws x 301 N rates
    # -------------------------------------------------------------------------

    profit_zone_1 <-
      crop_price *
      response_zone_1 -
      rep(
        nitrogen_cost,
        each =
          n_draws
      )


    profit_zone_2 <-
      crop_price *
      response_zone_2 -
      rep(
        nitrogen_cost,
        each =
          n_draws
      )


    # -------------------------------------------------------------------------
    # IMPLEMENTABLE decisions: choose each N rate BEFORE observing the true
    # response, maximizing POSTERIOR EXPECTED profit. Rates are fixed across
    # all posterior states when evaluating realized profit uncertainty.
    # -------------------------------------------------------------------------
    fixed_zone_1_index <- which.max(colMeans(profit_zone_1))
    fixed_zone_2_index <- which.max(colMeans(profit_zone_2))
    uniform_profit_surface <- w1 * profit_zone_1 + w2 * profit_zone_2
    fixed_uniform_index <- which.max(colMeans(uniform_profit_surface))

    posterior_vra_profit <-
      w1 * profit_zone_1[, fixed_zone_1_index] +
      w2 * profit_zone_2[, fixed_zone_2_index]
    posterior_uniform_profit <- uniform_profit_surface[, fixed_uniform_index]

    # Explicit oracle/perfect-information benchmark: draw-wise optimization.
    # NOT used to make the primary decision or train the primary surrogate.
    oracle_zone_1 <- row_grid_optimum(profit_zone_1, n_grid)
    oracle_zone_2 <- row_grid_optimum(profit_zone_2, n_grid)
    oracle_uniform <- row_grid_optimum(uniform_profit_surface, n_grid)
    oracle_gross_benefit <- w1 * oracle_zone_1$profit +
                            w2 * oracle_zone_2$profit - oracle_uniform$profit
    oracle_p_vra <- mean(oracle_gross_benefit - vra_cost > merb)

    # -------------------------------------------------------------------------
    # VRA benefit
    # -------------------------------------------------------------------------

    posterior_gross_benefit <-
      posterior_vra_profit -
      posterior_uniform_profit


    posterior_net_benefit <-
      posterior_gross_benefit -
      vra_cost


    p_vra <-
      mean(
        posterior_net_benefit >
          merb
      )


    bayesian_recommend_vra <-
      p_vra >=
      decision_probability_threshold


    # -------------------------------------------------------------------------
    # Known simulation truth under identical context
    # -------------------------------------------------------------------------

    true_result <-
      calculate_true_context(

        truth_zone_1 =
          truth_zone_1,

        truth_zone_2 =
          truth_zone_2,

        n_grid =
          n_grid,

        context_row =
          context_row
      )


    # Realized benefit of the implementable policy under known simulation truth.
    # This is different from the perfect-information truth benchmark.
    realized_vra_profit <-
      w1 * (crop_price * true_yield_response(n_grid[fixed_zone_1_index],
                 truth_zone_1$intercept, truth_zone_1$linear_coefficient,
                 truth_zone_1$quadratic_coefficient) -
                 nitrogen_price * n_grid[fixed_zone_1_index]) +
      w2 * (crop_price * true_yield_response(n_grid[fixed_zone_2_index],
                 truth_zone_2$intercept, truth_zone_2$linear_coefficient,
                 truth_zone_2$quadratic_coefficient) -
                 nitrogen_price * n_grid[fixed_zone_2_index])
    realized_uniform_profit <-
      w1 * (crop_price * true_yield_response(n_grid[fixed_uniform_index],
                 truth_zone_1$intercept, truth_zone_1$linear_coefficient,
                 truth_zone_1$quadratic_coefficient) -
                 nitrogen_price * n_grid[fixed_uniform_index]) +
      w2 * (crop_price * true_yield_response(n_grid[fixed_uniform_index],
                 truth_zone_2$intercept, truth_zone_2$linear_coefficient,
                 truth_zone_2$quadratic_coefficient) -
                 nitrogen_price * n_grid[fixed_uniform_index])
    realized_net_benefit <- realized_vra_profit - realized_uniform_profit - vra_cost
    realized_vra_worthwhile <- realized_net_benefit > merb

    # -------------------------------------------------------------------------
    # Store only compact summaries
    # -------------------------------------------------------------------------

    context_results[[context_index]] <-
      tibble(

        experimental_dataset_id =
          dataset_id,

        ml_environment_id =
          ml_environment_id,

        context_id =
          context_row$
            context_id,

        context_partition =
          context_row$
            context_partition,

        crop_price =
          crop_price,

        nitrogen_price =
          nitrogen_price,

        price_ratio =
          nitrogen_price /
          crop_price,

        zone_1_share =
          w1,

        zone_2_share =
          w2,

        vra_cost =
          vra_cost,

        merb =
          merb,

        n_posterior_draws =
          n_draws,
        recommended_zone_1_n = n_grid[fixed_zone_1_index],
        recommended_zone_2_n = n_grid[fixed_zone_2_index],
        recommended_uniform_n = n_grid[fixed_uniform_index],
        realized_vra_profit = realized_vra_profit,
        realized_uniform_profit = realized_uniform_profit,
        realized_gross_benefit = realized_vra_profit - realized_uniform_profit,
        realized_net_benefit = realized_net_benefit,
        realized_vra_worthwhile = realized_vra_worthwhile,
        oracle_p_vra = oracle_p_vra,
        oracle_posterior_gross_benefit_mean = mean(oracle_gross_benefit),


        # ---------------------------------------------------------------------
        # Bayesian EONR summaries
        # ---------------------------------------------------------------------

        posterior_zone_1_eonr_mean =
          mean(
            rep(n_grid[fixed_zone_1_index], n_draws)
          ),

        posterior_zone_1_eonr_median =
          median(
            rep(n_grid[fixed_zone_1_index], n_draws)
          ),

        posterior_zone_2_eonr_mean =
          mean(
            rep(n_grid[fixed_zone_2_index], n_draws)
          ),

        posterior_zone_2_eonr_median =
          median(
            rep(n_grid[fixed_zone_2_index], n_draws)
          ),

        posterior_uniform_eonr_mean =
          mean(
            rep(n_grid[fixed_uniform_index], n_draws)
          ),

        posterior_uniform_eonr_median =
          median(
            rep(n_grid[fixed_uniform_index], n_draws)
          ),


        # ---------------------------------------------------------------------
        # Bayesian economic summaries
        # ---------------------------------------------------------------------

        posterior_gross_benefit_mean =
          mean(
            posterior_gross_benefit
          ),

        posterior_gross_benefit_median =
          median(
            posterior_gross_benefit
          ),

        posterior_gross_benefit_q025 =
          unname(
            quantile(
              posterior_gross_benefit,
              0.025
            )
          ),

        posterior_gross_benefit_q975 =
          unname(
            quantile(
              posterior_gross_benefit,
              0.975
            )
          ),

        posterior_net_benefit_mean =
          mean(
            posterior_net_benefit
          ),

        posterior_net_benefit_median =
          median(
            posterior_net_benefit
          ),

        posterior_net_benefit_q025 =
          unname(
            quantile(
              posterior_net_benefit,
              0.025
            )
          ),

        posterior_net_benefit_q975 =
          unname(
            quantile(
              posterior_net_benefit,
              0.975
            )
          ),


        # ---------------------------------------------------------------------
        # Primary Bayesian target
        # ---------------------------------------------------------------------

        p_vra =
          p_vra,

        bayesian_recommend_vra =
          bayesian_recommend_vra,


        # ---------------------------------------------------------------------
        # Known simulation truth
        # ---------------------------------------------------------------------

        true_zone_1_eonr =
          true_result$
            true_zone_1_eonr,

        true_zone_2_eonr =
          true_result$
            true_zone_2_eonr,

        true_uniform_eonr =
          true_result$
            true_uniform_eonr,

        true_vra_profit =
          true_result$
            true_vra_profit,

        true_uniform_profit =
          true_result$
            true_uniform_profit,

        true_gross_benefit =
          true_result$
            true_gross_benefit,

        true_net_benefit =
          true_result$
            true_net_benefit,

        true_vra_worthwhile =
          true_result$
            true_vra_worthwhile
      )


    # -------------------------------------------------------------------------
    # Release context-specific large matrices immediately
    # -------------------------------------------------------------------------

    rm(
      profit_zone_1,
      profit_zone_2,
      uniform_profit_surface,
      posterior_vra_profit,
      posterior_uniform_profit,
      posterior_gross_benefit,
      posterior_net_benefit
    )
  }


  audit_1 <- zone_quality[zone_quality$experimental_dataset_id == dataset_id &
                          zone_quality$zone == "Zone 1", , drop = FALSE]
  audit_2 <- zone_quality[zone_quality$experimental_dataset_id == dataset_id &
                          zone_quality$zone == "Zone 2", , drop = FALSE]
  if (nrow(audit_1) != 1L || nrow(audit_2) != 1L)
    stop(dataset_id, ": missing or duplicate zone audit records")

  dataset_result <-
    bind_rows(
      context_results
    ) %>%

    mutate(
      zone_1_loo_status = audit_1$loo_status,
      zone_2_loo_status = audit_2$loo_status,
      worst_loo_status = if_else(
        "Problematic" %in% c(audit_1$loo_status, audit_2$loo_status),
        "Problematic", if_else(
          "Caution" %in% c(audit_1$loo_status, audit_2$loo_status),
          "Caution", "Reliable")),
      maximum_pareto_k = max(audit_1$maximum_pareto_k,
                             audit_2$maximum_pareto_k, na.rm = TRUE),
      minimum_accepted_models = min(audit_1$n_accepted, audit_2$n_accepted),


      bayesian_decision_correct =
        bayesian_recommend_vra ==
        true_vra_worthwhile,

      bayesian_decision_class =
        case_when(

          bayesian_recommend_vra &
            realized_vra_worthwhile ~
            "TP",

          !bayesian_recommend_vra &
            !realized_vra_worthwhile ~
            "TN",

          bayesian_recommend_vra &
            !realized_vra_worthwhile ~
            "FP",

          !bayesian_recommend_vra &
            realized_vra_worthwhile ~
            "FN",

          TRUE ~
            NA_character_
        ),

      true_decision_margin =
        realized_net_benefit -
        merb,

      posterior_mean_decision_margin =
        posterior_net_benefit_mean -
        merb
    )


  # ---------------------------------------------------------------------------
  # Internal per-dataset validation
  # ---------------------------------------------------------------------------

  if (
    nrow(
      dataset_result
    ) !=
      n_contexts
  ) {

    stop(
      dataset_id,
      ": expected 100 context results but obtained ",
      nrow(dataset_result),
      "."
    )
  }


  if (
    n_distinct(
      dataset_result$
        context_id
    ) !=
      n_contexts
  ) {

    stop(
      dataset_id,
      ": context IDs are incomplete or duplicated."
    )
  }


  if (
    any(
      !is.finite(
        dataset_result$
          p_vra
      )
    )
  ) {

    stop(
      dataset_id,
      ": non-finite Bayesian probability."
    )
  }


  if (
    any(
      dataset_result$
        p_vra <
        0 |
        dataset_result$
          p_vra >
        1
    )
  ) {

    stop(
      dataset_id,
      ": Bayesian probability outside [0,1]."
    )
  }


  # ---------------------------------------------------------------------------
  # Explicitly remove Bayesian checkpoint before returning
  # ---------------------------------------------------------------------------

  rm(
    checkpoint,
    zone_targets,
    response_zone_1,
    response_zone_2
  )


  gc(
    verbose = FALSE
  )


  dataset_result
}


# ==============================================================================
# 15. BUILD / RESUME MODULE 05 MANIFEST
# ==============================================================================

module_05_checkpoint_paths <-
  file.path(
    module_05_checkpoint_dir,
    paste0(
      dataset_ids,
      "_context_expansion.rds"
    )
  )


if (
  file.exists(
    manifest_file
  )
) {

  production_manifest <-
    readRDS(
      manifest_file
    )


  # Ensure current file existence is authoritative
  production_manifest <-
    production_manifest %>%

    mutate(

      result_file_exists =
        file.exists(
          result_file
        ),

      status =
        if_else(
          status ==
            "completed" &
            result_file_exists,

          "completed",
          "pending"
        )
    )

} else {

  production_manifest <-
    tibble(

      experimental_dataset_id =
        dataset_ids,

      result_file =
        module_05_checkpoint_paths,

      status =
        if_else(
          file.exists(
            module_05_checkpoint_paths
          ),
          "completed",
          "pending"
        ),

      elapsed_minutes =
        NA_real_,

      error_message =
        NA_character_
    )
}


saveRDS(
  production_manifest,
  manifest_file
)

write_csv(
  production_manifest,
  manifest_csv_file
)


# Verify every claimed completed checkpoint, including version and provenance.
# This prevents silently reusing stale results from a different decision rule.
for (i in seq_len(nrow(production_manifest))) {
  if (!file.exists(production_manifest$result_file[i])) {
    production_manifest$status[i] <- "pending"
    next
  }
  f <- production_manifest$result_file[i]
  valid <- tryCatch({
    x <- readRDS(f)
    source_file <- module_03_checkpoint_map$checkpoint_file[
      match(production_manifest$experimental_dataset_id[i],
            module_03_checkpoint_map$experimental_dataset_id)]
    identical(attr(x, "module_05_method"),
              "implementable_fixed_posterior_expected_profit_v2") &&
      identical(attr(x, "source_checkpoint_md5"),
                unname(tools::md5sum(source_file))) &&
      identical(attr(x, "context_design_md5"),
                unname(tools::md5sum(context_csv_file))) &&
      nrow(x) == n_contexts &&
      !anyDuplicated(x$context_id) &&
      all(is.finite(x$p_vra))
  }, error = function(e) FALSE)
  production_manifest$status[i] <- if (isTRUE(valid)) "completed" else "pending"
}
saveRDS(production_manifest, manifest_file)
readr::write_csv(production_manifest, manifest_csv_file)

# ==============================================================================
# 16. PRODUCTION LOOP
# ==============================================================================

cat("\n")
cat("============================================================\n")
cat("MODULE 05: MEMORY-SAFE CONTEXT EXPANSION\n")
cat("============================================================\n")

cat(
  "Total datasets:",
  expected_n_datasets,
  "\n"
)

cat(
  "Already completed:",
  sum(
    production_manifest$
      status ==
      "completed"
  ),
  "\n"
)

cat(
  "Remaining:",
  sum(
    production_manifest$
      status !=
      "completed"
  ),
  "\n"
)

cat(
  "Contexts per dataset:",
  n_contexts,
  "\n"
)

cat(
  "Expected final rows:",
  expected_n_context_rows,
  "\n"
)

cat(
  "Module 03 aggregate will NOT be loaded.\n"
)

cat(
  "One Bayesian dataset checkpoint will be processed at a time.\n"
)

cat("============================================================\n\n")


module_05_start_time <-
  Sys.time()


dataset_ids_to_run <-
  production_manifest %>%

  filter(
    status !=
      "completed"
  ) %>%

  pull(
    experimental_dataset_id
  )


if (run_mode == "pilot") {
  pilot_ids <- head(dataset_ids, 3L)
  dataset_ids_to_run <- intersect(dataset_ids_to_run, pilot_ids)
  cat("PILOT MODE: processing only ", paste(pilot_ids, collapse = ", "), "\n")
}

for (
  dataset_id in
    dataset_ids_to_run
) {

  dataset_index <-
    match(
      dataset_id,
      dataset_ids
    )


  module_03_checkpoint_file <-
    module_03_checkpoint_map %>%

    filter(
      experimental_dataset_id ==
        dataset_id
    ) %>%

    pull(
      checkpoint_file
    )


  output_checkpoint_file <-
    production_manifest %>%

    filter(
      experimental_dataset_id ==
        dataset_id
    ) %>%

    pull(
      result_file
    )


  cat(
    sprintf(
      "[%4d/%4d] %s ... ",
      dataset_index,
      expected_n_datasets,
      dataset_id
    )
  )


  dataset_start_time <-
    Sys.time()


  result <-
    tryCatch(

      {

        expanded_dataset <-
          expand_one_dataset(

            dataset_id =
              dataset_id,

            dataset_index =
              dataset_index,

            module_03_checkpoint_file =
              module_03_checkpoint_file
          )


        # ---------------------------------------------------------------------
        # Save immediately
        # ---------------------------------------------------------------------

        attr(expanded_dataset, "module_05_method") <- "implementable_fixed_posterior_expected_profit_v2"
        attr(expanded_dataset, "source_checkpoint_md5") <- unname(tools::md5sum(module_03_checkpoint_file))
        attr(expanded_dataset, "context_design_md5") <- unname(tools::md5sum(context_csv_file))
        saveRDS(
          expanded_dataset,
          output_checkpoint_file,
          compress = FALSE
        )


        elapsed_minutes <-
          as.numeric(
            difftime(
              Sys.time(),
              dataset_start_time,
              units = "mins"
            )
          )


        list(
          success =
            TRUE,

          elapsed_minutes =
            elapsed_minutes,

          error_message =
            NA_character_
        )
      },

      error =
        function(e) {

          list(
            success =
              FALSE,

            elapsed_minutes =
              as.numeric(
                difftime(
                  Sys.time(),
                  dataset_start_time,
                  units = "mins"
                )
              ),

            error_message =
              conditionMessage(e)
          )
        }
    )


  if (
    result$
      success
  ) {

    production_manifest <-
      production_manifest %>%

      mutate(

        status =
          if_else(
            experimental_dataset_id ==
              dataset_id,
            "completed",
            status
          ),

        elapsed_minutes =
          if_else(
            experimental_dataset_id ==
              dataset_id,
            result$
              elapsed_minutes,
            elapsed_minutes
          ),

        error_message =
          if_else(
            experimental_dataset_id ==
              dataset_id,
            NA_character_,
            error_message
          )
      )


    cat(
      sprintf(
        "COMPLETED | %.2f min\n",
        result$
          elapsed_minutes
      )
    )

  } else {

    production_manifest <-
      production_manifest %>%

      mutate(

        status =
          if_else(
            experimental_dataset_id ==
              dataset_id,
            "failed",
            status
          ),

        elapsed_minutes =
          if_else(
            experimental_dataset_id ==
              dataset_id,
            result$
              elapsed_minutes,
            elapsed_minutes
          ),

        error_message =
          if_else(
            experimental_dataset_id ==
              dataset_id,
            result$
              error_message,
            error_message
          )
      )


    cat(
      "FAILED\n"
    )

    cat(
      "    ",
      result$
        error_message,
      "\n"
    )
  }


  # ---------------------------------------------------------------------------
  # Save manifest after EVERY dataset
  # ---------------------------------------------------------------------------

  saveRDS(
    production_manifest,
    manifest_file
  )

  write_csv(
    production_manifest,
    manifest_csv_file
  )


  # ---------------------------------------------------------------------------
  # Release everything possible between datasets
  # ---------------------------------------------------------------------------

  rm(
    result
  )

  gc(
    verbose = FALSE
  )
}


module_05_end_time <-
  Sys.time()


# ==============================================================================
# 17. PRODUCTION STATUS
# ==============================================================================

n_completed <-
  sum(
    production_manifest$
      status ==
      "completed"
  )


n_failed <-
  sum(
    production_manifest$
      status ==
      "failed"
  )


n_pending <-
  sum(
    production_manifest$
      status ==
      "pending"
  )


cat("\n")
cat("============================================================\n")
cat("MODULE 05 DATASET EXPANSION FINISHED\n")
cat("============================================================\n")

cat(
  "Completed:",
  n_completed,
  "\n"
)

cat(
  "Failed:",
  n_failed,
  "\n"
)

cat(
  "Pending:",
  n_pending,
  "\n"
)


if (
  n_failed >
    0L
) {

  cat("\n--- FAILED DATASETS ---\n")

  print(
    production_manifest %>%
      filter(
        status ==
          "failed"
      ) %>%
      select(
        experimental_dataset_id,
        error_message
      ),
    n = Inf
  )
}


if (run_mode == "pilot") {
  cat("\nPilot finished. Inspect the three saved dataset checkpoints and manifest.\n")
  cat("Pilot output directory: ", output_dir, "\n")
} else {

# ==============================================================================
# 18. DO NOT AGGREGATE UNLESS ALL 1200 COMPLETED
# ==============================================================================

if (
  n_completed !=
    expected_n_datasets
) {

  stop(
    paste0(
      "Module 05 production is incomplete: ",
      n_completed,
      "/",
      expected_n_datasets,
      " datasets completed. ",
      "Rerun this script to retry only unfinished datasets."
    )
  )
}


# ==============================================================================
# 19. AGGREGATE ONLY THE SMALL MODULE 05 CHECKPOINTS
# ==============================================================================

cat(
  "\nAll 1200 datasets completed.\n"
)

cat(
  "Loading compact Module 05 context checkpoints...\n"
)


expanded_context_results <-
  map_dfr(
    production_manifest$
      result_file,

    readRDS
  )


# ==============================================================================
# 20. FINAL VALIDATION
# ==============================================================================

context_rows_per_dataset <-
  expanded_context_results %>%

  count(
    experimental_dataset_id,
    name =
      "n_context_rows"
  )


context_rows_per_context <-
  expanded_context_results %>%

  count(
    context_id,
    name =
      "n_dataset_rows"
  )


duplicate_check <-
  expanded_context_results %>%

  count(
    experimental_dataset_id,
    context_id,
    name =
      "n"
  )


final_validation <-
  tribble(

    ~check,
    ~valid,

    "Expected number of datasets completed",
    n_completed ==
      expected_n_datasets,

    "Expected number of expanded rows",
    nrow(
      expanded_context_results
    ) ==
      expected_n_context_rows,

    "Expected number of unique datasets",
    n_distinct(
      expanded_context_results$
        experimental_dataset_id
    ) ==
      expected_n_datasets,

    "Expected number of unique biological environments",
    n_distinct(
      expanded_context_results$
        ml_environment_id
    ) ==
      200L,

    "Expected number of unique contexts",
    n_distinct(
      expanded_context_results$
        context_id
    ) ==
      n_contexts,

    "Exactly 100 contexts per dataset",
    all(
      context_rows_per_dataset$
        n_context_rows ==
        n_contexts
    ),

    "Every context applied to all 1200 datasets",
    all(
      context_rows_per_context$
        n_dataset_rows ==
        expected_n_datasets
    ),

    "No duplicated dataset-context rows",
    all(
      duplicate_check$n ==
        1L
    ),

    "All Bayesian probabilities finite",
    all(
      is.finite(
        expanded_context_results$
          p_vra
      )
    ),

    "All Bayesian probabilities within [0,1]",
    all(
      expanded_context_results$
        p_vra >=
        0 &
        expanded_context_results$
          p_vra <=
        1
    ),

    "All posterior net-benefit means finite",
    all(
      is.finite(
        expanded_context_results$
          posterior_net_benefit_mean
      )
    ),

    "All true net benefits finite",
    all(
      is.finite(
        expanded_context_results$
          true_net_benefit
      )
    ),

    "All truth decisions present",
    all(
      !is.na(
        expanded_context_results$
          true_vra_worthwhile
      )
    ),

    "All Bayesian recommendations present",
    all(
      !is.na(
        expanded_context_results$
          bayesian_recommend_vra
      )
    ),

    "Development rows equal 80 contexts x 1200 datasets",
    sum(
      expanded_context_results$
        context_partition ==
        "development"
    ) ==
      n_development_contexts *
      expected_n_datasets,

    "Held-out rows equal 20 contexts x 1200 datasets",
    sum(
      expanded_context_results$
        context_partition ==
        "held_out"
    ) ==
      n_heldout_contexts *
      expected_n_datasets,

    "All implementable realized net benefits finite",
    all(is.finite(expanded_context_results$realized_net_benefit)),
    "All oracle probabilities in [0,1]",
    all(is.finite(expanded_context_results$oracle_p_vra) &
        expanded_context_results$oracle_p_vra >= 0 &
        expanded_context_results$oracle_p_vra <= 1),
    "All LOO statuses present",
    all(expanded_context_results$worst_loo_status %in%
        c("Reliable", "Caution", "Problematic")),
    "All Module 05 checkpoint files exist",
    all(
      file.exists(
        production_manifest$
          result_file
      )
    )
  )


# ==============================================================================
# 21. SUMMARY DIAGNOSTICS
# ==============================================================================

context_partition_summary <-
  expanded_context_results %>%

  count(
    context_partition,
    name =
      "n_rows"
  ) %>%

  mutate(
    percent =
      100 *
      n_rows /
      sum(n_rows)
  )


truth_decision_summary <-
  expanded_context_results %>%

  count(
    true_vra_worthwhile,
    name =
      "n_rows"
  ) %>%

  mutate(
    percent =
      100 *
      n_rows /
      sum(n_rows)
  )


bayesian_decision_summary <-
  expanded_context_results %>%

  count(
    bayesian_recommend_vra,
    name =
      "n_rows"
  ) %>%

  mutate(
    percent =
      100 *
      n_rows /
      sum(n_rows)
  )


bayesian_truth_confusion <-
  expanded_context_results %>%

  count(
    bayesian_decision_class,
    name =
      "n_rows"
  ) %>%

  mutate(
    percent =
      100 *
      n_rows /
      sum(n_rows)
  )


probability_summary <-
  expanded_context_results %>%

  summarise(

    n =
      n(),

    mean_p_vra =
      mean(
        p_vra
      ),

    sd_p_vra =
      sd(
        p_vra
      ),

    min_p_vra =
      min(
        p_vra
      ),

    q025_p_vra =
      unname(
        quantile(
          p_vra,
          0.025
        )
      ),

    median_p_vra =
      median(
        p_vra
      ),

    q975_p_vra =
      unname(
        quantile(
          p_vra,
          0.975
        )
      ),

    max_p_vra =
      max(
        p_vra
      )
  )


economic_summary <-
  expanded_context_results %>%

  summarise(

    mean_true_gross_benefit =
      mean(
        true_gross_benefit
      ),

    mean_true_net_benefit =
      mean(
        true_net_benefit
      ),

    mean_posterior_gross_benefit =
      mean(
        posterior_gross_benefit_mean
      ),

    mean_posterior_net_benefit =
      mean(
        posterior_net_benefit_mean
      ),

    mean_true_decision_margin =
      mean(
        true_decision_margin
      ),

    mean_posterior_decision_margin =
      mean(
        posterior_mean_decision_margin
      )
  )


context_range_summary <-
  context_design %>%

  summarise(

    crop_price_min =
      min(
        crop_price
      ),

    crop_price_max =
      max(
        crop_price
      ),

    nitrogen_price_min =
      min(
        nitrogen_price
      ),

    nitrogen_price_max =
      max(
        nitrogen_price
      ),

    zone_1_share_min =
      min(
        zone_1_share
      ),

    zone_1_share_max =
      max(
        zone_1_share
      ),

    vra_cost_min =
      min(
        vra_cost
      ),

    vra_cost_max =
      max(
        vra_cost
      ),

    merb_min =
      min(
        merb
      ),

    merb_max =
      max(
        merb
      )
  )


# ==============================================================================
# 22. COMPUTATION SUMMARY
# ==============================================================================

computation_summary <-
  production_manifest %>%

  summarise(

    n_datasets =
      n(),

    total_dataset_minutes =
      sum(
        elapsed_minutes,
        na.rm = TRUE
      ),

    mean_minutes_per_dataset =
      mean(
        elapsed_minutes,
        na.rm = TRUE
      ),

    median_minutes_per_dataset =
      median(
        elapsed_minutes,
        na.rm = TRUE
      ),

    maximum_minutes_per_dataset =
      max(
        elapsed_minutes,
        na.rm = TRUE
      )
  )


# ==============================================================================
# 23. SAVE FINAL AGGREGATE
# ==============================================================================

module_05_results <-
  list(

    module =
      "05_ml_context_expansion",

    created =
      Sys.time(),

    configuration =
      list(

        master_seed =
          module_05_master_seed,

        n_contexts =
          n_contexts,

        n_development_contexts =
          n_development_contexts,

        n_heldout_contexts =
          n_heldout_contexts,

        crop_price_range =
          crop_price_range,

        nitrogen_price_range =
          nitrogen_price_range,

        zone_1_share_range =
          zone_1_share_range,

        vra_cost_range =
          vra_cost_range,

        merb_range =
          merb_range,

        decision_probability_threshold =
          decision_probability_threshold,

        truth_operator =
          "strict >",
        primary_decision_rule = "fixed posterior expected-profit maximizing N rates",
        oracle_benchmark = "draw-wise perfect-information optimization",
        realized_truth = "profit of fixed Bayesian rates evaluated under true simulated curves",

        posterior_zone_pairing =
          paste0(
            "Independent zone posterior draws paired once per dataset ",
            "using a deterministic random permutation and held fixed ",
            "across all 100 contexts."
          ),

        module_03_io_strategy =
          paste0(
            "One frozen Module 03 dataset checkpoint loaded at a time; ",
            "aggregate Module 03 RDS not loaded."
          )
      ),

    context_design =
      context_design,

    context_validation =
      context_validation,

    dataset_environment_crosswalk =
      dataset_environment_crosswalk,

    production_manifest =
      production_manifest,

    expanded_context_results =
      expanded_context_results,

    summaries =
      list(

        context_partition =
          context_partition_summary,

        truth_decision =
          truth_decision_summary,

        bayesian_decision =
          bayesian_decision_summary,

        bayesian_truth_confusion =
          bayesian_truth_confusion,

        probability =
          probability_summary,

        economics =
          economic_summary,

        context_ranges =
          context_range_summary,

        computation =
          computation_summary
      ),

    validation =
      final_validation
  )


saveRDS(
  module_05_results,
  output_file,
  compress = FALSE
)


# ==============================================================================
# 24. SAVE LIGHTWEIGHT CSV
# ==============================================================================

expanded_summary_for_csv <-
  expanded_context_results %>%

  select(

    experimental_dataset_id,
    ml_environment_id,

    context_id,
    context_partition,

    crop_price,
    nitrogen_price,
    price_ratio,

    zone_1_share,
    zone_2_share,

    vra_cost,
    merb,

    posterior_gross_benefit_mean,
    posterior_net_benefit_mean,

    p_vra,
    bayesian_recommend_vra,
    recommended_zone_1_n, recommended_zone_2_n, recommended_uniform_n,
    realized_net_benefit, realized_vra_worthwhile,
    oracle_p_vra, oracle_posterior_gross_benefit_mean,
    worst_loo_status, maximum_pareto_k,

    true_gross_benefit,
    true_net_benefit,
    true_vra_worthwhile,

    true_decision_margin,

    bayesian_decision_class
  )


write_csv(
  expanded_summary_for_csv,
  expanded_summary_csv_file
)


# ==============================================================================
# 25. FINAL REPORT
# ==============================================================================

cat("\n")
cat("============================================================\n")
cat("MODULE 05 COMPLETED\n")
cat("============================================================\n")


cat(
  "\nExpanded rows:",
  nrow(
    expanded_context_results
  ),
  "\n"
)


cat(
  "Unique datasets:",
  n_distinct(
    expanded_context_results$
      experimental_dataset_id
  ),
  "\n"
)


cat(
  "Unique biological environments:",
  n_distinct(
    expanded_context_results$
      ml_environment_id
  ),
  "\n"
)


cat(
  "Unique contexts:",
  n_distinct(
    expanded_context_results$
      context_id
  ),
  "\n"
)


cat("\n--- FINAL VALIDATION ---\n")

print(
  final_validation,
  n = Inf
)


cat("\n--- CONTEXT PARTITIONS ---\n")

print(
  context_partition_summary,
  n = Inf
)


cat("\n--- REALIZED CONTEXT RANGES ---\n")

print(
  context_range_summary,
  width = Inf
)


cat("\n--- ORACLE TRUE-OPTIMAL VRA STATUS ---\n")

print(
  truth_decision_summary,
  n = Inf
)


cat("\n--- BAYESIAN VRA RECOMMENDATION ---\n")

print(
  bayesian_decision_summary,
  n = Inf
)


cat("\n--- BAYESIAN VS REALIZED POLICY TRUTH ---\n")

print(
  bayesian_truth_confusion,
  n = Inf
)


cat("\n--- BAYESIAN SUPPORT DISTRIBUTION ---\n")

print(
  probability_summary,
  width = Inf
)


cat("\n--- ECONOMIC SUMMARY ---\n")

print(
  economic_summary,
  width = Inf
)


cat("\n--- COMPUTATION TIME ---\n")

print(
  computation_summary,
  width = Inf
)


cat(
  "\nAggregate output:\n ",
  output_file,
  "\n"
)


cat(
  "\nDataset checkpoints:\n ",
  module_05_checkpoint_dir,
  "\n"
)


cat(
  "\nContext design CSV:\n ",
  context_csv_file,
  "\n"
)


cat(
  "\nSummary CSV:\n ",
  expanded_summary_csv_file,
  "\n"
)


if (
  !all(
    final_validation$
      valid
  )
) {

  cat("\n")
  cat("============================================================\n")
  cat("MODULE 05 VALIDATION FAILED\n")
  cat("============================================================\n")

  stop(
    "One or more Module 05 validation checks failed."
  )
}


cat("\n")
cat("============================================================\n")
cat("ALL MODULE 05 VALIDATION CHECKS PASSED.\n")
cat("Module 05 can be frozen after review of the summaries.\n")
cat("============================================================\n")

} # End full-production-only aggregation and reporting
