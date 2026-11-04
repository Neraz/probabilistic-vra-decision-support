# ============================================================
# 05_bootstrap_section_01.R
#
# BOOTSTRAP SETUP AND STRATIFIED RESAMPLING
# ============================================================
#
# Defines:
#
#   - bootstrap controls,
#   - reproducible bootstrap seeds,
#   - stratified resampling within zone x N rate, and
#   - validation of bootstrap samples.
#
# Observations are resampled with replacement independently
# within each zone x N-rate stratum. The original number of
# observations in every stratum is retained.
# ============================================================


# ------------------------------------------------------------
# 1. Required packages and objects
# ------------------------------------------------------------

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


required_objects <- c(
  "simulated_data",
  "bootstrap_replicates",
  "minimum_bootstrap_success_rate",
  "master_seed"
)

missing_objects <- required_objects[
  !vapply(
    required_objects,
    exists,
    logical(1),
    inherits = TRUE
  )
]

if (length(missing_objects) > 0L) {
  stop(
    paste0(
      "Required objects are missing: ",
      paste(
        missing_objects,
        collapse = ", "
      ),
      ". Source 00_config.R and 01_generate_data.R ",
      "before the bootstrap module."
    )
  )
}


# ------------------------------------------------------------
# 2. Bootstrap controls
# ------------------------------------------------------------

n_bootstrap <- as.integer(
  bootstrap_replicates
)


if (
  length(n_bootstrap) != 1L ||
    is.na(n_bootstrap) ||
    n_bootstrap < 1L
) {
  stop(
    "bootstrap_replicates must define a positive integer."
  )
}


bootstrap_confidence_level <- 0.95


bootstrap_lower_probability <-
  (
    1 -
      bootstrap_confidence_level
  ) / 2


bootstrap_upper_probability <-
  1 -
  bootstrap_lower_probability


# ------------------------------------------------------------
# 3. Bootstrap resampling design
# ------------------------------------------------------------

# Resampling is performed independently within each combination
# of management zone and experimental N rate. This preserves the
# treatment structure and the original replication level.

bootstrap_stratum_columns <- c(
  "zone",
  "n_rate"
)


# ------------------------------------------------------------
# 4. Generate reproducible bootstrap seeds
# ------------------------------------------------------------

create_bootstrap_seed_table <- function(
    experimental_dataset_id,
    study_component,
    environment_id,
    replicates_per_rate,
    simulation_repetition,
    simulation_seed,
    n_bootstrap_value = n_bootstrap,
    base_seed = master_seed
) {

  identifier_lengths <- c(
    length(
      experimental_dataset_id
    ),
    length(
      study_component
    ),
    length(
      environment_id
    ),
    length(
      replicates_per_rate
    ),
    length(
      simulation_repetition
    ),
    length(
      simulation_seed
    )
  )


  if (
    any(
      identifier_lengths != 1L
    )
  ) {
    stop(
      paste0(
        "A single experimental dataset and its ",
        "identifiers are required."
      )
    )
  }


  if (
    !is.numeric(
      n_bootstrap_value
    ) ||
      length(
        n_bootstrap_value
      ) != 1L ||
      !is.finite(
        n_bootstrap_value
      ) ||
      n_bootstrap_value < 1 ||
      n_bootstrap_value !=
        as.integer(
          n_bootstrap_value
        )
  ) {
    stop(
      "n_bootstrap_value must be a positive integer."
    )
  }


  dataset_number <- suppressWarnings(
    as.integer(
      gsub(
        "[^0-9]",
        "",
        experimental_dataset_id
      )
    )
  )


  if (
    is.na(dataset_number) ||
      dataset_number < 1L
  ) {
    stop(
      paste(
        "Could not derive a numeric seed component from",
        experimental_dataset_id
      )
    )
  }


  bootstrap_replicate <-
    seq_len(
      as.integer(
        n_bootstrap_value
      )
    )


  bootstrap_seed_numeric <-
    as.numeric(
      base_seed
    ) +
    as.numeric(
      dataset_number
    ) * 100000 +
    bootstrap_replicate


  if (
    any(
      !is.finite(
        bootstrap_seed_numeric
      )
    ) ||
      any(
        bootstrap_seed_numeric >
          .Machine$integer.max
      )
  ) {
    stop(
      paste0(
        "Bootstrap seed generation exceeded the ",
        "valid integer range."
      )
    )
  }


  tibble(
    experimental_dataset_id =
      experimental_dataset_id,

    study_component =
      study_component,

    environment_id =
      environment_id,

    replicates_per_rate =
      as.integer(
        replicates_per_rate
      ),

    simulation_repetition =
      as.integer(
        simulation_repetition
      ),

    simulation_seed =
      as.integer(
        simulation_seed
      ),

    bootstrap_replicate =
      bootstrap_replicate,

    bootstrap_seed =
      as.integer(
        bootstrap_seed_numeric
      )
  )
}


# ------------------------------------------------------------
# 5. Resample one experimental dataset
# ------------------------------------------------------------

resample_experimental_dataset <- function(
    experimental_data,
    bootstrap_replicate,
    bootstrap_seed
) {

  required_columns <- c(
    "experimental_dataset_id",
    "study_component",
    "environment_id",
    "replicates_per_rate",
    "simulation_repetition",
    "simulation_seed",
    bootstrap_stratum_columns,
    "replicate",
    "observed_yield"
  )


  missing_columns <- setdiff(
    required_columns,
    names(
      experimental_data
    )
  )


  if (
    length(
      missing_columns
    ) > 0L
  ) {
    stop(
      paste0(
        "The experimental dataset is missing: ",
        paste(
          missing_columns,
          collapse = ", "
        )
      )
    )
  }


  dataset_identifiers <-
    experimental_data %>%
    distinct(
      experimental_dataset_id,
      study_component,
      environment_id,
      replicates_per_rate,
      simulation_repetition,
      simulation_seed
    )


  if (
    nrow(
      dataset_identifiers
    ) != 1L
  ) {
    stop(
      paste0(
        "The supplied data must contain exactly ",
        "one experimental dataset."
      )
    )
  }


  if (
    length(
      bootstrap_replicate
    ) != 1L ||
      !is.finite(
        bootstrap_replicate
      )
  ) {
    stop(
      "bootstrap_replicate must be a single finite value."
    )
  }


  if (
    length(
      bootstrap_seed
    ) != 1L ||
      !is.finite(
        bootstrap_seed
      )
  ) {
    stop(
      "bootstrap_seed must be a single finite value."
    )
  }


  set.seed(
    as.integer(
      bootstrap_seed
    )
  )


  experimental_data %>%

    group_by(
      across(
        all_of(
          bootstrap_stratum_columns
        )
      )
    ) %>%

    group_modify(
      ~ {

        stratum_size <-
          nrow(
            .x
          )


        sampled_rows <-
          sample.int(
            n =
              stratum_size,

            size =
              stratum_size,

            replace =
              TRUE
          )


        .x[
          sampled_rows,
          ,
          drop = FALSE
        ] %>%

          mutate(
            original_replicate =
              replicate,

            bootstrap_sample_position =
              seq_len(
                stratum_size
              ),

            replicate =
              bootstrap_sample_position
          )
      }
    ) %>%

    ungroup() %>%

    mutate(
      bootstrap_replicate =
        as.integer(
          bootstrap_replicate
        ),

      bootstrap_seed =
        as.integer(
          bootstrap_seed
        )
    ) %>%

    relocate(
      experimental_dataset_id,
      study_component,
      environment_id,
      replicates_per_rate,
      simulation_repetition,
      simulation_seed,
      bootstrap_replicate,
      bootstrap_seed,
      zone,
      n_rate,
      replicate,
      original_replicate,
      bootstrap_sample_position
    )
}


# ------------------------------------------------------------
# 6. Validate one bootstrap sample
# ------------------------------------------------------------

validate_bootstrap_sample <- function(
    original_data,
    bootstrap_data
) {

  original_structure <-
    original_data %>%

    count(
      zone,
      n_rate,
      name = "original_n"
    )


  bootstrap_structure <-
    bootstrap_data %>%

    count(
      zone,
      n_rate,
      name = "bootstrap_n"
    )


  structure_check <-
    original_structure %>%

    full_join(
      bootstrap_structure,

      by = c(
        "zone",
        "n_rate"
      )
    ) %>%

    mutate(
      valid =
        !is.na(
          original_n
        ) &
        !is.na(
          bootstrap_n
        ) &
        original_n ==
          bootstrap_n
    )


  identifier_check <-
    bootstrap_data %>%

    summarise(
      n_experimental_datasets =
        n_distinct(
          experimental_dataset_id
        ),

      n_study_components =
        n_distinct(
          study_component
        ),

      n_environments =
        n_distinct(
          environment_id
        ),

      n_replication_levels =
        n_distinct(
          replicates_per_rate
        ),

      n_simulation_repetitions =
        n_distinct(
          simulation_repetition
        ),

      n_simulation_seeds =
        n_distinct(
          simulation_seed
        ),

      n_bootstrap_replicates =
        n_distinct(
          bootstrap_replicate
        ),

      n_bootstrap_seeds =
        n_distinct(
          bootstrap_seed
        )
    )


  validation_result <- list(
    valid_structure =
      all(
        structure_check$valid
      ),

    valid_row_count =
      nrow(
        original_data
      ) ==
      nrow(
        bootstrap_data
      ),

    valid_identifiers =
      all(
        unlist(
          identifier_check[
            1,
            ,
            drop = TRUE
          ]
        ) == 1L
      ),

    finite_response =
      all(
        is.finite(
          bootstrap_data$
            observed_yield
        )
      ),

    structure_check =
      structure_check,

    identifier_check =
      identifier_check
  )


  validation_result$valid <-
    validation_result$
      valid_structure &&
    validation_result$
      valid_row_count &&
    validation_result$
      valid_identifiers &&
    validation_result$
      finite_response


  validation_result
}


# ------------------------------------------------------------
# 7. Validate Section 01 interface
# ------------------------------------------------------------

required_section_01_functions <- c(
  "create_bootstrap_seed_table",
  "resample_experimental_dataset",
  "validate_bootstrap_sample"
)


missing_section_01_functions <-
  required_section_01_functions[
    !vapply(
      required_section_01_functions,
      exists,
      logical(1),
      inherits = TRUE
    )
  ]


if (
  length(
    missing_section_01_functions
  ) > 0L
) {
  stop(
    paste0(
      "Bootstrap Section 01 did not create: ",
      paste(
        missing_section_01_functions,
        collapse = ", "
      )
    )
  )
}


# ------------------------------------------------------------
# 8. Console summary
# ------------------------------------------------------------

cat(
  "\n============================================================\n",
  "Bootstrap Section 01 loaded successfully.\n",
  "============================================================\n",
  "Bootstrap replicates per dataset: ",
  n_bootstrap,
  "\n",
  "Bootstrap confidence level: ",
  bootstrap_confidence_level,
  "\n",
  "Resampling strata: ",
  paste(
    bootstrap_stratum_columns,
    collapse = " x "
  ),
  "\n",
  "============================================================\n\n",
  sep = ""
)