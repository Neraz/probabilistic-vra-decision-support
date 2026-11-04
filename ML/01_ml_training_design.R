# ============================================================
# 01_ml_training_design_final.R
# Independent ML nitrogen-rate experimental design
# No changes to frozen Bayesian production.
# ============================================================

required <- c("dplyr", "tidyr", "purrr", "tibble")
missing <- required[!vapply(required, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) stop("Missing packages: ", paste(missing, collapse = ", "))

set.seed(20260901)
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
project_root <- dirname(ml_dir)

design_dir <- file.path(
  project_root, "Simulations", "Output",
  "ML_Surrogate", "Training_Design"
)
dir.create(design_dir, recursive = TRUE, showWarnings = FALSE)

n_ml_datasets <- 1200L
replication_options <- 3:8
n_rate_options <- 4:8
n_min_options <- c(0, 20, 30)
n_max_range <- c(180, 300)
spacing_patterns <- c("regular", "irregular")
min_spacing <- 15

# All rates lie on a 5-kg grid. Minimum spacing is enforced AFTER rounding.
generate_n_rate_design <- function(n_rates, n_min, n_max, spacing_pattern) {
  stopifnot(n_rates >= 2L, n_min %% 5 == 0, n_max %% 5 == 0,
            n_max > n_min, spacing_pattern %in% spacing_patterns)
  lower <- as.integer(n_min / 5)
  upper <- as.integer(n_max / 5)
  min_gap_steps <- as.integer(ceiling(min_spacing / 5))
  total_steps <- upper - lower
  min_required <- (n_rates - 1L) * min_gap_steps
  if (total_steps < min_required) stop("Infeasible N-rate design")
  slack <- total_steps - min_required
  if (spacing_pattern == "regular") {
    # Evenly distribute all slack among gaps, exactly preserving endpoints.
    cumulative <- round(seq(0, slack, length.out = n_rates))
    steps <- lower + (0:(n_rates - 1L)) * min_gap_steps + cumulative
  } else {
    # Uniformly select ordered slack positions; gaps remain >= minimum.
    # Sample nondecreasing slack allocations via stars-and-bars.
    if (slack == 0L) {
      cumulative <- rep(0L, n_rates)
    } else {
      separators <- sort(sample.int(slack + n_rates - 2L, n_rates - 2L))
      extras <- diff(c(0L, separators, slack + n_rates - 1L)) - 1L
      cumulative <- c(0L, cumsum(extras))
    }
    steps <- lower + (0:(n_rates - 1L)) * min_gap_steps + cumulative
  }
  rates <- as.numeric(steps * 5)
  stopifnot(length(rates) == n_rates, min(diff(rates)) >= min_spacing,
            rates[1] == n_min, tail(rates, 1) == n_max)
  rates
}

ml_agronomic_design <- tibble::tibble(
  ml_dataset_id = sprintf("MLD%05d", seq_len(n_ml_datasets)),
  replicates_per_rate = sample(replication_options, n_ml_datasets, replace = TRUE),
  n_rates = sample(n_rate_options, n_ml_datasets, replace = TRUE),
  n_min = sample(n_min_options, n_ml_datasets, replace = TRUE,
                 prob = c(0.80, 0.10, 0.10)),
  n_max = round(runif(n_ml_datasets, n_max_range[1], n_max_range[2]) / 10) * 10,
  spacing_pattern = sample(spacing_patterns, n_ml_datasets, replace = TRUE,
                           prob = c(0.60, 0.40))
) |>
  dplyr::mutate(
    n_max = pmax(n_max, n_min + 100),
    n_rates_vector = purrr::pmap(
      list(n_rates, n_min, n_max, spacing_pattern), generate_n_rate_design),
    n_range = purrr::map_dbl(n_rates_vector, ~ max(.x) - min(.x)),
    mean_n_spacing = purrr::map_dbl(n_rates_vector, ~ mean(diff(.x))),
    min_n_spacing = purrr::map_dbl(n_rates_vector, ~ min(diff(.x))),
    max_n_spacing = purrr::map_dbl(n_rates_vector, ~ max(diff(.x))),
    sd_n_spacing = purrr::map_dbl(n_rates_vector, ~ stats::sd(diff(.x))),
    total_observations = 2L * n_rates * replicates_per_rate
  )

ml_n_rate_design_long <- ml_agronomic_design |>
  dplyr::select(ml_dataset_id, n_rates_vector) |>
  tidyr::unnest_longer(n_rates_vector, values_to = "n_rate") |>
  dplyr::group_by(ml_dataset_id) |>
  dplyr::mutate(n_rate_index = dplyr::row_number()) |>
  dplyr::ungroup()

validation <- tibble::tibble(
  check = c("Dataset count", "Unique IDs", "Requested rate count",
            "Strictly increasing", "Minimum spacing", "Grid multiples of 5",
            "Endpoints preserved", "Replication valid", "Rate count valid"),
  valid = c(
    nrow(ml_agronomic_design) == n_ml_datasets,
    dplyr::n_distinct(ml_agronomic_design$ml_dataset_id) == n_ml_datasets,
    all(purrr::map2_lgl(ml_agronomic_design$n_rates_vector,
                        ml_agronomic_design$n_rates, ~ length(.x) == .y)),
    all(purrr::map_lgl(ml_agronomic_design$n_rates_vector, ~ all(diff(.x) > 0))),
    all(ml_agronomic_design$min_n_spacing >= min_spacing),
    all(purrr::map_lgl(ml_agronomic_design$n_rates_vector, ~ all(.x %% 5 == 0))),
    all(purrr::pmap_lgl(list(ml_agronomic_design$n_rates_vector,
                            ml_agronomic_design$n_min, ml_agronomic_design$n_max),
                        function(rates, lower, upper) rates[1] == lower && tail(rates, 1) == upper)),
    all(ml_agronomic_design$replicates_per_rate %in% replication_options),
    all(ml_agronomic_design$n_rates %in% n_rate_options)
  )
)
if (!all(validation$valid)) stop("Design validation failed: ",
                                 paste(validation$check[!validation$valid], collapse = ", "))

results <- list(
  metadata = list(created = Sys.time(), random_seed = 20260901L,
                  n_ml_datasets = n_ml_datasets,
                  purpose = "Independent ML nitrogen-rate experimental design"),
  agronomic_design = ml_agronomic_design,
  n_rate_design_long = ml_n_rate_design_long,
  validation = validation,
  design_summary = ml_agronomic_design |>
    dplyr::summarise(n_datasets = dplyr::n(),
                     min_replicates = min(replicates_per_rate),
                     max_replicates = max(replicates_per_rate),
                     min_n_rates = min(n_rates), max_n_rates = max(n_rates),
                     min_n = min(n_min), max_n = max(n_max),
                     min_n_range = min(n_range), max_n_range = max(n_range),
                     mean_total_observations = mean(total_observations)),
  spacing_summary = dplyr::count(ml_agronomic_design, spacing_pattern) |>
    dplyr::mutate(proportion = n / sum(n)),
  replication_summary = dplyr::count(ml_agronomic_design, replicates_per_rate),
  n_rate_count_summary = dplyr::count(ml_agronomic_design, n_rates)
)
output_file <- file.path(design_dir, "ml_training_design_results.rds")
saveRDS(results, output_file)
cat("ML design saved:", output_file, "\n")
print(validation, n = Inf)
print(results$design_summary, width = Inf)
