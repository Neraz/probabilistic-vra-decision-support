
# ==============================================================
# SECTION 3.2 — BAYESIAN MODEL UNCERTAINTY AND EONR ESTIMATION
#
# Reproduce manuscript results from final corrected saved outputs
# No model fitting, simulation, or diagnostic exploration
# ==============================================================

# 1. Packages and paths -----------------------------------------

library(dplyr)
library(tidyr)
library(ggplot2)

# Determine repository root from this script's location
source_frames <- lapply(sys.frames(), function(frame) frame$ofile)
source_frames <- Filter(Negate(is.null), source_frames)

if (!length(source_frames)) {
  stop("Run this script using source() so its location can be determined.")
}

script_file <- normalizePath(
  tail(source_frames, 1L)[[1L]],
  mustWork = TRUE
)

results_dir <- dirname(script_file)
project_root <- dirname(results_dir)

# Simulation and Bayesian outputs
output_root <- file.path(project_root, "Simulations", "Output")

data_dir <- file.path(output_root, "Data")

bayes_dir <- file.path(
  output_root,
  "Bayesian_Final_Corrected",
  "Production",
  "Aggregated"
)

output_dir <- file.path(
  output_root,
  "Manuscript_Results",
  "Section_3_2"
)

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)


# 2. Read saved results ------------------------------------------

bayes <- readRDS(
  file.path(bayes_dir, "bayesian_production_aggregate.rds")
)

true_params <- read.csv(
  file.path(data_dir, "zone_true_parameters.csv")
)

tasks <- read.csv(
  file.path(data_dir, "simulation_tasks.csv")
)


# 3. Model eligibility and exclusions ----------------------------

eligibility <- bayes$model_averaging_validation

eligibility_summary <- eligibility %>%
  count(n_eligible_models, name = "n_analyses") %>%
  mutate(
    percent = 100 * n_analyses / sum(n_analyses)
  ) %>%
  arrange(desc(n_eligible_models))

excluded_models <- eligibility %>%
  filter(!is.na(excluded_models), excluded_models != "") %>%
  separate_rows(excluded_models, sep = ";") %>%
  count(excluded_models, name = "n_excluded")

all_models <- c(
  "quadratic",
  "linear_plateau",
  "quadratic_plateau",
  "mitscherlich"
)

exclusion_summary <- data.frame(model = all_models) %>%
  left_join(
    excluded_models,
    by = c("model" = "excluded_models")
  ) %>%
  mutate(
    n_excluded = replace_na(n_excluded, 0L),
    percent_excluded = 100 * n_excluded / nrow(eligibility)
  )

write.csv(
  eligibility_summary,
  file.path(output_dir, "Model_Eligibility_Summary.csv"),
  row.names = FALSE
)

write.csv(
  exclusion_summary,
  file.path(output_dir, "Model_Exclusion_Summary.csv"),
  row.names = FALSE
)


# 4. PSIS-LOO reliability ----------------------------------------

loo_summary <- bayes$loo_reliability_summary %>%
  mutate(
    percent = 100 * proportion
  )

write.csv(
  loo_summary,
  file.path(output_dir, "PSIS_LOO_Reliability.csv"),
  row.names = FALSE
)


# 5. Predictive stacking weights --------------------------------

# Complete the four-model set for every dataset-zone analysis.
# Excluded models receive zero weight, so all means use the same
# denominator of 1,800 dataset-zone analyses.

weights_complete <- bayes$stacking_weights %>%
  complete(
    nesting(experimental_dataset_id, zone),
    model = all_models,
    fill = list(stacking_weight = 0)
  )

# Mean weight across all dataset-zone analyses
mean_weights <- weights_complete %>%
  group_by(model) %>%
  summarise(
    mean_weight = mean(stacking_weight),
    .groups = "drop"
  )

# Highest-weight model in each dataset-zone analysis
# Alphabetical ordering provides deterministic tie-breaking.

best_models <- weights_complete %>%
  arrange(
    experimental_dataset_id,
    zone,
    desc(stacking_weight),
    model
  ) %>%
  group_by(experimental_dataset_id, zone) %>%
  slice_head(n = 1) %>%
  ungroup()

best_frequency <- best_models %>%
  count(model, name = "n_best") %>%
  complete(
    model = all_models,
    fill = list(n_best = 0)
  ) %>%
  mutate(
    percent_best = 100 * n_best / nrow(best_models)
  )

stacking_summary <- mean_weights %>%
  left_join(best_frequency, by = "model") %>%
  arrange(desc(mean_weight))

write.csv(
  stacking_summary,
  file.path(output_dir, "Model_Stacking_Weights.csv"),
  row.names = FALSE
)


# 6. Figure 4 — Predictive stacking weights ----------------------

figure4_data <- stacking_summary %>%
  mutate(
    model_label = recode(
      model,
      quadratic = "Quadratic",
      linear_plateau = "Linear plateau",
      quadratic_plateau = "Quadratic plateau",
      mitscherlich = "Mitscherlich"
    ),
    model_label = factor(
      model_label,
      levels = c(
        "Mitscherlich",
        "Quadratic plateau",
        "Linear plateau",
        "Quadratic"
      )
    ),
    percent_label = sprintf("%.1f%%", percent_best)
  )

figure4 <- ggplot(
  figure4_data,
  aes(x = mean_weight, y = model_label)
) +
  geom_col(
    width = 0.55,
    fill = "grey55"
  ) +
  geom_text(
    aes(label = percent_label),
    hjust = -0.15,
    size = 4.5
  ) +
  scale_x_continuous(
    limits = c(0, 0.82),
    breaks = seq(0, 0.8, 0.2),
    expand = c(0, 0)
  ) +
  labs(
    x = "Mean predictive stacking weight",
    y = NULL
  ) +
  theme_classic(base_size = 13) +
  theme(
    axis.text = element_text(size = 12),
    axis.title.x = element_text(size = 13),
    axis.line.y = element_blank(),
    axis.ticks.y = element_blank()
  )

ggsave(
  file.path(output_dir, "Figure_4_Bayesian_Stacking_Weights.png"),
  figure4,
  width = 7.5,
  height = 4.2,
  dpi = 300
)

ggsave(
  file.path(output_dir, "Figure_4_Bayesian_Stacking_Weights.pdf"),
  figure4,
  width = 7.5,
  height = 4.2
)


# 7. Bayesian EONR recovery --------------------------------------

# True zone-specific EONRs from the generating functions
truth <- true_params %>%
  select(
    study_component,
    environment_id,
    zone,
    true_eonr
  )

# Attach generating environment to each experimental dataset
dataset_truth <- tasks %>%
  select(
    experimental_dataset_id,
    study_component,
    environment_id,
    replicates_per_rate,
    simulation_repetition
  ) %>%
  left_join(
    truth,
    by = c("study_component", "environment_id"),
    relationship = "many-to-many"
  )

# Match posterior estimates to their true zone-specific EONRs
eonr_validation <- bayes$eonr_summary %>%
  left_join(
    dataset_truth,
    by = c("experimental_dataset_id", "zone"),
    relationship = "one-to-one"
  ) %>%
  mutate(
    error = posterior_mean_eonr - true_eonr,
    absolute_error = abs(error),
    squared_error = error^2,
    interval_width = upper_95_eonr - lower_95_eonr,
    covered = true_eonr >= lower_95_eonr &
              true_eonr <= upper_95_eonr
  )

# Overall accuracy
eonr_overall <- eonr_validation %>%
  summarise(
    n = n(),
    mean_bias = mean(error),
    MAE = mean(absolute_error),
    RMSE = sqrt(mean(squared_error)),
    correlation = cor(posterior_mean_eonr, true_eonr),
    coverage_95 = 100 * mean(covered),
    mean_interval_width = mean(interval_width),
    median_interval_width = median(interval_width)
  )

# Accuracy by experimental replication
eonr_by_replication <- eonr_validation %>%
  group_by(replicates_per_rate) %>%
  summarise(
    n = n(),
    mean_bias = mean(error),
    MAE = mean(absolute_error),
    RMSE = sqrt(mean(squared_error)),
    coverage_95 = 100 * mean(covered),
    mean_interval_width = mean(interval_width),
    .groups = "drop"
  )

write.csv(
  eonr_overall,
  file.path(output_dir, "EONR_Recovery_Overall.csv"),
  row.names = FALSE
)

write.csv(
  eonr_by_replication,
  file.path(output_dir, "EONR_Recovery_By_Replication.csv"),
  row.names = FALSE
)


# 8. Print manuscript results ------------------------------------

cat("\n============================================\n")
cat("SECTION 3.2 — FINAL MANUSCRIPT RESULTS\n")
cat("============================================\n")

cat("\nMODEL ELIGIBILITY\n")
print(eligibility_summary)

cat("\nMODEL EXCLUSIONS\n")
print(exclusion_summary)

cat("\nPSIS-LOO RELIABILITY\n")
print(loo_summary)

cat("\nPREDICTIVE STACKING WEIGHTS\n")
print(stacking_summary)

cat("\nEONR RECOVERY — OVERALL\n")
print(eonr_overall, width = Inf)

cat("\nEONR RECOVERY — BY REPLICATION\n")
print(eonr_by_replication, n = Inf, width = Inf)

cat("\nResults saved to:\n", output_dir, "\n")

print(figure4)
