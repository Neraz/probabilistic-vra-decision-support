# Section 3.3: paired decisions and replication sensitivity
# Reads final saved outputs only; no simulations or model refitting.
suppressPackageStartupMessages({
  library(dplyr)
  library(data.table)
})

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

bootstrap_dir <- file.path(
  output_root,
  "Data",
  "Bootstrap",
  "Aggregated"
)

bayes_file <- file.path(
  output_root,
  "Bayesian_Final_Corrected",
  "Production",
  "Aggregated",
  "bayesian_production_aggregate.rds"
)

bootstrap_file <- file.path(
  bootstrap_dir,
  "aggregated_bootstrap_results.rds"
)

output_dir <- file.path(
  output_root,
  "Manuscript_Results",
  "Section_3_3"
)

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

stopifnot(
  file.exists(bayes_file),
  file.exists(bootstrap_file)
)

message("Reading final corrected saved aggregates...")
bayes <- readRDS(bayes_file)
bootstrap_full <- readRDS(bootstrap_file)
expected_n <- 14229000L
keys <- c("experimental_dataset_id", "nitrogen_price", "vra_extra_cost", "merb")

# Paired individual decisions
boot_pair <- bootstrap_full$validated_recommendations %>%
  transmute(experimental_dataset_id, nitrogen_price, vra_extra_cost, merb,
            boot_true_vra = true_recommendation == "VRA",
            boot_correct = as.logical(correct_recommendation),
            boot_recommend_vra = probabilistic_recommendation == "VRA")
bayes_pair <- bayes$production_decisions %>%
  transmute(experimental_dataset_id, nitrogen_price, vra_extra_cost, merb,
            bayes_true_vra = as.logical(true_vra),
            bayes_correct = as.logical(decision_correct),
            bayes_recommend_vra = as.logical(recommend_vra))
stopifnot(nrow(boot_pair) == expected_n, nrow(bayes_pair) == expected_n)
# data.table uniqueN avoids materializing huge distinct tables
stopifnot(uniqueN(as.data.table(boot_pair), by = keys) == expected_n,
          uniqueN(as.data.table(bayes_pair), by = keys) == expected_n)
paired <- inner_join(boot_pair, bayes_pair, by = keys, relationship = "one-to-one")
stopifnot(nrow(paired) == expected_n,
          !anyNA(paired),
          all(paired$boot_true_vra == paired$bayes_true_vra),
          all(paired$boot_correct == (paired$boot_recommend_vra == paired$boot_true_vra)),
          all(paired$bayes_correct == (paired$bayes_recommend_vra == paired$bayes_true_vra)))
paired <- paired %>% mutate(paired_outcome = case_when(
  boot_correct & bayes_correct ~ "Both correct",
  !boot_correct & !bayes_correct ~ "Both incorrect",
  !boot_correct & bayes_correct ~ "Bayesian only correct",
  boot_correct & !bayes_correct ~ "Bootstrap only correct"
))
paired_summary <- paired %>% count(paired_outcome, name = "n") %>%
  mutate(percentage = 100 * n / sum(n))
discordance <- paired %>% summarise(
  n_discordant = sum(boot_correct != bayes_correct),
  bayesian_only_correct = sum(bayes_correct & !boot_correct),
  bootstrap_only_correct = sum(boot_correct & !bayes_correct),
  bayesian_share_of_discordance = 100 * bayesian_only_correct / n_discordant,
  bootstrap_share_of_discordance = 100 * bootstrap_only_correct / n_discordant,
  bootstrap_accuracy = mean(boot_correct),
  bayesian_accuracy = mean(bayes_correct),
  accuracy_difference_pp = 100 * (bayesian_accuracy - bootstrap_accuracy)
)
dataset_comparison <- paired %>% group_by(experimental_dataset_id) %>%
  summarise(bootstrap_accuracy = mean(boot_correct),
            bayesian_accuracy = mean(bayes_correct),
            accuracy_difference = bayesian_accuracy - bootstrap_accuracy,
            .groups = "drop")
dataset_summary <- dataset_comparison %>% summarise(
  n_datasets = n(),
  mean_accuracy_difference = mean(accuracy_difference),
  median_accuracy_difference = median(accuracy_difference),
  sd_accuracy_difference = sd(accuracy_difference),
  datasets_bayesian_better = sum(accuracy_difference > 0),
  datasets_bootstrap_better = sum(accuracy_difference < 0),
  datasets_equal = sum(accuracy_difference == 0)
)
stopifnot(nrow(dataset_comparison) == 900L,
          sum(paired_summary$n) == expected_n,
          sum(paired_summary$n[paired_summary$paired_outcome %in%
            c("Bayesian only correct", "Bootstrap only correct")]) == discordance$n_discordant,
          abs(discordance$bootstrap_accuracy - 0.9219081) < 1e-5,
          abs(discordance$bayesian_accuracy - 0.9285) < 1e-4)

# Replication: classification metrics by component from saved results
bootstrap_rep <- as.data.frame(bootstrap_full$performance_by_replication)
bayesian_rep <- as.data.frame(bayes$performance_by_replication)
# Print available names early to make schema mismatches explicit
message("Bootstrap replication fields: ", paste(names(bootstrap_rep), collapse = ", "))
message("Bayesian replication fields: ", paste(names(bayesian_rep), collapse = ", "))

# Bootstrap per-replication source has false-positive and false-negative rates;
# compute sensitivity and specificity only where class prevalence permits.
bootstrap_rep <- bootstrap_rep %>% transmute(
  method = "Bootstrap", study_component, replicates_per_rate,
  n_decisions, true_vra_rate, recommended_vra_rate,
  accuracy = overall_accuracy,
  sensitivity = if_else(true_vra_rate > 0, 1 - false_negative_rate, NA_real_),
  specificity = 1 - false_positive_rate,
  false_positive_rate, false_negative_rate,
  balanced_accuracy = if_else(true_vra_rate > 0,
                              (2 - false_negative_rate - false_positive_rate) / 2,
                              NA_real_),
  MAE = mean_absolute_delta_profit_error
)
bayesian_rep <- bayesian_rep %>% transmute(
  method = "Bayesian", study_component, replicates_per_rate,
  n_decisions, true_vra_rate, recommended_vra_rate,
  accuracy, sensitivity, specificity, false_positive_rate,
  false_negative_rate, balanced_accuracy,
  MAE = NA_real_
)
replication_comparison <- bind_rows(bootstrap_rep, bayesian_rep) %>%
  arrange(study_component, replicates_per_rate, method)

# Economic recovery MAE by replication and component, with equal dataset-price
# weighting (Bayesian table is already grouped by nitrogen price).
bayesian_mae <- bayes$gross_benefit_recovery_by_replication %>%
  group_by(study_component, replicates_per_rate) %>%
  summarise(MAE = weighted.mean(MAE, n_datasets), .groups = "drop")
replication_mae <- replication_comparison %>%
  select(method, study_component, replicates_per_rate, MAE) %>%
  left_join(bayesian_mae %>% mutate(method = "Bayesian") %>%
              rename(bayesian_recovery_MAE = MAE),
            by = c("method", "study_component", "replicates_per_rate")) %>%
  mutate(MAE = coalesce(MAE, bayesian_recovery_MAE)) %>%
  select(-bayesian_recovery_MAE)
replication_comparison <- replication_comparison %>%
  select(-MAE) %>%
  left_join(replication_mae, by = c("method", "study_component", "replicates_per_rate"))

# Exact checks against final published numbers, allowing rounding tolerances
stopifnot(
  abs(discordance$bootstrap_accuracy - 0.9219081) < 1e-5,
  abs(discordance$bayesian_accuracy - 0.9285) < 1e-4,
  abs(discordance$bayesian_only_correct - 208022) == 0,
  abs(discordance$bootstrap_only_correct - 114397) == 0,
  dataset_summary$datasets_bayesian_better == 346,
  dataset_summary$datasets_bootstrap_better == 331,
  dataset_summary$datasets_equal == 223
)

write.csv(paired_summary, file.path(output_dir, "paired_decision_summary.csv"), row.names = FALSE)
write.csv(discordance, file.path(output_dir, "paired_decision_discordance.csv"), row.names = FALSE)
write.csv(dataset_comparison, file.path(output_dir, "paired_accuracy_by_dataset.csv"), row.names = FALSE)
write.csv(dataset_summary, file.path(output_dir, "paired_accuracy_dataset_summary.csv"), row.names = FALSE)
write.csv(replication_comparison, file.path(output_dir, "decision_performance_by_replication.csv"), row.names = FALSE)
write.csv(replication_mae, file.path(output_dir, "gross_benefit_mae_by_replication.csv"), row.names = FALSE)

cat("\n=== PAIRED DECISIONS ===\n"); print(paired_summary)
cat("\n=== DISCORDANCE ===\n"); print(discordance, width = Inf)
cat("\n=== DATASET-LEVEL SUMMARY ===\n"); print(dataset_summary, width = Inf)
cat("\n=== HETEROGENEOUS ENVIRONMENTS BY REPLICATION ===\n")
print(replication_comparison %>% filter(study_component == "Main continuous") %>%
        select(method, replicates_per_rate, MAE, sensitivity, specificity, balanced_accuracy),
      n = Inf, width = Inf)
cat("\nSaved to: ", output_dir, "\n", sep = "")
