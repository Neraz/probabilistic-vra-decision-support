# Module 09 — Environmental break-even analysis for VRA
# Independent, conditional valuation of environmental benefits (EUR/ha).
# Does NOT assume or infer actual N savings or emissions reductions.
# Uses immutable compact Bayesian checkpoints; no model refitting.
# Bayesian decision identification is bounded by the saved MERB probability grid.

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

find_project_dir <- function(start_dir = getwd()) {
  marker <- file.path('Simulations', 'Output', 'Bayesian_Final_Corrected',
                      'Production', 'Dataset_Results')
  candidates <- c(Sys.getenv('PROJECT_DIR', unset = ''), start_dir)
  if (exists('project_dir', envir = .GlobalEnv, inherits = FALSE))
    candidates <- c(candidates, get('project_dir', envir = .GlobalEnv))
  if (requireNamespace('rstudioapi', quietly = TRUE) && rstudioapi::isAvailable()) {
    editor <- tryCatch(rstudioapi::getSourceEditorContext()$path, error = function(e) '')
    if (length(editor) == 1L && nzchar(editor)) candidates <- c(candidates, dirname(editor))
  }
  for (candidate in unique(candidates)) {
    if (length(candidate) != 1L || is.na(candidate) || !nzchar(candidate) || !dir.exists(candidate)) next
    current <- normalizePath(candidate, winslash = '/', mustWork = TRUE)
    repeat {
      if (dir.exists(file.path(current, marker))) return(current)
      parent <- dirname(current)
      if (identical(parent, current)) break
      current <- parent
    }
  }
  stop('Cannot locate project root; set PROJECT_DIR or run within the project.')
}

project_dir <- find_project_dir()

output_dir <- file.path(project_dir, 'Simulations', 'Output')

checkpoint_dir <- file.path(
  output_dir, 'Bayesian_Final_Corrected',
  'Production', 'Dataset_Results'
)

output_dir_09 <- file.path(
  output_dir, 'Bayesian_Final_Corrected',
  'Environmental_09_Breakeven'
)
dir.create(file.path(output_dir_09, 'Tables'), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(output_dir_09, 'Figures'), recursive = TRUE, showWarnings = FALSE)

# Conditional environmental values, not estimates of realized external benefits.
# Extend this grid after inspecting the first results if needed.
environmental_values <- seq(0, 50, by = 1) # EUR/ha
probability_cutoff <- 0.80
expected_datasets <- 900L
expected_decisions <- 14229000L
files <- sort(list.files(checkpoint_dir, pattern = '^D[0-9]{6}__bayesian_result\\.rds$', full.names = TRUE))
if (length(files) != expected_datasets) stop('Expected 900 checkpoints; found ', length(files))

extract_one <- function(path) {
  x <- readRDS(path)
  id <- x$experimental_dataset_id
  if (!identical(basename(path), paste0(id, '__bayesian_result.rds'))) stop('Checkpoint ID mismatch: ', path)
  d <- as.data.table(x$production_decisions)
  needed <- c('nitrogen_price', 'vra_extra_cost', 'merb', 'recommend_vra',
              'true_net_vra_benefit', 'probability_net_benefit_exceeds_merb',
              'decision_probability_threshold')
  if (!all(needed %in% names(d))) stop('Missing decision columns: ', id)
  d <- d[, ..needed]
  d[, experimental_dataset_id := id]
  d[, `:=`(recommend_vra = as.logical(recommend_vra),
           true_eligible = true_net_vra_benefit > merb)]
  if (anyNA(d) || nrow(d) != 10L * 31L * 51L) stop('Incomplete decision grid: ', id)
  if (any(abs(d$decision_probability_threshold - probability_cutoff) > 1e-10))
    stop('Unexpected probability threshold: ', id)
  if (!all(d$recommend_vra == (d$probability_net_benefit_exceeds_merb >= probability_cutoff)))
    stop('Baseline decision/probability disagreement: ', id)
  d
}

message('Loading 900 immutable Bayesian checkpoints...')
d <- rbindlist(lapply(files, extract_one), use.names = TRUE)
if (nrow(d) != expected_decisions) stop('Unexpected decision count: ', nrow(d))
setorder(d, experimental_dataset_id, nitrogen_price, vra_extra_cost, merb)
if (anyDuplicated(d, by = c('experimental_dataset_id', 'nitrogen_price', 'vra_extra_cost', 'merb')))
  stop('Duplicate economic decision keys')
merb_grid <- sort(unique(d$merb))
if (!identical(as.numeric(merb_grid), as.numeric(0:50))) stop('Expected MERB grid 0:50 in EUR 1 steps')

# Recover gross-benefit exceedance probabilities using the complete cost + MERB
# threshold grid (0:80). Under additive VRA costs, the posterior probability
# depends on the sum (cost + MERB), not on its decomposition.
# Cross-check this restriction before pooling repeated thresholds.
d[, gross_threshold := as.integer(round(vra_extra_cost + merb))]
if (any(abs(d$vra_extra_cost + d$merb - d$gross_threshold) > 1e-9))
  stop('Non-integer gross-benefit thresholds; revise lookup construction')

lookup <- d[, .(
  p_min = min(probability_net_benefit_exceeds_merb),
  p_max = max(probability_net_benefit_exceeds_merb),
  n_duplicates = .N
), by = .(experimental_dataset_id, nitrogen_price, gross_threshold)]

max_spread <- max(lookup$p_max - lookup$p_min)
message('Largest probability disagreement at equal gross threshold: ', signif(max_spread, 5))
# Equal thresholds must imply equal probabilities; otherwise costs enter the
# posterior benefit in a way that invalidates this reconstruction.
if (max_spread > 1e-8)
  stop('Posterior probabilities depend on more than cost + MERB; cannot pool threshold grid.')
lookup[, probability := (p_min + p_max) / 2]
setorder(lookup, experimental_dataset_id, nitrogen_price, gross_threshold)
checks <- lookup[, .(n_thresholds = .N,
                     minimum = min(gross_threshold), maximum = max(gross_threshold),
                     violations = sum(diff(probability) > 1e-8)),
                 by = .(experimental_dataset_id, nitrogen_price)]
if (!all(checks$n_thresholds == 81L & checks$minimum == 0L &
         checks$maximum == 80L & checks$violations == 0L))
  stop('Incomplete or nonmonotone reconstructed gross threshold grid')

cutoffs <- lookup[, .(
  n_yes = sum(probability >= probability_cutoff),
  highest_yes = if (any(probability >= probability_cutoff))
    as.numeric(max(gross_threshold[probability >= probability_cutoff])) else NA_real_
), by = .(experimental_dataset_id, nitrogen_price)]
cutoffs[, `:=`(
  cutoff_lower = fifelse(n_yes == 0L, -Inf, highest_yes),
  cutoff_upper = fifelse(n_yes == 81L, Inf,
                         fifelse(n_yes == 0L, 0, highest_yes + 1))
)]
d <- merge(d, cutoffs[, .(experimental_dataset_id, nitrogen_price,
                          cutoff_lower, cutoff_upper)],
           by = c('experimental_dataset_id', 'nitrogen_price'),
           all.x = TRUE, sort = FALSE)
d[, `:=`(
  true_breakeven_eur_ha = pmax(0, merb - true_net_vra_benefit),
  bayes_breakeven_lower = pmax(0, vra_extra_cost + merb - cutoff_upper),
  bayes_breakeven_upper = pmax(0, vra_extra_cost + merb - cutoff_lower)
)]
d[recommend_vra == TRUE, `:=`(bayes_breakeven_lower = 0,
                               bayes_breakeven_upper = 0)]
# Check that reconstructed threshold decisions reproduce every original decision.
reconstructed <- d$gross_threshold <= d$cutoff_lower
if (!all(reconstructed == d$recommend_vra))
  stop('Reconstructed gross threshold decisions disagree with original baseline')

# Save decision-level break-even bounds once; no repeated 14.2M-row exports.
fwrite(d[, .(experimental_dataset_id, nitrogen_price, vra_extra_cost, merb,
             true_eligible, recommend_vra, true_breakeven_eur_ha,
             bayes_breakeven_lower, bayes_breakeven_upper)],
       file.path(output_dir_09, 'Tables', 'decision_breakeven_bounds.csv.gz'))

# Exact true curve; lower/upper Bayesian recommendation rates, derived by
# monotonicity from the saved probability grid. No interpolation/extrapolation.
# Evaluate in N-price chunks to limit memory.
results <- vector('list', length(unique(d$nitrogen_price)))
price_values <- sort(unique(d$nitrogen_price))
for (i in seq_along(price_values)) {
  price <- price_values[i]
  message('Evaluating environmental values for nitrogen price ', price)
  q <- d[nitrogen_price == price]
  pieces <- vector('list', length(environmental_values))
  for (j in seq_along(environmental_values)) {
    E <- environmental_values[j]
    true_yes <- (q$true_net_vra_benefit + E) > q$merb
    if (E == 0) {
      bayes_low <- q$recommend_vra
      bayes_high <- q$recommend_vra
    } else {
      shifted <- q$vra_extra_cost + q$merb - E
      # At cutoff_lower, the recommendation is certain YES.
      # At cutoff_upper or above, the recommendation is certain NO.
      bayes_low <- shifted <= q$cutoff_lower
      bayes_high <- shifted < q$cutoff_upper
      # For unbounded tails, finite shifts are unresolved as appropriate.
    }
    if (anyNA(bayes_low) || anyNA(bayes_high))
      stop('Missing Bayesian decisions at environmental value ', E, ' and N price ', price)
    pieces[[j]] <- data.table(
      nitrogen_price = price,
      environmental_value_eur_ha = E,
      n_decisions = nrow(q),
      true_economic_rate = mean(true_yes),
      bayes_rate_lower = mean(bayes_low),
      bayes_rate_upper = mean(bayes_high),
      identified_share = mean(bayes_low == bayes_high),
      true_new_rate = mean(!q$true_eligible & true_yes),
      bayes_new_lower = mean(!q$recommend_vra & bayes_low),
      bayes_new_upper = mean(!q$recommend_vra & bayes_high)
    )
  }
  results[[i]] <- rbindlist(pieces)
}
by_price <- rbindlist(results)
summary <- by_price[, .(
  n_decisions = sum(n_decisions),
  true_economic_rate = weighted.mean(true_economic_rate, n_decisions),
  bayes_rate_lower = weighted.mean(bayes_rate_lower, n_decisions),
  bayes_rate_upper = weighted.mean(bayes_rate_upper, n_decisions),
  identified_share = weighted.mean(identified_share, n_decisions),
  true_new_rate = weighted.mean(true_new_rate, n_decisions),
  bayes_new_lower = weighted.mean(bayes_new_lower, n_decisions),
  bayes_new_upper = weighted.mean(bayes_new_upper, n_decisions)
), by = environmental_value_eur_ha]
setorder(summary, environmental_value_eur_ha)
base <- summary[environmental_value_eur_ha == 0]
if (nrow(base) != 1L || abs(base$bayes_rate_lower - base$bayes_rate_upper) > 1e-12)
  stop('Baseline Bayesian bounds must coincide')
summary[, `:=`(
  true_change_pp = 100 * (true_economic_rate - base$true_economic_rate),
  bayes_change_lower_pp = 100 * (bayes_rate_lower - base$bayes_rate_lower),
  bayes_change_upper_pp = 100 * (bayes_rate_upper - base$bayes_rate_upper)
)]
if (any(summary$bayes_rate_lower > summary$bayes_rate_upper + 1e-12))
  stop('Inconsistent identification bounds')
if (any(diff(summary$true_economic_rate) < -1e-12) ||
    any(diff(summary$bayes_rate_lower) < -1e-12) ||
    any(diff(summary$bayes_rate_upper) < -1e-12))
  stop('Nonmonotonic environmental sensitivity')
if (any(summary$n_decisions != expected_decisions)) stop('Changing denominator')

fwrite(lookup, file.path(output_dir_09, 'Tables', 'reconstructed_gross_probability_grid.csv.gz'))
fwrite(by_price, file.path(output_dir_09, 'Tables', 'sensitivity_by_nitrogen_price.csv'))
fwrite(summary, file.path(output_dir_09, 'Tables', 'sensitivity_overall.csv'))

# Distribution of break-even values; explicitly retain unresolved tails.
breakeven_summary <- d[, .(
  n = .N,
  true_baseline_share = mean(true_eligible),
  bayes_baseline_share = mean(recommend_vra),
  true_median_required = median(true_breakeven_eur_ha[!true_eligible]),
  true_p75_required = as.numeric(quantile(true_breakeven_eur_ha[!true_eligible], .75)),
  bayes_fraction_upper_unbounded = mean(is.infinite(bayes_breakeven_upper[!recommend_vra])),
  bayes_fraction_lower_zero = mean(bayes_breakeven_lower[!recommend_vra] == 0)
), by = nitrogen_price]
fwrite(breakeven_summary, file.path(output_dir_09, 'Tables', 'breakeven_diagnostics_by_price.csv'))

if (anyNA(summary$bayes_rate_lower) || anyNA(summary$bayes_rate_upper))
  stop('Missing Bayesian sensitivity results; figure not generated')

# Figure: shaded interval is IDENTIFICATION, not statistical uncertainty.
fig_data <- rbindlist(list(
  summary[, .(environmental_value_eur_ha, strategy = 'True economic potential',
              lower = 100 * true_economic_rate, upper = 100 * true_economic_rate)],
  summary[, .(environmental_value_eur_ha, strategy = 'Bayesian recommendations',
              lower = 100 * bayes_rate_lower, upper = 100 * bayes_rate_upper)]
))
fig_data[, strategy := factor(strategy,
  levels = c('True economic potential', 'Bayesian recommendations'))]
p <- ggplot(fig_data, aes(x = environmental_value_eur_ha, group = strategy)) +
  geom_ribbon(aes(ymin = lower, ymax = upper, fill = strategy), alpha = .15,
              colour = NA) +
  geom_line(aes(y = lower, colour = strategy), linewidth = .8) +
  geom_line(aes(y = upper, colour = strategy), linewidth = .8, linetype = 'dashed') +
  geom_point(data = fig_data[environmental_value_eur_ha == 0],
             aes(y = lower, colour = strategy), size = 2.5) +
  scale_x_continuous(breaks = seq(0, 50, 10)) +
  labs(x = 'Monetary value of environmental benefits (EUR/ha)',
       y = 'Share of decisions (%)', colour = NULL, fill = NULL,
       caption = 'Bayesian bounds reflect incomplete identification below zero gross-benefit threshold;\nnot credible intervals. Environmental benefits are scenario values, not measured outcomes.') +
  theme_minimal(base_size = 12) +
  theme(legend.position = 'bottom', plot.caption = element_text(size = 9))
ggsave(file.path(output_dir_09, 'Figures', 'figure6_environmental_breakeven.png'),
       p, width = 9, height = 5.6, dpi = 300)
ggsave(file.path(output_dir_09, 'Figures', 'figure6_environmental_breakeven.pdf'),
       p, width = 9, height = 5.6)

saveRDS(list(
  assumptions = list(environmental_values_eur_ha = environmental_values,
    probability_cutoff = probability_cutoff,
    interpretation = 'Conditional environmental benefit; not measured emissions or nitrogen savings',
    bayesian_method = 'Reconstructed gross-benefit probability grid (VRA cost + MERB, EUR 0:80); exact at integer nonnegative thresholds, bounds below zero',
    true_method = 'True economic benefit plus specified environmental scenario value',
    checkpoints = length(files), decisions = nrow(d), generated_at = Sys.time()),
  summary = summary, by_nitrogen_price = by_price,
  breakeven_diagnostics = breakeven_summary
), file.path(output_dir_09, 'module09_environmental_breakeven.rds'))

message('Module 09 complete: ', output_dir_09)
print(summary[environmental_value_eur_ha %in% c(0, 2, 5, 10, 20, 30, 50),
  .(environmental_value_eur_ha, true_economic_rate,
    bayes_rate_lower, bayes_rate_upper, identified_share)])
message('Baseline true: ', round(100 * base$true_economic_rate, 3), '%; Bayesian: ',
        round(100 * base$bayes_rate_lower, 3), '%')
