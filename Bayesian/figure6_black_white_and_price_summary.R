# Figure 6 and nitrogen-price summaries — standalone post-processing
# Requires only the completed Module 09 CSV outputs; no checkpoints or model fits.
suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

# Change this if your project is not the current working directory.
source_frames <- lapply(sys.frames(), function(frame) frame$ofile)
source_frames <- Filter(Negate(is.null), source_frames)

if (length(source_frames) == 0L) {
  stop("Cannot determine script location. Run this script using source().")
}

script_file <- normalizePath(
  tail(source_frames, 1L)[[1L]],
  mustWork = TRUE
)

bayesian_dir <- dirname(script_file)
project_dir <- dirname(bayesian_dir)

output_dir <- file.path(project_dir, "Simulations", "Output")

source_dir <- file.path(
  output_dir, "Bayesian_Final_Corrected",
  "Environmental_09_Breakeven", "Tables"
)

figure_dir <- file.path(
  output_dir, "Bayesian_Final_Corrected",
  "Environmental_09_Breakeven", "Figures"
)

dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)

all_path <- file.path(source_dir, 'sensitivity_overall.csv')
price_path <- file.path(source_dir, 'sensitivity_by_nitrogen_price.csv')
if (!file.exists(all_path) || !file.exists(price_path)) {
  stop('Module 09 output CSVs not found. Set project_dir to your project root.')
}
all <- fread(all_path)
by_price <- fread(price_path)

# Bayesian bounds are almost coincident. Use their midpoint for the main line,
# and retain the actual lower/upper bounds in the accompanying summaries.
all[, bayes_mid := (bayes_rate_lower + bayes_rate_upper) / 2]
plot_dt <- rbindlist(list(
  all[, .(environmental_value_eur_ha,
          outcome = 'True economic potential', share = 100 * true_economic_rate)],
  all[, .(environmental_value_eur_ha,
          outcome = 'Bayesian recommendations', share = 100 * bayes_mid)]
))
plot_dt[, outcome := factor(outcome,
  levels = c('True economic potential', 'Bayesian recommendations'))]

p <- ggplot(plot_dt, aes(environmental_value_eur_ha, share, linetype = outcome)) +
  geom_line(colour = 'black', linewidth = 0.95, lineend = 'round') +
  scale_linetype_manual(values = c('True economic potential' = 'solid',
                                   'Bayesian recommendations' = 'longdash')) +
  scale_x_continuous(breaks = seq(0, 50, 10), limits = c(0, 50),
                     expand = expansion(mult = c(0, 0.015))) +
  scale_y_continuous(breaks = seq(0, 100, 20), limits = c(0, 100),
                     expand = expansion(mult = c(0, 0))) +
  labs(x = 'Monetary value of environmental benefits (EUR/ha)',
       y = 'Share of decisions (%)', linetype = NULL) +
  theme_classic(base_size = 13) +
  theme(panel.grid.major.y = element_line(colour = 'grey88', linewidth = 0.3),
        axis.line = element_line(colour = 'black', linewidth = 0.4),
        legend.position = 'bottom',
        legend.text = element_text(size = 11),
        axis.title = element_text(size = 13),
        axis.text = element_text(size = 11),
        plot.margin = margin(10, 15, 8, 10)) +
  guides(linetype = guide_legend(override.aes = list(linewidth = 1.1)))

print(p)
ggsave(file.path(figure_dir, 'figure6_black_white.png'), p,
       width = 8.5, height = 5.4, dpi = 400, bg = 'white')
ggsave(file.path(figure_dir, 'figure6_black_white.pdf'), p,
       width = 8.5, height = 5.4, bg = 'white')

# Price-specific summary, including identification bounds and reference price.
selected_values <- c(0, 5, 10, 20, 30, 50)
price_summary <- by_price[environmental_value_eur_ha %in% selected_values,
  .(true_potential_pct = 100 * first(true_economic_rate),
    bayes_min_pct = 100 * min(bayes_rate_lower),
    bayes_max_pct = 100 * max(bayes_rate_upper),
    bayes_mean_pct = 100 * mean((bayes_rate_lower + bayes_rate_upper) / 2),
    bayes_reference_1_25_pct = 100 * mean(
      ((bayes_rate_lower + bayes_rate_upper) / 2)[nitrogen_price == 1.25])),
  by = environmental_value_eur_ha]
setorder(price_summary, environmental_value_eur_ha)
fwrite(price_summary, file.path(source_dir, 'figure6_nitrogen_price_summary.csv'))

cat('\nNitrogen-price sensitivity summary (percent):\n')
print(price_summary, digits = 4)
cat('\nFigure 6 saved to:\n', figure_dir, '\n')
cat('Figure uses all nitrogen-price scenarios, not only the EUR 1.25 reference.\n')
cat('Bayesian line is the midpoint of narrow identification bounds.\n')
