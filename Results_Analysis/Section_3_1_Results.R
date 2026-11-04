
# ==============================================================
# FIGURE 3 — SECTION 3.1
# Simulated nitrogen-response heterogeneity and economic benefit
# ==============================================================

library(dplyr)
library(tidyr)
library(ggplot2)
library(patchwork)

# --------------------------------------------------------------
# 1. Load final simulation outputs
# --------------------------------------------------------------

# Determine repository root from this script's location
source_frames <- lapply(sys.frames(), function(frame) frame$ofile)
source_frames <- Filter(Negate(is.null), source_frames)

if (length(source_frames) == 0L) {
  stop("Run this script using source() so its location can be determined.")
}

script_file <- normalizePath(
  tail(source_frames, 1L)[[1L]],
  mustWork = TRUE
)

results_dir <- dirname(script_file)
project_root <- dirname(results_dir)

# Simulation outputs are stored inside Simulations/Output
output_root <- file.path(project_root, "Simulations", "Output")

sim <- readRDS(
  file.path(
    output_root,
    "Data",
    "module_01_results.rds"
  )
)

env   <- sim$biological_environments
pars  <- sim$zone_parameters
benef <- sim$true_gross_benefit

stopifnot(
  nrow(env) == 30,
  nrow(benef) == 30
)

# --------------------------------------------------------------
# 2. Select representative biological environments
# --------------------------------------------------------------

main_env <- env %>%
  filter(study_component == "Main continuous")

null_env <- env %>%
  filter(study_component == "Null benchmark")

# Null environments with contrasting curvature
null_flat <- null_env %>%
  slice_max(quadratic_coefficient, n = 1)

null_steep <- null_env %>%
  slice_min(quadratic_coefficient, n = 1)

# Four heterogeneous environments spanning the EONR gap range
targets <- c(25, 55, 80, 105)

selected_main <- lapply(
  targets,
  function(target) {
    main_env %>%
      slice_min(
        abs(eonr_gap - target),
        n = 1
      )
  }
) %>%
  bind_rows()

selected_env <- bind_rows(
  null_flat,
  null_steep,
  selected_main
) %>%
  distinct(environment_id, .keep_all = TRUE) %>%
  mutate(
    panel = LETTERS[row_number()],
    panel_label = case_when(
      panel == "A" ~ "A. Null: low curvature",
      panel == "B" ~ "B. Null: high curvature",
      TRUE ~ paste0(
        panel,
        ". EONR gap = ",
        round(eonr_gap, 1),
        " kg N/ha"
      )
    )
  )

stopifnot(nrow(selected_env) == 6)

# --------------------------------------------------------------
# 3. Generate true nitrogen-response curves
# --------------------------------------------------------------

N_grid <- seq(0, 300, by = 1)

curve_data <- pars %>%
  filter(
    environment_id %in% selected_env$environment_id
  ) %>%
  select(
    environment_id,
    zone,
    intercept,
    linear_coefficient,
    quadratic_coefficient,
    true_eonr
  ) %>%
  crossing(N = N_grid) %>%
  mutate(
    expected_yield =
      intercept +
      linear_coefficient * N +
      quadratic_coefficient * N^2
  ) %>%
  left_join(
    selected_env %>%
      select(
        environment_id,
        panel_label
      ),
    by = "environment_id"
  ) %>%
  mutate(
    panel_label = factor(
      panel_label,
      levels = selected_env$panel_label
    )
  )

eonr_lines <- curve_data %>%
  distinct(
    panel_label,
    zone,
    true_eonr
  )

zone_colors <- c(
  "Zone 1" = "#D55E00",
  "Zone 2" = "#0072B2"
)

# --------------------------------------------------------------
# 4. Panel A — Representative true response curves
# --------------------------------------------------------------

pA <- ggplot(
  curve_data,
  aes(
    x = N,
    y = expected_yield,
    color = zone
  )
) +
  geom_line(
    linewidth = 1.0
  ) +
  geom_vline(
    data = eonr_lines,
    aes(
      xintercept = true_eonr,
      color = zone
    ),
    linetype = "dashed",
    linewidth = 0.75,
    alpha = 0.9,
    show.legend = FALSE
  ) +
  facet_wrap(
    ~ panel_label,
    ncol = 2
  ) +
  scale_color_manual(
    values = zone_colors
  ) +
  scale_x_continuous(
    breaks = seq(0, 300, 100)
  ) +
  coord_cartesian(
    xlim = c(0, 300),
    ylim = c(5, 20)
  ) +
  labs(
    x = expression(
      "Nitrogen rate (kg N ha"^{-1}*")"
    ),
    y = expression(
      "True expected yield (t ha"^{-1}*")"
    ),
    color = NULL
  ) +
  theme_classic(
    base_size = 14
  ) +
  theme(
    legend.position = "top",
    legend.text = element_text(size = 12),
    legend.key.width = grid::unit(1.2, "cm"),

    strip.background = element_blank(),
    strip.text = element_text(
      face = "bold",
      size = 11
    ),

    axis.title = element_text(size = 14),
    axis.text = element_text(size = 12),

    panel.spacing = grid::unit(1.1, "lines")
  )

# --------------------------------------------------------------
# 5. Prepare Panel B data
# --------------------------------------------------------------

benef_plot <- benef %>%
  mutate(
    environment_type = if_else(
      study_component == "Null benchmark",
      "Null environment",
      "Heterogeneous environment"
    ),
    curvature =
      abs(quadratic_coefficient) * 1e4
  )

stopifnot(
  nrow(benef_plot) == 30,
  n_distinct(benef_plot$environment_id) == 30
)

# --------------------------------------------------------------
# 6. Panel B — True economic benefit of VRA
# --------------------------------------------------------------

pB <- ggplot(
  benef_plot,
  aes(
    x = eonr_gap,
    y = true_delta_profit
  )
) +
  geom_hline(
    yintercept = 0,
    linetype = "dashed",
    linewidth = 0.55,
    color = "grey50"
  ) +
  geom_point(
    aes(
      fill = curvature,
      shape = environment_type
    ),
    size = 3.8,
    stroke = 0.75,
    color = "grey25",
    alpha = 0.95
  ) +
  scale_shape_manual(
    values = c(
      "Heterogeneous environment" = 21,
      "Null environment" = 24
    ),
    name = "Simulation environment"
  ) +
  scale_fill_viridis_c(
    option = "D",
    name = expression(
      atop(
        "Quadratic coefficient magnitude",
        (abs(beta[2]) %*% 10^4)
      )
    )
  ) +  
  scale_x_continuous(
    breaks = seq(0, 120, 30),
    expand = expansion(mult = c(0.02, 0.04))
  ) +
  scale_y_continuous(
    expand = expansion(mult = c(0.03, 0.08))
  ) +
  labs(
    x = expression(
      "True between-zone EONR gap (kg N ha"^{-1}*")"
    ),
    y = expression(
      "True gross VRA benefit ("*Euro*" ha"^{-1}*")"
    )
  ) +
  guides(
    fill = guide_colorbar(
      order = 1,
      title.position = "top",
      barwidth = grid::unit(1.1, "cm"),
      barheight = grid::unit(4.0, "cm")
    ),
    shape = guide_legend(
      order = 2,
      title.position = "top",
      override.aes = list(
        fill = "white",
        color = "grey25",
        size = 3.5
      )
    )
  ) +
  theme_classic(
    base_size = 14
  ) +
  theme(
    legend.position = "right",
    legend.title = element_text(
      size = 11,
      face = "bold"
    ),
    legend.text = element_text(size = 11),
    axis.title = element_text(size = 14),
    axis.text = element_text(size = 12)
  )

# --------------------------------------------------------------
# 7. Combine panels
# --------------------------------------------------------------

figure_3 <- pA + pB +
  plot_layout(
    widths = c(1.55, 1)
  ) +
  plot_annotation(
    tag_levels = "A"
  ) &
  theme(
    plot.tag = element_text(
      face = "bold",
      size = 16
    )
  )

print(figure_3)

# --------------------------------------------------------------
# 8. Save complete figure
# --------------------------------------------------------------

fig_dir <- file.path(
  output_root,
  "Manuscript_Figures"
)

dir.create(
  fig_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

ggsave(
  file.path(fig_dir, "Figure_3.png"),
  plot = figure_3,
  width = 14,
  height = 8,
  dpi = 600,
  bg = "white"
)

ggsave(
  file.path(fig_dir, "Figure_3.pdf"),
  plot = figure_3,
  width = 14,
  height = 8,
  device = grDevices::cairo_pdf,
  bg = "white"
)

cat("\nFigure 3 saved to:\n", fig_dir, "\n")


# ==============================================================
# 9. ECONOMIC DECISION-SPACE SUMMARY — SECTION 3.1
# ==============================================================
# Purpose:
# Reproduce the true economic decision classifications reported
# in Section 3.1 using the saved simulation results.
#
# Economic categories:
# 1. Gross VRA benefit does not exceed implementation costs
# 2. Positive net VRA benefit, but does not exceed MERB
# 3. Net VRA benefit exceeds MERB (VRA justified)
#
# Decision rule:
# True gross benefit - VRA implementation cost > MERB
# ==============================================================


# --------------------------------------------------------------
# 9.1 Load saved economic decision results
# --------------------------------------------------------------

bootstrap_path <- file.path(
  output_root,
  "Data",
  "Bootstrap",
  "Aggregated",
  "aggregated_bootstrap_results.rds"
)

bootstrap <- readRDS(bootstrap_path)

# Keep only variables required for Section 3.1
dec <- bootstrap$validated_recommendations %>%
  select(
    study_component,
    nitrogen_price,
    vra_extra_cost,
    merb,
    true_delta_profit,
    true_net_benefit,
    true_margin_over_merb,
    true_exceeds_merb
  )

rm(bootstrap)
gc()


# --------------------------------------------------------------
# 9.2 Verify the economic decision rule
# --------------------------------------------------------------

decision_audit <- dec %>%
  summarise(
    total_cases = n(),

    n_inconsistent_net = sum(
      abs(
        true_net_benefit -
          (true_delta_profit - vra_extra_cost)
      ) > 1e-8,
      na.rm = TRUE
    ),

    n_inconsistent_margin = sum(
      abs(
        true_margin_over_merb -
          (true_net_benefit - merb)
      ) > 1e-8,
      na.rm = TRUE
    ),

    n_inconsistent_decisions = sum(
      true_exceeds_merb !=
        (true_margin_over_merb > 0),
      na.rm = TRUE
    )
  )

print(decision_audit)

stopifnot(
  decision_audit$total_cases == 14229000,
  decision_audit$n_inconsistent_net == 0,
  decision_audit$n_inconsistent_margin == 0,
  decision_audit$n_inconsistent_decisions == 0
)


# --------------------------------------------------------------
# 9.3 Classify true economic outcomes
# --------------------------------------------------------------

economic_summary <- dec %>%
  mutate(
    economic_category = case_when(
      true_net_benefit <= 0 ~
        "Gross benefit does not exceed implementation costs",

      true_net_benefit > 0 &
        true_net_benefit <= merb ~
        "Positive net benefit, but does not exceed MERB",

      true_net_benefit > merb ~
        "VRA economically justified"
    )
  ) %>%
  count(economic_category, name = "n_cases") %>%
  mutate(
    percentage = round(
      100 * n_cases / sum(n_cases), 2
    )
  )

cat("\n=== ECONOMIC DECISION-SPACE SUMMARY ===\n")
print(economic_summary, n = Inf)

stopifnot(
  sum(economic_summary$n_cases) == 14229000,
  sum(economic_summary$n_cases[
    economic_summary$economic_category ==
      "VRA economically justified"
  ]) == sum(dec$true_exceeds_merb)
)


# --------------------------------------------------------------
# 9.4 Verify zero-cost, zero-MERB scenario
# --------------------------------------------------------------

extreme_check <- dec %>%
  filter(
    vra_extra_cost == 0,
    merb == 0
  ) %>%
  group_by(study_component) %>%
  summarise(
    n_cases = n(),
    min_gross_benefit = min(true_delta_profit),
    max_gross_benefit = max(true_delta_profit),
    true_vra_rate = mean(true_exceeds_merb),
    .groups = "drop"
  )

cat("\n=== ZERO-COST, ZERO-MERB CHECK ===\n")
print(extreme_check, width = Inf)

stopifnot(
  extreme_check$true_vra_rate[
    extreme_check$study_component == "Main continuous"
  ] == 1,

  extreme_check$true_vra_rate[
    extreme_check$study_component == "Null benchmark"
  ] == 0
)


# --------------------------------------------------------------
# 9.5 Save reproducible Section 3.1 summaries
# --------------------------------------------------------------

summary_dir <- file.path(
  output_root,
  "Manuscript_Results",
  "Section_3_1"
)

dir.create(
  summary_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

write.csv(
  economic_summary,
  file.path(
    summary_dir,
    "economic_decision_summary.csv"
  ),
  row.names = FALSE
)

write.csv(
  extreme_check,
  file.path(
    summary_dir,
    "zero_cost_zero_merb_check.csv"
  ),
  row.names = FALSE
)

write.csv(
  decision_audit,
  file.path(
    summary_dir,
    "economic_decision_audit.csv"
  ),
  row.names = FALSE
)

cat(
  "\nSection 3.1 economic summaries saved to:\n",
  summary_dir,
  "\n"
)

# Release large decision table
rm(dec)
gc()