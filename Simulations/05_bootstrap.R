# ============================================================
# 05_bootstrap.R
#
# BOOTSTRAP UNCERTAINTY ANALYSIS
# ============================================================
#
# Loads the eight sections that implement the bootstrap
# uncertainty analysis for the probabilistic VRA decision
# framework.
#
# This loader only defines the bootstrap analysis functions.
# The production bootstrap is started by the main simulation
# runner after all modules have been loaded successfully.
# ============================================================


# ------------------------------------------------------------
# 1. Locate bootstrap-module directory
# ------------------------------------------------------------

if (
  !exists(
    "project_dir",
    inherits = TRUE
  )
) {
  stop(
    paste0(
      "project_dir is not available. ",
      "Run the analysis through Main.R."
    )
  )
}


bootstrap_module_directory <-
  normalizePath(
    project_dir,
    winslash = "/",
    mustWork = TRUE
  )


# ------------------------------------------------------------
# 2. Bootstrap section files
# ------------------------------------------------------------

bootstrap_section_files <- c(
  "05_bootstrap_section_01.R",
  "05_bootstrap_section_02.R",
  "05_bootstrap_section_03.R",
  "05_bootstrap_section_04.R",
  "05_bootstrap_section_05.R",
  "05_bootstrap_section_06.R",
  "05_bootstrap_section_07.R",
  "05_bootstrap_section_08.R"
)


bootstrap_section_paths <-
  file.path(
    bootstrap_module_directory,
    bootstrap_section_files
  )


# ------------------------------------------------------------
# 3. Verify that every section exists
# ------------------------------------------------------------

missing_bootstrap_sections <-
  bootstrap_section_paths[
    !file.exists(
      bootstrap_section_paths
    )
  ]


if (
  length(
    missing_bootstrap_sections
  ) > 0L
) {
  stop(
    paste0(
      "The following bootstrap section files were not found:\n",
      paste(
        missing_bootstrap_sections,
        collapse = "\n"
      )
    )
  )
}


# ------------------------------------------------------------
# 4. Source Bootstrap Sections 01-08
# ------------------------------------------------------------

cat(
  "\n============================================================\n",
  "Loading Bootstrap Module 05\n",
  "============================================================\n",
  sep = ""
)


for (
  i in seq_along(
    bootstrap_section_paths
  )
) {

  cat(
    "\nLoading ",
    bootstrap_section_files[i],
    "...\n",
    sep = ""
  )


  source(
    bootstrap_section_paths[i],
    local = FALSE,
    chdir = TRUE
  )
}


# ------------------------------------------------------------
# 5. Validate final bootstrap interface
# ------------------------------------------------------------

required_bootstrap_interface <- c(
  "run_bootstrap_dataset",
  "evaluate_bootstrap_economic_surface",
  "run_complete_bootstrap_analysis",
  "evaluate_aggregated_bootstrap_quality",
  "run_production_bootstrap_analysis",
  "create_manuscript_bootstrap_decision_table",
  "create_manuscript_environment_summary"
)


missing_bootstrap_interface <-
  required_bootstrap_interface[
    !vapply(
      required_bootstrap_interface,
      exists,
      logical(1),
      inherits = TRUE
    )
  ]


if (
  length(
    missing_bootstrap_interface
  ) > 0L
) {
  stop(
    paste0(
      "Bootstrap Module 05 did not create the following ",
      "required functions: ",
      paste(
        missing_bootstrap_interface,
        collapse = ", "
      )
    )
  )
}


# ------------------------------------------------------------
# 6. Completion message
# ------------------------------------------------------------

cat(
  "\n============================================================\n",
  "Bootstrap Module 05 loaded successfully.\n",
  "All eight bootstrap sections are available.\n",
  "Production bootstrap has not been started by this loader.\n",
  "============================================================\n\n",
  sep = ""
)