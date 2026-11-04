# ============================================================
# Main.R
#
# COMPLETE VRA SIMULATION WORKFLOW
# ============================================================
#
# Entry point for the complete simulation workflow.
# Run this file from the project repository to execute the
# production analysis defined in 06_run_simulation.R.
# ============================================================


# ------------------------------------------------------------
# 1. Locate project directory
# ------------------------------------------------------------

get_script_directory <- function() {

  # Execution with Rscript
  command_args <- commandArgs(
    trailingOnly = FALSE
  )

  file_arg <- grep(
    "^--file=",
    command_args,
    value = TRUE
  )

  if (length(file_arg) > 0L) {

    script_path <- sub(
      "^--file=",
      "",
      file_arg[1L]
    )

    return(
      dirname(
        normalizePath(
          script_path,
          winslash = "/",
          mustWork = TRUE
        )
      )
    )
  }


  # Execution with source()
  source_frames <- sys.frames()

  for (i in rev(seq_along(source_frames))) {

    source_file <- source_frames[[i]]$ofile

    if (
      !is.null(source_file) &&
      nzchar(source_file)
    ) {

      return(
        dirname(
          normalizePath(
            source_file,
            winslash = "/",
            mustWork = TRUE
          )
        )
      )
    }
  }


  # Interactive execution
  normalizePath(
    getwd(),
    winslash = "/",
    mustWork = TRUE
  )
}




project_dir <- get_script_directory()


# ------------------------------------------------------------
# 2. Locate master runner
# ------------------------------------------------------------

master_runner_file <- file.path(
  project_dir,
  "06_run_simulation.R"
)


if (!file.exists(master_runner_file)) {

  stop(
    paste0(
      "06_run_simulation.R was not found in the project directory:\n",
      project_dir
    )
  )
}


# ------------------------------------------------------------
# 3. Start workflow
# ------------------------------------------------------------

main_started <- Sys.time()


cat(
  "\n============================================================\n",
  "Starting complete VRA simulation workflow\n",
  "Project directory: ", project_dir, "\n",
  "Started: ", format(main_started), "\n",
  "============================================================\n\n",
  sep = ""
)


# ------------------------------------------------------------
# 4. Run complete simulation
# ------------------------------------------------------------

source(
  master_runner_file,
  local = FALSE,
  chdir = TRUE
)

# ------------------------------------------------------------
# 5. Validate final result
# ------------------------------------------------------------

if (!exists(
  "complete_simulation_results",
  inherits = TRUE
)) {

  stop(
    paste0(
      "06_run_simulation.R finished without creating ",
      "complete_simulation_results."
    )
  )
}


if (!is.list(complete_simulation_results)) {

  stop(
    "complete_simulation_results is not a valid result object."
  )
}


# ------------------------------------------------------------
# 6. Report completion
# ------------------------------------------------------------

main_completed <- Sys.time()

main_elapsed_seconds <- as.numeric(
  difftime(
    main_completed,
    main_started,
    units = "secs"
  )
)


cat(
  "\n============================================================\n",
  "Complete VRA simulation workflow finished successfully.\n",
  "Completed: ", format(main_completed), "\n",
  "Total elapsed time: ",
  round(main_elapsed_seconds / 60, 2),
  " minutes\n",
  "Master result object: complete_simulation_results\n",
  "============================================================\n\n",
  sep = ""
)