# In the RStudio project, run source("run_all_figures.R").
# Figure 1 simulates its seeded example. The other plots use the saved plot_inputs/.
# Figure 2 is a separate schematic.

run_all_figures <- function(project_dir = ".", output_dir = file.path(project_dir, "figures")) {
  project_dir <- normalizePath(project_dir, mustWork = TRUE)
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  output_dir <- normalizePath(output_dir, mustWork = TRUE)

  # Pair each standalone plotting script with the PDF it produces.
  plots <- list(
    Fig1 = c("R/plotting/simplot.R", "figures/fig1.pdf"),
    Fig3 = c("R/plotting/run_convergence_stack.R", "figures/convergence_stack.pdf"),
    Fig4 = c("R/plotting/run_convergence_sequence_lengths.R", "figures/convergence_sequence_lengths.pdf"),
    Fig5 = c("R/plotting/plot_underreporting_pmo.R",
             "figures/underreporting_increased_nplot/buffer_18/underreporting_buffer_18.pdf"),
    S1_Fig = c("R/plotting/run_convergence_independent.R", "figures/convergence_independent_datasets.pdf"),
    S2_Fig = c("R/plotting/plot_analytic_pmo_priors.R", "results/prior_comparison/analytic_pmo_three_priors.pdf"),
    S3_Fig = c("R/plotting/run_si_summary.R", "figures/serial_interval_summary/serial_interval_mean.pdf"),
    S4_Fig = c("R/plotting/plot_si_discretisation.R",
               "figures/serial_interval_discretisation/serial_interval_discretisation.pdf"),
    S5_Fig = c("R/plotting/run_threshold_comparison.R", "figures/threshold_comparison/threshold_comparison.pdf"),
    S6_Fig = c("R/plotting/plot_pmo_by_R0.R", "figures/pmo_by_R0/pmo_by_R0.pdf"),
    S7_Fig = c("R/plotting/plot_I1_priors.R", "figures/I1_priors.pdf"),
    S8_Fig = c("R/plotting/plot_underreporting_pmo.R",
               "figures/underreporting_increased_nplot/buffer_36/underreporting_buffer_36.pdf")
  )

  # Standalone scripts also save individual panels, TIFFs and tables. Keep those
  # in a temporary project so only the manuscript PDFs reach the output folder.
  build_dir <- tempfile("manuscript-plots-")
  dir.create(build_dir)
  original_dir <- getwd()
  on.exit({
    setwd(original_dir)
    unlink(build_dir, recursive = TRUE)
  }, add = TRUE)

  for (folder in c("R", "plot_inputs")) {
    path <- file.path(project_dir, folder)
    if (!dir.exists(path) || !file.copy(path, build_dir, recursive = TRUE)) {
      stop("Could not copy ", folder, "/ into the temporary project.")
    }
  }
  setwd(build_dir)
  rscript <- file.path(R.home("bin"), if (.Platform$OS.type == "windows") "Rscript.exe" else "Rscript")
  for (id in names(plots)) {
    script <- plots[[id]][1L]
    pdf <- plots[[id]][2L]
    message("Building ", id, " with ", script)
    # Set the underreporting bound explicitly for the two versions of this figure.
    buffer <- if (id == "S8_Fig") 36L else 18L
    command <- sprintf("options(pmo.underreporting_buffer = %dL); source('%s')", buffer, script)
    status <- system2(rscript, c("--vanilla", "-e", shQuote(command)))
    if (status != 0L || !file.exists(pdf) || file.size(pdf) == 0) {
      stop("Could not build ", id, " with ", script)
    }
  }

  # Finish every plot before replacing any previous export. Rename completed
  # files on the destination filesystem so a partial PDF is never published.
  filenames <- paste0(names(plots), ".pdf")
  sources <- vapply(plots, `[[`, character(1), 2L)
  staged <- tempfile(pattern = filenames, tmpdir = output_dir)
  on.exit(unlink(staged), add = TRUE)
  if (!all(file.copy(sources, staged))) stop("Could not stage the PDFs in ", output_dir)
  destinations <- file.path(output_dir, filenames)
  published <- file.rename(staged, destinations)
  if (!all(published)) {
    stop("Could not replace ", paste(filenames[!published], collapse = ", "),
         ". Close any open copies and rerun.")
  }
  message("Saved ", length(destinations), " manuscript PDFs in ", output_dir)
  invisible(destinations)
}

if (isTRUE(getOption("pmo.run_all_figures.autorun", TRUE))) {
  run_all_figures()
}