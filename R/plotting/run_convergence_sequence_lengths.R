# Run from the project root: source("R/plotting/run_convergence_sequence_lengths.R")
# Panels (a–d) use the same simulation dataset and two to five observed weeks.
source("R/plotting/convergence_plot_helpers.R", local = TRUE)

make_sequence_length_convergence <- function(
    output_file = "figures/convergence_sequence_lengths.pdf",
    master_file = "data/training_data_temporal_seed_123.rds",
    ml_dir = "plot_inputs/sequence_lengths",
    annotation_y = list(NULL, c(ML = 0.40, TM = 0.13), c(ML = 0.40, TM = 0.23), NULL),
    output_root = getOption("pmo.convergence_output_root")) {
  targets <- list(c(1, 1), c(1, 1, 0), c(1, 1, 0, 4), c(1, 1, 0, 4, 7))
  stopifnot(length(annotation_y) == 4L)
  plotter <- load_convergence_plotter()
  inputs <- convergence_plot_inputs(
    output_root, sprintf("length_%d_weeks", lengths(targets)), ml_dir, master_file
  )
  master_dt <- if (!is.null(output_root) || !missing(master_file)) readRDS(inputs$master)
  plots <- lapply(seq_along(targets), function(i) {
    plotter$plot_convergence(
      targets[[i]], master_dt, panel_label = letters[i], profile = "quad",
      merged_dir = inputs$dirs[i], annotation_y = annotation_y[[i]],
      max_simulations = 1000000L,
      annotation_side = if (i == 3L) list(ML = "left") else list()
    )
  })
  names(plots) <- letters[1:4]
  save_convergence_quad(plots, plotter, output_file)
  invisible(list(plots = plots, targets = targets, file = output_file))
}

# Entries in annotation_y control label positions for panels (a) through (d).
convergence_sequence_lengths <- make_sequence_length_convergence()
