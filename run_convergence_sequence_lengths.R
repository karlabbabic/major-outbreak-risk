# Run from the project root: source("run_convergence_sequence_lengths.R")
# Uses saved ML curves and the original matching TM simulations.
source("convergence_plot_helpers.R", local = TRUE)

make_sequence_length_convergence <- function(
    output_file = "figures/convergence_sequence_lengths.pdf",
    master_file = "data/training_data_pointmass_I5_10mil_complete5_seed123.rds",
    ml_dir = "data/convergence_sequence_lengths_complete",
    annotation_y = list(NULL, c(ML = 0.40, TM = 0.13), c(ML = 0.40, TM = 0.23), NULL)) {
  targets <- list(c(1, 1), c(1, 1, 0), c(1, 1, 0, 4), c(1, 1, 0, 4, 7))
  stopifnot(length(annotation_y) == 4L)
  plotter <- load_convergence_plotter()
  master_dt <- readRDS(master_file)
  # The historical master filename says 1mil, but it contains 10 million rows.
  # Existing plotting logic limits displayed TM trajectories to one million;
  # convergence statistics still use the full saved trajectory, as before.
  plots <- lapply(seq_along(targets), function(i) {
    columns <- paste0("I", seq_along(targets[[i]]))
    ml_file <- file.path(ml_dir, paste0("new_merged_pmo_", paste(columns, collapse = ""), ".csv"))
    if (!file.exists(ml_file)) stop("Missing saved ML curve: ", ml_file)
    plotter$plot_convergence(
      targets[[i]], master_dt, panel_label = letters[i], profile = "quad",
      ml_file = ml_file, annotation_y = annotation_y[[i]],
      annotation_side = if (i == 3L) list(ML = "left") else list()
    )
  })
  names(plots) <- letters[1:4]
  save_convergence_quad(plots, plotter, output_file)
  invisible(list(plots = plots, targets = targets, file = output_file))
}

# ML files contain only the selected sequences, copied from the legacy results.
# sources.csv records the original files, checksums and retained training sizes.
# Entries in annotation_y correspond to (a)-(d); panel (b) is below its curve.
# To move a panel's labels, supply annotation_y as in the independent runner.
convergence_sequence_lengths <- make_sequence_length_convergence()
