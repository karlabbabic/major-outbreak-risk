# Four independent datasets; all panels condition on {1,2,0}.
source("R/plotting/convergence_plot_helpers.R", local = TRUE)

make_independent_convergence <- function(
    output_file = "figures/convergence_independent_datasets.pdf",
    seeds = c(3L, 12L, 24L, 6L),
    show_sequence_titles = FALSE,
    annotation_y = list(NULL, NULL, NULL, c(ML = 0.40, TM = 0.15)),
    output_root = getOption("pmo.convergence_output_root")) {
  stopifnot(length(seeds) == 4L, !anyDuplicated(seeds), length(annotation_y) == 4L)
  plotter <- load_convergence_plotter()
  plots <- lapply(seq_along(seeds), function(i) {
    inputs <- convergence_plot_inputs(
      output_root, sprintf("independent_seed%d", seeds[i]),
      if (seeds[i] %in% c(3L, 12L, 24L, 6L)) {
        sprintf("plot_inputs/independent/seed_%d", seeds[i])
      } else {
        sprintf("results/seed_%d", seeds[i])
      },
      sprintf("data/training_data_1mil_seed_%d.rds", seeds[i])
    )
    master_dt <- if (!is.null(output_root) || !seeds[i] %in% c(3L, 12L, 24L, 6L)) {
      readRDS(inputs$master)
    }
    p <- plotter$plot_convergence(
      c(1, 2, 0), master_dt, panel_label = letters[i], profile = "quad",
      merged_dir = inputs$dirs, annotation_y = annotation_y[[i]]
    )
    # A blank title keeps the same header spacing and native tag position.
    if (!show_sequence_titles) p <- p + ggplot2::labs(title = " ")
    p
  })
  names(plots) <- letters[1:4]
  save_convergence_quad(plots, plotter, output_file)
  invisible(list(plots = plots, seeds = seeds, file = output_file))
}

# Entries correspond to panels (a)-(d). NULL uses automatic text positions.
# Panel (d) is placed below its curve. To override another panel:
# annotation_y = list(c(ML = 0.55, TM = 0.30), NULL, NULL, NULL)
convergence_independent <- make_independent_convergence()
