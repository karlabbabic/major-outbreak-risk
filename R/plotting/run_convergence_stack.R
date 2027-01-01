# Run from the major-outbreak-risk RStudio project root:
# source("R/plotting/run_convergence_stack.R")
# Reads existing results only. Exports figures/convergence_stack.pdf.
source("R/plotting/convergence_plot_helpers.R", local = TRUE)

make_convergence_stack <- function(
    output_file = "figures/convergence_stack.pdf",
    master_file = "data/training_data_baseline_seed_123.rds",
    merged_dir = "plot_inputs/baseline",
    output_root = getOption("pmo.convergence_output_root")) {
  if (!file.exists("R/plotting/plot_convergence.R")) {
    stop("Run this script from the major-outbreak-risk project root.")
  }

  # Isolate plotting objects and source dependencies into the same environment.
  plot_environment <- function() {
    env <- new.env(parent = globalenv())
    env$source <- function(file, ...) base::source(file, local = env, ...)
    env
  }

  convergence <- plot_environment()
  base::source("R/plotting/plot_convergence.R", local = convergence)

  inputs <- convergence_plot_inputs(output_root, "main_3_weeks", merged_dir, master_file)
  master_dt <- if (!is.null(output_root) || !missing(master_file)) readRDS(inputs$master)
  p_a <- convergence$plot_convergence(
    c(1, 2, 0), master_dt, panel_label = "a", profile = "stacked",
    merged_dir = inputs$dirs, max_simulations = 1000000L,
    annotation_y = NULL  # For example: c(ML = 0.65, TM = 0.45)
  )
  p_b <- convergence$plot_convergence(
    c(1, 0, 0), master_dt, panel_label = "b", profile = "stacked",
    merged_dir = inputs$dirs, max_simulations = 1000000L,
    annotation_y = NULL  # For example: c(ML = 0.65, TM = 0.45)
  )

  # Reuse panel (c)'s existing calculations, skipping its separate print/export.
  summary <- plot_environment()
  for (expr in parse("R/plotting/plot_pmo_comparison_summary.R")) {
    if (is.call(expr) && as.character(expr[[1]])[1] %in%
        c("print", "ggsave", "save_figure", "fwrite", "dir.create")) next
    eval(expr, envir = summary)
  }
  plots <- list(a = p_a, b = p_b, c = summary$p)

  settings <- convergence$FIGURE_STYLE
  panel_width_mm <- convergence$PMO_PROFILES$stacked$width * 25.4
  panel_height_mm <- settings$stacked_panel_height_mm
  dir.create(dirname(output_file), recursive = TRUE, showWarnings = FALSE)

  # Equal viewports preserve each panel's full width and annotation space.
  write_pdf <- function() {
    grDevices::cairo_pdf(
      output_file, width = panel_width_mm / 25.4,
      height = 3 * panel_height_mm / 25.4,
      family = settings$font_family, bg = "white"
    )
    on.exit(grDevices::dev.off(), add = TRUE)
    grid::grid.newpage()
    grid::pushViewport(grid::viewport(layout = grid::grid.layout(3, 1)))
    for (i in seq_along(plots)) {
      print(plots[[i]], vp = grid::viewport(layout.pos.row = i, layout.pos.col = 1))
    }
  }
  write_pdf()
  # Save exactly the values drawn in panel (c), for numerical verification.
  data.table::fwrite(summary$results,
    file.path(dirname(output_file), "main_figure3c_values.csv"))
  message("Saved ", output_file, " (", panel_width_mm, " x ",
          3 * panel_height_mm, " mm).")
  invisible(list(plots = plots, file = output_file))
}

convergence_stack <- make_convergence_stack()
