# Shared helpers for the two four-panel convergence runners.
# Plot styling and convergence calculations remain in the existing files.

load_convergence_plotter <- function() {
  file <- "plot_convergence.R"
  if (!file.exists(file)) stop("Run from the major-outbreak-risk project root.")
  env <- new.env(parent = globalenv())
  env$source <- function(file, ...) base::source(file, local = env, ...)
  base::source(file, local = env)
  env
}

save_convergence_quad <- function(plots, plotter, output_file) {
  stopifnot(length(plots) == 4L)
  settings <- plotter$FIGURE_STYLE
  width_mm <- settings$wide_width_mm
  height_mm <- 2 * settings$stacked_panel_height_mm
  dir.create(dirname(output_file), recursive = TRUE, showWarnings = FALSE)
  grDevices::cairo_pdf(output_file, width = width_mm / 25.4,
                       height = height_mm / 25.4,
                       family = settings$font_family, bg = "white")
  on.exit(grDevices::dev.off(), add = TRUE)
  grid::grid.newpage()
  grid::pushViewport(grid::viewport(layout = grid::grid.layout(2, 2)))
  for (i in seq_along(plots)) {
    print(plots[[i]], vp = grid::viewport(
      layout.pos.row = (i - 1L) %/% 2L + 1L,
      layout.pos.col = (i - 1L) %% 2L + 1L
    ))
  }
  message("Saved ", output_file, " (", width_mm, " x ", height_mm, " mm).")
  invisible(output_file)
}
