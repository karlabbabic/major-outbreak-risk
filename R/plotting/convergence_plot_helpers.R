# Locate the ML curves and the matching simulation dataset used for TM.
# Panels that share one simulation dataset can be resolved together.
convergence_plot_inputs <- function(output_root, model_ids, saved_dirs, saved_master) {
  if (is.null(output_root)) {
    return(list(dirs = rep_len(saved_dirs, length(model_ids)), master = saved_master))
  }

  dirs <- file.path(output_root, model_ids)
  records <- lapply(seq_along(dirs), function(i) {
    path <- file.path(dirs[i], "run_info.rds")
    if (!file.exists(path)) stop("Missing convergence training record: ", path)
    record <- readRDS(path)$settings
    if (!identical(record$model_id, model_ids[i])) stop("Wrong model in ", path)
    record
  })
  hashes <- unique(vapply(records, `[[`, character(1), "master_md5"))
  if (length(hashes) != 1L) stop("These panels were trained on different datasets.")

  # If the training dataset has moved (e.g., from the cluster to a laptop),
  # use the local copy only if its checksum matches the training record.
  paths <- unique(c(vapply(records, `[[`, character(1), "master_file"), saved_master))
  for (path in paths[file.exists(paths)]) {
    if (identical(unname(tools::md5sum(path)), unname(hashes))) {
      return(list(dirs = dirs, master = path))
    }
  }
  stop("Cannot locate the matching TM simulation dataset for ", paste(model_ids, collapse = ", "))
}

load_convergence_plotter <- function() {
  file <- "R/plotting/plot_convergence.R"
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
