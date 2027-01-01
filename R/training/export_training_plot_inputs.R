# After running both training scripts, run from the project root:
# Rscript R/training/export_training_plot_inputs.R
library(data.table)

export_training_plot_inputs <- function(convergence_dir = "results/convergence",
                                        full_size_dir = "results/full_size",
                                        output_dir = "plot_inputs") {
  # Each convergence trainer output already contains the histories used in its panel.
  seeds <- c(3L, 12L, 24L, 6L)
  weeks <- 2:5
  curves <- data.frame(
    model = c("main_3_weeks", paste0("independent_seed", seeds),
              sprintf("length_%d_weeks", weeks)),
    folder = c("baseline", file.path("independent", paste0("seed_", seeds)),
               rep("sequence_lengths", length(weeks))),
    weeks = c(3L, rep(3L, length(seeds)), weeks)
  )
  curve_files <- sprintf("ml_pmo_by_training_size_%d_weeks.csv", curves$weeks)
  sources <- file.path(convergence_dir, curves$model, curve_files)
  destinations <- file.path(output_dir, curves$folder, curve_files)
  if (any(!file.exists(sources))) {
    stop("Missing convergence results:\n", paste(sources[!file.exists(sources)], collapse = "\n"))
  }

  # Figures 3c and S2-S4 compare the same eight three-week incidence histories.
  histories <- data.table(
    I1 = 1L, I2 = c(0L, 0L, 2L, 2L, 2L, 3L, 3L, 4L),
    I3 = c(0L, 1L, 0L, 1L, 3L, 1L, 2L, 3L)
  )
  folders <- c(
    uniform_0_10_2mil = "baseline",
    gamma_2_1_2mil = "r0_priors/gamma_2_1_2mil",
    gamma_5_5_2mil = "r0_priors/gamma_5_5_2mil",
    uniform_0_10_si_08_2mil = "serial_interval_mean/mean_0.8x_2mil",
    uniform_0_10_si_12_2mil = "serial_interval_mean/mean_1.2x_2mil",
    uniform_0_10_si_direct_binning_2mil = "serial_interval_discretisation/direct_binning_2mil"
  )

  # Check all six pairs before writing any figure inputs.
  summaries <- list()
  for (model in names(folders)) {
    for (method in c("ml", "tm")) {
      filename <- sprintf("%s_pmo_3_weeks.csv", method)
      path <- file.path(full_size_dir, model, filename)
      columns <- c(names(histories), if (method == "tm") c("n_seq", "major"),
                   paste0("pmo_", method))
      predictions <- fread(path, select = columns)
      selected <- predictions[histories, on = names(histories), nomatch = NULL]
      if (!identical(names(selected), columns) || nrow(selected) != 8L ||
          anyDuplicated(selected, by = names(histories)) || anyNA(selected)) {
        stop("Expected one complete estimate for each of the eight histories in ", path)
      }
      summaries[[file.path(output_dir, folders[[model]], filename)]] <- selected
    }
  }

  paths <- c(destinations, names(summaries))
  for (folder in unique(dirname(paths))) {
    dir.create(folder, recursive = TRUE, showWarnings = FALSE)
  }
  # Finish writing each CSV before replacing an existing plotting input.
  temporary <- vapply(dirname(paths), function(folder) tempfile(tmpdir = folder), character(1))
  on.exit(unlink(temporary), add = TRUE)
  names(temporary) <- paths
  copied <- file.copy(sources, temporary[destinations])
  if (!all(copied)) stop("Could not copy: ", paste(sources[!copied], collapse = ", "))
  for (path in names(summaries)) fwrite(summaries[[path]], temporary[[path]])
  replaced <- file.rename(temporary, paths)
  if (!all(replaced)) stop("Could not replace: ", paste(paths[!replaced], collapse = ", "))
  message("Exported nine ML convergence curves and six pairs of ML/TM summaries.")
  invisible(paths)
}

if (sys.nframe() == 0L) export_training_plot_inputs()
