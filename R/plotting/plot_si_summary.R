library(data.table)
library(ggplot2)
source("R/plotting/figure_style.R")
source("R/analysis/compute_analytic_pmo.R")

SI_COLOURS <- c(w_08 = "#984EA3", original = "#1693D2", w_12 = "#E69F00")
SI_LABELS <- c(w_08 = "0.8\u00d7", original = "1\u00d7", w_12 = "1.2\u00d7")

theme_pmo_figure <- function() theme_figure()

plot_serial_intervals <- function(weights, title = "Serial interval distributions") {
  df <- melt(as.data.table(weights), id.vars = "week",
             measure.vars = names(SI_COLOURS),
             variable.name = "Scenario", value.name = "Probability")
  ggplot(df, aes(week, Probability, colour = Scenario)) +
    geom_line(linewidth = 0.6) +
    geom_point(size = 1.8, show.legend = FALSE) +
    scale_colour_manual(values = SI_COLOURS, labels = SI_LABELS) +
    scale_x_continuous(breaks = weights$week) +
    scale_y_continuous(labels = function(x) trimws(formatC(x, format = "fg", digits = 2))) +
    labs(title = title, x = "Serial interval (weeks)", y = "Probability", colour = "Relative mean") +
    theme_figure()
}

build_pmo_summary <- function(Ys, w, pmo_dir, prior = prior_R(0, 10)) {
  n_weeks <- unique(lengths(Ys))
  stopifnot(length(Ys) > 0, length(n_weeks) == 1, n_weeks > 0,
            all(is.finite(unlist(Ys))), all(unlist(Ys) >= 0),
            all(unlist(Ys) == floor(unlist(Ys))),
            length(w) >= n_weeks - 1, all(is.finite(w)), all(w >= 0),
            abs(sum(w) - 1) < 1e-6)
  cols <- paste0("I", seq_len(n_weeks))
  selected <- as.data.table(do.call(rbind, Ys))
  setnames(selected, cols)
  seq_labels <- vapply(Ys, function(y) paste0("{", paste(y, collapse = ","), "}"), "")
  stopifnot(!anyDuplicated(seq_labels))
  selected[, Sequence := factor(seq_labels, levels = seq_labels)]
  selected[, Analytic := vapply(Ys, function(y) {
    compute_analytic_outbreak_prob(I = y, w = w, prior = prior)
  }, numeric(1))]

  ml <- fread(file.path(pmo_dir, paste0("ml_pmo_", n_weeks, "_weeks.csv")))
  tm <- fread(file.path(pmo_dir, paste0("tm_pmo_", n_weeks, "_weeks.csv")))
  stopifnot(!anyDuplicated(ml[, ..cols]), !anyDuplicated(tm[, ..cols]))
  setnames(ml, "pmo_ml", "ML")
  setnames(tm, "pmo_tm", "TM")
  results <- merge(selected, ml[, c(cols, "ML"), with = FALSE],
                   by = cols, all.x = TRUE, sort = FALSE)
  results <- merge(results, tm[, c(cols, "TM"), with = FALSE],
                   by = cols, all.x = TRUE, sort = FALSE)
  setorder(results, Sequence)
  if (anyNA(results$ML)) stop("Missing saved ML estimates for selected sequences.")
  if (anyNA(results$TM)) warning("No saved TM estimate for: ",
                               paste(results$Sequence[is.na(results$TM)], collapse = ", "))
  stopifnot(all(is.finite(results$Analytic)))
  probs <- unlist(results[, .(Analytic, ML, TM)], use.names = FALSE)
  stopifnot(all(is.na(probs) | (is.finite(probs) & probs >= 0 & probs <= 1)))
  results
}

plot_pmo_summary <- function(results, title = NULL) {
  ggplot(results, aes(x = Sequence)) +
    geom_col(aes(y = Analytic), fill = PMO_COLOURS[["Analytic"]], width = 0.6, alpha = 0.5) +
    geom_point(aes(y = TM), colour = PMO_COLOURS[["TM"]], size = 1.5, stroke = 0.2,
               position = position_nudge(x = -0.15), na.rm = TRUE) +
    geom_point(aes(y = ML), colour = PMO_COLOURS[["ML"]], size = 1.5, stroke = 0.2,
               position = position_nudge(x = 0.15)) +
    scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.25),
                       labels = c("0", "0.25", "0.5", "0.75", "1")) +
    labs(title = title, x = "Observed incidence", y = "PMO") +
    theme_figure() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
}

save_figure_panels <- function(plots, out_dir, width_mm = 90, height_mm = 60) {
  stopifnot(length(plots) > 0, length(names(plots)) == length(plots),
            all(nzchar(names(plots))), !anyDuplicated(names(plots)))
  metrics_file <- tempfile(fileext = ".pdf")
  grDevices::cairo_pdf(metrics_file, width = width_mm / 25.4,
                       height = height_mm / 25.4, family = FIGURE_STYLE$font_family)
  on.exit({
    grDevices::dev.off()
    unlink(metrics_file)
  }, add = TRUE)
  grobs <- lapply(plots, ggplotGrob)
  widths <- do.call(grid::unit.pmax, lapply(grobs, function(g) g$widths))
  heights <- do.call(grid::unit.pmax, lapply(grobs, function(g) g$heights))
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  for (i in seq_along(grobs)) {
    grobs[[i]]$widths <- widths
    grobs[[i]]$heights <- heights
    save_figure(grobs[[i]], file.path(out_dir, paste0(names(plots)[i], ".pdf")),
                 width = width_mm, height = height_mm)
  }
  invisible(grobs)
}
