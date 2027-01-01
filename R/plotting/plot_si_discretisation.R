source("R/plotting/plot_si_summary.R")
width_mm <- 100
height_mm <- 140
out_dir <- "figures/serial_interval_discretisation"
scenarios <- data.table(
  weight_column = c("original", "direct_binning"),
  label = c("Original", "Direct binning"),
  folder = c("plot_inputs/baseline", "plot_inputs/serial_interval_discretisation/direct_binning_2mil")
)
discretisation_colours <- c("Original" = "#1693D2", "Direct binning" = "#FF6017")
Ys <- list(c(1, 2, 0), c(1, 0, 0), c(1, 2, 1), c(1, 4, 3),
           c(1, 3, 1), c(1, 2, 3), c(1, 0, 1), c(1, 3, 2))

weights <- fread("plot_inputs/serial_interval_weights.csv")
needed <- c("week", scenarios$weight_column)
if (!all(needed %in% names(weights))) {
  stop("Weights CSV must contain: ", paste(needed, collapse = ", "))
}
stopifnot(identical(as.integer(weights$week), seq_len(nrow(weights))))
for (column in scenarios$weight_column) {
  stopifnot(all(is.finite(weights[[column]])), all(weights[[column]] >= 0),
            abs(sum(weights[[column]]) - 1) < 1e-6)
}

results <- rbindlist(lapply(seq_len(nrow(scenarios)), function(i) {
  df <- build_pmo_summary(
    Ys, w = weights[[scenarios$weight_column[i]]],
    pmo_dir = scenarios$folder[i], prior = prior_R(0, 10)
  )
  df[, Discretisation := scenarios$label[i]]
  df
}))
if (anyNA(results[, .(Analytic, ML, TM)])) {
  stop("Missing estimates for selected sequences; check the saved ML/TM outputs.")
}
results[, Discretisation := factor(Discretisation, levels = scenarios$label)]

common_theme <- theme_figure()
weight_long <- melt(weights, id.vars = "week",
                    measure.vars = scenarios$weight_column,
                    variable.name = "weight_column", value.name = "Probability")
weight_long[, Discretisation := factor(
  scenarios$label[match(weight_column, scenarios$weight_column)], levels = scenarios$label
)]

p_a <- ggplot(weight_long, aes(week, Probability, colour = Discretisation,
                                linetype = Discretisation, shape = Discretisation)) +
  geom_line(linewidth = 0.6) +
  geom_point(size = 1.8) +
  scale_colour_manual(values = discretisation_colours) +
  scale_linetype_manual(values = c("solid", "dashed")) +
  scale_shape_manual(values = c(16, 1)) +
  scale_x_continuous(breaks = weights$week) +
  scale_y_continuous(limits = c(0, NA),
                     labels = function(x) trimws(formatC(x, format = "fg", digits = 2))) +
  labs(tag = "(a)",
       x = "Serial interval (weeks)", y = "Probability",
       colour = NULL, linetype = NULL, shape = NULL) +
  common_theme

summary_data <- copy(results)
summary_data[, x_bar := as.numeric(Sequence) +
               (as.integer(Discretisation) - 1.5) * 0.36]
p_b <- ggplot(summary_data, aes(x_bar, Analytic, fill = Discretisation)) +
  geom_col(width = 0.30, alpha = 0.5) +
  geom_point(aes(x = x_bar - 0.068, y = TM), colour = PMO_COLOURS[["TM"]], size = 1.05, stroke = 0.2) +
  geom_point(aes(x = x_bar + 0.068, y = ML), colour = PMO_COLOURS[["ML"]], size = 1.05, stroke = 0.2) +
  scale_fill_manual(values = discretisation_colours) +
  scale_x_continuous(breaks = seq_along(Ys), labels = levels(results$Sequence),
                     limits = c(0.5, length(Ys) + 0.5)) +
  scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.25),
                     labels = c("0", "0.25", "0.5", "0.75", "1")) +
  labs(tag = "(b)", x = "Observed incidence", y = "PMO") +
  common_theme + theme(axis.text.x = element_text(angle = 45, hjust = 1))

p_a <- inline_figure_title(p_a)
p_b <- inline_figure_title(p_b)
figure <- patchwork::wrap_plots(p_a, p_b, ncol = 1)
if (interactive()) print(figure)
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
save_figure(figure, file.path(out_dir, "serial_interval_discretisation.pdf"),
              width = width_mm, height = height_mm)
save_figure(figure, file.path(out_dir, "serial_interval_discretisation.tif"),
              width = width_mm, height = height_mm)
fwrite(results, file.path(out_dir, "discretisation_pmo_values.csv"))
fwrite(weights[, ..needed], file.path(out_dir, "plotted_discretisation_weights.csv"))
