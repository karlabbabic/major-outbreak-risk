source("R/plotting/plot_si_summary.R")

width_mm <- FIGURE_STYLE$wide_width_mm
height_mm <- 132

weights <- fread("plot_inputs/serial_interval_weights.csv")
scenarios <- data.table(
  weight_column = c("w_08", "original", "w_12"),
  label = c("Shorter mean (0.8\u00d7)", "Baseline mean (1\u00d7)", "Longer mean (1.2\u00d7)"),
  folder = c("plot_inputs/serial_interval_mean/mean_0.8x_2mil", "plot_inputs/baseline", "plot_inputs/serial_interval_mean/mean_1.2x_2mil")
)

# Retain the same sequence order in all three summaries.
Ys <- list(c(1, 2, 0), c(1, 0, 0), c(1, 2, 1), c(1, 4, 3),
           c(1, 3, 1), c(1, 2, 3), c(1, 0, 1), c(1, 3, 2))
summaries <- lapply(seq_len(nrow(scenarios)), function(i) {
  build_pmo_summary(Ys, w = weights[[scenarios$weight_column[i]]],
                    pmo_dir = scenarios$folder[i])
})

p_si <- plot_serial_intervals(weights, title = "Serial interval distribution")
p_08 <- plot_pmo_summary(summaries[[1]], title = scenarios$label[1])
p_original <- plot_pmo_summary(summaries[[2]], title = scenarios$label[2])
p_12 <- plot_pmo_summary(summaries[[3]], title = scenarios$label[3])

p_si <- p_si + theme_figure_legend() +
  guides(colour = guide_legend(ncol = 1)) +
  theme(legend.position = "inside", legend.direction = "vertical",
        legend.position.inside = c(0.94, 0.94),
        legend.justification.inside = c(1, 1),
        legend.title.position = "top",
        legend.title = element_text(hjust = 0, margin = margin(b = 1),
                                    size = FIGURE_STYLE$axis_text_pt),
        legend.text = element_text(margin = margin(l = 3),
                                   size = FIGURE_STYLE$axis_text_pt),
        legend.key.width = grid::unit(6, "mm"),
        legend.key.height = grid::unit(3.1, "mm"),
        legend.key.spacing.y = grid::unit(0, "pt"),
        legend.background = element_blank(), legend.key = element_blank(),
        legend.margin = margin(0, 0, 0, 0))

plots <- list(serial_interval = p_si, summary_08 = p_08,
              summary_original = p_original, summary_12 = p_12)

plots <- Map(function(p, tag) inline_figure_title(p + labs(tag = tag)),
              plots, paste0("(", letters[1:4], ")"))

out_dir <- file.path("figures", "serial_interval_summary")

save_figure_panels(plots, out_dir,
                    width_mm = width_mm / 2, height_mm = height_mm / 2)

figure <- patchwork::wrap_plots(plots, ncol = 2)
if (interactive()) print(figure)

out_dir <- file.path("figures", "serial_interval_summary")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

save_figure(figure, file.path(out_dir, "serial_interval_mean.pdf"),
              width = width_mm, height = height_mm)
save_figure(figure, file.path(out_dir, "serial_interval_mean.tif"),
              width = width_mm, height = height_mm)

for (i in seq_along(summaries)) {
  fwrite(summaries[[i]], file.path(out_dir, paste0("values_", scenarios$weight_column[i], ".csv")))
}
fwrite(weights, file.path(out_dir, "plotted_serial_interval_weights.csv"))

