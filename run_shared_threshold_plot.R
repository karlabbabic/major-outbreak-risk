source("plot_threshold_comparison.R")
n <- 2000000L
seed <- 123L
run_name <- sprintf("shared_thresholds_n%d_seed%d", n, seed)
scenarios <- fread(file.path("pmo_outputs", run_name, "scenarios.csv"))
stopifnot(all(startsWith(scenarios$folder, paste0(run_name, "/"))),
          all(c(50, 100, 200, 500) %in% scenarios$threshold))
w <- readRDS("data/serial_interval_weights.rds")
Ys <- list(c(1, 2, 0), c(1, 0, 0), c(1, 2, 1), c(1, 4, 3),
           c(1, 3, 1), c(1, 2, 3), c(1, 0, 1), c(1, 3, 2))
results <- build_threshold_results(Ys, scenarios, w, prior = prior_R(0, 10))
p_a <- plot_threshold_curve(results, target = c(1, 2, 0), include_analytic = TRUE)
results_b <- copy(results[threshold %in% c(50, 100, 200, 500)])
results_b[, Threshold := droplevels(Threshold)]
p_b <- plot_threshold_summary(results_b, include_analytic = TRUE)
width_mm <- 140 
height_mm <- 72
stack_width_mm <- 125
stack_height_mm <- 147
figure <- plot_threshold_summary(results_b, include_analytic = TRUE, tag = NULL)
stacked_figure <- patchwork::wrap_plots(p_a, p_b, ncol = 1)
if (interactive()) print(figure)

out_dirs <- c(file.path("figures", run_name), file.path("figures", "threshold_comparison"))
for (out_dir in out_dirs) {
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  save_figure(figure, file.path(out_dir, "threshold_comparison.pdf"),
              width = width_mm, height = height_mm)
  save_figure(stacked_figure, file.path(out_dir, "threshold_comparison_stacked.pdf"),
              width = stack_width_mm, height = stack_height_mm)
  fwrite(results, file.path(out_dir, "threshold_comparison_values.csv"))
  fwrite(results[as.character(Sequence) == "{1,2,0}"],
         file.path(out_dir, "target_sequence_values.csv"))
}
save_figure(figure, file.path("figures", "threshold_comparison", "threshold_comparison_panel_b.pdf"),
            width = width_mm, height = height_mm)

