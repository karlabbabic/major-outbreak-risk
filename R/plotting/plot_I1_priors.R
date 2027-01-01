source("R/plotting/figure_style.R")
library(patchwork)

width_mm <- FIGURE_STYLE$wide_width_mm
height_mm <- FIGURE_STYLE$stacked_panel_height_mm
I1_values <- 1:10
rates <- c(1, 2, 3)

prior_values <- do.call(rbind, lapply(rates, function(lambda) data.frame(
  lambda = lambda, I1 = I1_values,
  Probability = dpois(I1_values, lambda) / (1 - dpois(0, lambda))
)))
probability_limit <- ceiling(max(prior_values$Probability) * 10) / 10

plots <- lapply(seq_along(rates), function(k) {
  p <- ggplot(prior_values[prior_values$lambda == rates[k], ],
              aes(I1, Probability)) +
    geom_col(fill = "#1693D2", width = 0.82) +
    scale_x_continuous(breaks = I1_values, minor_breaks = NULL) +
    scale_y_continuous(
      limits = c(0, probability_limit),
      breaks = scales::breaks_width(0.2),
      labels = function(x) trimws(formatC(x, format = "fg", digits = 2))
    ) +
    labs(tag = paste0("(", letters[k], ")"),
         x = expression(italic(I)[1]), y = "Probability") +
    theme_figure() +
    theme(panel.grid.minor = element_blank())
  inline_figure_title(p)
})
figure <- patchwork::wrap_plots(plots, nrow = 1)
if (interactive()) print(figure)

save_figure(figure, "figures/I1_priors.pdf", width = width_mm, height = height_mm)
save_figure(figure, "figures/I1_priors.tif", width = width_mm, height = height_mm)
data.table::fwrite(prior_values, "figures/I1_priors_values.csv")
