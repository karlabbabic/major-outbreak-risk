
# Panel (c), below the stacked convergence panels: 90 x 60 mm.
# Compare analytic, ML and TM PMOs using the existing 2-million outputs.

library(data.table)
library(ggplot2)

source("R/plotting/figure_style.R")
source("R/analysis/compute_analytic_pmo.R")

w <- read.csv("plot_inputs/serial_interval_weights.csv")$original

font_family <- FIGURE_STYLE$font_family

prior <- prior_R(0, 10)
out_dir <- "plot_inputs/baseline"

ml <- fread(file.path(out_dir, "ml_pmo_3_weeks.csv"))
tm <- fread(file.path(out_dir, "tm_pmo_3_weeks.csv"))

Ys <- list(
  c(1, 2, 0),
  c(1, 0, 0),
  c(1, 2, 1),
  c(1, 4, 3),
  c(1, 3, 1),
  c(1, 2, 3),
  c(1, 0, 1),
  c(1, 3, 2)
)

results <- rbindlist(lapply(Ys, function(y) {
  data.table(
    I1 = y[1],
    I2 = y[2],
    I3 = y[3],
    Sequence = paste0("{", paste(y, collapse = ","), "}"),
    Analytic = compute_analytic_outbreak_prob(
      I = y,
      w = w,
      prior = prior
    )
  )
}))

results <- merge(
  results,
  ml[, .(I1, I2, I3, ML = pmo_ml)],
  by = c("I1", "I2", "I3"),
  all.x = TRUE,
  sort = FALSE
)

results <- merge(
  results,
  tm[, .(I1, I2, I3, TM = pmo_tm)],
  by = c("I1", "I2", "I3"),
  all.x = TRUE,
  sort = FALSE
)

seq_labels <- vapply(Ys, function(y) {
  paste0("{", paste(y, collapse = ","), "}")
}, character(1))

results[, Sequence := factor(Sequence, levels = seq_labels)]

p <- ggplot(results, aes(x = Sequence)) +
  
  geom_col(
    aes(y = Analytic),
    fill = PMO_COLOURS[["Analytic"]],
    width = 0.6,
    alpha = 0.5
  ) +
  
  geom_point(
    aes(y = TM), shape = 16,
    colour = PMO_COLOURS[["TM"]], size = 1.8,
    position = position_nudge(x = -0.15)
  ) +
  
  geom_point(
    aes(y = ML), shape = 16,
    colour = PMO_COLOURS[["ML"]], size = 1.8,
    position = position_nudge(x = 0.15)
  ) +
  
  scale_y_continuous(
    limits = c(0, 1.05),
    breaks = seq(0, 1, 0.25),
    labels = c("0", "0.25", "0.5", "0.75", "1")
  ) +
  
  labs(
    title = " ",  # Empty title: match the header spacing of panels (a) and (b).
    x = "Observed incidence",
    y = "PMO",
    tag = "(c)"
  ) +
  
  theme_figure() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1)
  )

p <- inline_figure_title(p)

print(p)

save_figure(p, "figures/convergence1_c.pdf", width = 90, height = FIGURE_STYLE$stacked_panel_height_mm)
