source("R/plotting/figure_style.R")

# Parameters
set.seed(42)
T <- 200  # Total time steps
w <- read.csv("plot_inputs/serial_interval_weights.csv")$original
S <- length(w)
stopifnot(S == 10L)
n_plot <- 300L
threshold <- 100    # Outbreak threshold

# Storage
sim_mat <- matrix(0, nrow = n_plot, ncol = T)
outbreak_flag <- numeric(n_plot)
R_vec <- rep(1.5, n_plot)

# Simulations
for (sim in 1:n_plot) {
  R_sim <- R_vec[sim]
  I <- integer(T)
  I[1] <- 1
  for (t in 2:T) {
    lambda <- 0
    for (s in 1:min(t - 1, S)) {
      lambda <- lambda + w[s] * I[t - s]
    }
    I[t] <- rpois(1, R_sim*lambda)
  }
  sim_mat[sim, ] <- I
  outbreak_flag[sim] <- as.integer(sum(I) >= threshold)
}

totals <- rowSums(sim_mat)
stopifnot(all(is.finite(totals)), all(outbreak_flag == (totals >= threshold)))
pmo <- mean(outbreak_flag)
colours <- c("No" = "#00A88A", "Yes" = "#F36F5B")
width_mm <- FIGURE_STYLE$wide_width_mm
height_mm <- 72  # Extra room for the rotated bin labels and vertical axis titles.
annotation_pt <- FIGURE_STYLE$annotation_pt

cumulative <- t(apply(sim_mat, 1, cumsum))
trajectories <- data.frame(
  sim_id = rep(seq_len(n_plot), each = T),
  week = rep(seq_len(T), times = n_plot),
  cases = as.vector(t(cumulative)),
  major = rep(ifelse(outbreak_flag == 1, "Yes", "No"), each = T)
)
panel_a <- ggplot(trajectories, aes(week, cases, group = sim_id, colour = major)) +
  geom_line(aes(alpha = major), linewidth = 0.4) +
  scale_alpha_manual(values = c("Yes" = 0.25, "No" = 0.35), guide = "none") +
  geom_hline(yintercept = threshold, colour = "grey25", linetype = "dashed", linewidth = 0.45) +
  annotate("text", x = 103, y = threshold + 4, label = "Major outbreak\nthreshold",
           hjust = 1, vjust = 0, lineheight = 1, family = FIGURE_STYLE$font_family,
           size = annotation_pt, size.unit = "pt") +
  scale_colour_manual(values = colours) +
  coord_cartesian(xlim = c(0, 100), ylim = c(0, 200)) +
  labs(tag = "(a)", x = "Time (weeks)", y = "Cumulative cases") +
  theme_figure()

lower <- seq(0, threshold - 1, by = 10)
bin_labels <- c(paste0(lower, "\u2013", c(lower[-1], threshold) - 1), paste0("\u2265", threshold))
bins <- cut(totals, breaks = c(lower, threshold, Inf), right = FALSE, labels = bin_labels)
counts <- as.data.frame(table(bins), responseName = "count")
counts$major <- ifelse(counts$bins == tail(bin_labels, 1), "Yes", "No")
major_count <- tail(counts$count, 1)
stopifnot(sum(counts$count) == n_plot, major_count == sum(outbreak_flag))
panel_b <- ggplot(counts, aes(bins, count)) +
  geom_col(aes(fill = major), width = 1) +
  scale_fill_manual(values = colours) +
  annotate("label", x = length(bin_labels) - 0.65, y = 0.86 * major_count,
           label = sprintf("PMO \u2248 %.2f", pmo), hjust = 1,
           family = FIGURE_STYLE$font_family, size = annotation_pt, size.unit = "pt",
           colour = colours[["Yes"]], fill = "white", text.colour = "#61151C",
           linewidth = 0.35, label.padding = grid::unit(0.15, "lines")) +
  labs(tag = "(b)", x = "Total number of cases", y = "Number of outbreaks") +
  theme_figure() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1))

figure <- patchwork::wrap_plots(inline_figure_title(panel_a), inline_figure_title(panel_b), nrow = 1)
if (interactive()) print(figure)
save_figure(figure, "figures/fig1.pdf", width_mm, height_mm)