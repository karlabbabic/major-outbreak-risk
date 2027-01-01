library(data.table)
source("R/plotting/figure_style.R")

input_file <- "plot_inputs/fixed_r0/pmo_summary.csv"
out_dir <- "figures/pmo_by_R0"
width_mm <- 100
height_mm <- 147
R_colours <- c("0.8" = "#1693D2", "1.2" = "#FF6017", "1.5" = "#CC79A7",
               "2" = "#009E73", "3" = "#45499D")

summary_dt <- fread(input_file)
required <- c("R_true", "T", "n", "mean_pmo", "brier_est", "brier_true")
if (!all(required %in% names(summary_dt))) {
  stop("Summary must contain: ", paste(required, collapse = ", "))
}
stopifnot(!anyDuplicated(summary_dt[, .(R_true, T)]),
          all(is.finite(as.matrix(summary_dt[, ..required]))),
          all(summary_dt$T >= 1 & summary_dt$T == floor(summary_dt$T)),
          all(summary_dt$n > 0))
values <- unlist(summary_dt[, .(mean_pmo, brier_est, brier_true)], use.names = FALSE)
stopifnot(all(values >= 0 & values <= 1))
R_levels <- as.character(sort(unique(summary_dt$R_true)))
if (!all(R_levels %in% names(R_colours))) {
  stop("Add colours to R_colours for: ", paste(setdiff(R_levels, names(R_colours)), collapse = ", "))
}
summary_dt[, R_group := factor(as.character(R_true), levels = R_levels)]
setorder(summary_dt, R_true, T)
weeks <- sort(unique(summary_dt$T))

# Use shared compact paper style.
common_theme <- theme_figure()
colour_scale <- function() {
  scale_colour_manual(
    values = R_colours,
    breaks = R_levels,
    name = NULL,
    labels = function(x) parse(text = paste0("italic(R)[0] == ", x))
  )
}

p_a <- ggplot(summary_dt, aes(T, mean_pmo, colour = R_group, group = R_group)) +
  geom_line(linewidth = 0.6) +
  geom_point(size = 1.8) +
  colour_scale() +
  scale_x_continuous(breaks = weeks) +
  scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.25),
                     labels = c("0", "0.25", "0.5", "0.75", "1")) +
  labs(tag = "(a)",
       x = "Weeks of incidence data", y = "PMO") +
  common_theme +
  guides(colour = guide_legend(nrow = 1, override.aes = list(shape = NA)))

# Solid: estimated PMO using Uniform(0,10); dashed: reference using the true R0.
# Colours identify R0, not ML/TM. These are the analytic evaluation results.
brier_dt <- melt(summary_dt, id.vars = c("R_true", "R_group", "T"),
                  measure.vars = c("brier_est", "brier_true"),
                  variable.name = "Method", value.name = "Brier")
p_b <- ggplot(brier_dt, aes(T, Brier, colour = R_group, linetype = Method,
                             group = interaction(R_group, Method))) +
  geom_line(linewidth = 0.6) +
  colour_scale() +
  scale_linetype_manual(values = c(brier_est = "solid", brier_true = "dashed")) +
  scale_x_continuous(breaks = weeks) +
  scale_y_continuous(limits = c(0, NA), breaks = scales::breaks_pretty(n = 4),
                     labels = function(x) formatC(x, format = "fg", digits = 2)) +
  labs(tag = "(b)",
       x = "Weeks of incidence data", y = "Brier score") +
  common_theme + guides(colour = "none", linetype = "none")

# Compact vertical R0 legend in the unused upper-right of panel (b).
p_b <- p_b + theme_figure_legend() +
  guides(colour = guide_legend(ncol = 1,
           override.aes = list(linetype = "solid", linewidth = 0.6)),
         linetype = "none") +
  theme(legend.position = "inside", legend.direction = "vertical",
        legend.position.inside = c(0.94, 0.965),
        legend.justification.inside = c(1, 1),
        legend.title.position = "top",
        legend.title = element_text(hjust = 0, margin = margin(b = 0),
                                    size = FIGURE_STYLE$axis_text_pt),
        legend.text = element_text(margin = margin(l = 3),
                                   size = FIGURE_STYLE$axis_text_pt),
        legend.key.width = grid::unit(6, "mm"),
        legend.key.height = grid::unit(3.1, "mm"),
        legend.key.spacing.y = grid::unit(0, "pt"),
        legend.background = element_blank(), legend.key = element_blank(),
        legend.margin = margin(0, 0, 0, 0))

p_a <- inline_figure_title(p_a)
p_b <- inline_figure_title(p_b)
figure <- patchwork::wrap_plots(p_a, p_b, ncol = 1)
if (interactive()) print(figure)
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
save_figure(figure, file.path(out_dir, "pmo_by_R0.pdf"),
            width = width_mm, height = height_mm)
fwrite(summary_dt[, setdiff(names(summary_dt), "R_group"), with = FALSE],
       file.path(out_dir, "plotted_pmo_by_R0_summary.csv"))
