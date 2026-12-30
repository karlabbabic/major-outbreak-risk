# Run from the major-outbreak-risk project root. Reads completed results only.
library(data.table)
source("figure_style.R")

buffer_to_plot <- 18L  # Main figure: 18; sensitivity figure: 36.
stopifnot(buffer_to_plot %in% c(18L, 36L))
folder <- file.path("results", "underreporting_2mil", paste0("buffer_", buffer_to_plot))
out_dir <- file.path("figures/underreporting_increased_nplot", paste0("buffer_", buffer_to_plot))
posterior_Y <- c(1, 2, 0)
p_pick <- 0.5
top_n <- 10L
highlight <- TRUE
width_mm <- FIGURE_STYLE$wide_width_mm
height_mm <- 185
tm_dot_size <- 2.85
ml_dot_size <- 1.6
ml_white_outline <- 0.35
format_ticks <- function(x) trimws(formatC(x, format = "fg", digits = 2))
Y_values <- list(c(1, 0, 0), c(1, 1, 0), c(1, 2, 0), c(1, 1, 2))
Y_colours <- c("{1,0,0}" = "#F26A61", "{1,1,0}" = "#6A9F2E",
               "{1,2,0}" = "#1F97D4", "{1,1,2}" = "#C77CFF")
label_Y <- function(y) paste0("{", paste(y, collapse = ","), "}")
common_theme <- theme_figure()
posterior_label_angle <- 45
pmo_margin <- calc_element("plot.margin", common_theme)
pmo_margin[2] <- grid::unit(37, "pt")

summary_dt <- rbindlist(lapply(Y_values, function(y) {
  path <- file.path(folder, paste0("summary_over_p_Y_", paste(y, collapse = "_"), ".csv"))
  x <- fread(path)
  stopifnot(all(x$Y1 == y[1]), all(x$Y2 == y[2]), all(x$Y3 == y[3]), !anyDuplicated(x$p))
  x[, Y_label := label_Y(y)]
  x
}))
post_path <- file.path(folder, paste0("posterior_rows_at_p_0.5_Y_",
                                      paste(posterior_Y, collapse = "_"), ".csv"))
post_cols <- paste0("P_I_given_Y_pois", 1:3)
posterior <- fread(post_path, select = c("Y1", "Y2", "Y3", "buffer", "p", "I1", "I2", "I3", post_cols))
posterior <- posterior[abs(p - p_pick) < 1e-9]
if (!nrow(posterior)) stop("Chosen reporting probability is absent from the posterior file.")
stopifnot(all(posterior$Y1 == posterior_Y[1]), all(posterior$Y2 == posterior_Y[2]),
          all(posterior$Y3 == posterior_Y[3]), !anyDuplicated(posterior[, .(I1, I2, I3)]))
summary_pick <- summary_dt[Y_label == label_Y(posterior_Y) & abs(p - p_pick) < 1e-9]
stopifnot(nrow(summary_pick) == 1L, all(posterior$buffer == summary_pick$buffer),
          nrow(posterior) == summary_pick$n_sequences)

top_posterior <- rbindlist(lapply(1:3, function(k) {
  x <- posterior[, .(I1, I2, I3, Probability = get(post_cols[k]))]
  stopifnot(all(is.finite(x$Probability)), abs(sum(x$Probability) - 1) < 1e-8)
  setorder(x, -Probability, I1, I2, I3)
  x <- head(x, top_n)
  x[, `:=`(prior = k, top_mass = sum(Probability),
           I_label = paste0("{", I1, ",", I2, ",", I3, "}"))]
  x
}))
posterior_limit <- ceiling(max(top_posterior$Probability) * 40) / 40

make_posterior_panel <- function(k, tag) {
  x <- copy(top_posterior[prior == k])
  x[, I_label := factor(I_label, levels = I_label)]
  plot <- ggplot(x, aes(I_label, Probability)) +
    geom_col(fill = "#1693D2", width = 0.82) +
    scale_y_continuous(limits = c(0, posterior_limit), breaks = scales::breaks_pretty(n = 4),
                       labels = format_ticks) +
    labs(tag = tag,
         x = "True incidence data", y = "Posterior probability") +
    common_theme + theme(axis.text.x = element_text(angle = posterior_label_angle, hjust = 1,
                                                    vjust = 1))
  inline_figure_title(plot)
}

make_pmo_panel <- function(k, tag) {
  x <- summary_dt[, .(Y_label, p, Analytic = get(paste0("analytic_pmo_pois", k)),
                      ML = get(paste0("ml_pmo_pois", k)), TM = get(paste0("tm_pmo_pois", k)))]
  bad <- melt(x, id.vars = c("Y_label", "p"), measure.vars = c("Analytic", "ML", "TM"),
              variable.name = "Method", value.name = "PMO")[!is.finite(PMO)]
  if (nrow(bad)) {
    examples <- head(bad, 6L)
    stop("Missing/non-finite PMOs for prior ", k, ": ",
         paste(paste0(examples$Y_label, ", p=", examples$p, " (", examples$Method, ")"),
               collapse = "; "),
         ". Check the analytic/estimator grid and regenerate the summaries. Folder: ", folder,
         call. = FALSE)
  }
  setorder(x, Y_label, p)
  dots <- x[abs(p * 20 - round(p * 20)) < 1e-8]
  endpoints <- x[, .SD[which.max(p)], by = Y_label]
  plot <- ggplot(x, aes(p, Analytic, colour = Y_label, group = Y_label)) +
    geom_line(linewidth = 0.6) +
    scale_colour_manual(values = Y_colours, guide = "none")
  if (highlight) {
    focus <- dots[Y_label == label_Y(posterior_Y) & abs(p - p_pick) < 1e-9]
    stopifnot(nrow(focus) == 1L)
    plot <- plot + geom_point(data = focus, aes(y = TM), shape = 21, size = tm_dot_size + 0.35,
                              stroke = 1.1, fill = NA, colour = "#D9A400")
  }
  plot <- plot +
    geom_point(data = dots, aes(y = TM), shape = 16, size = tm_dot_size,
               colour = PMO_COLOURS[["TM"]]) +
    geom_point(data = dots, aes(y = ML), shape = 21, size = ml_dot_size,
               fill = PMO_COLOURS[["ML"]], colour = "white", stroke = ml_white_outline) +
    geom_text(data = endpoints, aes(x = p + 0.025, label = Y_label),
              family = FIGURE_STYLE$font_family, size = FIGURE_STYLE$annotation_pt, size.unit = "pt", hjust = 0) +
    scale_x_continuous(breaks = seq(0.3, 1, 0.1),
                       minor_breaks = seq(35, 95, 10) / 100,
                       expand = expansion(mult = c(0.02, 0.025)), labels = format_ticks) +
    scale_y_continuous(limits = c(0, 1.03), breaks = seq(0, 1, 0.25),
                       labels = format_ticks) +
    labs(tag = tag,
         x = expression(paste("Reporting probability (", italic(p), ")")), y = "PMO") + common_theme +
    coord_cartesian(xlim = c(0.3, 1), clip = "off") +
    theme(plot.margin = pmo_margin,
          panel.grid.minor.x = element_line(colour = "grey93", linewidth = 0.22),
          axis.text.x = element_text(hjust = 0.5))
  inline_figure_title(plot)
}

plots <- unlist(lapply(1:3, function(k) list(
  make_posterior_panel(k, paste0("(", letters[2*k-1], ")")),
  make_pmo_panel(k, paste0("(", letters[2*k], ")"))
)), recursive = FALSE)

row_margin_pt <- 1
plots <- lapply(seq_along(plots), function(i) {
  p <- plots[[i]]
  m <- calc_element("plot.margin", p$theme)
  if (i > 2L) m[1] <- grid::unit(row_margin_pt, "pt")
  if (i < 5L) m[3] <- grid::unit(row_margin_pt, "pt")
  p + theme(plot.margin = m)
})
figure <- patchwork::wrap_plots(plots, ncol = 2)
if (interactive()) print(figure)
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
save_figure(figure, file.path(out_dir, sprintf("underreporting_buffer_%d.pdf", buffer_to_plot)),
            width = width_mm, height = height_mm)
fwrite(summary_dt, file.path(out_dir, "plotted_pmo_summaries.csv"))
fwrite(top_posterior, file.path(out_dir, "plotted_top_posterior.csv"))
