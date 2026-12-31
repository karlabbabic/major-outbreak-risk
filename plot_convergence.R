# Plot convergence of PMO estimates for a chosen incidence sequence.
# For the target sequence I, compare ML and TM estimates as the
# number of simulations increases, against the analytic ('true') PMO.

library(data.table)
library(scales)

source("figure_style.R")
source("calculate_tm_convergence.R")
source("compute_analytic_pmo.R")

PMO_PROFILES <- list(
  stacked = list(
    width = 90 / 25.4, height = FIGURE_STYLE$stacked_panel_height_mm / 25.4
  ),
  quad = list(
    width = FIGURE_STYLE$wide_width_mm / 2 / 25.4, height = FIGURE_STYLE$stacked_panel_height_mm / 25.4
  ),
  single = list(
    width = 246.123 / 72, height = 137.14 / 72
  )
)

pt_to_mm <- function(pt) pt * 25.4 / 72.27

format_pmo_n <- function(x) {
  format(x, big.mark = ",", scientific = FALSE, trim = TRUE)
}

sequence_string <- function(target) {
  paste0("{", paste(target, collapse = ","), "}")
}

read_tm_convergence <- function(path, max_simulations) {
  if (!file.exists(path)) stop("Missing saved TM curve: ", path)
  curve <- fread(path)
  required <- c("n_train", "n_matches", "n_major", "pmo_tm")
  if (!all(required %in% names(curve)) || !nrow(curve)) {
    stop("Incomplete TM convergence CSV: ", path)
  }
  steps <- diff(c(0, curve$n_matches))
  majors <- diff(c(0, curve$n_major))
  if (anyNA(curve[, ..required]) || any(curve$n_train < curve$n_matches) ||
      any(diff(curve$n_train) <= 0) || curve$n_matches[1] != 1 ||
      any(head(steps, -1L) != 1) || !tail(steps, 1L) %in% 0:1 ||
      any(!majors %in% 0:1 | majors > steps) ||
      any(abs(curve$pmo_tm - curve$n_major / curve$n_matches) > 1e-14)) {
    stop("Inconsistent TM counts or estimates in ", path)
  }
  # Integer counts recover the exact ratio despite decimal rounding in CSV.
  curve[, pmo_tm := n_major / n_matches]
  last_n <- min(max_simulations, tail(curve$n_train, 1L))
  curve <- curve[n_train <= last_n]
  if (!nrow(curve)) stop("No exact TM matches within the simulation limit.")
  if (tail(curve$n_train, 1L) < last_n) {
    endpoint <- copy(tail(curve, 1L))
    endpoint$n_train <- as.integer(last_n)
    curve <- rbind(curve, endpoint)
  }
  curve
}

get_convergence_n <- function(df, lower_bound, upper_bound) {
  df <- df[order(df$sims), ]
  if (!nrow(df)) return(NA_real_)
  in_band <- !is.na(df$pmo) &
    df$pmo >= lower_bound & df$pmo <= upper_bound
  consistent_from_here <- rev(cummin(as.integer(rev(in_band)))) == 1L
  idx <- which(consistent_from_here)
  if (length(idx)) as.numeric(df$sims[idx[1]]) else NA_real_
}

# Text to the right of a convergence marker except when close to the
# right-hand side of the log-scale plot, to avoid clipping.
annotation_position <- function(n, x_max = 1e6, side = NULL) {
  if (is.null(side)) side <- if (n > 2e4) "left" else "right"
  if (identical(side, "left")) {
    list(x = n / 1.13, hjust = 1)
  } else {
    list(x = n * 1.15, hjust = 0)
  }
}

# Clip only curve ink at the display cutoff, without clipping grid padding.
# A vertical step at xmax otherwise extends half its stroke width past xmax.
GeomConvergenceStep <- ggplot2::ggproto(
  "GeomConvergenceStep", ggplot2::GeomStep,
  draw_panel = function(data, panel_params, coord, lineend = "butt", linejoin = "round",
                        linemitre = 10, arrow = NULL, arrow.fill = NULL,
                        direction = "hv", flipped_aes = FALSE) {
    curve <- ggplot2::GeomStep$draw_panel(
      data, panel_params, coord, lineend = lineend, linejoin = linejoin,
      linemitre = linemitre, arrow = arrow, arrow.fill = arrow.fill,
      direction = direction, flipped_aes = flipped_aes
    )
    # ggplot has already transformed the log10 x scale at this stage.
    cap <- coord$transform(data.frame(x = log10(1e6), y = 0), panel_params)$x[1]
    if (cap <= 0) return(grid::nullGrob())
    if (cap >= 1) return(curve)
    grid::grobTree(curve, vp = grid::viewport(
      x = 0, width = cap, just = "left", xscale = c(0, cap), clip = "on"
    ))
  }
)
geom_convergence_step <- function(...) {
  layer <- ggplot2::geom_step(...)
  layer$geom <- GeomConvergenceStep
  layer
}

# ggplot2 builds a single geom_step() path with approximately twice as
# many vertices as observations. Illustrator truncates imported PDF paths
# that exceed about 32,000 vertices. Split long curves into independently
# editable paths, repeating each preceding endpoint to avoid visual gaps.
# This changes ONLY the graphics, never the estimates or convergence results.
chunk_step_path <- function(df, chunk_rows = 3000L) {
  if (chunk_rows < 2L) stop("chunk_rows must be at least 2.")
  n <- nrow(df)
  if (n == 0L) {
    df$path_chunk <- integer(0)
    return(df)
  }
  if (n == 1L) {
    df$path_chunk <- 1L
    return(df)
  }
  starts <- seq.int(1L, n - 1L, by = chunk_rows - 1L)
  pieces <- lapply(seq_along(starts), function(k) {
    first <- starts[k]
    last <- min(n, first + chunk_rows - 1L)
    part <- df[first:last, , drop = FALSE]
    part$path_chunk <- as.integer(k)
    part
  })
  data.table::rbindlist(pieces, use.names = TRUE)
}

plot_convergence <- function(target,
                             master_dt = NULL,
                             width = 0.1,
                             panel_label = NULL,
                             merged_dir = ".",
                             profile = c("stacked", "quad", "single"),
                             ml_file = NULL,
                             annotation_y = NULL,
                             font_family = FIGURE_STYLE$font_family,
                             w_file = "plot_inputs/serial_interval_weights.csv",
                             analytic_prob = NULL,
                             prior_min = 0,
                             prior_max = 10,
                             annotation_side = list(),
                             max_simulations = Inf) {
  
  profile <- match.arg(profile)
  target <- as.integer(target)
  if (!length(target) || anyNA(target) || any(target < 0)) {
    stop("target must be a non-empty vector of non-negative incidence counts.")
  }
  if (!is.finite(width) || width <= 0 || width > 1) {
    stop("width must be in (0, 1].")
  }
  if (!length(analytic_prob)) analytic_prob <- NULL
  
  col_names <- paste0("I", seq_along(target))
  
  if (is.null(ml_file)) {
    ml_file <- file.path(
      merged_dir,
      sprintf("ml_pmo_by_training_size_%d_weeks.csv", length(target))
    )
  }
  if (!file.exists(ml_file)) {
    stop("Cannot find ML predictions: ", ml_file,
         "\nPass ml_file = 'path/to/your/file.csv' if named differently.")
  }
  ml_data <- fread(ml_file)
  needed <- c(col_names, "n_train", "pmo_ml")
  missing <- setdiff(needed, names(ml_data))
  if (length(missing)) {
    stop("Missing ML CSV columns: ", paste(missing, collapse = ", "))
  }
  for (j in seq_along(target)) {
    ml_data <- ml_data[get(col_names[j]) == target[j]]
  }
  if (!nrow(ml_data)) {
    stop("Incidence sequence ", sequence_string(target),
         " was not found in ", ml_file)
  }
  ml_df <- ml_data[, .(sims = as.numeric(n_train),
                       pmo = as.numeric(pmo_ml))]
  setorder(ml_df, sims)
  if (anyNA(ml_df$sims) || anyNA(ml_df$pmo) ||
      any(ml_df$sims < 1) || any(ml_df$pmo < 0 | ml_df$pmo > 1)) {
    stop("Invalid n_train or pmo_ml values in the ML file.")
  }
  if (anyDuplicated(ml_df$sims)) {
    stop("Multiple ML estimates found at the same n_train. ",
         "Filter to one classifier/seed before plotting.")
  }
  # Figure 4 assesses both methods over the same range of simulation counts.
  if (length(max_simulations) != 1L || !is.numeric(max_simulations) ||
      is.na(max_simulations) || max_simulations < 1 ||
      max_simulations != floor(max_simulations)) {
    stop("max_simulations must be a positive integer or Inf.")
  }
  if (is.finite(max_simulations)) {
    ml_df <- ml_df[sims <= max_simulations]
    if (!nrow(ml_df)) stop("No saved ML estimates within the simulation limit.")
  }
  if (is.null(master_dt)) {
    tm_curve <- read_tm_convergence(tm_convergence_file(merged_dir, target), max_simulations)
  } else {
    tm_curve <- tm_convergence_from_simulations(master_dt, target, max_simulations)
  }
  tm_df <- tm_curve[, .(sims = as.numeric(n_train), pmo = pmo_tm, match_index = n_matches)]
  last_n <- tail(tm_df$sims, 1L)
  if (is.null(analytic_prob)) {
    w <- if (tolower(tools::file_ext(w_file)) == "rds") {
      readRDS(w_file)  # Explicit legacy w_file argument.
    } else {
      read.csv(w_file)$original
    }
    analytic_prob <- compute_analytic_outbreak_prob(
      I = target, w = w, prior = prior_R(prior_min, prior_max)
    )
  }
  if (length(analytic_prob) != 1 || !is.finite(analytic_prob) ||
      analytic_prob < 0 || analytic_prob > 1) {
    stop("analytic_prob must be one probability in [0, 1].")
  }
  lower_bound <- max(0, analytic_prob - width / 2)
  upper_bound <- min(1, analytic_prob + width / 2)
  
  critical_n_ml <- get_convergence_n(ml_df, lower_bound, upper_bound)
  critical_n_tm <- get_convergence_n(tm_df, lower_bound, upper_bound)
  matches_required_tm <- if (!is.na(critical_n_tm)) {
    tm_df$match_index[which(tm_df$sims == critical_n_tm)[1]]
  } else NA_integer_
  
  # For a very low analytic PMO, put labels above the trajectories
  # Overrides can be specified per plot.
  narrow_panel <- PMO_PROFILES[[profile]]$width < 90 / 25.4
  if (is.null(annotation_y)) {
    annotation_y <- if (analytic_prob < 0.35) {
      if (narrow_panel) c(ML = 0.72, TM = 0.40) else c(ML = 0.67, TM = 0.42)
    } else {
      if (narrow_panel) c(ML = 0.58, TM = 0.23) else c(ML = 0.52, TM = 0.27)
    }
  }
  if (!all(c("ML", "TM") %in% names(annotation_y))) {
    stop("annotation_y must be a named vector, e.g. c(ML=0.46, TM=0.32).")
  }
  # Wrap long labels in narrower panels so ordinary scale padding is enough.
  annotation_label <- function(label) {
    if (!narrow_panel) return(label)
    lines <- strsplit(label, "\n", fixed = TRUE)[[1]]
    paste(unlist(lapply(lines, strwrap, width = 16)), collapse = "\n")
  }
  
  # Draw each step curve as several short PDF paths. The overlapped
  # endpoints make the segments visually continuous in Illustrator.
  # Limit displayed ML values only; retain the full ml_df for convergence statistics.
  ml_draw <- chunk_step_path(ml_df[sims <= 1e6])
  tm_end <- min(last_n, 1e6)
  tm_plot <- tm_df[sims <= tm_end]
  if (nrow(tm_plot) && tail(tm_plot$sims, 1) < tm_end) {
    endpoint <- copy(tail(tm_plot, 1))
    endpoint$sims <- tm_end
    tm_plot <- rbind(tm_plot, endpoint)
  }
  tm_draw <- chunk_step_path(tm_plot)
  
  title <- NULL
  tag <- NULL
  if (!is.null(panel_label)) {
    label <- as.character(panel_label)
    if (nzchar(label)) {
      if (!grepl("^\\(", label)) label <- paste0("(", label, ")")
      title <- sequence_string(target)
      tag <- label
    }
  }
  
  p <- ggplot() +
    annotate("rect", xmin = 1e-3, xmax = 1e6,
             ymin = lower_bound, ymax = upper_bound,
             fill = PMO_COLOURS[["Analytic"]], alpha = 0.25) +
    annotate("segment", x = 1e-3, xend = 1e6,
             y = analytic_prob, yend = analytic_prob, linetype = "dashed",
             colour = PMO_COLOURS[["Analytic"]], linewidth = 0.75) +
    geom_convergence_step(data = tm_draw,
                          aes(x = sims, y = pmo, group = path_chunk),
                          colour = PMO_COLOURS[["TM"]],
                          linewidth = 0.8, alpha = 0.70, direction = "hv") +
    geom_convergence_step(data = ml_draw,
                          aes(x = sims, y = pmo, group = path_chunk),
                          colour = PMO_COLOURS[["ML"]],
                          linewidth = 0.8, alpha = 0.74, direction = "hv") +
    scale_x_log10(
      breaks = 10^c(0, 2, 4, 6),
      labels = format_pmo_n,
      minor_breaks = NULL
    ) +
    scale_y_continuous(
      limits = c(0, 1.05),
      breaks = seq(0, 1, 0.25),
      labels = c("0", "0.25", "0.5", "0.75", "1")
    ) +
    labs(title = title, tag = tag,
         x = expression("Training dataset size (" * italic(S) * ")"), y = "PMO") +
    coord_cartesian(xlim = c(1, 1e6), clip = "on") +
    theme_figure(font_family) +
    # Leave room for the final decimal tick label at the panel edge.
    theme(plot.margin = margin(5.5, 14, 5.5, 5.5, unit = "pt"))
  p <- inline_figure_title(p)
  
  # Coloured dashed vertical convergence thresholds
  if (!is.na(critical_n_tm)) {
    p <- p + geom_vline(xintercept = critical_n_tm,
                        linetype = "44", colour = PMO_COLOURS[["TM"]],
                        linewidth = 0.68)
  }
  if (!is.na(critical_n_ml)) {
    p <- p + geom_vline(xintercept = critical_n_ml,
                        linetype = "48", colour = PMO_COLOURS[["ML"]],
                        linewidth = 0.68)
  }
  
  if (!is.na(critical_n_ml)) {
    a <- annotation_position(critical_n_ml, side = annotation_side[["ML"]])
    p <- p + annotate(
      "text", x = a$x, y = annotation_y[["ML"]], hjust = a$hjust,
      label = sprintf('italic(S) == "%s"', format_pmo_n(critical_n_ml)), parse = TRUE,
      colour = PMO_COLOURS[["ML"]],
      family = font_family,
      size = pt_to_mm(FIGURE_STYLE$annotation_pt), lineheight = 0.9
    )
  }
  if (!is.na(critical_n_tm)) {
    a <- annotation_position(critical_n_tm, side = annotation_side[["TM"]])
    p <- p + annotate(
      "text", x = a$x, y = annotation_y[["TM"]], hjust = a$hjust,
      label = sprintf('italic(S) == "%s"', format_pmo_n(critical_n_tm)),
      parse = TRUE, vjust = 0,
      colour = PMO_COLOURS[["TM"]],
      family = font_family,
      size = pt_to_mm(FIGURE_STYLE$annotation_pt), lineheight = 0.9
    ) + annotate(
      "text", x = a$x, y = annotation_y[["TM"]], hjust = a$hjust, vjust = 1,
      label = annotation_label(paste(
        format_pmo_n(matches_required_tm),
        if (matches_required_tm == 1) "match" else "matches"
      )),
      colour = PMO_COLOURS[["TM"]], family = font_family,
      size = pt_to_mm(FIGURE_STYLE$annotation_pt), lineheight = 0.9
    )
  }
  
  cat("\nSequence:", sequence_string(target), "\n")
  cat("Analytic PMO:", sprintf("%.5f", analytic_prob), "\n")
  cat("ML converged at:", critical_n_ml, "simulations\n")
  cat("TM converged at:", critical_n_tm, "simulations\n")
  cat("TM matches required:", matches_required_tm, "\n\n")
  
  # Also retain computed values for checking between re-runs.
  attr(p, "convergence_summary") <- list(
    target = target,
    analytic_pmo = analytic_prob,
    tolerance = c(lower_bound, upper_bound),
    ml_n = critical_n_ml,
    tm_n = critical_n_tm,
    tm_matches = matches_required_tm
  )
  p
}
