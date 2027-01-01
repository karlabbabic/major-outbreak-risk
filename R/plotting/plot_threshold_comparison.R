library(data.table)
library(ggplot2)
source("R/analysis/compute_analytic_pmo.R")

METHOD_COLOURS <- c(ML = "#538F40", TM = "#45499D", "Analytic reference" = "#EC4D53")
THRESHOLD_COLOURS <- c("50" = "#bd7eb0", "100" = "#1693D2",
                       "200" = "#ffaa00", "500" = "#269a4f")
source("R/plotting/figure_style.R")

theme_threshold_figure <- function() theme_figure()

build_threshold_results <- function(Ys, scenarios, w, prior = prior_R(0, 10),
                                    results_root = "results/thresholds") {
  stopifnot(length(Ys) > 0, all(lengths(Ys) == 3L),
            all(is.finite(unlist(Ys))), all(unlist(Ys) >= 0),
            all(unlist(Ys) == floor(unlist(Ys))),
            length(w) >= 2, all(is.finite(w)), all(w >= 0), abs(sum(w) - 1) < 1e-6,
            nrow(scenarios) > 0, !anyDuplicated(scenarios$threshold),
            all(is.finite(scenarios$threshold)), all(scenarios$threshold > 0),
            all(scenarios$threshold == floor(scenarios$threshold)))
  cols <- c("I1", "I2", "I3")
  selected <- as.data.table(do.call(rbind, Ys))
  setnames(selected, cols)
  seq_labels <- vapply(Ys, function(y) paste0("{", paste(y, collapse = ","), "}"), "")
  stopifnot(!anyDuplicated(seq_labels))
  selected[, Sequence := factor(seq_labels, levels = seq_labels)]
  selected[, Analytic := vapply(Ys, function(y) {
    compute_analytic_outbreak_prob(I = y, w = w, prior = prior)
  }, numeric(1))]

  results <- rbindlist(lapply(seq_len(nrow(scenarios)), function(i) {
    folder <- file.path(results_root, scenarios$folder[i])
    ml <- fread(file.path(folder, "ml_pmo_3_weeks.csv"))
    tm <- fread(file.path(folder, "tm_pmo_3_weeks.csv"))
    stopifnot(!anyDuplicated(ml[, ..cols]), !anyDuplicated(tm[, ..cols]))
    setnames(ml, "pmo_ml", "ML")
    setnames(tm, "pmo_tm", "TM")
    result <- merge(selected, ml[, c(cols, "ML"), with = FALSE],
                     by = cols, all.x = TRUE, sort = FALSE)
    result <- merge(result, tm[, c(cols, "TM"), with = FALSE],
                     by = cols, all.x = TRUE, sort = FALSE)
    result[, threshold := scenarios$threshold[i]]
    result
  }))
  if (anyNA(results[, .(ML, TM)])) stop("Missing ML/TM estimates for selected sequences.")
  probs <- unlist(results[, .(ML, TM, Analytic)], use.names = FALSE)
  stopifnot(all(is.finite(probs)), all(probs >= 0 & probs <= 1))
  results[, Threshold := factor(threshold, levels = scenarios$threshold)]
  setorder(results, Sequence, Threshold)
  results
}

plot_threshold_curve <- function(results, target = c(1, 2, 0), include_analytic = TRUE) {
  label <- paste0("{", paste(target, collapse = ","), "}")
  df <- results[as.character(Sequence) == label]
  if (!nrow(df)) stop("Target sequence is not in the results.")
  p <- ggplot(df, aes(x = threshold))
  if (include_analytic) {
    p <- p + geom_segment(x = min(df$threshold), xend = max(df$threshold),
                          y = df$Analytic[1L], yend = df$Analytic[1L],
                          data = df[1L], inherit.aes = FALSE, colour = METHOD_COLOURS[["Analytic reference"]],
                          linetype = "dashed", linewidth = 0.6)
  }
  p <- p +
    geom_line(aes(y = TM), colour = METHOD_COLOURS[["TM"]], linewidth = 0.65) +
    geom_point(aes(y = ML), colour = METHOD_COLOURS[["ML"]], size = 1.65, stroke = 0.2) +
    scale_x_continuous(breaks = seq(50, 500, by = 50), limits = c(50, 500)) +
    scale_y_continuous(breaks = scales::breaks_pretty(n = 3),
                       labels = function(x) formatC(x, format = "fg", digits = 3),
                       limits = c(0.5, 1)) +
    labs(title = label, tag = "(a)",
         x = "Outbreak threshold (cumulative cases)", y = "PMO") +
    theme_threshold_figure()
  inline_figure_title(p)
}


plot_threshold_summary <- function(results, include_analytic = TRUE, tag = "(b)") {
  df <- copy(results)
  df[, Threshold := droplevels(Threshold)]
  n <- nlevels(df$Threshold)
  offsets <- (seq_len(n) - (n + 1) / 2) * 0.72 / n
  df[, x_bar := as.numeric(Sequence) + offsets[as.integer(Threshold)]]
  reference <- unique(df[, .(Sequence, Analytic)])
  reference[, x := as.numeric(Sequence)]
  p <- ggplot(df, aes(x_bar, TM, fill = Threshold)) +
    geom_col(width = 0.64 / n, alpha = 0.7)
  if (include_analytic) {
    p <- p + geom_segment(data = reference,
                          aes(x = x - 0.48, xend = x + 0.48, y = Analytic, yend = Analytic),
                          inherit.aes = FALSE, colour = METHOD_COLOURS[["Analytic reference"]],
                          linetype = "32", linewidth = 0.45)
  }
  p <- p +
    scale_fill_manual(name = "Outbreak\nthreshold", values = THRESHOLD_COLOURS,
                        breaks = levels(df$Threshold)) +
    scale_x_continuous(breaks = seq_len(nlevels(df$Sequence)),
                         labels = levels(df$Sequence), limits = c(0.5, nlevels(df$Sequence) + 0.5)) +
    scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.25),
                         labels = c("0", "0.25", "0.5", "0.75", "1")) +
    labs(tag = tag,
         x = "Observed incidence", y = "PMO") +
    theme_threshold_figure() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
    guides(fill = guide_legend(ncol = 1))
  inline_figure_title(p)
}

