# All four thresholds use the same two million simulated outbreaks (simulation seed 123).
source("R/plotting/plot_threshold_comparison.R")

w <- read.csv("plot_inputs/serial_interval_weights.csv")$original
tm_file <- "plot_inputs/outbreak_thresholds/tm_pmo_by_threshold_2mil.csv"
results <- fread(tm_file)
thresholds <- c(50L, 100L, 200L, 500L)
Ys <- list(c(1, 2, 0), c(1, 0, 0), c(1, 2, 1), c(1, 4, 3),
           c(1, 3, 1), c(1, 2, 3), c(1, 0, 1), c(1, 3, 2))

# Each observed sequence has one analytic reference for all four thresholds.
reference <- as.data.table(do.call(rbind, Ys))
setnames(reference, c("I1", "I2", "I3"))
labels <- vapply(Ys, function(y) paste0("{", paste(y, collapse = ","), "}"), "")
reference[, Sequence := factor(labels, levels = labels)]
reference[, Analytic := vapply(Ys, compute_analytic_outbreak_prob, numeric(1),
                               w = w, prior = prior_R(0, 10))]

keys <- c("I1", "I2", "I3")
stopifnot(!anyDuplicated(results, by = c(keys, "threshold")),
          all(results$threshold %in% thresholds))
results <- merge(reference, results, by = keys)
stopifnot(nrow(results) == length(Ys) * length(thresholds),
          all(is.finite(results$pmo_tm)), all(results$pmo_tm >= 0 & results$pmo_tm <= 1))
setnames(results, "pmo_tm", "TM")
results[, Threshold := factor(threshold, levels = thresholds)]
setorder(results, Sequence, Threshold)

width_mm <- 140
height_mm <- 72
figure <- plot_threshold_summary(results, include_analytic = TRUE, tag = NULL)
if (interactive()) print(figure)

out_dir <- "figures/threshold_comparison"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
save_figure(figure, file.path(out_dir, "threshold_comparison.pdf"),
            width = width_mm, height = height_mm)
fwrite(results, file.path(out_dir, "threshold_comparison_values.csv"))
