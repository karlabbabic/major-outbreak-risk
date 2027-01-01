# From the project root, run Rscript R/analysis/calculate_threshold_pmo.R, or source this
# file in RStudio and call calculate_threshold_pmo() with the simulation RDS.
library(data.table)

calculate_threshold_pmo <- function(
    input_file = "data/outbreak_thresholds.rds",
    output_file = "plot_inputs/outbreak_thresholds/tm_pmo_by_threshold_2mil.csv") {
  outbreaks <- readRDS(input_file)
  info <- attr(outbreaks, "simulation_metadata")
  weights <- read.csv("plot_inputs/serial_interval_weights.csv")$original
  thresholds <- c(50L, 100L, 200L, 500L)
  if (!isTRUE(info$n == 2000000L) || nrow(outbreaks) != info$n ||
      !isTRUE(info$seed == 123L) || !isTRUE(info$max_threshold == max(thresholds)) ||
      !isTRUE(info$I1 == 1L) || !isTRUE(info$store_until == 3L) ||
      !identical(info$R_prior, "Uniform(0,10)") || !identical(info$w, weights)) {
    stop("The simulation dataset does not match the S5 settings.")
  }

  setDT(outbreaks)
  # A trajectory below 500 has a known final size only if it went extinct.
  if (anyNA(outbreaks$size_at_stop) || anyNA(outbreaks$stop_reason) ||
      any(outbreaks$size_at_stop < max(thresholds) & outbreaks$stop_reason != "extinct")) {
    stop("Some trajectories have unresolved outcomes at 500 cases.")
  }

  # Sequence order matches the published bars from left to right.
  sequences <- data.table(
    I1 = 1L,
    I2 = c(2L, 0L, 2L, 4L, 3L, 2L, 0L, 3L),
    I3 = c(0L, 0L, 1L, 3L, 1L, 3L, 1L, 2L)
  )
  matched <- outbreaks[sequences, on = .(I1, I2, I3), .(I1, I2, I3, size_at_stop)]
  if (anyNA(matched$size_at_stop)) {
    stop("At least one plotted incidence sequence has no matching simulations.")
  }

  # The denominator for a sequence is the same at every threshold.
  results <- rbindlist(lapply(thresholds, function(k) {
    matched[, .(threshold = k, pmo_tm = mean(size_at_stop >= k), matches = .N),
            by = .(I1, I2, I3)]
  }))
  setcolorder(results, c("threshold", "I1", "I2", "I3", "pmo_tm", "matches"))
  dir.create(dirname(output_file), recursive = TRUE, showWarnings = FALSE)
  fwrite(results, output_file)
  invisible(results)
}

if (sys.nframe() == 0L) {
  calculate_threshold_pmo()
}
