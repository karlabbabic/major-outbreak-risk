## Serial interval discretisation (based on Ogi-Gittins et al)
library(data.table)

# Parameters of the gamma dist (WHO Ebola Response Team)
mean_si <- 15.3/7
sd_si <- 9.3/7

# Convert mean and sd to shape and rate of gamma
shape_si <- (mean_si / sd_si)^2
rate_si <- mean_si / (sd_si^2)

# Triangular discretisation with the remaining probability assigned to week 1.
k_max <- 10L
compute_weights <- function(mean_weeks) {
  shape <- (mean_weeks / sd_si)^2
  rate <- mean_weeks / sd_si^2
  wk <- vapply(2:k_max, function(k) {
    integrate(function(u) (1 - abs(u - k)) * dgamma(u, shape, rate),
              lower = k - 1, upper = k + 1)$value
  }, numeric(1))
  c(1 - sum(wk), wk)
}
w <- compute_weights(mean_si)

# Alternative: direct weekly binning
compute_wk_binned <- function(k) {
  pgamma(k + 0.5, shape = shape_si, rate = rate_si) -
    pgamma(k - 0.5, shape = shape_si, rate = rate_si)
}

wk_binned <- sapply(2:k_max, compute_wk_binned)

# Same normalisation convention as original method
w_binned <- c(1 - sum(wk_binned), wk_binned)

# Retain the exact baseline doubles used in the archived simulations.
weights <- data.table(
  week = seq_len(k_max), w_08 = compute_weights(0.8 * mean_si),
  original = sprintf("%.17g", w), w_12 = compute_weights(1.2 * mean_si),
  direct_binning = w_binned
)
dir.create("plot_inputs", showWarnings = FALSE)
fwrite(weights, "plot_inputs/serial_interval_weights.csv", quote = FALSE)
