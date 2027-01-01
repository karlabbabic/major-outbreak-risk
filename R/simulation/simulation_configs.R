# Settings for the simulation datasets used in the manuscript.
# From the project root: source("R/simulation/simulation_configs.R")
# Inspect one configuration with simulation_configs$gamma_5_5.

# Gamma arguments in R are shape = (mean / SD)^2 and rate = mean / SD^2.
uniform_R0 <- function(n) runif(n, min = 0, max = 10)
gamma_5_5_R0 <- function(n) rgamma(n, shape = 1, rate = 0.2)  # mean 5, SD 5
gamma_2_1_R0 <- function(n) rgamma(n, shape = 4, rate = 2)    # mean 2, SD 1

# Most datasets use the baseline settings below. Each entry gives its
# filename and any settings that change. n is the total number of outbreaks.
# lambda_I1 = NULL fixes I1 at 1. A numeric lambda uses a zero-truncated
# Poisson draw at the start of each outbreak.
simulation_config <- function(file, n = 2000000L, seed = 123L, store_until = 3L,
                              draw_R0 = uniform_R0, weights = "original",
                              lambda_I1 = NULL, thresholds = 100L, max_time = 1000L,
                              reseed_before_outbreaks = TRUE) {
  list(file = file, n = n, seed = seed, store_until = store_until,
       draw_R0 = draw_R0, weights = weights, lambda_I1 = lambda_I1,
       thresholds = thresholds, max_time = max_time,
       reseed_before_outbreaks = reseed_before_outbreaks)
}

simulation_configs <- list(
  # Baseline and sequence-length convergence (Figures 3 and 4)
  baseline = simulation_config("training_data_baseline_seed_123.rds"),
  temporal = simulation_config("training_data_temporal_seed_123.rds",
                               store_until = 5L),
  
  # Independent datasets (Figure S1, in panel order)
  seed_3  = simulation_config("training_data_1mil_seed_3.rds",  n = 1000000L, seed = 3L),
  seed_12 = simulation_config("training_data_1mil_seed_12.rds", n = 1000000L, seed = 12L),
  seed_24 = simulation_config("training_data_1mil_seed_24.rds", n = 1000000L, seed = 24L),
  seed_6  = simulation_config("training_data_1mil_seed_6.rds",  n = 1000000L, seed = 6L),
  
  # Alternative R0 priors (Figure S2)
  gamma_5_5 = simulation_config("training_data_2mil_gamma_5_5.rds", draw_R0 = gamma_5_5_R0),
  gamma_2_1 = simulation_config("training_data_2mil_gamma_2_1.rds", draw_R0 = gamma_2_1_R0),
  
  # Alternative columns of plot_inputs/serial_interval_weights.csv (Figures S3 and S4)
  si_08 = simulation_config("training_data_2mil_si_08.rds", weights = "w_08"),
  si_12 = simulation_config("training_data_2mil_si_12.rds", weights = "w_12"),
  si_binned = simulation_config("training_data_2mil_si_binned.rds", weights = "direct_binning"),
  
  # Underreporting (Figures 5 and S8). Both buffers use the first 2M rows of each dataset.
  pois_1 = simulation_config("training_data_pois_1.rds",
                             lambda_I1 = 1),
  pois_2 = simulation_config("training_data_pois_2.rds",
                             lambda_I1 = 2),
  pois_3 = simulation_config("training_data_pois_3.rds",
                             lambda_I1 = 3),
  
  # Figure S5: draw all R0 values, continue the
  # same RNG stream and label each trajectory at all ten cumulative thresholds.
  # An active outbreak adds at least one case every 10 weeks, so 500 * 10 weeks suffices.
  outbreak_thresholds = simulation_config("outbreak_thresholds.rds",
                                        thresholds = seq(50L, 500L, by = 50L),
                                        max_time = 5000L, reseed_before_outbreaks = FALSE),
  
  # Fixed-R0 evaluation (Figure S6): 10,000 outbreaks per value, in this order.
  # Set the seed once and carry the RNG stream across all five groups.
  fixed_R0 = simulation_config("fixed_R0.rds", n = 50000L, store_until = 6L,
                               draw_R0 = function(n) rep(c(0.8, 1.2, 1.5, 2, 3), each = n / 5L),
                               reseed_before_outbreaks = FALSE)
)
