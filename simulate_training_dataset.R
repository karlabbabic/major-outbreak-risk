# From the project root:
# source("simulate_training_dataset.R")
# simulate_training_dataset("pois_2")

library(data.table)
source("simulation_configs.R", local = TRUE)

# Renewal–Poisson simulation function
sim_check <- function(R, w, I1, threshold = 100, max_time = 1000, store_until = 3) {
  I <- integer(max_time)
  I[1] <- I1
  
  I_store <- integer(store_until)
  I_store[1] <- I1
  
  zero_run <- 0
  serial_len <- length(w)
  cum_cases <- I1
  
  threshold_reached <- (cum_cases >= threshold)
  
  if (threshold_reached && store_until == 1) {
    return(list(I_early = I_store, outcome = "major_outbreak"))
  }
  
  for (t in 2:max_time) {
    lambda_t <- 0
    max_s <- min(t - 1, serial_len)
    
    for (s in 1:max_s) {
      lambda_t <- lambda_t + w[s] * I[t - s]
    }
    
    I[t] <- rpois(1, R * lambda_t)
    cum_cases <- cum_cases + I[t]
    
    if (t <= store_until) {
      I_store[t] <- I[t]
    }
    
    if (I[t] == 0L) {
      zero_run <- zero_run + 1
    } else {
      zero_run <- 0
    }
    
    if (cum_cases >= threshold) {
      threshold_reached <- TRUE
    }
    
    if (zero_run >= serial_len) {
      return(list(I_early = I_store, outcome = if (threshold_reached)
        "major_outbreak" else "extinction"))
    }
    
    if (threshold_reached && t >= store_until) {
      return(list(I_early = I_store, outcome = "major_outbreak"))
    }
  }
  # safety
  list(I_early = I_store, outcome = "undetermined")
}

# Poisson draw
pois_prior <- function(lambda) {
  x <- 0
  while (x == 0) {
    x <- rpois(1, lambda)
  }
  x
}

# Generate one dataset using the corresponding entry in simulation_configs.R.
simulate_training_dataset <- function(dataset, output_dir = "data") {
  cfg <- simulation_configs[[dataset]]
  if (is.null(cfg)) stop("Unknown dataset: ", dataset)
  w <- if (cfg$weights == "original") {
    readRDS("data/serial_interval_weights.rds")
  } else {
    read.csv("data/serial_interval_weights.csv")[[cfg$weights]]
  }
  stopifnot(length(w) > 0L, all(is.finite(w)), abs(sum(w) - 1) < 1e-8)

  if (dataset == "shared_thresholds") {
    # This simulator records the cumulative count needed to label every threshold.
    source("sensitivity_analyses/threshold/shared_threshold_functions.R", local = TRUE)
    dt <- simulate_shared_dataset(cfg$n, w, max_threshold = max(cfg$thresholds),
                                 seed = cfg$seed, store_until = cfg$store_until,
                                 max_time = cfg$max_time)
  } else {
    set.seed(cfg$seed, kind = "Mersenne-Twister", normal.kind = "Inversion",
             sample.kind = "Rejection")
    R_vals <- cfg$draw_R0(cfg$n)
    stopifnot(length(R_vals) == cfg$n)
    if (cfg$reseed_before_outbreaks) set.seed(cfg$seed)

    I_mat <- matrix(0L, nrow = cfg$n, ncol = cfg$store_until)
    outcomes <- character(cfg$n)
    for (i in seq_len(cfg$n)) {
      I1_i <- if (is.null(cfg$lambda_I1)) 1L else pois_prior(cfg$lambda_I1)
      sim <- sim_check(R_vals[i], w, I1_i, threshold = cfg$thresholds,
                       max_time = cfg$max_time, store_until = cfg$store_until)
      I_mat[i, ] <- sim$I_early
      outcomes[i] <- sim$outcome
      if (i %% 100000L == 0L) message("Simulated ", i, " / ", cfg$n)
    }

    dt <- as.data.table(I_mat)
    setnames(dt, paste0("I", seq_len(cfg$store_until)))
    if (dataset == "fixed_R0") {
      dt[, R_true := R_vals]
      dt[, sim_id := seq_len(.N), by = R_true]
      setcolorder(dt, c(paste0("I", seq_len(cfg$store_until)), "sim_id", "R_true"))
    } else {
      if (dataset == "temporal" || !is.null(cfg$lambda_I1)) dt[, I1_draw := I1]
      dt[, R := R_vals]
    }
    dt[, outcome := outcomes]
    dt[, outcome_bin := match(outcome, c("extinction", "major_outbreak")) - 1L]
    if (dataset != "fixed_R0") dt[, outcome_bin := factor(outcome_bin, levels = 0:1)]
    if (!is.null(cfg$lambda_I1)) {
      setattr(dt, "simulation_metadata", list(
        n = cfg$n, lambda_I1 = cfg$lambda_I1, R0_prior = "Uniform(0,10)",
        seed_R0 = cfg$seed, seed_trajectories = cfg$seed, rng_kind = RNGkind(),
        weights = w, threshold = cfg$thresholds, store_until = cfg$store_until,
        max_time = cfg$max_time))
    }
  }

  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  path <- file.path(output_dir, cfg$file)
  tmp <- tempfile(tmpdir = output_dir)
  on.exit(unlink(tmp), add = TRUE)
  saveRDS(dt, tmp)
  if (!file.rename(tmp, path)) stop("Could not save ", path)
  message("Saved ", path)
  invisible(path)
}
