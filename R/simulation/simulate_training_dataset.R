# From the project root:
# source("R/simulation/simulate_training_dataset.R")
# simulate_training_dataset("pois_2")

library(data.table)
source("R/simulation/simulation_configs.R", local = TRUE)

# Simulate one renewal-Poisson trajectory through extinction or the threshold.
simulate_outbreak <- function(R, w, I1, threshold = 100, max_time = 1000, store_until = 3) {
  incidence <- integer(store_until)
  incidence[1L] <- I1
  cases <- I1
  week <- 1L
  zero_weeks <- 0L
  lag_length <- length(w)
  reason <- "time_limit"
  if (I1 == 0) reason <- "extinct"
  if (cases >= threshold && store_until == 1L) reason <- "reached_max"

  while (reason == "time_limit" && week < max_time) {
    week <- week + 1L
    infectiousness <- 0
    for (lag in seq_len(min(week - 1L, lag_length))) {
      infectiousness <- infectiousness + w[lag] * incidence[week - lag]
    }
    new_cases <- rpois(1L, R * infectiousness)
    incidence[week] <- new_cases
    cases <- cases + new_cases
    zero_weeks <- if (new_cases == 0L) zero_weeks + 1L else 0L

    if (zero_weeks >= lag_length) {
      reason <- "extinct"
    } else if (cases >= threshold && week >= store_until) {
      # Complete the observation window even if the threshold was reached earlier.
      reason <- "reached_max"
    }
  }

  outcome <- if (reason == "time_limit") {
    "undetermined"
  } else if (cases >= threshold) {
    "major_outbreak"
  } else {
    "extinction"
  }
  list(I_early = incidence[seq_len(store_until)], outcome = outcome,
       size_at_stop = cases, stop_reason = reason, weeks = week)
}

# Poisson draw
pois_prior <- function(lambda) {
  x <- 0
  while (x == 0) {
    x <- rpois(1, lambda)
  }
  x
}

# Check the settings shared by all simulation datasets before drawing any outbreaks.
validate_simulation_settings <- function(n, w, threshold, store_until, max_time) {
  is_positive_integer <- function(x) {
    is.numeric(x) && length(x) == 1L && is.finite(x) && x >= 1 && x == floor(x)
  }

  stopifnot(
    is_positive_integer(n),
    is.numeric(w), length(w) > 0L, all(is.finite(w)), all(w >= 0),
    abs(sum(w) - 1) < 1e-8,
    is_positive_integer(threshold),
    is_positive_integer(store_until),
    is_positive_integer(max_time), max_time >= store_until
  )
}

# Generate one dataset using the corresponding entry in simulation_configs.R.
simulate_training_dataset <- function(dataset, output_dir = "data") {
  cfg <- simulation_configs[[dataset]]
  if (is.null(cfg)) stop("Unknown dataset: ", dataset)
  w <- read.csv("plot_inputs/serial_interval_weights.csv")[[cfg$weights]]

  threshold_sensitivity <- dataset == "outbreak_thresholds"
  threshold <- if (threshold_sensitivity) max(cfg$thresholds) else cfg$thresholds
  validate_simulation_settings(cfg$n, w, threshold, cfg$store_until, cfg$max_time)

  set.seed(cfg$seed, kind = "Mersenne-Twister", normal.kind = "Inversion",
           sample.kind = "Rejection")
  if (threshold_sensitivity) rng_start <- .Random.seed
  R_vals <- cfg$draw_R0(cfg$n)
  stopifnot(length(R_vals) == cfg$n)
  if (cfg$reseed_before_outbreaks) set.seed(cfg$seed)

  if (threshold_sensitivity) {
    totals <- numeric(cfg$n)
    reasons <- character(cfg$n)
    weeks <- integer(cfg$n)
  } else {
    outcomes <- character(cfg$n)
  }
  I_mat <- matrix(if (threshold_sensitivity) 0 else 0L,
                  nrow = cfg$n, ncol = cfg$store_until)
  for (i in seq_len(cfg$n)) {
    I1_i <- if (is.null(cfg$lambda_I1)) 1L else pois_prior(cfg$lambda_I1)
    sim <- simulate_outbreak(R_vals[i], w, I1_i, threshold = threshold,
                             max_time = cfg$max_time, store_until = cfg$store_until)
    I_mat[i, ] <- sim$I_early
    if (threshold_sensitivity) {
      # The same trajectory supplies the outcome at every smaller threshold.
      totals[i] <- sim$size_at_stop
      reasons[i] <- sim$stop_reason
      weeks[i] <- sim$weeks
    } else {
      outcomes[i] <- sim$outcome
    }
    if (i %% 100000L == 0L) message("Simulated ", i, " / ", cfg$n)
  }

  dt <- as.data.table(I_mat)
  setnames(dt, paste0("I", seq_len(cfg$store_until)))
  if (threshold_sensitivity) {
    dt[, `:=`(trajectory_id = seq_len(.N), R = R_vals, size_at_stop = totals,
             stop_reason = reasons, weeks = weeks)]
    setattr(dt, "simulation_metadata", list(
      n = cfg$n, seed = cfg$seed, max_threshold = threshold, I1 = 1,
      store_until = cfg$store_until, max_time = cfg$max_time, R_prior = "Uniform(0,10)",
      w = w, rng_kind = RNGkind(), rng_start = rng_start, rng_end = .Random.seed,
      session_info = sessionInfo()
    ))
  } else {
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
