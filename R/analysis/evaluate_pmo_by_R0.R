# Called by local_scripts/refresh_analytic_caches.R; uses the corrected shared analytic helper.
library(data.table)

input_file <- "data/fixed_R0.rds"
output_dir <- "data"

T_vals <- 1:6

source("R/analysis/compute_analytic_pmo.R")

prior <- prior_R(L = 0, U = 10)

w <- read.csv(
  "plot_inputs/serial_interval_weights.csv"
)$original

w <- as.numeric(w)

dt <- as.data.table(readRDS(input_file))

# Rename R column if necessary
if (!"R_true" %in% names(dt) && "R" %in% names(dt)) {
  setnames(dt, "R", "R_true")
}

# Simulation ID within each R0
if (!"sim_id" %in% names(dt)) {
  dt[, sim_id := seq_len(.N), by = R_true]
}

# Binary outbreak outcome
dt[, outcome_bin := as.integer(
  outcome == "major_outbreak"
)]

# Check for undetermined outcomes
if (any(!dt$outcome %in%
        c("major_outbreak", "extinction"))) {
  stop("Undetermined outcomes in simulated data.")
}

# Incidence columns
incidence_cols <- paste0("I", T_vals)

stopifnot(
  all(incidence_cols %in% names(dt)),
  length(w) >= max(T_vals) - 1
)

I_mat <- as.matrix(dt[, ..incidence_cols])

n <- nrow(dt)

cat("Number of simulated outbreaks:", n, "\n")

# 3. Calculate PMOs for T = 1,...,6

results_list <- vector("list", length(T_vals))

for (k in seq_along(T_vals)) {
  
  T <- T_vals[k]
  
  cat("\nCalculating PMO for T =", T, "\n")
  
  # First T weeks of incidence
  I_T <- I_mat[, 1:T, drop = FALSE]
  
  # Identify repeated incidence histories
  history_key <- do.call(
    paste,
    c(as.data.frame(I_T), sep = "_")
  )
  
  unique_keys <- unique(history_key)
  
  # Row corresponding to each unique history
  first_rows <- match(unique_keys, history_key)
  
  # Map every simulation to its unique history
  history_id <- match(history_key, unique_keys)
  
  cat(
    "Unique incidence histories:",
    length(unique_keys), "\n"
  )
  
  # 3a. Estimated PMO: Method 1

  # Same observed incidence gives the same estimated PMO regardless of true R0
  pmo_est_unique <- vapply(
    first_rows,
    function(i) {
      
      incidence <- as.numeric(I_T[i, ])
      
      compute_analytic_outbreak_prob(
        I = incidence,
        w = w,
        prior = prior
      )
      
    },
    numeric(1)
  )
  
  # Assign estimates to all simulations
  pmo_est <- pmo_est_unique[history_id]
  
  # 3b. Reference PMO using true R0

  pmo_true <- numeric(n)
  
  for (R0 in sort(unique(dt$R_true))) {
    
    idx <- which(dt$R_true == R0)
    
    # Unique incidence histories within this R0
    unique_ids <- unique(history_id[idx])
    
    pmo_true_unique <- vapply(
      unique_ids,
      function(j) {
        
        i <- first_rows[j]
        incidence <- as.numeric(I_T[i, ])
        
        compute_major_outbreak_prob(
          R = R0,
          I = incidence,
          w = w
        )
        
      },
      numeric(1)
    )
    
    pmo_true[idx] <- pmo_true_unique[
      match(history_id[idx], unique_ids)
    ]
  }
  
  # 3c. Check results
  if (any(!is.finite(pmo_est)) ||
      any(!is.finite(pmo_true))) {
    stop(paste("Invalid PMO values for T =", T))
  }
  
  if (any(pmo_est < -1e-8 | pmo_est > 1 + 1e-8) ||
      any(pmo_true < -1e-8 | pmo_true > 1 + 1e-8)) {
    stop(paste("PMO outside [0,1] for T =", T))
  }
  
  # 3d. Store results
  results_list[[k]] <- data.table(
    sim_id = dt$sim_id,
    R_true = dt$R_true,
    T = T,
    pmo_est = pmo_est,
    pmo_true = pmo_true,
    outcome_bin = dt$outcome_bin
  )
  
  cat("Completed T =", T, "\n")
}

# 4. Combine PMO results

results_dt <- rbindlist(results_list)

setorder(results_dt, R_true, sim_id, T)

# 5. Calculate performance measures

summary_dt <- results_dt[
  ,
  .(
    n = .N,
    
    mean_pmo = mean(pmo_est),
    
    mean_pmo_true = mean(pmo_true),
    
    brier_est = mean(
      (pmo_est - outcome_bin)^2
    ),
    
    brier_true = mean(
      (pmo_true - outcome_bin)^2
    )
  ),
  by = .(R_true, T)
]

setorder(summary_dt, R_true, T)

cat("\nSummary results:\n")
print(summary_dt)

# 6. Save results

dir.create(
  output_dir,
  showWarnings = FALSE,
  recursive = TRUE
)

saveRDS(
  results_dt,
  file.path(output_dir, "fixed_R0_pmo_results.rds")
)

saveRDS(
  summary_dt,
  file.path(output_dir, "fixed_R0_pmo_summary.rds")
)

dir.create("plot_inputs/fixed_r0", showWarnings = FALSE, recursive = TRUE)
fwrite(summary_dt, "plot_inputs/fixed_r0/pmo_summary.csv")

cat("\nPMO calculations completed.\n")