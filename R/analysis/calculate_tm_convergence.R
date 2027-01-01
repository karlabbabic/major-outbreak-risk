# Rebuild the published curves from the archived simulation datasets:
# Rscript R/analysis/calculate_tm_convergence.R
# In RStudio: source("R/analysis/calculate_tm_convergence.R"); export_tm_convergence()

tm_convergence_file <- function(directory, target) {
  file.path(directory, paste0("tm_convergence_", paste(target, collapse = "_"), ".csv"))
}

# Between exact matches, both the numerator and denominator stay constant.
tm_convergence_from_simulations <- function(master_dt, target, max_simulations = Inf) {
  incidence <- paste0("I", seq_along(target))
  missing_columns <- setdiff(c(incidence, "outcome_bin"), names(master_dt))
  if (length(missing_columns)) {
    stop("Missing simulation columns: ", paste(missing_columns, collapse = ", "))
  }
  last_n <- min(nrow(master_dt), max_simulations)
  rows <- seq_len(last_n)
  matched <- rep(TRUE, last_n)
  for (j in seq_along(target)) {
    observed <- master_dt[[incidence[j]]][rows]
    matched <- matched & !is.na(observed) & observed == target[j]
  }
  match_rows <- which(matched)
  if (!length(match_rows)) {
    stop("No exact TM matches for {", paste(target, collapse = ","), "}.")
  }
  outcomes <- master_dt$outcome_bin[match_rows]
  if (anyNA(outcomes)) stop("Missing outcome_bin among matched rows.")
  n_matches <- seq_along(match_rows)
  n_major <- cumsum(outcomes == 1)
  curve <- data.table::data.table(
    n_train = match_rows, n_matches = n_matches, n_major = n_major,
    pmo_tm = n_major / n_matches
  )
  # Carry the last estimate to the end without counting an extra match.
  if (tail(match_rows, 1L) < last_n) {
    endpoint <- data.table::copy(tail(curve, 1L))
    endpoint$n_train <- as.integer(last_n)
    curve <- rbind(curve, endpoint)
  }
  curve
}

export_tm_convergence <- function(data_dir = "data", project_dir = ".") {
  write_curves <- function(dataset, directory, targets) {
    simulations <- readRDS(file.path(data_dir, dataset))
    directory <- file.path(project_dir, directory)
    dir.create(directory, recursive = TRUE, showWarnings = FALSE)
    for (target in targets) {
      curve <- tm_convergence_from_simulations(simulations, target, 1000000L)
      path <- tm_convergence_file(directory, target)
      data.table::fwrite(curve, path)
      message("Saved ", path)
    }
  }

  write_curves("training_data_baseline_seed_123.rds", "plot_inputs/baseline",
               list(c(1, 2, 0), c(1, 0, 0)))
  write_curves("training_data_temporal_seed_123.rds",
               "plot_inputs/sequence_lengths",
               list(c(1, 1), c(1, 1, 0), c(1, 1, 0, 4), c(1, 1, 0, 4, 7)))
  for (seed in c(3L, 12L, 24L, 6L)) {
    write_curves(sprintf("training_data_1mil_seed_%d.rds", seed),
                 sprintf("plot_inputs/independent/seed_%d", seed), list(c(1, 2, 0)))
  }
  invisible(NULL)
}

if (sys.nframe() == 0L) export_tm_convergence()
