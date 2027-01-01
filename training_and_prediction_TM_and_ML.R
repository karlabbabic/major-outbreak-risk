# Full size ML and TM PMO estimates
# Saves the fitted model and PMO estimates so figures can be replotted without loading the forest
# Example dry run with the manuscript datasets:
# run_full_size_ML_TM(".", "results/full_size", dry_run = TRUE)

# Datasets for the nine full size models
full_size_models <- function(project_dir = ".") {
  model <- function(file, figures, underreporting = FALSE, simulation_seed = 123L) {
    list(
      master_file = file.path(project_dir, "data", file), weeks = 3L,
      figures = figures, underreporting = underreporting, simulation_seed = simulation_seed
    )
  }
  list(
    uniform_0_10_2mil = model(
      "training_data_baseline_seed_123.rds",
      "Figures 2, 3c, S2, S3 baseline and S4 baseline", simulation_seed = 123L
    ),
    gamma_2_1_2mil = model("training_data_2mil_gamma_2_1.rds", "Figure S2"),
    gamma_5_5_2mil = model("training_data_2mil_gamma_5_5.rds", "Figure S2"),
    uniform_0_10_si_08_2mil = model("training_data_2mil_si_08.rds", "Figure S3"),
    uniform_0_10_si_12_2mil = model("training_data_2mil_si_12.rds", "Figure S3"),
    uniform_0_10_si_direct_binning_2mil = model("training_data_2mil_si_binned.rds", "Figure S4"),
    underreporting_prior_1 = model(
      "training_data_pois_1.rds", "Figures 5a,b and S8a,b",
      underreporting = TRUE, simulation_seed = 123L
    ),
    underreporting_prior_2 = model(
      "training_data_pois_2.rds", "Figures 5c,d and S8c,d",
      underreporting = TRUE, simulation_seed = 123L
    ),
    underreporting_prior_3 = model(
      "training_data_pois_3.rds", "Figures 5e,f and S8e,f",
      underreporting = TRUE, simulation_seed = 123L
    )
  )
}

# Fit one forest per dataset and calculate TM estimates from the same rows
run_full_size_ML_TM <- function(
    project_dir, output_root, model_ids = NULL, models = full_size_models(project_dir),
    n_train = 2000000L, rf_seed = 123L, rf_num_trees = 1000L,
    rf_threads = as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", "1")),
    prediction_grids = list(), dry_run = FALSE) {
  model_ids <- validate_full_size_inputs(
    models, model_ids, prediction_grids, n_train, rf_seed, rf_num_trees, rf_threads, dry_run
  )
  n_train <- as.integer(n_train)
  predictors <- c("I1", "I2", "I3")
  plan <- plan_full_size_models(models, model_ids, prediction_grids, predictors, n_train, rf_seed)
  if (dry_run) {
    print(plan$table)
    return(invisible(plan$table))
  }
  check_full_size_output_dirs(output_root, model_ids)
  previous_threads <- data.table::setDTthreads(rf_threads)
  on.exit(data.table::setDTthreads(previous_threads), add = TRUE)

  settings <- list(
    probability = TRUE, mtry = length(predictors), num.trees = rf_num_trees,
    num.threads = rf_threads, min.node.size = 10L, sample.fraction = 1,
    replace = TRUE, splitrule = "gini"
  )
  seeds <- list()
  for (id in model_ids) {
    model_config <- models[[id]]
    grid <- plan$grids[[id]]
    forest_seed <- as.integer(plan$table[model_id == id, forest_seed])
    run_info <- full_size_run_info(
      id, model_config, grid, settings, n_train, rf_seed, forest_seed
    )
    message("Loading ", id, ": ", run_info$master_file)
    training <- read_full_size_rows(run_info$master_file, predictors, n_train)

    # Train random forest
    forest <- ranger::ranger(
      outcome_bin ~ I1 + I2 + I3, data = training, probability = settings$probability,
      mtry = settings$mtry, num.trees = settings$num.trees, num.threads = settings$num.threads,
      min.node.size = settings$min.node.size, sample.fraction = settings$sample.fraction,
      replace = settings$replace, splitrule = settings$splitrule, seed = forest_seed
    )
    forest$run_metadata <- run_info

    # TM uses every exact match to an observed incidence sequence.
    tm <- training[, .(n_seq = .N, major = sum(outcome_bin == "1")), by = predictors]
    tm[, pmo_tm := major / n_seq]
    data.table::setorderv(tm, predictors)

    # ML estimates the probability of a major outbreak (class 1) at each grid point.
    probabilities <- predict(forest, data = grid, num.threads = rf_threads, seed = forest_seed)$predictions
    if (!"1" %in% colnames(probabilities)) {
      stop("Positive class missing from predictions for ", id)
    }
    ml <- data.table::as.data.table(grid)
    ml[, pmo_ml := as.numeric(probabilities[, "1"])]
    if (any(!is.finite(ml$pmo_ml)) || any(ml$pmo_ml < 0 | ml$pmo_ml > 1 + 1e-12)) {
      stop("Invalid ML probabilities for ", id)
    }
    data.table::setorderv(ml, predictors)

    seeds[[id]] <- data.table::data.table(
      model_id = id, weeks = run_info$weeks, n_train = n_train,
      forest_seed = forest_seed, prediction_seed = forest_seed
    )
    save_full_size_results(file.path(output_root, id), forest, ml, tm, seeds[[id]])
    message(id, " n=", n_train, " seed=", forest_seed)
    rm(training, forest)
    invisible(gc())
  }
  invisible(data.table::rbindlist(seeds))
}

# Check analysis settings and plan prediction grids
validate_full_size_inputs <- function(
    models, model_ids, prediction_grids, n_train, rf_seed, rf_num_trees, rf_threads, dry_run) {
  for (package in c("data.table", "ranger")) {
    if (!requireNamespace(package, quietly = TRUE)) stop("Install package: ", package)
  }
  positive_integer <- function(x) {
    is.numeric(x) && length(x) == 1L && is.finite(x) && x >= 1 && x == floor(x)
  }
  if (!all(vapply(list(n_train, rf_seed, rf_num_trees, rf_threads), positive_integer, logical(1))) ||
      n_train > .Machine$integer.max) {
    stop("Supply positive integers for the training size, seed, tree count and thread count.")
  }
  if (!is.logical(dry_run) || length(dry_run) != 1L || is.na(dry_run)) {
    stop("dry_run must be TRUE or FALSE.")
  }
  if (is.null(model_ids)) model_ids <- names(models)
  if (!length(model_ids) || anyDuplicated(model_ids) || anyNA(model_ids) ||
      !all(model_ids %in% names(models)) || anyDuplicated(names(models))) {
    stop("Choose unique model_ids from names(models).")
  }
  if (any(!grepl("^[A-Za-z0-9_]+$", model_ids))) {
    stop("Model IDs must contain only letters, numbers and underscores.")
  }
  if (length(prediction_grids) && (is.null(names(prediction_grids)) ||
      anyDuplicated(names(prediction_grids)) || !all(names(prediction_grids) %in% names(models)))) {
    stop("prediction_grids must be named by model ID.")
  }
  model_ids
}

full_size_counts_valid <- function(histories) {
  valid_column <- function(x) is.numeric(x) && all(is.finite(x) & x >= 0 & x == floor(x))
  all(vapply(histories, valid_column, logical(1)))
}

plan_full_size_models <- function(models, model_ids, prediction_grids, predictors, n_train, rf_seed) {
  grids <- list()
  rows <- list()
  for (id in model_ids) {
    model <- models[[id]]
    if (length(model$weeks) != 1L || !isTRUE(model$weeks == length(predictors))) {
      stop("Full-size models require three weeks of incidence: ", id)
    }
    grid <- prediction_grids[[id]]
    if (is.null(grid)) {
      # The wider grid covers latent incidence sequences in the underreporting analysis.
      grid <- if (isTRUE(model$underreporting)) {
        expand.grid(I1 = 1:37, I2 = 0:38, I3 = 0:38)
      } else {
        expand.grid(I1 = 1:21, I2 = 0:20, I3 = 0:20)
      }
    }
    grid <- as.data.frame(grid)
    if (!all(predictors %in% names(grid))) stop("Missing incidence predictors in grid for ", id)
    grid <- grid[predictors]
    rownames(grid) <- NULL
    if (!nrow(grid) || !full_size_counts_valid(grid) || anyDuplicated(grid)) {
      stop("Invalid incidence counts or duplicate sequences in grid for ", id)
    }
    if (!file.exists(model$master_file)) stop("Training dataset does not exist: ", model$master_file)
    seed <- rf_seed + 2 * as.double(n_train) + model$weeks %% 2L
    if (seed > .Machine$integer.max) stop("Forest seed exceeds the integer range.")
    grids[[id]] <- grid
    rows[[id]] <- data.frame(
      model_id = id, figures = model$figures, master_file = model$master_file,
      weeks = model$weeks, n_train = n_train, forest_seed = seed, prediction_histories = nrow(grid)
    )
  }
  list(grids = grids, table = data.table::rbindlist(rows))
}

# Prepare training rows and record fitting settings
read_full_size_rows <- function(path, predictors, n_train) {
  master <- data.table::as.data.table(readRDS(path))
  columns <- c(predictors, "outcome_bin")
  if (!all(columns %in% names(master)) || n_train > nrow(master)) {
    stop("Missing training columns or insufficient training rows in ", path)
  }
  training <- master[seq_len(n_train), ..columns]
  labels <- as.character(training$outcome_bin)
  if (anyNA(labels) || !all(labels %in% c("0", "1")) || !full_size_counts_valid(training[, ..predictors])) {
    stop("Invalid incidence or unresolved outbreak outcome in ", path)
  }
  if (!any(labels == "1")) stop("No major outbreak in the selected training rows: ", path)
  training[, outcome_bin := factor(labels, levels = c("0", "1"))]
  training
}

full_size_run_info <- function(id, model, grid, settings, n_train, rf_seed, forest_seed) {
  c(list(
    format_version = 1L, model_id = id, figures = model$figures,
    master_file = normalizePath(model$master_file, winslash = "/", mustWork = TRUE),
    weeks = as.integer(model$weeks), predictors = names(grid), prediction_grid = grid,
    underreporting = isTRUE(model$underreporting),
    n_train = n_train, row_selection = "First n_train rows, in stored order"
  ), settings, list(
    rf_seed = rf_seed, forest_seed = forest_seed, prediction_seed = forest_seed,
    seed_rule = "rf_seed + 2*n_train + (weeks %% 2)",
    prediction_seed_rule = "Same explicit numeric seed as the forest",
    simulation_seed = model$simulation_seed,
    R_version = as.character(getRversion()), platform = R.version$platform,
    ranger_version = as.character(utils::packageVersion("ranger")), RNGkind = RNGkind()
  ))
}

# Export results to a fresh directory for each model
check_full_size_output_dirs <- function(output_root, model_ids) {
  for (id in model_ids) {
    path <- file.path(output_root, id)
    if (file.exists(path) && (!dir.exists(path) || length(list.files(path, all.files = TRUE, no.. = TRUE)))) {
      stop("Output already exists for ", id, ". Choose a fresh output folder.")
    }
  }
}

save_full_size_results <- function(path, forest, ml, tm, seeds) {
  dir.create(path, recursive = TRUE, showWarnings = FALSE)
  data.table::fwrite(ml, file.path(path, "ml_pmo_3_weeks.csv"))
  data.table::fwrite(tm, file.path(path, "tm_pmo_3_weeks.csv"))
  saveRDS(forest, file.path(path, "rf_3_weeks.rds"))
  saveRDS(list(settings = forest$run_metadata, session_info = sessionInfo()), file.path(path, "run_info.rds"))
  data.table::fwrite(seeds, file.path(path, "training_seeds.csv"))
}
