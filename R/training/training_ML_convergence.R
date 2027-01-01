# Convergence of ML estimates of major outbreak probability
# Omit sizes to use the manuscript schedule for each selected model.
# Supply sizes to use the same custom schedule for every selected model.
# Example dry run (before fitting):
# run_ML_convergence(".", "results/convergence", sizes = c(50L, 100L),
#                    model_ids = "independent_seed3", dry_run = TRUE)

# Datasets and incidence histories for each figure
convergence_models <- function(project_dir = ".") {
  model <- function(file, weeks, histories, figures, simulation_seed) {
    list(
      master_file = file.path(project_dir, "data", file),
      weeks = weeks,
      prediction_grid = histories,
      figures = figures,
      simulation_seed = simulation_seed
    )
  }

  independent <- function(seed, figure) {
    model(
      sprintf("training_data_1mil_seed_%d.rds", seed), 3L,
      data.frame(I1 = 1L, I2 = 2L, I3 = 0L), figure, seed
    )
  }

  temporal_file <- "training_data_temporal_seed_123.rds"
  history <- data.frame(I1 = 1L, I2 = 1L, I3 = 0L, I4 = 4L, I5 = 7L)

  list(
    main_3_weeks = model(
      "training_data_baseline_seed_123.rds", 3L,
      data.frame(I1 = c(1L, 1L), I2 = c(2L, 0L), I3 = c(0L, 0L)),
      "Figure 3a,b", 123L
    ),
    independent_seed3 = independent(3L, "Figure S1a"),
    independent_seed12 = independent(12L, "Figure S1b"),
    independent_seed24 = independent(24L, "Figure S1c"),
    independent_seed6 = independent(6L, "Figure S1d"),
    length_2_weeks = model(temporal_file, 2L, history[1:2], "Figure 4a", 123L),
    length_3_weeks = model(temporal_file, 3L, history[1:3], "Figure 4b", 123L),
    length_4_weeks = model(temporal_file, 4L, history[1:4], "Figure 4c", 123L),
    length_5_weeks = model(temporal_file, 5L, history, "Figure 4d", 123L)
  )
}

# Training dataset sizes for each ML convergence curve. 
# Fitting a forest costs more computationally as the training dataset and
# the length of the incidence sequence grows, so the curves use
# consecutive small training sizes and selected larger sizes.
# Fitting starts once the training data contain at least one major outbreak.
manuscript_training_sizes <- function(model_id) {
  if (!is.character(model_id) || length(model_id) != 1L || is.na(model_id)) {
    stop("Supply one model ID.")
  }
  if (model_id == "main_3_weeks") {
    sizes <- c(1:20000, seq(21000L, 91000L, by = 10000L),
               seq(30000L, 100000L, by = 10000L))
  } else if (model_id == "independent_seed3") {
    sizes <- c(1:20000, seq(30000L, 100000L, by = 10000L))
  } else if (model_id %in% c("independent_seed12", "independent_seed24", "independent_seed6")) {
    sizes <- c(1:30000, seq(40000L, 100000L, by = 10000L))
  } else if (model_id %in% c("length_2_weeks", "length_3_weeks")) {
    sizes <- c(1:10000, seq(11000L, 91000L, by = 10000L))
  } else if (model_id %in% c("length_4_weeks", "length_5_weeks")) {
    sizes <- c(1:1000, seq(2000L, 10000L, by = 1000L),
               seq(20000L, 100000L, by = 10000L))
  } else {
    stop("No manuscript schedule for ", model_id, ". Supply sizes for a custom run.")
  }
  sort(c(sizes, seq(200000L, 1000000L, by = 100000L)))
}

# Random seeds
convergence_seed <- function(rf_seed, n_train, weeks) {
  rf_seed + 2 * as.double(n_train) + weeks %% 2L
}

# Run convergence analysis

# Train random forests on the first n simulations for each training size.
# Set dry_run = TRUE to preview the analysis without fitting models.
# Save PMO estimates and random seeds for each model.

run_ML_convergence <- function(
    project_dir, output_root, sizes = NULL, model_ids = NULL,
    models = convergence_models(project_dir), rf_seed = 123L, rf_num_trees = 1000L,
    rf_threads = as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", "1")),
    save_models = FALSE, resume = TRUE, dry_run = FALSE) {
  model_ids <- validate_convergence_inputs(
    sizes, rf_seed, rf_num_trees, rf_threads, save_models, resume, dry_run,
    model_ids, models
  )
  if (!is.null(sizes)) sizes <- sort(unique(as.integer(sizes)))
  plan <- plan_convergence(models, model_ids, sizes, rf_seed)
  if (dry_run) {
    print(plan$table)
    return(invisible(plan$table))
  }

  trainer_md5 <- convergence_code_md5()
  previous_threads <- data.table::setDTthreads(rf_threads)
  on.exit(data.table::setDTthreads(previous_threads), add = TRUE)
  all_seeds <- list()

  for (id in model_ids) {
    model <- models[[id]]
    sizes <- plan$sizes[[id]]
    grid <- plan$grids[[id]]
    weeks <- as.integer(model$weeks)
    # Random forest settings
    settings <- list(
      probability = TRUE, mtry = weeks, num.trees = rf_num_trees,
      num.threads = rf_threads, min.node.size = 10L, sample.fraction = 1,
      replace = TRUE, splitrule = "gini"
    )
    model_dir <- file.path(output_root, id)
    run_info <- prepare_convergence_run(model_dir, id, model, grid, settings,
                                     rf_seed, trainer_md5, save_models, resume)
    # Select incidence and outbreak outcome columns, preserving simulation order
    master <- read_training_rows(run_info, max(sizes))

    # Start at the first training size containing a major outbreak
    first_positive_row <- match("1", master$outcome_bin)
    if (is.na(first_positive_row)) {
      stop("No major outbreaks within the requested training sizes: ", id)
    }
    eligible <- sizes >= first_positive_row
    data.table::fwrite(
      data.table::data.table(n_train = sizes, eligible = eligible),
      file.path(model_dir, "requested_sizes.csv")
    )
    training_sizes <- sizes[eligible]
    estimates <- vector("list", length(training_sizes))

    for (i in seq_along(training_sizes)) {
      n <- training_sizes[i]
      seed <- as.integer(convergence_seed(rf_seed, n, weeks))
      directory <- file.path(model_dir, paste0("n_", n))
      checkpoint <- convergence_fit_info(directory, run_info, n, seed)

      if (file.exists(checkpoint$settings)) {
        result <- read_convergence_fit(checkpoint, resume)
      } else {
        dir.create(directory, recursive = TRUE, showWarnings = FALSE)
        forest <- ranger::ranger(
          formula = stats::reformulate(names(grid), "outcome_bin"),
          data = master[seq_len(n)],
          probability = settings$probability, mtry = settings$mtry,
          num.trees = settings$num.trees, num.threads = settings$num.threads,
          min.node.size = settings$min.node.size,
          sample.fraction = settings$sample.fraction,
          replace = settings$replace, splitrule = settings$splitrule, seed = seed
        )
        probabilities <- predict(forest, data = grid, num.threads = rf_threads,
                                 seed = seed)$predictions
        if (!"1" %in% colnames(probabilities)) {
          stop("Positive class missing: ", id, " n=", n)
        }
        # Estimate PMO for each incidence history
        pmo <- as.numeric(probabilities[, "1"])
        if (any(!is.finite(pmo)) || any(pmo < 0 | pmo > 1 + 1e-12)) {
          stop("Invalid probabilities.")
        }
        result <- data.table::as.data.table(grid)
        result[, pmo_ml := pmo]
        save_convergence_fit(checkpoint, result, forest)
        rm(forest)
      }
      result[, n_train := n]
      estimates[[i]] <- result
      message(id, " n=", n, " seed=", seed)
    }

    # Merge results across all completed training sizes
    all_seeds[[id]] <- export_convergence_results(
      estimates, training_sizes, run_info, model_dir, resume
    )
    rm(master, estimates)
    invisible(gc())
  }
  invisible(data.table::rbindlist(all_seeds))
}

# Check analysis settings

is_whole_number <- function(x) {
  is.numeric(x) && length(x) > 0L && all(is.finite(x) & x == floor(x))
}

valid_incidence_counts <- function(histories) {
  valid_column <- function(x) {
    is.numeric(x) && all(is.finite(x) & x >= 0 & x == floor(x))
  }
  all(vapply(histories, valid_column, logical(1)))
}

validate_convergence_inputs <- function(sizes, rf_seed, rf_num_trees, rf_threads,
                                        save_models, resume, dry_run,
                                        model_ids, models) {
  for (package in c("data.table", "ranger")) {
    if (!requireNamespace(package, quietly = TRUE)) {
      stop("Install package: ", package)
    }
  }
  if (!is.null(sizes) && (!is_whole_number(sizes) || any(sizes < 1) ||
                          any(sizes > .Machine$integer.max))) {
    stop("sizes must contain positive integers.")
  }
  settings <- c(rf_seed, rf_num_trees, rf_threads)
  if (!is_whole_number(settings) || length(rf_seed) != 1L ||
      length(rf_num_trees) != 1L || length(rf_threads) != 1L ||
      any(settings < 1)) {
    stop("Invalid seed, tree count or thread count.")
  }
  for (flag in list(save_models, resume, dry_run)) {
    if (!is.logical(flag) || length(flag) != 1L || is.na(flag)) {
      stop("save_models, resume and dry_run must be TRUE or FALSE.")
    }
  }
  if (is.null(model_ids)) {
    model_ids <- names(models)
  }
  if (!length(model_ids) || anyDuplicated(model_ids) || anyNA(model_ids) ||
      !all(model_ids %in% names(models)) || anyDuplicated(names(models))) {
    stop("Choose unique model_ids from names(models).")
  }
  if (any(!grepl("^[A-Za-z0-9_]+$", model_ids))) {
    stop("Model IDs must contain only letters, numbers and underscores.")
  }
  model_ids
}

plan_convergence <- function(models, model_ids, custom_sizes, rf_seed) {
  schedules <- list()
  grids <- list()
  rows <- list()
  for (id in model_ids) {
    model <- models[[id]]
    weeks <- model$weeks
    if (!is_whole_number(weeks) || length(weeks) != 1L || weeks < 1L) {
      stop("Invalid weeks: ", id)
    }
    predictors <- paste0("I", seq_len(weeks))
    grid <- as.data.frame(model$prediction_grid)
    if (!all(predictors %in% names(grid))) {
      stop("Grid is missing predictors: ", id)
    }
    grid <- grid[predictors]
    rownames(grid) <- NULL
    if (!nrow(grid) || !valid_incidence_counts(grid) || anyDuplicated(grid)) {
      stop("Invalid grid: ", id)
    }
    sizes <- if (is.null(custom_sizes)) manuscript_training_sizes(id) else custom_sizes
    schedules[[id]] <- sizes
    seeds <- convergence_seed(rf_seed, sizes, weeks)
    if (any(seeds > .Machine$integer.max)) {
      stop("Forest seed exceeds integer range.")
    }
    if (!file.exists(model$master_file)) {
      stop("Master dataset not found: ", model$master_file)
    }
    grids[[id]] <- grid
    rows[[id]] <- data.frame(
      model_id = id, figures = model$figures, master_file = model$master_file,
      weeks = weeks, sizes = length(sizes), first_size = min(sizes),
      last_size = max(sizes), first_forest_seed = min(seeds),
      last_forest_seed = max(seeds), prediction_histories = nrow(grid),
      stringsAsFactors = FALSE
    )
  }
  list(grids = grids, sizes = schedules, table = data.table::rbindlist(rows))
}

read_training_rows <- function(run_info, largest_size) {
  message("Loading ", run_info$model_id, ": ", run_info$master_file)
  master <- data.table::as.data.table(readRDS(run_info$master_file))
  predictors <- run_info$predictors
  columns <- c(predictors, "outcome_bin")
  if (!all(columns %in% names(master)) || largest_size > nrow(master)) {
    stop("Missing training columns or insufficient training data: ", run_info$model_id)
  }
  master <- master[seq_len(largest_size), ..columns]
  labels <- as.character(master$outcome_bin)
  if (anyNA(labels) || any(!labels %in% c("0", "1")) ||
      !valid_incidence_counts(master[, ..predictors])) {
    stop("Invalid incidence counts or outbreak outcomes: ", run_info$model_id)
  }
  master[, outcome_bin := factor(labels, levels = c("0", "1"))]
  master
}

# Save and check previous runs
# Only reuse results if the data, code, settings and R and ranger
# versions are unchanged.
# Use a new output directory if the training code has changed.
# Only one job should write to a given model directory at a time.

file_md5 <- function(path) {
  unname(tools::md5sum(path))
}

convergence_code_md5 <- function() {
  # Check whether the training code has changed since previous runs.
  # Use function arguments and bodies to obtain a stable checksum.
  functions <- list(
    convergence_models, manuscript_training_sizes, run_ML_convergence, convergence_seed, is_whole_number,
    valid_incidence_counts, validate_convergence_inputs, plan_convergence,
    file_md5, convergence_code_md5, prepare_convergence_run, read_training_rows,
    convergence_fit_info, read_convergence_fit, save_convergence_fit,
    export_convergence_results
  )
  code <- lapply(functions, function(fun) {
    list(
      formals = deparse(formals(fun), width.cutoff = 500L),
      body = deparse(body(fun), width.cutoff = 500L)
    )
  })
  path <- tempfile(fileext = ".rds")
  on.exit(unlink(path))
  saveRDS(code, path, version = 3, compress = FALSE)
  file_md5(path)
}

prepare_convergence_run <- function(model_dir, id, model, grid, settings,
                                 rf_seed, trainer_md5, save_models, resume) {
  master_file <- normalizePath(model$master_file, winslash = "/", mustWork = TRUE)
  run_info <- c(
    list(
      format_version = 1L, model_id = id, figures = model$figures,
      master_file = master_file, master_md5 = file_md5(master_file),
      trainer_md5 = trainer_md5, weeks = as.integer(model$weeks),
      predictors = names(grid), prediction_grid = grid,
      row_selection = "First n_train rows, in stored order"
    ),
    settings,
    list(
      rf_seed = rf_seed, seed_rule = "rf_seed + 2*n_train + (weeks %% 2)",
      prediction_seed_rule = "Same explicit numeric seed as the forest",
      simulation_seed = model$simulation_seed, save_models = save_models,
      R_version = as.character(getRversion()), platform = R.version$platform,
      ranger_version = as.character(utils::packageVersion("ranger")),
      RNGkind = RNGkind()
    )
  )
  dir.create(model_dir, recursive = TRUE, showWarnings = FALSE)
  run_info_file <- file.path(model_dir, "run_info.rds")
  if (file.exists(run_info_file)) {
    if (!resume || !identical(readRDS(run_info_file)$settings, run_info)) {
      stop("Cannot reuse previous results with different data, code, settings or software: ", model_dir)
    }
  } else {
    if (length(list.files(model_dir, all.files = TRUE, no.. = TRUE))) {
      stop("New output directory must be empty: ", model_dir)
    }
    saveRDS(list(settings = run_info, session_info = sessionInfo()), run_info_file)
  }
  run_info
}

convergence_fit_info <- function(directory, run_info, n, seed) {
  weeks <- run_info$weeks
  list(
    directory = directory,
    settings = file.path(directory, "settings.rds"),
    predictions = file.path(directory, paste0("ml_pmo_", weeks, "_weeks.csv")),
    forest = file.path(directory, paste0("rf_", weeks, "_weeks.rds")),
    fit_settings = list(run_info = run_info, n_train = n,
                    forest_seed = seed, prediction_seed = seed)
  )
}

read_convergence_fit <- function(checkpoint, resume) {
  saved <- readRDS(checkpoint$settings)
  matches_file <- function(path, checksum) {
    file.exists(path) && identical(checksum, file_md5(path))
  }
  if (!resume || !identical(saved$settings, checkpoint$fit_settings) ||
      !matches_file(checkpoint$predictions, saved$ml_md5) ||
      (checkpoint$fit_settings$run_info$save_models &&
       !matches_file(checkpoint$forest, saved$model_md5))) {
    stop("Incomplete or incompatible saved model results: ", checkpoint$directory)
  }
  data.table::fread(checkpoint$predictions)
}

save_convergence_fit <- function(checkpoint, results, forest) {
  data.table::fwrite(results, checkpoint$predictions)
  model_md5 <- NULL
  if (checkpoint$fit_settings$run_info$save_models) {
    forest$run_metadata <- checkpoint$fit_settings
    saveRDS(forest, checkpoint$forest)
    model_md5 <- file_md5(checkpoint$forest)
  }
  # Save settings last so interrupted fits can be rerun.
  saveRDS(
    list(settings = checkpoint$fit_settings, ml_md5 = file_md5(checkpoint$predictions),
         model_md5 = model_md5),
    checkpoint$settings
  )
}

# Merge and save PMO estimates

export_convergence_results <- function(estimates, sizes, run_info, model_dir, resume) {
  directories <- list.dirs(model_dir, recursive = FALSE, full.names = TRUE)
  directories <- directories[grepl("^n_[0-9]+$", basename(directories))]
  previous_sizes <- as.integer(sub("^n_", "", basename(directories)))
  earlier <- which(!(previous_sizes %in% sizes))
  completed <- earlier[file.exists(file.path(directories[earlier], "settings.rds"))]
  previous <- lapply(completed, function(i) {
    n <- previous_sizes[i]
    seed <- as.integer(convergence_seed(run_info$rf_seed, n, run_info$weeks))
    checkpoint <- convergence_fit_info(directories[i], run_info, n, seed)
    result <- read_convergence_fit(checkpoint, resume)
    result[, n_train := n]
    result
  })
  predictions <- data.table::rbindlist(c(estimates, previous))
  sizes <- c(sizes, previous_sizes[completed])

  data.table::setorderv(predictions, c(run_info$predictors, "n_train"))
  filename <- sprintf("ml_pmo_by_training_size_%d_weeks.csv", run_info$weeks)
  data.table::fwrite(predictions, file.path(model_dir, filename))
  seeds <- as.integer(convergence_seed(run_info$rf_seed, sizes,
                                       run_info$weeks))
  seed_records <- data.table::data.table(
    model_id = run_info$model_id, weeks = run_info$weeks, n_train = sizes,
    forest_seed = seeds, prediction_seed = seeds
  )
  data.table::setorder(seed_records, n_train)
  data.table::fwrite(seed_records, file.path(model_dir, "training_seeds.csv"))
  seed_records
}
