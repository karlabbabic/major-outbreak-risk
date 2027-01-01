# Underreporting analysis for Figures 5 and S8. Run from the project root.
# Calculate results for buffers 18 and 36 using the saved ML and TM estimates
# for each of the three initial-incidence priors (lambda = 1, 2 and 3).

# Compute a checksum to check whether the code, inputs 
# or saved results have changed before reusing
pmo_hash_object <- function(x) {
  file <- tempfile(fileext='.rds');on.exit(unlink(file))
  saveRDS(x,file,version=3,compress=FALSE)
  unname(tools::md5sum(file))
}

# Return the saved results if valid
# Otherwise, calculate and save the analytic PMO and likelihood for each sequence
pmo_process_analytic_chunk <- function(j,parts,grid,core,w,key,folder,force) {
  rows <- parts[[j]]
  file <- file.path(folder,sprintf('chunk_%03d.rds',j))
  cached <- if(!force && file.exists(file))tryCatch(readRDS(file),error=function(e)NULL)else NULL
  if(!is.null(cached) && identical(cached$key,key) && identical(cached$rows,rows) &&
     identical(cached$payload_md5,pmo_hash_object(as.data.frame(cached$values)))) {
    values <- cached$values
  } else {
    values <- data.table::copy(grid[rows])
    calculations <- lapply(rows,function(i) {
      incidence <- unlist(grid[i],use.names=FALSE)
      probability <- core$compute_analytic_outbreak_prob(incidence,w,core$prior_R(0,10))
      likelihood <- core$integrate_R(Vectorize(function(R)core$compute_likelihood(R,incidence,w)/10),
        0,10,rel.tol=1e-10,abs.tol=0,subdivisions=1000L)$value
      c(probability=probability,likelihood=likelihood)
    })
    values[,PMO_analytic:=vapply(calculations,`[`,numeric(1),'probability')]
    values[,likelihood:=vapply(calculations,`[`,numeric(1),'likelihood')]
    stopifnot(all(is.finite(values$PMO_analytic)), all(values$PMO_analytic >= -1e-12), all(values$PMO_analytic <= 1 + 1e-12))
    stopifnot(all(is.finite(values$likelihood)),all(values$likelihood>0))
    saveRDS(list(key=key,rows=rows,values=values,
      payload_md5=pmo_hash_object(as.data.frame(values))),file)
  }
  stopifnot(identical(unname(as.matrix(values[,.(I1,I2,I3)])),unname(as.matrix(grid[rows]))))
  message('Analytic chunk ',j,' complete; rows ',min(rows),'-',max(rows),'; process ',Sys.getpid())
  values
}

# Build the table of possible true three-week incidence sequences and their
# analytic PMOs and likelihoods for the underreporting analysis.
pmo_latent_analytic <- function(core,w,force=FALSE,chunk_size=1000L,workers=3L) {
  grid <- data.table::as.data.table(expand.grid(I1=1:37,I2=0:38,I3=0:38))
  key <- pmo_hash_object(list(version=1L,helper=unname(tools::md5sum('R/analysis/compute_analytic_pmo.R')),
    builder=unname(tools::md5sum('R/analysis/calculate_pmo_underreporting.R')),w=w,grid=as.data.frame(grid)))
  folder <- file.path('results/analytic_cache_chunks',key)
  dir.create(folder,recursive=TRUE,showWarnings=FALSE)
  parts <- split(seq_len(nrow(grid)),ceiling(seq_len(nrow(grid))/chunk_size))
  cluster <- NULL
  if(workers>1L) {
    cluster <- tryCatch(parallel::makePSOCKcluster(workers,setup_timeout=30L,
      outfile=file.path(normalizePath(folder,winslash='/',mustWork=TRUE),'workers.log')),
      error=function(e){message('Parallel setup unavailable; using one process: ',conditionMessage(e));NULL})
  }
  if(!is.null(cluster)) {
    on.exit(parallel::stopCluster(cluster),add=TRUE)
    parallel::clusterExport(cluster, "pmo_hash_object",
                            envir = environment())
    worker_info <- parallel::clusterCall(cluster,function(project) {
      setwd(project);library(data.table);data.table::setDTthreads(1L)
      list(pid=Sys.getpid(),R=as.character(getRversion()))
    },getwd())
    jsonlite::write_json(worker_info,file.path(folder,'workers_metadata.json'),auto_unbox=TRUE,pretty=TRUE)
    message('Recalculating ',nrow(grid),' analytic histories using ',length(cluster),' processes; chunk folder: ',folder)
    result <- parallel::parLapplyLB(cluster,seq_along(parts),pmo_process_analytic_chunk,
      parts=parts,grid=grid,core=core,w=w,key=key,folder=folder,force=force)
  } else {
    result <- lapply(seq_along(parts),pmo_process_analytic_chunk,
      parts=parts,grid=grid,core=core,w=w,key=key,folder=folder,force=force)
  }
  values <- data.table::rbindlist(result)
  stopifnot(nrow(values)==nrow(grid),
    identical(unname(as.matrix(values[,.(I1,I2,I3)])),unname(as.matrix(grid))))
  values
}

# Join analytic, ML and TM estimates by true incidence sequence.
# Calculate sequence weights under each I1 prior before accounting for reporting.
pmo_merge_latent_models <- function(analytic) {
  dt <- data.table::copy(analytic)
  keys <- c('I1','I2','I3')
  for(k in 1:3) {
    folder <- file.path('results/full_size',paste0('underreporting_prior_',k))
    ml <- data.table::fread(file.path(folder,'ml_pmo_3_weeks.csv'))[,c(keys,'pmo_ml'),with=FALSE]
    tm <- data.table::fread(file.path(folder,'tm_pmo_3_weeks.csv'))
    tm_column <- if('pmo_tm' %in% names(tm))'pmo_tm'else'TM'
    tm <- tm[,c(keys,tm_column),with=FALSE]
    stopifnot(!anyDuplicated(ml[,..keys]),!anyDuplicated(tm[,..keys]))
    data.table::setnames(ml,'pmo_ml',paste0('ML_PMO_pois',k))
    data.table::setnames(tm,tm_column,paste0('TM_PMO_pois',k))
    dt <- merge(dt,ml,by=keys,all.x=TRUE,sort=FALSE)
    dt <- merge(dt,tm,by=keys,all.x=TRUE,sort=FALSE)
    stopifnot(!anyNA(dt[[paste0('ML_PMO_pois',k)]]))
    pi1 <- stats::dpois(dt$I1,k)/(1-stats::dpois(0,k))
    unnormalised <- dt$likelihood*pi1
    dt[[paste0('Prior_pois_',k)]] <- pi1
    dt[[paste0('Posterior_pois_',k)]] <- unnormalised/sum(unnormalised)
  }
  stopifnot(nrow(dt)==56277L)
  data.table::setorderv(dt,keys)
  dt
}

# Average each method over the posterior mass for which it has an estimate.
weighted_pmo <- function(pmo, posterior) {
  available <- is.finite(pmo)
  sum(pmo[available] * posterior[available]) / sum(posterior[available])
}

# For one reported sequence and buffer, update the sequence weights at each reporting
# probability and save the posterior-weighted PMOs for all three methods.
pmo_summarise_underreporting <- function(dt, Y, buffer, p_grid = seq(.3, 1, .01), posterior_p = .5) {
  latent <- dt[I1 >= Y[1] & I1 <= Y[1] + buffer &
               I2 >= Y[2] & I2 <= Y[2] + buffer &
               I3 >= Y[3] & I3 <= Y[3] + buffer]
  stopifnot(nrow(latent) == (buffer + 1L)^3L)
  folder <- file.path("results/underreporting_2mil", paste0("buffer_", buffer))
  dir.create(folder, recursive = TRUE, showWarnings = FALSE)
  sequence_id <- paste(Y, collapse = "_")
  posterior_files <- character()
  summaries <- vector("list", length(p_grid))

  for (i in seq_along(p_grid)) {
    reporting <- p_grid[i]
    reporting_likelihood <- dbinom(Y[1], latent$I1, reporting) *
                  dbinom(Y[2], latent$I2, reporting) *
                  dbinom(Y[3], latent$I3, reporting)
    row <- data.table::data.table(
      Y1 = Y[1], Y2 = Y[2], Y3 = Y[3], buffer = buffer,
      max_I1 = Y[1] + buffer, max_I2 = Y[2] + buffer, max_I3 = Y[3] + buffer,
      n_sequences = nrow(latent), p = reporting
    )
    save_posterior <- any(abs(reporting - posterior_p) < 1e-9)
    if (save_posterior) {
      detail <- data.table::copy(latent)
      detail[, `:=`(Y1 = Y[1], Y2 = Y[2], Y3 = Y[3], buffer = buffer, p = reporting,
                   binom_likelihood = reporting_likelihood, I_sequence = paste(I1, I2, I3, sep = "-"))]
    }

    for (k in 1:3) {
      prior_weights <- latent[[paste0("Posterior_pois_", k)]]
      weights <- prior_weights * reporting_likelihood
      total <- sum(weights)
      stopifnot(is.finite(total), total > 0)
      posterior <- weights / total
      ml <- latent[[paste0("ML_PMO_pois", k)]]
      tm <- latent[[paste0("TM_PMO_pois", k)]]

      row[[paste0("posterior_sum_pois", k)]] <- sum(posterior)
      row[[paste0("analytic_pmo_pois", k)]] <- weighted_pmo(latent$PMO_analytic, posterior)
      row[[paste0("ml_pmo_pois", k)]] <- weighted_pmo(ml, posterior)
      row[[paste0("tm_pmo_pois", k)]] <- weighted_pmo(tm, posterior)
      row[[paste0("ml_support_mass_pois", k)]] <- sum(posterior[is.finite(ml)])
      row[[paste0("tm_support_mass_pois", k)]] <- sum(posterior[is.finite(tm)])
      if (save_posterior) {
        detail[[paste0("P_I_prior_pois", k)]] <- prior_weights
        detail[[paste0("P_I_given_Y_pois", k)]] <- posterior
      }
    }
    summaries[[i]] <- row
    if (save_posterior) {
      file <- file.path(folder, sprintf("posterior_rows_at_p_%s_Y_%s.csv",
                                        format(reporting, trim = TRUE), sequence_id))
      data.table::fwrite(detail, file)
      posterior_files <- c(posterior_files, file)
    }
  }
  file <- file.path(folder, paste0("summary_over_p_Y_", sequence_id, ".csv"))
  data.table::fwrite(data.table::rbindlist(summaries), file)
  c(file, posterior_files)
}

# Export the PMO curves and the posterior bars used in one manuscript figure.
export_underreporting_plot_inputs <- function(buffer, observed) {
  source_dir <- file.path("results/underreporting_2mil", paste0("buffer_", buffer))
  plot_dir <- file.path("plot_inputs/underreporting", paste0("buffer_", buffer))
  pmo_columns <- unlist(lapply(1:3, function(k) {
    paste0(c("analytic", "ml", "tm"), "_pmo_pois", k)
  }))
  curves <- data.table::rbindlist(lapply(observed, function(y) {
    file <- paste0("summary_over_p_Y_", paste(y, collapse = "_"), ".csv")
    x <- data.table::fread(file.path(source_dir, file),
                           select = c("Y1", "Y2", "Y3", "buffer", "p", pmo_columns))
    stopifnot(nrow(x) > 0L, all(x$buffer == buffer), !anyDuplicated(x$p),
              all(x$Y1 == y[1]), all(x$Y2 == y[2]), all(x$Y3 == y[3]))
    x
  }))

  # Rank against the full posterior before retaining ten rows from each prior.
  file <- file.path(source_dir, "posterior_rows_at_p_0.5_Y_1_2_0.csv")
  cols <- paste0("P_I_given_Y_pois", 1:3)
  posterior <- data.table::fread(file, select = c("Y1", "Y2", "Y3", "p", "buffer",
                                                  "I1", "I2", "I3", cols))
  stopifnot(nrow(posterior) == (buffer + 1L)^3L,
            all(posterior$buffer == buffer), all(posterior$p == 0.5),
            all(posterior$Y1 == 1 & posterior$Y2 == 2 & posterior$Y3 == 0),
            !anyDuplicated(posterior, by = c("I1", "I2", "I3")))
  top <- data.table::rbindlist(lapply(1:3, function(k) {
    x <- posterior[, .(I1, I2, I3, Probability = get(cols[k]))]
    stopifnot(all(is.finite(x$Probability)), all(x$Probability >= 0),
              abs(sum(x$Probability) - 1) < 1e-8)
    data.table::setorder(x, -Probability, I1, I2, I3)
    x <- head(x, 10L)
    x[, prior := k]
    x
  }))
  dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)
  paths <- file.path(plot_dir, c("pmo_by_reporting_probability.csv",
                                "top10_posterior_Y_1_2_0_p_0.5.csv"))
  data.table::fwrite(curves, paths[1])
  data.table::fwrite(top, paths[2])
  paths
}

# Build the shared incidence table and calculate underreporting results
# for all four reported sequences using buffers of 18 and 36 cases per week.
calculate_pmo_underreporting <- function(force = FALSE, chunk_size = 1000L, workers = 3L) {
  stopifnot(length(force) == 1L, is.logical(force), !is.na(force),
            length(chunk_size) == 1L, is.finite(chunk_size), chunk_size >= 1, chunk_size == floor(chunk_size),
            length(workers) == 1L, is.finite(workers), workers >= 1, workers == floor(workers))
  previous_threads <- data.table::setDTthreads(2L)
  on.exit(data.table::setDTthreads(previous_threads), add = TRUE)
  dir.create('results',showWarnings=FALSE)
  core <- new.env(parent=globalenv())
  sys.source('R/analysis/compute_analytic_pmo.R',envir=core)
  w <- data.table::fread('plot_inputs/serial_interval_weights.csv')$original
  stopifnot(length(w) == 10L, all(is.finite(w)), all(w >= 0), abs(sum(w) - 1) < 1e-12)
  analytic <- pmo_latent_analytic(core,w,force=force,chunk_size=chunk_size,workers=workers)
  analytic_file <- 'results/analytic_pmo_3_weeks_current.csv'
  data.table::fwrite(analytic,analytic_file)
  merged <- pmo_merge_latent_models(analytic)
  merged_file <- 'results/underreporting_2mil/latent_predictions_and_likelihood.csv'
  dir.create(dirname(merged_file),recursive=TRUE,showWarnings=FALSE)
  data.table::fwrite(merged,merged_file)
  outputs <- c(analytic_file,merged_file)
  observed <- list(c(1L,0L,0L),c(1L,1L,0L),c(1L,2L,0L),c(1L,1L,2L))
  for(buffer in c(18L,36L))for(Y in observed) {
    message('Refreshing under-reporting: buffer ',buffer,'; Y={',paste(Y,collapse=','),'}')
    outputs <- c(outputs,pmo_summarise_underreporting(merged,Y,buffer))
  }
  for (buffer in c(18L, 36L)) {
    outputs <- c(outputs, export_underreporting_plot_inputs(buffer, observed))
  }
  invisible(outputs)
}

calculate_pmo_underreporting()
