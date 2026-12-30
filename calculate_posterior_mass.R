# Sum the ten largest posterior probabilities for Y = {1, 2, 0} at p = 0.5.
results_dir <- "results/underreporting_2mil"
probability_cols <- paste0("P_I_given_Y_pois", 1:3)

posterior_mass <- data.table::rbindlist(lapply(c(18L, 36L), function(buffer) {
  file <- file.path(results_dir, paste0("buffer_", buffer), "posterior_rows_at_p_0.5_Y_1_2_0.csv")
  if (!file.exists(file)) stop("Missing ", file, ". Run calculate_pmo_underreporting.R first.")
  posterior <- data.table::fread(file, select = probability_cols)

  top10_mass <- vapply(posterior, function(probability) {
    stopifnot(length(probability) >= 10L, all(is.finite(probability)), all(probability >= 0),
              abs(sum(probability) - 1) < 1e-8)
    sum(head(sort(probability, decreasing = TRUE), 10L))
  }, numeric(1))

  data.table::data.table(buffer = buffer, prior = 1:3, top10_mass = unname(top10_mass))
}))

data.table::fwrite(posterior_mass, file.path(results_dir, "posterior_top10_mass.csv"))
print(posterior_mass)