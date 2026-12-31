# Sum the ten plotted posterior probabilities for Y = {1, 2, 0} at p = 0.5.
posterior_mass <- data.table::rbindlist(lapply(c(18L, 36L), function(buffer) {
  file <- file.path("plot_inputs/underreporting", paste0("buffer_", buffer),
                    "top10_posterior_Y_1_2_0_p_0.5.csv")
  x <- data.table::fread(file)
  stopifnot(setequal(x$prior, 1:3), all(x[, .N, by = prior]$N == 10L),
            !anyDuplicated(x, by = c("prior", "I1", "I2", "I3")),
            all(is.finite(x$Probability)), all(x$Probability >= 0))
  x[, .(buffer = buffer, top10_mass = base::sum(Probability)), by = prior]
}))
data.table::setcolorder(posterior_mass, c("buffer", "prior", "top10_mass"))
results_dir <- "results/underreporting_2mil"
dir.create(results_dir, recursive = TRUE, showWarnings = FALSE)
data.table::fwrite(posterior_mass, file.path(results_dir, "posterior_top10_mass.csv"))
print(posterior_mass)
