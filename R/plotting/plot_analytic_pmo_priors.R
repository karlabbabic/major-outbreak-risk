# Compare analytic PMO under three priors on the reproduction number R.
# Panel A: prior densities; Panel B: grouped analytic PMO bars.
library(ggplot2)
library(patchwork)

source("R/plotting/figure_style.R")
source("R/analysis/compute_analytic_pmo.R")
w <- read.csv("plot_inputs/serial_interval_weights.csv")$original

prior_gamma_R <- function(mean, sd) {
  stopifnot(length(mean) == 1L, length(sd) == 1L,
            is.finite(mean), is.finite(sd), mean > 0, sd > 0)
  shape <- (mean / sd)^2
  rate  <- mean / sd^2

  list(
    pdf = function(R) dgamma(R, shape = shape, rate = rate),
    support = c(0, Inf)
  )
}

priors <- list(
  "Uniform(0, 10)"        = prior_R(0, 10),
  "Gamma(mean=5, SD=5)"   = prior_gamma_R(mean = 5, sd = 5),
  "Gamma(mean=2, SD=1)"   = prior_gamma_R(mean = 2, sd = 1)
)

prior_cols <- c(
  "Uniform(0, 10)"         = "#1693D2",
  "Gamma(mean=5, SD=5)"   = "#663535",
  "Gamma(mean=2, SD=1)" = "#ff7f00"
)

Ys <- list(
  c(1, 2, 0),
  c(1, 0, 0),
  c(1, 2, 1),
  c(1, 4, 3),
  c(1, 3, 1),
  c(1, 2, 3),
  c(1, 0, 1),
  c(1, 3, 2)
)

compute_selected_pmo <- function(Ys, w, priors) {
  stopifnot(length(Ys) > 0L, length(priors) > 0L)
  t_weeks <- length(Ys[[1L]])
  stopifnot(t_weeks >= 1L, length(w) >= t_weeks - 1L)

  valid_sequence <- vapply(Ys, function(y) {
    is.numeric(y) && length(y) == t_weeks &&
      all(is.finite(y)) && all(y >= 0) && all(y == floor(y))
  }, logical(1))
  if (!all(valid_sequence)) {
    stop("All sequences in Ys must be equally long, nonnegative integer vectors.")
  }

  labels <- vapply(Ys, function(y) {
    paste0("{", paste(y, collapse = ","), "}")
  }, character(1))
  if (anyDuplicated(labels)) stop("Please provide unique sequences in Ys.")

  results <- do.call(rbind, lapply(seq_along(Ys), function(i) {
    probabilities <- vapply(priors, function(prior) {
      compute_analytic_outbreak_prob(I = Ys[[i]], w = w, prior = prior)
    }, numeric(1))

    data.frame(
      Sequence = labels[i],
      Prior = names(priors),
      PMO = unname(probabilities),
      stringsAsFactors = FALSE
    )
  }))

  results$Sequence <- factor(results$Sequence, levels = labels)
  results$Prior <- factor(results$Prior, levels = names(priors))
  results
}

results_selected <- compute_selected_pmo(Ys, w, priors)

library(data.table)

# Directories containing ML and TM outputs
method_dirs <- c(
  "Uniform(0, 10)"       = "plot_inputs/baseline",
  "Gamma(mean=5, SD=5)"  = "plot_inputs/r0_priors/gamma_5_5_2mil",
  "Gamma(mean=2, SD=1)"  = "plot_inputs/r0_priors/gamma_2_1_2mil"
)

read_method_estimates <- function(prior_name, out_dir) {
  
  ml_file <- file.path(out_dir, "ml_pmo_3_weeks.csv")
  tm_file <- file.path(out_dir, "tm_pmo_3_weeks.csv")
  
  if (!file.exists(ml_file) || !file.exists(tm_file)) {
    warning("Missing ML/TM outputs for: ", prior_name)
    return(NULL)
  }
  
  ml <- fread(ml_file)[, .(I1, I2, I3, ML = pmo_ml)]
  tm <- fread(tm_file)[, .(I1, I2, I3, TM = pmo_tm)]
  
  estimates <- merge(
    ml, tm,
    by = c("I1", "I2", "I3"),
    all = TRUE
  )
  
  estimates[, Prior := prior_name]
  
  estimates
}

method_estimates <- rbindlist(
  lapply(names(method_dirs), function(name) {
    read_method_estimates(name, method_dirs[[name]])
  }),
  fill = TRUE
)

# Add incidence columns to analytic results
seq_keys <- rbindlist(lapply(seq_along(Ys), function(i) {
  data.table(
    Sequence = paste0("{", paste(Ys[[i]], collapse = ","), "}"),
    I1 = Ys[[i]][1],
    I2 = Ys[[i]][2],
    I3 = Ys[[i]][3]
  )
}))

results_selected <- merge(
  as.data.table(results_selected),
  seq_keys,
  by = "Sequence",
  all.x = TRUE
)

# Join ML and TM estimates
results_selected <- merge(
  results_selected,
  method_estimates,
  by = c("Prior", "I1", "I2", "I3"),
  all.x = TRUE
)

# Restore factor ordering
results_selected[, Sequence := factor(
  Sequence,
  levels = seq_keys$Sequence
)]

results_selected[, Prior := factor(
  Prior,
  levels = names(priors)
)]

dodge_width <- 0.82
n_priors <- length(priors)

results_selected[, x_bar :=
                   as.integer(Sequence) +
                   (as.integer(Prior) - (n_priors + 1) / 2) *
                   dodge_width / n_priors
]

R_plot_max <- 10
R_grid <- sort(unique(c(seq(0, R_plot_max, length.out = 2001), 10)))

prior_density_df <- do.call(rbind, lapply(names(priors), function(prior_name) {
  data.frame(
    R = R_grid,
    Density = priors[[prior_name]]$pdf(R_grid),
    Prior = prior_name,
    stringsAsFactors = FALSE
  )
}))
prior_density_df$Prior <- factor(prior_density_df$Prior,
                                levels = names(priors))

common_theme <- theme_figure()

p_prior <- ggplot(prior_density_df,
                  aes(x = R, y = Density, colour = Prior)) +
  geom_line(linewidth = 0.95) +
  
  geom_point(
    data = data.frame(
      R = c(0, 0),
      Density = c(0, 0),
      Method = c("ML", "TM")
    ),
    aes(x = R, y = Density, shape = Method),
    inherit.aes = FALSE,
    alpha = 0,
    show.legend = TRUE
  ) +
  
  scale_colour_manual(values = prior_cols, breaks = names(priors)) +
  scale_shape_manual(values = c("ML" = 1, "TM" = 1)) +
  
  guides(
    colour = guide_legend(title = "Prior", order = 1),
    shape = guide_legend(
      title = "Method", order = 2,
      override.aes = list(alpha = 1, colour = "black")
    )
  ) +
  
  scale_x_continuous(
    limits = c(0, R_plot_max),
    labels = function(x) trimws(formatC(x, format = "fg", digits = 2))
  ) +
  scale_y_continuous(
    labels = function(x) trimws(formatC(x, format = "fg", digits = 2))
  ) +
  
  labs(x = expression(paste("Reproduction number (", italic(R)[0], ")")),
       y = "Prior probability density") +
  common_theme

method_point_size <- 1.2
p_pmo <- ggplot(results_selected,
                aes(x = x_bar, y = PMO, fill = Prior)) +
  
  geom_col(width = 0.78 / n_priors, alpha = 0.7) +
  
  geom_point(
    aes(x = x_bar - 0.065, y = TM, shape = "TM"),
    colour = PMO_COLOURS[["TM"]],
    size = method_point_size,
    na.rm = TRUE
  ) +
  
  geom_point(
    aes(x = x_bar + 0.065, y = ML, shape = "ML"),
    colour = PMO_COLOURS[["ML"]],
    size = method_point_size,
    # stroke = 0.65,
    na.rm = TRUE
  ) +
  
  scale_shape_manual(
    name = "Method",
    values = c("ML" = 16, "TM" = 16)
  ) +
  
  scale_fill_manual(
    values = prior_cols,
    breaks = names(priors)
  ) +
  
  scale_x_continuous(
    breaks = seq_along(Ys),
    labels = levels(results_selected$Sequence)
  ) +
  
  scale_y_continuous(
    # breaks = seq(0, 1, by = 0.2),
    labels = function(x)
      trimws(formatC(x, format = "fg", digits = 2))
  ) +
  
  coord_cartesian(ylim = c(0, 1)) +
  
  labs(
    x = "Observed incidence",
    y = "PMO"
  ) +
  
  common_theme +
  
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    # panel.grid.major.x = element_blank(),
    legend.position = "none"
  )

p_prior <- inline_figure_title(p_prior + labs(tag = "(a)"))
p_pmo <- inline_figure_title(p_pmo + labs(tag = "(b)"))
p <- patchwork::wrap_plots(p_prior, p_pmo, ncol = 1)

if (interactive()) print(p)

out_dir <- file.path("results", "prior_comparison")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

width_mm <- 100
height_mm <- 140
ggsave(file.path(out_dir, "analytic_pmo_three_priors.png"),
       plot = p, width = width_mm, height = height_mm, units = "mm",
       dpi = 300, bg = "white")
save_figure(p, file.path(out_dir, "analytic_pmo_three_priors.pdf"),
              width = width_mm, height = height_mm)
save_figure(p, file.path(out_dir, "analytic_pmo_three_priors.tif"),
              width = width_mm, height = height_mm)
data.table::fwrite(results_selected,
                   file.path(out_dir, "analytic_pmo_three_priors.csv"))
