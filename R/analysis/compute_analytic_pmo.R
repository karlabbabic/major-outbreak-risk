# Analytic PMO calculation

library(data.table)

w <- read.csv("plot_inputs/serial_interval_weights.csv")$original

# Major outbreak probability given R
compute_major_outbreak_prob <- function(R, I, w, tol = 1e-12, max_iter = 1000) {
  if (R <= 1) return(0)
  I <- as.numeric(I)
  T <- length(I)
  
  if (T > 1) {
    w <- w[seq_len(T - 1)]
  } else {
    w <- numeric(0)
  }
  
  # For R > 1, solve p = 1 - exp(-R * p) for the positive survival probability p.
  # Use expm1() for numerical accuracy when p is close to zero
  survival <- uniroot(
    function(p) -expm1(-R * p) - p,
    interval = c(.Machine$double.eps, 1),
    tol = tol,
    maxiter = max_iter
  )$root
  q <- 1 - survival
  
  prob_no_outbreak <- 1
  
  for (t in seq_len(T)) {
    if (t == T) {
      term <- q^I[t]
    } else {
      w_slice <- w[1:(T - t)]
      term <- (exp(R * (1 - sum(w_slice)) * (q - 1)))^I[t]
    }
    prob_no_outbreak <- prob_no_outbreak * term
  }
  
  1 - prob_no_outbreak
}

compute_likelihood <- function(R, I, w) {
  I <- as.numeric(I)
  T <- length(I)
  
  if (T > 1) {
    w <- w[seq_len(T - 1)]
  } else {
    w <- numeric(0)
  }
  
  likelihood <- 1
  
  if (T >= 2) {
    for (t in 2:T) {
      lambda_t <- 0
      for (s in 1:(t - 1)) {
        lambda_t <- lambda_t + R * I[t - s] * w[s]
      }
      likelihood <- likelihood * dpois(I[t], lambda = lambda_t)
    }
  }
  
  likelihood
}

prior_R <- function(L = 0, U = 10) {
  list(
    pdf = function(R) ifelse(R >= L & R <= U, 1 / (U - L), 0),
    support = c(L, U)
  )
}

# Unnormalised posterior
posterior_R <- function(R, I, w, prior) {
  compute_likelihood(R, I, w) * prior$pdf(R)
}

# Split integration at R = 1, where the conditional PMO starts to become positive
integrate_R <- function(f, lower, upper, ...) {
  bounds <- sort(unique(c(lower, upper, if (lower < 1 && upper > 1) 1)))
  pieces <- lapply(seq_len(length(bounds) - 1L), function(i)
    integrate(f, lower = bounds[i], upper = bounds[i + 1L], ...))
  list(value = sum(vapply(pieces, function(x) x$value, numeric(1))),
       abs.error = sum(vapply(pieces, function(x) x$abs.error, numeric(1))),
       subdivisions = sum(vapply(pieces, function(x) x$subdivisions, numeric(1))))
}

# Average the conditional PMO over the posterior distribution of R
compute_analytic_outbreak_prob <- function(I, w, prior) {
  I <- as.numeric(I)
  stopifnot(length(w) >= length(I) - 1)
  
  if (length(I) > 1) {
    w_use <- w[seq_len(length(I) - 1)]
  } else {
    w_use <- numeric(0)
  }
  
  a <- prior$support[1]
  b <- prior$support[2]
  
  integrand <- Vectorize(function(R) {
    posterior_R(R, I, w_use, prior) *
      compute_major_outbreak_prob(R, I, w_use)
  })
  
  normaliser <- Vectorize(function(R) {
    posterior_R(R, I, w_use, prior)
  })
  
  norm_constant <- integrate_R(
    normaliser,
    lower = a,
    upper = b,
    rel.tol = 1e-10,
    abs.tol = 0,
    subdivisions = 1000L
  )$value
  
  result <- integrate_R(
    integrand,
    lower = a,
    upper = b,
    rel.tol = 1e-10,
    abs.tol = 0,
    subdivisions = 1000L
  )$value / norm_constant
  
  result
}

# example: compute_analytic_outbreak_prob(I = c(1,2,0),
#                                w = w,
#                                prior = prior_R(0,10))

