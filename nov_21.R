## Numerical check: LAD (tau = 0.5) with a quadratic trend and Gaussian AR(1) errors
## Compares the empirical variance with (a) the i.i.d. formula and (b) the long-run-variance formula
## Requires: install.packages("quantreg")

library(quantreg)
set.seed(7)

n    <- 1000      # sample size
reps <- 500       # Monte Carlo replications
tau  <- 0.5       # closed form for omega^2 below is valid for tau = 0.5 and Gaussian errors
burn <- 300       # burn-in for the AR(1) process
beta <- c(2, 1, 1)

u <- (1:n) / n    # rescaled time t/n: then n * Var(beta_hat_scaled_j) = n^(2j+1) * Var(beta_hat_j)

# Hilbert matrix H_3 and its inverse
H  <- outer(0:2, 0:2, function(i, j) 1 / (i + j + 1))
Hi <- solve(H)

run_one <- function(phi) {
  est <- matrix(NA_real_, reps, 3)
  for (r in 1:reps) {
    eps <- rnorm(n + burn)
    e   <- as.numeric(stats::filter(eps, phi, method = "recursive"))[-(1:burn)]
    y   <- beta[1] + beta[2] * u + beta[3] * u^2 + e
    est[r, ] <- coef(rq(y ~ u + I(u^2), tau = tau, method = "br"))
  }
  
  # Theory (N(0,1) innovations, so the marginal sd of e_t is 1/sqrt(1 - phi^2))
  sd_e   <- 1 / sqrt(1 - phi^2)
  f0     <- 1 / (sd_e * sqrt(2 * pi))               # marginal density of e_t at its median
  k      <- 1:300
  omega2 <- 0.25 + (1 / pi) * sum(asin(phi^k))      # long-run variance (Sheppard's formula)
  
  data.frame(
    coefficient   = c("beta_0", "beta_1", "beta_2"),
    empirical     = n * apply(est, 2, var),
    iid_formula   = tau * (1 - tau) / f0^2 * diag(Hi),
    LRV_formula   = omega2 / f0^2 * diag(Hi)
  ) -> out
  attr(out, "omega2") <- omega2
  out
}

for (phi in c(0, 0.6)) {
  res <- run_one(phi)
  cat(sprintf("\nphi = %.1f   omega^2 = %.3f (i.i.d. value: 0.250)\n", phi, attr(res, "omega2")))
  print(round(res[, -1], 1), row.names = FALSE)
}
