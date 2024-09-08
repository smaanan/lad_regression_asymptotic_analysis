objective_a <- function(a, y, b, psi) {
  residuals <- y[2:T] - a - b * (2:T) - psi * (y[1:(T-1)] - a - b * (1:(T-1)))
  sum(residuals^2) / T
}

objective_b <- function(b, y, a, psi) {
  residuals <- y[2:T] - a - b * (2:T) - psi * (y[1:(T-1)] - a - b * (1:(T-1)))
  sum(residuals^2) / T
}

objective_psi <- function(psi, y, a, b) {
  residuals <- y[2:T] - a - b * (2:T) - psi * (y[1:(T-1)] - a - b * (1:(T-1)))
  sum(residuals^2) / T
}

optimize_a <- function(y, b, psi) {
  optimize(f = function(a) objective_a(a, y, b, psi), interval = c(-100, 100))$minimum
}

optimize_b <- function(y, a, psi) {
  optimize(f = function(b) objective_b(b, y, a, psi), interval = c(-100, 100))$minimum
}

optimize_psi <- function(y, a, b) {
  optimize(f = function(psi) objective_psi(psi, y, a, b), interval = c(-100, 100))$minimum
}

max_iterations <- 10000
tolerance <- 1e-6

# Initialize old values
a_old <- 0
b_old <- 0
psi_old <- 0

for (i in 1:max_iterations) {
  a_new <- optimize_a(y, b_old, psi_old)
  b_new <- optimize_b(y, a_new, psi_old)
  psi_new <- optimize_psi(y, a_new, b_new)
  
  if (max(abs(c(a_new - a_old, b_new - b_old, psi_new - psi_old))) < tolerance) {
    break
  }
  
  a_old <- a_new
  b_old <- b_new
  psi_old <- psi_new
}

a_new
b_new
psi_new

