# Simulate data

set.seed(123)

T <- 100

a_0 <- 1
b_0 <- 2
sigma_0 <- 1

epsilon <- rnorm(T-1, mean = 0, sd = sigma_0)

y <- numeric(T)
e <- numeric(T)

e[1] <- rnorm(1)
y[1] <- a_0 + b_0*1 + e[1]

for (t in 2:T) {
  e[t] <- 0.5*e[t-1]+epsilon[t-1]
  y[t] <- a_0 + b_0*t + e[t]
}

# Define objective function

objGaussian <- function(params, y){
  a <- params[1]
  b <- params[2]
  psi <- params[3]
  
  residuals <- y[2:T]-a-b*(2:T)-psi*(y[1:(T-1)]-a-b*(1:(T-1)))
  sum(residuals^2)/T
}

# Optimize parameters

init_par <- c(a = 0, b = 0, psi = 0)

fitGaussian <- optim(par = init_par, fn = objGaussian, y = y)

# Estimate Sigma

a_hat <- fitGaussian$par[1]
b_hat <- fitGaussian$par[2]
psi_hat <- fitGaussian$par[3]

residuals <- y[2:T]-a_hat-b_hat*(2:T)-psi_hat*(y[1:(T-1)]-a_hat-b_hat*(1:(T-1)))
sigma_hat_sq <- sum(residuals^2)/T

