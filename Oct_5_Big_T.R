# Load necessary libraries
library(quantreg)  # rq for quantile regression
library(L1pack)    # lad function for LAD regression

set.seed(123)  # Fix seed for reproducibility

# Function to generate the data with noise
generate_data <- function(T, beta_true, sigma0) {
  rlaplace <- function(n, scale) {
    return(rexp(n, rate = 1/scale) - rexp(n, rate = 1/scale))
  }
  e <- rlaplace(T, scale = sigma0)  # Laplace noise
  X <- cbind(1, 1:T)  # Design matrix for y = beta_1 + beta_2 * t
  y <- X %*% beta_true + e
  return(list(X = X, y = y))
}

# List of sample sizes
sample_sizes <- c(1000, 5000, 10000, 20000, 50000)

# True values of beta
beta_true <- c(1, 2)

# Storage for results
results <- list()

# Number of simulations for each T
N <- 1000

# Estimate beta using different methods
estimate_beta <- function(X, y) {
  # Create a data frame for the LAD method and rq method
  data <- data.frame(y = y, t = 1:nrow(X))  # Create a data frame with y and t
  
  # 1. rq method from quantreg
  rq_fit <- rq(y ~ t, data = data, tau = 0.5)  # Use the formula interface
  beta_rq <- coef(rq_fit)
  
  # 2. lad method from L1pack
  lad_fit <- lad(y ~ t, data = data)  # Use the formula interface for LAD
  beta_lad <- coef(lad_fit)
  
  # 3. Barrodale & Roberts (BR) method using lad with "BR" option
  lad_br_fit <- lad(y ~ t, data = data, method = "BR")  # Use the formula interface for BR
  beta_br <- coef(lad_br_fit)
  
  # 4. Iteratively Reweighted Least Squares (IRLS)
  beta_irls <- irls_lad(as.matrix(X), y)  # Your implemented IRLS function
  
  return(list(rq = beta_rq, lad = beta_lad, br = beta_br, irls = beta_irls))
}

# Loop through different values of T
for (T in sample_sizes) {
  deltas_list <- list()  # Store deltas for each simulation
  
  for (sim in 1:N) {
    data <- generate_data(T, beta_true, sigma0 = 1)
    X <- data$X
    y <- data$y
    beta_estimates <- estimate_beta(X, y)
    
    # Compute sqrt(T)(beta^*(T) - beta_true)
    deltas <- lapply(beta_estimates, function(beta_hat) sqrt(T) * (beta_hat - beta_true))
    
    # Store results for this simulation
    deltas_list[[sim]] <- deltas
  }
  
  # Aggregate results for this T
  results[[as.character(T)]] <- lapply(deltas_list, function(d) sapply(d, unlist))  # Unlist deltas
}

# Convert results to a usable format for plotting and comparison
deltas_1 <- sapply(results, function(d) sapply(d, `[`, 1))  # Extract beta_1 deltas
deltas_2 <- sapply(results, function(d) sapply(d, `[`, 2))  # Extract beta_2 deltas

# Plot the behavior of sqrt(T)(beta_1^*(T) - beta_1(true)) and sqrt(T)(beta_2^*(T) - beta_2(true))
par(mfrow = c(1, 2))

# Set up colors for different methods
colors <- c("blue", "red", "green", "purple")

# Plot for beta_1^*
plot(sample_sizes, abs(deltas_1[1, ]), type = "b", col = colors[1], pch = 19, 
     xlab = "T", ylab = expression(sqrt(T) * (beta[1]^"*" - beta[1]^true)), 
     main = expression(paste("Estimates of ", sqrt(T), "(beta[1]^* - beta[1]^true)")))
lines(sample_sizes, abs(deltas_1[2, ]), type = "b", col = colors[2], pch = 19)
lines(sample_sizes, abs(deltas_1[3, ]), type = "b", col = colors[3], pch = 19)
lines(sample_sizes, abs(deltas_1[4, ]), type = "b", col = colors[4], pch = 19)

# Add a legend
legend("topright", legend = rownames(deltas_1), col = colors, pch = 19)

# Plot for beta_2^*
plot(sample_sizes, abs(deltas_2[1, ]), type = "b", col = colors[1], pch = 19, 
     xlab = "T", ylab = expression(sqrt(T) * (beta[2]^"*" - beta[2]^true)), 
     main = expression(paste("Estimates of ", sqrt(T), "(beta[2]^* - beta[2]^true)")))
lines(sample_sizes, abs(deltas_2[2, ]), type = "b", col = colors[2], pch = 19)
lines(sample_sizes, abs(deltas_2[3, ]), type = "b", col = colors[3], pch = 19)
lines(sample_sizes, abs(deltas_2[4, ]), type = "b", col = colors[4], pch = 19)

# Add a legend
legend("topright", legend = rownames(deltas_2), col = colors, pch = 19)
