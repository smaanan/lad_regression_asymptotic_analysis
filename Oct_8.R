# Load necessary libraries
library(quantreg)  # rq for quantile regression
library(L1pack)    # lad function for LAD regression
library(doParallel) # for parallel processing
library(foreach)   # for looping
library(ggplot2)   # for plotting

# Set seed for reproducibility
set.seed(123)

# Function to generate data with Laplace noise
generate_data <- function(T, beta_true, sigma0) {
  rlaplace <- function(n, scale) {
    return(rexp(n, rate = 1/scale) - rexp(n, rate = 1/scale))
  }
  e <- rlaplace(T, scale = sigma0)  # Laplace noise
  X <- cbind(1, 1:T)  # Design matrix for y = beta_1 + beta_2 * t
  y <- X %*% beta_true + e
  return(list(X = X, y = y))
}

# Function to estimate beta using different methods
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
  # beta_irls <- irls_lad(as.matrix(X), y)  # Your implemented IRLS function
  
  return(list(rq = beta_rq, lad = beta_lad, br = beta_br))
}

# List of sample sizes to simulate
sample_sizes <- c(1000, 5000, 10000, 20000, 50000)

# True values of beta
beta_true <- c(1, 2)

# Number of simulations for each T
N <- 1000  # Adjust N to a lower value for quick results

# Storage for results
results <- list()

# Set up parallel backend
cl <- makeCluster(detectCores() - 1) # Leave one core free
registerDoParallel(cl)

# Loop through different values of T
for (T in sample_sizes) {
  deltas_list <- foreach(sim = 1:N, .combine = 'rbind', .packages = c('quantreg', 'L1pack')) %dopar% {
    # Generate data
    data <- generate_data(T, beta_true, sigma0 = 1)
    X <- data$X
    y <- data$y
    
    # Estimate beta
    beta_estimates <- estimate_beta(X, y)
    
    # Calculate the terms
    delta_1 <- sqrt(T) * (beta_estimates$rq[1] - beta_true[1])  # For beta_1
    delta_2 <- T^(3/2) * (beta_estimates$rq[2] - beta_true[2])  # For beta_2
    
    return(c(delta_1, delta_2))
  }
  
  # Store results for this T
  results[[as.character(T)]] <- deltas_list
}

# Stop the cluster
stopCluster(cl)

# Convert results to a usable format for covariance calculation
deltas_df <- do.call(rbind, lapply(results, function(d) data.frame(deltas = d)))
colnames(deltas_df) <- c("delta_1", "delta_2")

# Calculate the covariance matrices of the coefficient estimates
cov_results <- lapply(results, function(x) cov(x))

# Construct data frame to store results
cov_df <- data.frame(
  T = sample_sizes,
  cov_12 = sapply(cov_results, function(x) if (is.matrix(x) && nrow(x) >= 2 && ncol(x) >= 2) x[1, 2] else NA),  # cov(Intercept, t)
  var_1 = sapply(cov_results, function(x) if (is.matrix(x) && nrow(x) >= 1 && ncol(x) >= 1) x[1, 1] else NA),   # var(Intercept)
  var_2 = sapply(cov_results, function(x) if (is.matrix(x) && nrow(x) >= 2 && ncol(x) >= 2) x[2, 2] else NA)    # var(t)
)

# Calculate the theoretical values
theoretical_values <- c(4, -6, 12)

# Calculate the differences
cov_df$diff_cov_12 <- cov_df$cov_12 - theoretical_values[2]
cov_df$diff_var_1 <- cov_df$var_1 - theoretical_values[1]
cov_df$diff_var_2 <- cov_df$var_2 - theoretical_values[3]

# Plotting the differences
par(mfrow = c(1, 3))

# Plot for difference in covariance C(1,2)
plot(cov_df$T, cov_df$diff_cov_12, type = "b", col = "blue", pch = 19, 
     xlab = "Sample Size (T)", ylab = "Difference C(1,2) - (-6)", 
     main = "Difference in Cov(β1*, β2*)")
abline(h = 0, col = "red", lty = 2)

# Plot for difference in variance C(1,1)
plot(cov_df$T, cov_df$diff_var_1, type = "b", col = "green", pch = 19, 
     xlab = "Sample Size (T)", ylab = "Difference C(1,1) - 4", 
     main = "Difference in Var(β1*)")
abline(h = 0, col = "red", lty = 2)

# Plot for difference in variance C(2,2)
plot(cov_df$T, cov_df$diff_var_2, type = "b", col = "purple", pch = 19, 
     xlab = "Sample Size (T)", ylab = "Difference C(2,2) - 12", 
     main = "Difference in Var(β2*)")
abline(h = 0, col = "red", lty = 2)
