# Load necessary libraries
library(quantreg)  # rq for quantile regression
library(L1pack)    # lad function for LAD regression
library(ggplot2)
library(dplyr)
library(doParallel)  # For parallel computing
library(foreach)     # For running loops in parallel

set.seed(123)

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

# Number of simulations
N <- 5000

# Set up parallel backend with number of cores available
cl <- makeCluster(detectCores() - 1) # Leave one core free
registerDoParallel(cl)

# Initialize a list to store results for each sample size
results <- list()

# Loop through different values of T
for (T in sample_sizes) {
  start_time <- Sys.time() 
  # Perform parallelized simulations for each T
  deltas_list <- foreach(sim = 1:N, .combine = 'rbind', .packages = c('quantreg', 'L1pack')) %dopar% {
    data <- generate_data(T, beta_true, sigma0 = 1)
    X <- data$X
    y <- data$y
    
    # Estimate using rq method (quantile regression)
    rq_fit <- rq(y ~ X[, 2])
    beta_rq <- coef(rq_fit)
    
    # Calculate the empirical covariance for rq
    delta_rq_1 <- sqrt(T) * (beta_rq[1] - beta_true[1])
    delta_rq_2 <- T^(3/2) * (beta_rq[2] - beta_true[2])
    
    return(c(delta_rq_1, delta_rq_2))  # Return the deltas
  }
  
  # Store the results for this sample size
  results[[as.character(T)]] <- deltas_list
  end_time <- Sys.time()
  time_taken <- end_time - start_time
  cat("Time taken for T =", T, "with N =", N, "iterations: ", time_taken, "\n")
}

# Stop the cluster
stopCluster(cl)

# Calculate the empirical covariances based on the collected results
cov_11 <- sapply(results, function(x) mean(x[, 1]^2))  # Variance of delta_rq_1
cov_12 <- sapply(results, function(x) mean(x[, 1] * x[, 2]))  # Covariance
cov_22 <- sapply(results, function(x) mean(x[, 2]^2))  # Variance of delta_rq_2



# Theoretical values
theoretical_cov_11 <- 4
theoretical_cov_12 <- -6
theoretical_cov_22 <- 12

# Differences between empirical and theoretical values
diff_11 <- abs(cov_11 - theoretical_cov_11)
diff_12 <- abs(cov_12 - theoretical_cov_12)
diff_22 <- abs(cov_22 - theoretical_cov_22)

# Combine data into a data frame for plotting
plot_data <- data.frame(
  T = rep(sample_sizes, 3),
  Difference = c(diff_11, diff_12, diff_22),
  Term = factor(rep(c("C(1,1)", "C(1,2)", "C(2,2)"), each = length(sample_sizes)))
)

# Plot the differences using ggplot
ggplot(plot_data, aes(x = T, y = Difference, color = Term)) +
  geom_line(linewidth = 1) +
  geom_point(size = 2) +
  facet_wrap(~Term, scales = "free_y", nrow = 1) +
  scale_x_continuous(trans = "log10") +
  labs(title = "Difference Between Empirical and Theoretical Covariance Terms (Parallel)",
       x = "T (log scale)", y = "Absolute Difference") +
  theme_minimal()


par(mfrow = c(1, 3))

# Plot 1: Absolute difference for Cov_11
plot(sample_sizes, diff_11, type = "b", col = "black", pch = 19, lwd = 2, bg = "gray", lty = 2,
     xlab = "Sample Size (T)", ylab = "Absolute Difference", 
     main = expression(paste("|",C[11]-4,"|")))
grid()
# Plot 2: Absolute difference for Cov_22
plot(sample_sizes, diff_12, type = "b", col = "black", pch = 19, lwd = 2, bg = "gray", lty = 2,
     xlab = "Sample Size (T)", ylab = "Absolute Difference", 
     main = expression(paste("|",C[12]+6,"|")))
grid()
# Plot 3: Absolute difference for Cov_12 (off-diagonal)
plot(sample_sizes, diff_22, type = "b", col = "black", pch = 19, lwd = 2, bg = "gray", lty = 2,
     xlab = "Sample Size (T)", ylab = "Absolute Difference", 
     main = expression(paste("|",C[22]-12,"|")))
grid()
# Reset plotting layout
par(mfrow = c(1, 1))

