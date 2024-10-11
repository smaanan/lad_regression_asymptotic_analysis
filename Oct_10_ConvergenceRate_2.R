# Load necessary libraries
library(quantreg)  # rq for quantile regression
library(L1pack)    # lad function for LAD regression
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
N <- 1000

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

# Calculate the empirical variances of T^1/2(beta_1^* - beta_1_true) and T^3/2(beta_2^* - beta_2_true)
var_1 <- sapply(results, function(x) var(x[, 1]))  # Variance of delta_rq_1
var_2 <- sapply(results, function(x) var(x[, 2]))  # Variance of delta_rq_2

# Theoretical variances
theoretical_var_1 <- 4
theoretical_var_2 <- 12

# Differences between empirical and theoretical variances
diff_var_1 <- abs(var_1 - theoretical_var_1)
diff_var_2 <- abs(var_2 - theoretical_var_2)

# Plot the convergence of variances over sample sizes
par(mfrow = c(1, 2))

# Plot 1: Absolute difference for variance of T^1/2(beta_1^*)
plot(sample_sizes, diff_var_1, type = "b", col = "blue", pch = 19, lwd = 2, 
     xlab = "Sample Size (T)", ylab = "Absolute Difference", 
     main = expression(paste("|Var(T^{1/2}(", beta[1]^"*" ,"-", beta[1]^true ,")) - 4|")))
grid()

# Plot 2: Absolute difference for variance of T^3/2(beta_2^*)
plot(sample_sizes, diff_var_2, type = "b", col = "red", pch = 19, lwd = 2, 
     xlab = "Sample Size (T)", ylab = "Absolute Difference", 
     main = expression(paste("|Var(T^{3/2}(", beta[2]^"*" ,"-", beta[2]^true ,")) - 12|")))
grid()

# Reset plot layout
par(mfrow = c(1, 1))


# Compute the rate of decrease for the difference
rate_of_decrease <- function(differences, sample_sizes) {
  rates <- numeric(length(differences) - 1)
  for (i in 1:(length(differences) - 1)) {
    rates[i] <- (differences[i + 1] - differences[i]) / (sample_sizes[i + 1] - sample_sizes[i])
  }
  return(rates)
}

# Calculate rate of decrease for diff_11 and diff_22 (beta_1^* and beta_2^*)
rate_diff_11 <- rate_of_decrease(diff_11, sample_sizes)
rate_diff_22 <- rate_of_decrease(diff_22, sample_sizes)

# Create a new sample sizes vector for plotting rates (because we lose 1 element)
sample_sizes_rates <- sample_sizes[-1]


# Set up the PNG file for saving the plots
png("plotsConvergence.png", width = 1200, height = 600, res = 150)

# Set up 1x2 plotting layout
par(mfrow = c(1, 2))  # 1 row, 2 columns layout

# Define limits for the first plot
ylim_1 <- range(diff_11, diff_22)

# Plot for difference in variance
plot(sample_sizes, diff_11, type = "b", col = "blue", pch = 19, lwd = 2,
     xlab = "Sample Size (T)", ylab = "Absolute Difference (log)",
     main = expression(paste("Difference in Variance of ",C[11]," and ",C[22])), log = "y", ylim = ylim_1)
grid()

# Add second line for C[22]
lines(sample_sizes, diff_22, type = "b", col = "red", pch = 19, lwd = 2)

# Add legend
legend("topright", legend = c(expression(C[11]), expression(C[22])), col = c("blue", "red"), pch = 19, lwd = 2)

# Define limits for the second plot
ylim_2 <- range(c(abs(rate_diff_11), abs(rate_diff_22)))

# Plot for rate of decrease
plot(sample_sizes_rates, abs(rate_diff_22), type = "b", col = "red", pch = 19, lwd = 2,
     xlab = "Sample Size (T)", ylab = "Rate of Decrease (log)", 
     main = expression(paste("Rate of Decrease for ",C[11]," and ",C[22])), log = "y", ylim = ylim_2)

# Add second line for C[11]
lines(sample_sizes_rates, abs(rate_diff_11), type = "b", col = "blue", pch = 19, lwd = 2)
grid()

# Add a legend to the second plot
legend("topright", legend = c(expression(C[11]), expression(C[22])), col = c("blue", "red"), lwd = 2, pch = 19)

# Reset plotting layout
par(mfrow = c(1, 1))

# Close the PNG device
dev.off()
