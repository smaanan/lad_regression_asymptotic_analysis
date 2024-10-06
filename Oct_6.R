# Load necessary libraries
library(quantreg)  # rq for quantile regression
library(L1pack)    # lad function for LAD regression
library(doParallel) # for parallel processing
library(foreach)   # for looping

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
# sample_sizes <- c(1000, 5000, 10000, 20000, 50000)
sample_sizes <- c(100, 200, 500, 1000, 2000)

# True values of beta
beta_true <- c(1, 2)

# Storage for results
results <- list()

# Number of simulations for each T
N <- 1000  # Adjust N to a lower value for now

# Set up parallel backend
cl <- makeCluster(detectCores() - 1) # Leave one core free
registerDoParallel(cl)

# Track time for each T value
for (T in sample_sizes) {
  start_time <- Sys.time()  # Start timer
  
  # Perform simulations in parallel
  deltas_list <- foreach(sim = 1:N, .combine = 'c', .packages = c('quantreg', 'L1pack')) %dopar% {
    data <- generate_data(T, beta_true, sigma0 = 1)
    X <- data$X
    y <- data$y
    beta_estimates <- estimate_beta(X, y)
    
    # Compute sqrt(T)(beta^*(T) - beta_true)
    deltas <- lapply(beta_estimates, function(beta_hat) sqrt(T) * (beta_hat - beta_true))
    return(deltas)
  }
  
  # Aggregate results for this T
  results[[as.character(T)]] <- deltas_list
  
  # Stop timer and print time taken
  end_time <- Sys.time()
  time_taken <- end_time - start_time
  cat("Time taken for T =", T, "with N =", N, "iterations: ", time_taken, "\n")
}

# Stop the cluster
stopCluster(cl)


################################################################################
################ VISUALIZE THE RESULTS #########################################
################################################################################

# Function to extract the relevant deltas for beta_1 and beta_2
extract_deltas <- function(deltas_list, N) {
  deltas_1 <- matrix(NA, nrow = N, ncol = 4)  # Storage for beta_1 results (for all 4 methods)
  deltas_2 <- matrix(NA, nrow = N, ncol = 4)  # Storage for beta_2 results (for all 4 methods)
  
  for (i in 1:N) {
    deltas_1[i, ] <- unlist(lapply(deltas_list[[i]], `[`, 1))  # Extract beta_1 deltas
    deltas_2[i, ] <- unlist(lapply(deltas_list[[i]], `[`, 2))  # Extract beta_2 deltas
  }
  
  return(list(deltas_1 = deltas_1, deltas_2 = deltas_2))
}

# Create empty lists to store results for each T
all_deltas_1 <- list()
all_deltas_2 <- list()

# Loop over sample sizes to structure the results
for (T in sample_sizes) {
  deltas <- extract_deltas(results[[as.character(T)]], N)
  all_deltas_1[[as.character(T)]] <- deltas$deltas_1  # Store beta_1 deltas
  all_deltas_2[[as.character(T)]] <- deltas$deltas_2  # Store beta_2 deltas
}


# Function to compute means and standard deviations
compute_summary_stats <- function(delta_matrix) {
  means <- colMeans(delta_matrix)
  sds <- apply(delta_matrix, 2, sd)
  return(list(means = means, sds = sds))
}

# Calculate summary statistics for each T and method
means_1 <- sapply(all_deltas_1, function(delta_matrix) compute_summary_stats(delta_matrix)$means)
means_2 <- sapply(all_deltas_2, function(delta_matrix) compute_summary_stats(delta_matrix)$means)
sds_1 <- sapply(all_deltas_1, function(delta_matrix) compute_summary_stats(delta_matrix)$sds)
sds_2 <- sapply(all_deltas_2, function(delta_matrix) compute_summary_stats(delta_matrix)$sds)

# Transpose the results for easier plotting
means_1 <- t(means_1)
means_2 <- t(means_2)
sds_1 <- t(sds_1)
sds_2 <- t(sds_2)

# Set up colors for the different methods
colors <- c("blue", "red", "green", "purple")

# Plot for beta_1^*
par(mfrow = c(1, 2))  # Set up 2 side-by-side plots

plot(sample_sizes, abs(means_1[,1]), type = "b", col = colors[1], pch = 19, ylim = c(0, max(abs(means_1))),
     xlab = "T", ylab = expression(sqrt(T) * (beta[1]^"*" - beta[1]^true)), 
     main = expression(paste("Estimates of ", sqrt(T), "(beta[1]^* - beta[1]^true)")))

# Add lines for other methods
for (i in 2:4) {
  lines(sample_sizes, abs(means_1[,i]), type = "b", col = colors[i], pch = 19)
}

# Add a legend
legend("topright", legend = c("rq", "lad", "br", "irls"), col = colors, pch = 19)

# Plot for beta_2^*
plot(sample_sizes, abs(means_2[,1]), type = "b", col = colors[1], pch = 19, ylim = c(0, max(abs(means_2))),
     xlab = "T", ylab = expression(sqrt(T) * (beta[2]^"*" - beta[2]^true)), 
     main = expression(paste("Estimates of ", sqrt(T), "(beta[2]^* - beta[2]^true)")))

# Add lines for other methods
for (i in 2:4) {
  lines(sample_sizes, abs(means_2[,i]), type = "b", col = colors[i], pch = 19)
}

# Add a legend
legend("topright", legend = c("rq", "lad", "br", "irls"), col = colors, pch = 19)

# Plot with error bars for beta_1^*
plot(sample_sizes, abs(means_1[,1]), type = "b", col = colors[1], pch = 19, ylim = c(0, max(abs(means_1))),
     xlab = "T", ylab = expression(sqrt(T) * (beta[1]^"*" - beta[1]^true)), 
     main = expression(paste("Estimates of ", sqrt(T), "(beta[1]^* - beta[1]^true)")))
arrows(sample_sizes, abs(means_1[,1] - sds_1[,1]), sample_sizes, abs(means_1[,1] + sds_1[,1]), 
       angle = 90, code = 3, length = 0.1, col = colors[1])

# Repeat for the other methods if necessary...


