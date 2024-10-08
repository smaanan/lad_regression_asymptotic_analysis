# Load necessary libraries
library(quantreg)  # rq for quantile regression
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
sample_sizes <- c(1000, 2000, 5000, 10000, 20000)
# Define a broader range of sample sizes
# sample_sizes <- seq(100, 10000, by = 500)


# True values of beta
beta_true <- c(1, 2)

# Storage for results
results <- list()

# Function to estimate beta using the rq method with "br" option
estimate_beta <- function(X, y) {
  # Create a data frame for the rq method
  data <- data.frame(y = y, t = 1:nrow(X))  # Create a data frame with y and t
  
  # rq method with "br" option
  rq_br_fit <- rq(y ~ t, data = data, tau = 0.5, method = "br")
  beta_rq_br <- coef(rq_br_fit)
  
  return(beta_rq_br)
}

# Number of simulations for each T
N <- 5000  # Adjust N to a lower value for testing

# Set up parallel backend
cl <- makeCluster(detectCores() - 1) # Leave one core free
registerDoParallel(cl)

# Track time for each T value
for (T in sample_sizes) {
  start_time <- Sys.time()  # Start timer
  
  # Perform simulations in parallel
  deltas_list <- foreach(sim = 1:N, .combine = 'rbind', .packages = c('quantreg')) %dopar% {
    data <- generate_data(T, beta_true, sigma0 = 1)
    X <- data$X
    y <- data$y
    beta_estimate <- estimate_beta(X, y)
    
    # Compute sqrt(T)(beta^*(T) - beta_true)
    deltas <- sqrt(T) * (beta_estimate - beta_true)
    return(deltas)
  }
  
  # Store results in a data frame
  results[[as.character(T)]] <- data.frame(
    sim = 1:N,
    beta_1_delta = deltas_list[, 1],
    beta_2_delta = deltas_list[, 2]
  )
  
  # Stop timer and print time taken
  end_time <- Sys.time()
  time_taken <- end_time - start_time
  cat("Time taken for T =", T, "with N =", N, "iterations: ", time_taken, "\n")
}

# Stop the cluster
stopCluster(cl)

# Now you can access results for each sample size
# Example: View results for T = 100
print(results[["100"]])



# Initialize a list to store summary statistics
summary_results <- list()

# Loop through the results for each sample size
for (T in sample_sizes) {
  # Extract the deltas for the current sample size
  deltas <- results[[as.character(T)]]
  
  # Calculate mean and standard deviation for beta_1 and beta_2 deltas
  summary_stats <- data.frame(
    sample_size = T,
    mean_beta_1_delta = mean(deltas$beta_1_delta),
    sd_beta_1_delta = sd(deltas$beta_1_delta),
    mean_beta_2_delta = mean(deltas$beta_2_delta),
    sd_beta_2_delta = sd(deltas$beta_2_delta)
  )
  
  # Store the summary stats in the list
  summary_results[[as.character(T)]] <- summary_stats
}

# Combine all summary statistics into a single data frame
final_summary <- do.call(rbind, summary_results)

# Print the final summary
print(final_summary)


library(ggplot2)

# Convert final_summary to a long format for plotting
long_summary <- tidyr::pivot_longer(final_summary, 
                                    cols = c(mean_beta_1_delta, mean_beta_2_delta), 
                                    names_to = "parameter", 
                                    values_to = "mean_delta")

ggplot(long_summary, aes(x = sample_size, y = mean_delta, color = parameter)) +
  geom_line() +
  geom_point() +
  scale_x_continuous(breaks = sample_sizes) +
  labs(title = "Mean Deltas by Sample Size",
       x = "Sample Size (T)",
       y = "Mean Delta",
       color = "Parameter") +
  theme_minimal()
