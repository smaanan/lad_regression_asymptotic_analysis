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
N <- 1000

# Set up parallel backend with number of cores available
cl <- makeCluster(detectCores() - 1) # Leave one core free
registerDoParallel(cl)

# Perform parallelized simulations for each T
results_parallel <- foreach(t_idx = seq_along(sample_sizes), .packages = c('quantreg', 'L1pack')) %dopar% {
  
  T <- sample_sizes[t_idx]
  cov_11 <- numeric(N)
  cov_12 <- numeric(N)
  cov_22 <- numeric(N)
  
  for (n in 1:N) {
    data <- generate_data(T, beta_true, sigma0 = 1)
    X <- data$X
    y <- data$y
    
    # Estimate using rq method (quantile regression)
    rq_fit <- rq(y ~ X[, 2])
    beta_rq <- coef(rq_fit)
    
    # Calculate the empirical covariance for rq
    delta_rq_1 <- sqrt(T) * (beta_rq[1] - beta_true[1])
    delta_rq_2 <- T^(3/2) * (beta_rq[2] - beta_true[2])
    
    cov_11[n] <- delta_rq_1^2
    cov_12[n] <- delta_rq_1 * delta_rq_2
    cov_22[n] <- delta_rq_2^2
  }
  
  return(list(cov_11 = cov_11, cov_12 = cov_12, cov_22 = cov_22))
}

# Stop the cluster
stopCluster(cl)

# Collect results and compute the empirical means across simulations
mean_cov_11_parallel <- sapply(results_parallel, function(res) mean(res$cov_11))
mean_cov_12_parallel <- sapply(results_parallel, function(res) mean(res$cov_12))
mean_cov_22_parallel <- sapply(results_parallel, function(res) mean(res$cov_22))

# Theoretical values
theoretical_cov_11 <- 4
theoretical_cov_12 <- -6
theoretical_cov_22 <- 12

# Differences between empirical and theoretical values
diff_11_parallel <- abs(mean_cov_11_parallel - theoretical_cov_11)
diff_12_parallel <- abs(mean_cov_12_parallel - theoretical_cov_12)
diff_22_parallel <- abs(mean_cov_22_parallel - theoretical_cov_22)

# Combine data into a data frame for plotting
plot_data_parallel <- data.frame(
  T = rep(sample_sizes, 3),
  Difference = c(diff_11_parallel, diff_12_parallel, diff_22_parallel),
  Term = factor(rep(c("C(1,1)", "C(1,2)", "C(2,2)"), each = length(sample_sizes)))
)

# Plot the differences using ggplot
ggplot(plot_data_parallel, aes(x = T, y = Difference, color = Term)) +
  geom_line(linewidth = 1) +
  geom_point(size = 2) +
  facet_wrap(~Term, scales = "free_y", nrow = 1) +
  scale_x_continuous(trans = "log10") +
  labs(title = "Difference Between Empirical and Theoretical Covariance Terms (Parallel)",
       x = "T (log scale)", y = "Absolute Difference") +
  theme_minimal()
