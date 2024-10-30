
# Revised MLE Approximation for beta_2 using Azzouz's suggested likelihood approximation with `optimize`
estimate_mle_approx <- function(y, T, N = 1000) {
  # Generate sample from Laplace for v_samples to approximate integration over e_1
  v_samples <- rexp(N, rate = 1) - rexp(N, rate = 1)
  
  # Compute differences y_t - y_{t-1}
  y_diff <- diff(y)
  
  # Define the approximate log-likelihood function
  approximate_log_likelihood <- function(beta2) {
    log_likelihoods <- sapply(v_samples, function(v) {
      sum_term <- abs(v + y_diff[1] - beta2)
      for (t in 2:length(y_diff)) {
        sum_term <- sum_term + abs(v + sum(y_diff[1:t] - beta2))
      }
      -sum_term  # Returning negative sum for log-likelihood
    })
    mean_log_likelihood <- mean(log_likelihoods) - (T - 1) * log(2)  # Scale by 2^-(T - 1) in log form
    return(mean_log_likelihood)
  }
  
  # Define the negative log-likelihood for optimization
  nll_approx <- function(beta2) -approximate_log_likelihood(beta2)
  
  # Run optimization using `optimize`
  optim_result <- optimize(nll_approx, interval = c(1, 3), tol = 1e-8)  # Adjust interval as needed
  
  # Return the optimized beta_2 estimate
  return(optim_result$minimum)
}


# Revised MLE Approximation for beta_2 with LLN normalization by 1/N
estimate_mle_approx <- function(y, T, N = 1000) {
  # Generate sample from Laplace for v_samples to approximate integration over e_1
  v_samples <- rexp(N, rate = 1) - rexp(N, rate = 1)
  
  # Compute differences y_t - y_{t-1}
  y_diff <- diff(y)
  
  # Define the approximate log-likelihood function with LLN normalization
  approximate_log_likelihood <- function(beta2) {
    log_likelihoods <- sapply(v_samples, function(v) {
      sum_term <- abs(v + y_diff[1] - beta2)
      for (t in 2:length(y_diff)) {
        sum_term <- sum_term + abs(v + sum(y_diff[1:t] - beta2))
      }
      -sum_term  # Returning negative sum for log-likelihood
    })
    mean_log_likelihood <- (mean(log_likelihoods) - (T - 1) * log(2)) / N  # Apply 1/N normalization
    return(mean_log_likelihood)
  }
  
  # Define the negative log-likelihood for optimization
  nll_approx <- function(beta2) -approximate_log_likelihood(beta2)
  
  # Run optimization using `optimize`
  optim_result <- optimize(nll_approx, interval = c(1, 3), tol = 1e-8)  # Adjust interval as needed
  
  # Return the optimized beta_2 estimate
  return(optim_result$minimum)
}

