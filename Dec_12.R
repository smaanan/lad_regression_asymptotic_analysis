library(quantreg)

# Noise generator function
generate_noise <- function(n, scale = 1, type = "Laplace") {
  if (type == "Laplace") {
    return(rexp(n, rate = 1 / scale) - rexp(n, rate = 1 / scale))
  } else if (type == "Gaussian") {
    return(rnorm(n, mean = 0, sd = scale))
  } else if (type == "Cauchy") {
    return(rcauchy(n, scale = scale))
  } else {
    stop("Unsupported noise type")
  }
}

# Generalized data generator function
generate_data <- function(T, beta0, beta1 = NULL, noise) {
  e <- noise[1:T]
  if (is.null(beta1)) {
    y <- beta0 + e
    return(data.frame(y = y))
  } else {
    i <- 1:T
    y <- beta0 + beta1 * i + e
    return(data.frame(y = y, i = i))
  }
}

# LAD fitting function (for Model 2 only)
fit_lad_model2 <- function(data) {
  model <- rq(y ~ i, data = data, tau = 0.5, method = "fn")
  return(coef(model))
}

# Unified function to find T(alpha) for both beta0 and beta1
find_T_alpha_combined <- function(alpha, beta0, beta1 = NULL, scale, noise_type, max_T, N, target) {
  for (T in seq(100, max_T, by = 100)) {
    abs_diff <- replicate(N, {
      noise <- generate_noise(T, scale, noise_type)
      data <- generate_data(T, beta0, beta1, noise)
      
      if (is.null(beta1)) {
        # For beta0, calculate the median for Model 1
        abs(median(data$y) - beta0)
      } else {
        # For beta1, fit LAD for Model 2
        estimates <- fit_lad_model2(data)
        abs(estimates[target] - c(beta0, beta1)[target])
      }
    })
    
    cat(sprintf("Testing %s with noise type: %s at T = %d\n", 
                ifelse(is.null(beta1), "Model1", "Model2"), noise_type, T))
    if (all(abs_diff < T^(-alpha))) {
      return(T)
    }
  }
  return(NA) # If no T is found
}

# Main script for both beta0 and beta1
alpha <- 1/4
beta0 <- 2
beta1 <- 1
scale <- 1
noise_types <- c("Laplace", "Gaussian", "Cauchy")
max_T <- 20000
N <- 1000

# Results for beta0
results_alpha_beta0 <- data.frame(Model = character(), Noise_Type = character(), T_alpha = numeric())
for (noise_type in noise_types) {
  T_alpha <- find_T_alpha_combined(alpha, beta0, NULL, scale, noise_type, max_T, N, target = 1)
  results_alpha_beta0 <- rbind(results_alpha_beta0, 
                               data.frame(Model = "Model1", Noise_Type = noise_type, T_alpha = T_alpha))
}

# Results for beta1 (Model 2 only)
results_alpha_beta1 <- data.frame(Noise_Type = character(), T_alpha = numeric())
for (noise_type in noise_types) {
  T_alpha <- find_T_alpha_combined(alpha, beta0, beta1, scale, noise_type, max_T, N, target = 2)
  results_alpha_beta1 <- rbind(results_alpha_beta1, 
                               data.frame(Noise_Type = noise_type, T_alpha = T_alpha))
}

# Print results
cat("Results for beta0:\n")
print(results_alpha_beta0)

cat("Results for beta1:\n")
print(results_alpha_beta1)

# Save results to CSV
write.csv(results_alpha_beta0, file = "T_alpha_beta0_results.csv", row.names = FALSE)
write.csv(results_alpha_beta1, file = "T_alpha_beta1_results.csv", row.names = FALSE)
