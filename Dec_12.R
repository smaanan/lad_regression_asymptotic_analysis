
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

# Model 1: y_i = beta0 + e_i
generate_data_model1 <- function(T, beta0, noise) {
  e <- noise[1:T]
  y <- beta0 + e
  return(data.frame(y = y))
}

# Model 2: y_i = beta0 + beta1 * i + e_i
generate_data_model2 <- function(T, beta0, beta1, noise) {
  i <- 1:T
  e <- noise[1:T]
  y <- beta0 + beta1 * i + e
  return(data.frame(y = y, i = i))
}

# LAD fitting function for Model 2 (requires library 'quantreg')
fit_lad_model2 <- function(data) {
  model <- rq(y ~ i, data = data, tau = 0.5, method = "fn")
  return(coef(model))
}

# Find T(alpha) function
find_T_alpha <- function(alpha, beta0, beta1, scale, model, noise_type, max_T, N) {
  for (T in seq(100, max_T, by = 100)) {
    cat("Processing Model:", model, "| Noise Type:", noise_type, "| T:", T, "\n")
    abs_diff_beta0 <- replicate(N, {
      noise <- generate_noise(T, scale, noise_type)
      data <- if (model == "Model1") {
        generate_data_model1(T, beta0, noise)
      } else {
        generate_data_model2(T, beta0, beta1, noise)
      }
      
      if (model == "Model1") {
        # For Model 1, estimate beta0 directly using the median
        abs(median(data$y) - beta0)
      } else {
        # For Model 2, fit LAD and estimate beta0
        estimates <- fit_lad_model2(data)
        abs(estimates[1] - beta0)
      }
    })
    
    if (all(abs_diff_beta0 < T^(-alpha))) {
      return(T)
    }
  }
  return(NA) # If no T is found
}

# Main script to compute T(alpha) for multiple settings
alpha <- 1/4
beta0 <- 2
beta1 <- 1
scale <- 1
noise_types <- c("Laplace", "Gaussian", "Cauchy")
models <- c("Model1", "Model2")
max_T <- 20000
N <- 1000

results_alpha <- data.frame(Model = character(), 
                            Noise_Type = character(), 
                            T_alpha = numeric())

for (model in models) {
  for (noise_type in noise_types) {
    T_alpha <- find_T_alpha(alpha, beta0, beta1, scale, model, noise_type, max_T, N)
    results_alpha <- rbind(results_alpha, 
                           data.frame(Model = model, Noise_Type = noise_type, T_alpha = T_alpha))
  }
}

# Print results
print(results_alpha)

# Save results to CSV
write.csv(results_alpha, file = "T_alpha_results.csv", row.names = FALSE)
