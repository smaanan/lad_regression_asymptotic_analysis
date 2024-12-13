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

# Initialize parameters
alpha_values <- c(1/4, 1/5, 1/6) #c(1/4, 1/3)
beta0 <- 2
beta1 <- 1
scale <- 1
noise_types <- c("Laplace", "Gaussian", "Cauchy")
max_T <- 20000
N <- 5000

# Results storage for T(alpha)
T_alpha_values <- data.frame(Noise_Type = character(), Model1 = numeric(), Model2 = numeric())

for (noise_type in noise_types) {
  T_alpha_model1 <- find_T_alpha_combined(alpha_values[1], beta0, NULL, scale, noise_type, max_T, N, target = 1)
  T_alpha_model2 <- find_T_alpha_combined(alpha_values[1], beta0, beta1, scale, noise_type, max_T, N, target = 2)
  
  T_alpha_values <- rbind(T_alpha_values, 
                          data.frame(Noise_Type = noise_type, 
                                     Model1 = T_alpha_model1, 
                                     Model2 = T_alpha_model2))
}

# Compute sigma^2 for each noise type
sigma_0_values <- list(
  Laplace = 1 / (4 * (1 / (2 * scale))^2),
  Gaussian = 1 / (4 * (1 / (sqrt(2 * pi) * scale))^2),
  Cauchy = 1 / (4 * (1 / (pi * scale))^2)
)

# Compute thresholds and compare
thresholds <- data.frame()
for (noise_type in names(sigma_0_values)) {
  sigma_0 <- sigma_0_values[[noise_type]]
  if (!is.na(sigma_0)) {
    for (alpha in alpha_values) {
      threshold <- (1.96 * sigma_0)^(-1 / (1/2 - alpha))
      T_model1 <- T_alpha_values[T_alpha_values$Noise_Type == noise_type, "Model1"]
      T_model2 <- T_alpha_values[T_alpha_values$Noise_Type == noise_type, "Model2"]
      
      thresholds <- rbind(
        thresholds,
        data.frame(
          Noise_Type = noise_type,
          Alpha = alpha,
          Threshold = threshold,
          T_Model1 = T_model1,
          Model1_Satisfied = T_model1 > threshold,
          T_Model2 = T_model2,
          Model2_Satisfied = T_model2 > threshold
        )
      )
    }
  }
}

# Print results
cat("T(alpha) Results:\n")
print(T_alpha_values)

cat("Threshold Comparison:\n")
print(thresholds)

# Save results to CSV
write.csv(T_alpha_values, file = "T_alpha_results.csv", row.names = FALSE)
write.csv(thresholds, file = "Threshold_comparison_results.csv", row.names = FALSE)
