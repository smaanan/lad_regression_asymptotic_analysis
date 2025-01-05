library(quantreg)

# Noise generator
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

# Generate data for Model 1: y_t = beta0 + e_t
generate_data_model1 <- function(T, beta0, noise) {
  y <- beta0 + noise[1:T]
  return(data.frame(y = y))
}

# Generate data for Model 2: y_t = beta0 + beta1 * t + e_t
generate_data_model2 <- function(T, beta0, beta1, noise) {
  i <- 1:T
  y <- beta0 + beta1 * i + noise[1:T]
  return(data.frame(y = y, i = i))
}

# LAD regression for Model 2
fit_lad_model2 <- function(data) {
  model <- rq(y ~ i, data = data, tau = 0.5, method = "fn")
  return(coef(model))
}

# Experiment 1: Independent trajectories for each T
experiment1 <- function(alpha, beta0, beta1, scale, noise_type, max_T, N, model) {
  pb <- txtProgressBar(min = 0, max = length(seq(100, max_T, by = 100)), style = 3)
  idx <- 0
  for (T in seq(100, max_T, by = 100)) {
    abs_diff <- replicate(N, {
      noise <- generate_noise(T, scale, noise_type)
      if (model == "Model1") {
        data <- generate_data_model1(T, beta0, noise)
        abs(median(data$y) - beta0)
      } else if (model == "Model2") {
        data <- generate_data_model2(T, beta0, beta1, noise)
        estimates <- fit_lad_model2(data)
        abs(estimates[1] - beta0)  # Targeting beta0 for this experiment
      }
    })
    idx <- idx + 1
    setTxtProgressBar(pb, idx)
    if (all(abs_diff < T^(-alpha))) {
      close(pb)
      return(T)
    }
  }
  close(pb)
  return(NA)
}

# Experiment 2: Fixed noise trajectory
experiment2 <- function(alpha, beta0, beta1, scale, noise_type, max_T, N, model) {
  pb <- txtProgressBar(min = 0, max = length(seq(100, max_T, by = 100)), style = 3)
  idx <- 0
  fixed_noise <- generate_noise(max_T, scale, noise_type)
  for (T in seq(100, max_T, by = 100)) {
    abs_diff <- replicate(N, {
      if (model == "Model1") {
        data <- generate_data_model1(T, beta0, fixed_noise)
        abs(median(data$y) - beta0)
      } else if (model == "Model2") {
        data <- generate_data_model2(T, beta0, beta1, fixed_noise)
        estimates <- fit_lad_model2(data)
        abs(estimates[1] - beta0)  # Targeting beta0 for this experiment
      }
    })
    idx <- idx + 1
    setTxtProgressBar(pb, idx)
    if (all(abs_diff < T^(-alpha))) {
      close(pb)
      return(T)
    }
  }
  close(pb)
  return(NA)
}

# Parameters
alpha <- 1/4
beta0 <- 2
beta1 <- 0.5
scale <- 1
noise_types <- c("Laplace", "Gaussian", "Cauchy")
max_T <- 20000
N <- 1000

# Run experiments
results <- data.frame(Model = character(), Experiment = character(), Noise_Type = character(), T_alpha = numeric())
for (noise_type in noise_types) {
  for (model in c("Model1", "Model2")) {
    cat(sprintf("Running Experiment 1 for %s with %s...\n", model, noise_type))
    T_alpha_exp1 <- experiment1(alpha, beta0, beta1, scale, noise_type, max_T, N, model)
    results <- rbind(results, data.frame(Model = model, Experiment = "Experiment1", Noise_Type = noise_type, T_alpha = T_alpha_exp1))
    
    cat(sprintf("Running Experiment 2 for %s with %s...\n", model, noise_type))
    T_alpha_exp2 <- experiment2(alpha, beta0, beta1, scale, noise_type, max_T, N, model)
    results <- rbind(results, data.frame(Model = model, Experiment = "Experiment2", Noise_Type = noise_type, T_alpha = T_alpha_exp2))
  }
}

# Print results
print(results)

# Save results to CSV
write.csv(results, file = "T_alpha_experiments.csv", row.names = FALSE)
