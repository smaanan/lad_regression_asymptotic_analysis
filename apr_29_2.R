library(quantreg)

# -------------------------
# 1. Noise generator (adjusted variance)
# -------------------------
generate_noise <- function(n, scale = 1, type = "Laplace") {
  sigma_factor <- 0.5
  adjusted_scale <- scale * sqrt(sigma_factor)  # Adjust scale
  if (type == "Laplace") {
    return(rexp(n, rate = 1/adjusted_scale) - rexp(n, rate = 1/adjusted_scale))
  } else if (type == "Gaussian") {
    return(rnorm(n, mean = 0, sd = adjusted_scale))
  } else if (type == "Cauchy") {
    return(rcauchy(n, scale = adjusted_scale))
  } else {
    stop("Unsupported noise type")
  }
}

# -------------------------
# 2. Data generator for Model 2 (p=1)
# -------------------------
generate_data_model2 <- function(T, beta0, beta1, noise) {
  t <- 1:T
  y <- beta0 + beta1 * t + noise[1:T]
  return(data.frame(y = y, t = t))
}

# -------------------------
# 3. LAD estimator for beta1
# -------------------------
compute_beta1_hat <- function(data) {
  fit <- rq(y ~ t, data = data, tau = 0.5)
  return(coef(fit)[2])  # beta1 coefficient
}

# -------------------------
# 4. Compute maximum T^{3/2} |hat(beta1) - beta1|
# -------------------------
compute_max_three_half_diff <- function(beta0, beta1, noise, max_T) {
  T_values <- seq(100, max_T, by = 100)
  pb <- txtProgressBar(min = 0, max = length(T_values), style = 3)
  max_diff <- max(sapply(seq_along(T_values), function(i) {
    T <- T_values[i]
    data <- generate_data_model2(T, beta0, beta1, noise)
    abs_hat_beta1 <- abs(compute_beta1_hat(data) - beta1)
    setTxtProgressBar(pb, i)
    T^(3/2) * abs_hat_beta1
  }))
  close(pb)
  return(max_diff)
}

# -------------------------
# 5. Main simulation
# -------------------------
# Parameters
beta0 <- 2
beta1 <- 0.1
scale <- 1
max_T <- 1e6
seed_count <- 50
noise_types <- c("Laplace", "Gaussian", "Cauchy")

# Initialize results storage
results <- data.frame(Noise_Type = character(), Seed = integer(), Max_T_Three_Half_Diff = numeric())

cat("Starting reduced variance simulations for p=1...\n")
pb_outer <- txtProgressBar(min = 0, max = length(noise_types), style = 3)

for (noise_type_index in seq_along(noise_types)) {
  noise_type <- noise_types[noise_type_index]
  cat(sprintf("Processing %s noise...\n", noise_type))
  
  pb_inner <- txtProgressBar(min = 0, max = seed_count, style = 3)
  
  for (i in 1:seed_count) {
    seed <- sample.int(1e6, 1)
    set.seed(seed)
    fixed_noise <- generate_noise(max_T, scale = scale, type = noise_type)
    
    # Compute max T^{3/2} * |hat(beta1) - beta1|
    max_diff <- compute_max_three_half_diff(beta0, beta1, fixed_noise, max_T)
    cat(sprintf("  Seed: %d, Max_T_Three_Half_Diff: %.4f\n", seed, max_diff))
    
    # Store results
    results <- rbind(results, data.frame(Noise_Type = noise_type, Seed = seed, Max_T_Three_Half_Diff = max_diff))
    setTxtProgressBar(pb_inner, i)
  }
  
  close(pb_inner)
  setTxtProgressBar(pb_outer, noise_type_index)
}
close(pb_outer)

# Save results
write.csv(results, "max_T_three_half_diff_results_reduced_variance.csv", row.names = FALSE)
cat("Results saved to 'max_T_three_half_diff_results_reduced_variance.csv'.\n")

# -------------------------
# 6. Plotting
# -------------------------

# Load results
results <- read.csv("max_T_three_half_diff_results_reduced_variance.csv")

# Make sure Noise_Type is a factor
results$Noise_Type <- factor(results$Noise_Type, levels = c("Laplace", "Gaussian", "Cauchy"))

# Define plot layout
png("max_T_three_half_diff_plots_reduced_variance.png", width = 1200, height = 500, res = 120)
par(mfrow = c(1, 3), mar = c(5, 5, 4, 2) + 0.1)

# Plot for each noise type
noise_labels <- levels(results$Noise_Type)

for (i in seq_along(noise_labels)) {
  noise_type <- noise_labels[i]
  noise_data <- results[results$Noise_Type == noise_type, ]
  
  avg_value <- mean(noise_data$Max_T_Three_Half_Diff, na.rm = TRUE)
  
  plot(
    x = 1:nrow(noise_data),
    y = noise_data$Max_T_Three_Half_Diff,
    col = "blue",
    pch = 16,
    xlab = "Seed Index",
    ylab = expression(max(T^{3/2} * "|" * hat(beta)[1](T) - beta[1] * "|")),
    main = paste(noise_type, "Noise (Reduced Variance)"),
    ylim = range(results$Max_T_Three_Half_Diff, na.rm = TRUE)
  )
  
  abline(h = avg_value, col = "red", lty = 3, lwd = 2)
  grid()
  
  legend(
    "topright",
    legend = c("Max Values", sprintf("Avg: %.4f", avg_value)),
    col = c("blue", "red"),
    pch = c(16, NA),
    lty = c(NA, 3),
    bty = "o",
    lwd = c(NA, 2)
  )
}

dev.off()

cat("Plots saved to 'max_T_three_half_diff_plots_reduced_variance.png'.\n")
