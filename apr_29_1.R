library(quantreg)

# Noise generator
generate_noise <- function(n, scale = 1, type = "Laplace") {
  if (type == "Laplace") {
    return(rexp(n, rate = 1/scale) - rexp(n, rate = 1/scale))
  } else if (type == "Gaussian") {
    return(rnorm(n, mean = 0, sd = scale))
  } else if (type == "Cauchy") {
    return(rcauchy(n, scale = scale))
  } else {
    stop("Unsupported noise type")
  }
}

# Generate data for Model 2: y_t = beta0 + beta1 * t + e_t
generate_data_model2 <- function(T, beta0, beta1, noise) {
  t <- 1:T
  y <- beta0 + beta1 * t + noise[1:T]
  return(data.frame(y = y, t = t))
}

# Fit quantile regression and extract beta1 estimate
compute_beta1_hat <- function(data) {
  fit <- rq(y ~ t, data = data, tau = 0.5)
  return(coef(fit)[2])  # Second coefficient is beta1
}

# Compute max(T^{3/2} |hat(beta_1) - beta_1|) for T <= max_T
compute_max_three_half_diff <- function(beta0, beta1, noise, max_T) {
  T_values <- seq(100, max_T, by = 100)
  pb <- txtProgressBar(min = 0, max = length(T_values), style = 3)
  max_T_three_half_diff <- max(sapply(seq_along(T_values), function(i) {
    T <- T_values[i]
    data <- generate_data_model2(T, beta0, beta1, noise)
    abs_hat_beta1 <- abs(compute_beta1_hat(data) - beta1)
    setTxtProgressBar(pb, i)
    T^(3/2) * abs_hat_beta1
  }))
  close(pb)
  return(max_T_three_half_diff)
}

# Parameters
beta0 <- 2  # Example value
beta1 <- 0.1  # Example value
scale <- 1
noise_types <- c("Laplace", "Gaussian", "Cauchy")
max_T <- 1e6
seed_count <- 50  # Number of seeds

# Initialize results storage
results <- data.frame(Noise_Type = character(), Seed = integer(), Max_T_Three_Half_Diff = numeric())

# Main analysis loop
cat("Starting simulations for p=1...\n")
pb_outer <- txtProgressBar(min = 0, max = length(noise_types), style = 3)
for (noise_type_index in seq_along(noise_types)) {
  noise_type <- noise_types[noise_type_index]
  cat(sprintf("Processing %s noise...\n", noise_type))
  
  pb_inner <- txtProgressBar(min = 0, max = seed_count, style = 3)
  for (i in 1:seed_count) {
    seed <- sample.int(1e6, 1)
    set.seed(seed)
    fixed_noise <- generate_noise(max_T, scale = scale, type = noise_type)
    
    # Compute maximum T^{3/2} * |hat(beta1) - beta1|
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
write.csv(results, "max_T_three_half_diff_results.csv", row.names = FALSE)
cat("Results saved to 'max_T_three_half_diff_results.csv'.\n")


# -------------------------
# Plotting for p = 1 supremum results
# -------------------------

# Load results (in case you want to run plot separately)
results <- read.csv("max_T_three_half_diff_results.csv")

# Ensure consistent factor ordering
results$Noise_Type <- factor(results$Noise_Type, levels = c("Laplace", "Gaussian", "Cauchy"))

# Define plot layout
png("max_T_three_half_diff_plots_with_avg.png", width = 1200, height = 600, res = 120)
par(mfrow = c(1, 3), mar = c(5, 5, 4, 2) + 0.1)  # 1x3 layout

# Plot per noise type
noise_labels <- levels(results$Noise_Type)

for (i in seq_along(noise_labels)) {
  noise_type <- noise_labels[i]
  noise_data <- subset(results, Noise_Type == noise_type)
  
  avg_val <- mean(noise_data$Max_T_Three_Half_Diff, na.rm = TRUE)
  
  plot(
    x = 1:nrow(noise_data),
    y = noise_data$Max_T_Three_Half_Diff,
    col = "blue", pch = 16,
    xlab = "Seed Index",
    ylab = expression(max(T^{3/2} * "|" * hat(beta)[1](T) - beta[1] * "|")),
    main = paste(noise_type, "Noise"),
    ylim = range(results$Max_T_Three_Half_Diff, na.rm = TRUE)
  )
  
  abline(h = avg_val, col = "red", lty = 3, lwd = 2)
  grid()
  
  legend(
    "topright",
    legend = c("Max Values", sprintf("Avg: %.4f", avg_val)),
    col = c("blue", "red"),
    pch = c(16, NA), lty = c(NA, 3),
    bty = "o", lwd = c(NA, 2)
  )
}

dev.off()

cat("Plots saved to 'max_T_three_half_diff_plots_with_avg.png'.\n")
