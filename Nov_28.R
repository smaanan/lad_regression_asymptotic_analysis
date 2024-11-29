# Load required libraries
library(quantreg)
library(stringr)

# Define noise generation functions
generate_noise <- function(T, density_type, scale = 1) {
  if (density_type == "gaussian") {
    return(rnorm(T, mean = 0, sd = scale))
  } else if (density_type == "laplace") {
    return(rlaplace(T, scale = scale))
  } else if (density_type == "cauchy") {
    return(rcauchy(T, location = 0, scale = scale))
  } else {
    stop("Unknown density type!")
  }
}

# Generate polynomial data
generate_polynomial_data <- function(T, beta_true, density_type, scale = 1) {
  e <- generate_noise(T, density_type, scale = scale)
  t <- 1:T
  X <- sapply(0:(length(beta_true) - 1), function(p) t^p)
  y <- X %*% beta_true + e
  return(list(X = X, y = y))
}

# Fit LAD model
fit_lad <- function(X, y) {
  fit <- rq(y ~ X[, -1], tau = 0.5, method = "fn")
  return(coef(fit))
}

# Define parameters
sample_sizes <- c(50, 100, 200, 500, 1000, 2000, 5000)
N <- 1000  # Number of replications
noise_types <- c("gaussian", "laplace", "cauchy")
betas <- list(
  p1 = c(1, 2),       # True coefficients for p=1
  p2 = c(1, 2, 3)     # True coefficients for p=2
)

cases <- list(
  case1 = list(gaussian = 1, laplace = 1, cauchy = 1),
  case2 = list(gaussian = 1, laplace = 2, cauchy = 1),
  case3 = list(gaussian = 1, laplace = 0.5, cauchy = 1),
  case4 = list(gaussian = 1 / sqrt(2 * pi), laplace = 1 / 2, cauchy = 1 / pi)
)

# Storage for results
results <- list()
set.seed(123)

# Run simulations only once per noise type and scale combination
simulated_results <- list()
for (noise in noise_types) {
  simulated_results[[noise]] <- list()
  for (scale in unique(unlist(lapply(cases, `[[`, noise)))) {
    bias_results <- numeric()
    variance_results <- numeric()
    
    for (T in sample_sizes) {
      biases <- numeric(N)
      
      for (i in 1:N) {
        data <- generate_polynomial_data(T, betas$p1, noise, scale = scale) # Using p1, as the process is similar for all cases
        X <- data$X
        y <- data$y
        beta_hat <- fit_lad(X, y)
        
        # Compute the unnormalized quantity
        bias_term <- sum(abs((beta_hat - betas$p1) * T^(0:(length(betas$p1) - 1))))
        biases[i] <- bias_term
      }
      
      # Store mean (bias) and variance
      bias_results <- c(bias_results, mean(biases))
      variance_results <- c(variance_results, var(biases))
    }
    simulated_results[[noise]][[as.character(scale)]] <- list(bias = bias_results, variance = variance_results)
  }
}

# Assign results to respective cases
for (p in names(betas)) {
  for (case_name in names(cases)) {
    scales <- cases[[case_name]]
    bias_results <- list()
    variance_results <- list()
    
    for (noise in noise_types) {
      scale <- scales[[noise]]
      bias_results[[noise]] <- simulated_results[[noise]][[as.character(scale)]]$bias
      variance_results[[noise]] <- simulated_results[[noise]][[as.character(scale)]]$variance
    }
    
    # Store results for the current case
    results[[p]][[case_name]] <- list(bias = bias_results, variance = variance_results)
  }
}

# Plot results
pch_values <- c(3, 4, 18, 20)  # Different symbols for cases
colors <- c("red", "blue", "gray60")
plot_titles <- c("Bias Curves", "Variance Curves")

png("Combined_Bias_Variance_2x2_29_2.png", width = 1200, height = 800, res = 120)
par(mfrow = c(2, 2), mar = c(4, 4, 2, 1))

for (p in names(betas)) {
  for (plot_type in c("bias", "variance")) {
    ylim_range <- range(sapply(results[[p]], function(x) unlist(lapply(x[[plot_type]], range))))
    
    plot(NULL, log = "x", xlim = range(sample_sizes), 
         ylim = ylim_range, 
         xlab = "Sample Size (T)", 
         ylab = str_to_title(plot_type), 
         main = paste(plot_titles[ifelse(plot_type == "bias", 1, 2)], sprintf("(p=%d)", length(betas[[p]]) - 1)))
    
    for (case_idx in seq_along(cases)) {
      case_name <- names(cases)[case_idx]
      
      for (i in seq_along(noise_types)) {
        noise <- noise_types[i]
        lines(sample_sizes, results[[p]][[case_name]][[plot_type]][[noise]], 
              col = colors[i], lwd = 1, lty = i)
        points(sample_sizes, results[[p]][[case_name]][[plot_type]][[noise]], 
               col = colors[i], pch = pch_values[case_idx])
      }
    }
    
    # Add legends
    legend("topright", 
           legend = str_to_title(noise_types), 
           col = colors, 
           lty = 1:length(noise_types), 
           lwd = 1, bty = "n", inset = c(.2, 0))
    legend("topright", 
           legend = paste("Case", 1:4), 
           pch = pch_values, 
           col = "black", bty = "n")
  }
}

dev.off()














# Run simulations once per noise type, scale, and case combination
# simulated_results <- list()
# for (case_name in names(cases)) {
#   scales <- cases[[case_name]]
#   
#   for (noise in noise_types) {
#     scale <- scales[[noise]]
#     key <- paste(case_name, noise, scale, sep = "_")
#     
#     if (!key %in% names(simulated_results)) {
#       bias_results <- numeric()
#       variance_results <- numeric()
#       
#       for (T in sample_sizes) {
#         biases <- numeric(N)
#         
#         for (i in 1:N) {
#           data <- generate_polynomial_data(T, betas$p1, noise, scale = scale) # Using p1
#           X <- data$X
#           y <- data$y
#           beta_hat <- fit_lad(X, y)
#           
#           # Compute unnormalized bias term
#           bias_term <- sum(abs((beta_hat - betas$p1) * T^(0:(length(betas$p1) - 1))))
#           biases[i] <- bias_term
#         }
#         
#         # Store mean (bias) and variance
#         bias_results <- c(bias_results, mean(biases))
#         variance_results <- c(variance_results, var(biases))
#       }
#       simulated_results[[key]] <- list(bias = bias_results, variance = variance_results)
#     }
#   }
# }


# Assign results to respective cases
# results <- list()
# for (p in names(betas)) {
#   for (case_name in names(cases)) {
#     scales <- cases[[case_name]]
#     bias_results <- list()
#     variance_results <- list()
#     
#     for (noise in noise_types) {
#       scale <- scales[[noise]]
#       key <- paste(case_name, noise, scale, sep = "_")
#       bias_results[[noise]] <- simulated_results[[key]]$bias
#       variance_results[[noise]] <- simulated_results[[key]]$variance
#     }
#     
#     # Store results for the current case
#     results[[p]][[case_name]] <- list(bias = bias_results, variance = variance_results)
#   }
# }

# for (p in names(betas)) {
#   for (plot_type in c("bias", "variance")) {
#     ylim_range <- range(sapply(results[[p]], function(x) unlist(lapply(x[[plot_type]], range))))
#     
#     plot(NULL, log = "x", xlim = range(sample_sizes), 
#          ylim = ylim_range, 
#          xlab = "Sample Size (T)", 
#          ylab = str_to_title(plot_type), 
#          main = paste(plot_titles[ifelse(plot_type == "bias", 1, 2)], sprintf("(p=%d)", length(betas[[p]]) - 1)))
#     
#     for (case_idx in seq_along(cases)) {
#       case_name <- names(cases)[case_idx]
#       
#       for (i in seq_along(noise_types)) {
#         noise <- noise_types[i]
#         lines(sample_sizes, results[[p]][[case_name]][[plot_type]][[noise]], 
#               col = colors[i], lwd = 1, lty = i)
#         points(sample_sizes, results[[p]][[case_name]][[plot_type]][[noise]], 
#                col = colors[i], pch = pch_values[case_idx])
#       }
#     }
#     
#     # Add legends
#     legend("topright", 
#            legend = str_to_title(noise_types), 
#            col = colors, 
#            lty = 1:length(noise_types), 
#            lwd = 1, bty = "n", inset = c(.2, 0))
#     legend("topright", 
#            legend = paste("Case", 1:4), 
#            pch = pch_values, 
#            col = "black", bty = "n")
#   }
# }














