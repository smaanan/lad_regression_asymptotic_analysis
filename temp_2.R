# Load necessary library
library(quantreg)

# Function to generate Laplace-distributed noise
rlaplace <- function(n, scale) {
  return(rexp(n, rate = 1/scale) - rexp(n, rate = 1/scale))
}

# Prepare an empty plot with the specified main title
plot(NULL, xlim = c(-2.5, 2.5), ylim = c(0, 5), xlab = "Value", ylab = "Density", 
     main = expression(paste("Distribution of ", T^{1/2}, "(", beta^"*"-beta, ")")))

# Function to run the analysis for a given sample size
run_analysis <- function(T, beta_1, beta_2, sigma0) {
  # Generate Laplace noise
  e <- rlaplace(T, scale = sigma0)
  
  # Construct response variable
  y_t <- beta_1 + (1:T) * beta_2 + e
  
  # Fit LAD model
  fit <- rq(y_t ~ I(1:T), tau = 0.5)
  beta_hat <- coef(fit)
  
  # Calculate T^{1/2}(\beta^* - \beta)
  T_half_diff <- sqrt(T) * (beta_hat - c(beta_1, beta_2))
  
  # Calculate density
  density_estimate <- density(T_half_diff)
  
  # Plot density
  lines(density_estimate, col = ifelse(T == 10, "red", 
                                       ifelse(T == 30, "blue", 
                                              ifelse(T == 50, "green", "orange"))), lwd = 2)
}

# Set parameters
beta_1 <- 1
beta_2 <- 2
sigma0 <- 1  # Scale parameter

# Experiment with different sample sizes
sample_sizes <- c(10, 30, 50, 70)

# Loop through sample sizes and run analysis
for (T in sample_sizes) {
  run_analysis(T, beta_1, beta_2, sigma0)
}

# Add a legend
legend("topright", legend = paste("T =", sample_sizes), 
       col = c("red", "blue", "green", "orange"), lwd = 2)
