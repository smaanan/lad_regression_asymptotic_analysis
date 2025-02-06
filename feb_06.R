# ------------------------------------------------------------
# Robust Analysis of CO₂ Emissions using LAD Regression (EKC Model)
# ------------------------------------------------------------
library(quantreg)
library(dplyr)
library(pracma)  # for hilbert()

# ------------------------------------------------------------
# Load and Prepare Data
# ------------------------------------------------------------
# Assuming co2_gdp is already loaded in the workspace
co2_gdp <- co2_gdp %>% 
  mutate(log_CO2 = log(CO2),         # Log-transform CO₂ emissions
         GDP_scaled = GDP / 1000)     # Scale GDP for numerical stability

# Data quality check
if (any(co2_gdp$CO2 <= 0)) stop("CO₂ values must be positive for log transformation")

# ------------------------------------------------------------
# LAD Polynomial Regression Model (EKC Specification)
# ------------------------------------------------------------
log_CO2 <- co2_gdp$log_CO2
gdp <- co2_gdp$GDP_scaled
gdp2 <- gdp^2  # Quadratic term for EKC

# Fit LAD model at the median (tau=0.5)
lad_model <- rq(log_CO2 ~ gdp + gdp2, tau = 0.5)
beta_hat <- coef(lad_model)
cat("LAD Coefficient Estimates:\n")
print(beta_hat)

# ------------------------------------------------------------
# Theoretical Asymptotic Variance Calculation Setup
# ------------------------------------------------------------
# Use the Hilbert matrix for the quadratic model
H_inv <- solve(hilbert(3))

# We will not use an empirical f(0) here.
# Instead, we compare three distributions with their theoretical f(0):
noise_types <- list(
  Laplace  = 1/2,
  Gaussian = 1/sqrt(2*pi),
  Cauchy   = 1/pi
)

# For all calculations we need the scaling factors:
# T_length <- nrow(co2_gdp)
# scaling_factors <- c(T_length^(1/2), T_length^(3/2), T_length^(5/2))

GDP_max <- max(gdp)
scaling_factors <- c(GDP_max^(1/2), GDP_max^(3/2), GDP_max^(5/2))


# ------------------------------------------------------------
# Delta Method Implementation for EKC Peak Parameterization
# ------------------------------------------------------------
# Parameter transformations:
# We use the formulation: a = exp(beta0 - beta1^2/(4 beta2))
a  <- exp(beta_hat[1] - beta_hat[2]^2/(4 * beta_hat[3]))
l  <- -beta_hat[2] / (2 * beta_hat[3])  # Turning point (GDP threshold)
s2 <- -1 / beta_hat[3]                  # Dispersion parameter

cat("\nCalculated EKC Parameters:\n")
cat(sprintf("a (Peak Height): %.3f\n", a))
cat(sprintf("l (Turning Point in GDP, in scaled units): %.3f   (or %.1f USD)\n", l, l * 1000))
cat(sprintf("s² (Dispersion): %.3f\n", s2))


# Gradient calculations for a, l, and s²
grad_a <- c( a, 
             a * (-beta_hat[2] / (2 * beta_hat[3])), 
             a * ( beta_hat[2]^2 / (4 * beta_hat[3]^2)) )
grad_l <- c(0,
            -1/(2*beta_hat[3]),
            beta_hat[2] / (2*beta_hat[3]^2))
grad_s2 <- c(0, 0, 1/(beta_hat[3]^2))

# Function to compute the parameter CIs for a given f(0) value (noise type)
compute_param_CI <- function(f0_val, grad_a, grad_l, grad_s2, scaling_factors, H_inv) {
  omega2 <- 1/(4 * f0_val^2)
  Sigma_beta_noise <- omega2 * diag(1/scaling_factors) %*% H_inv %*% diag(1/scaling_factors)
  
  var_a  <- t(grad_a) %*% Sigma_beta_noise %*% grad_a
  var_l  <- t(grad_l) %*% Sigma_beta_noise %*% grad_l
  var_s2 <- t(grad_s2) %*% Sigma_beta_noise %*% grad_s2
  
  list(
    a_ci  = a  + c(-1.96, 1.96) * sqrt(as.numeric(var_a)),
    l_ci  = l  + c(-1.96, 1.96) * sqrt(as.numeric(var_l)),
    s2_ci = s2 + c(-1.96, 1.96) * sqrt(as.numeric(var_s2))
  )
}

# Compute parameter CIs for each noise type and print them
param_CIs <- lapply(noise_types, function(f0_val) {
  compute_param_CI(f0_val, grad_a, grad_l, grad_s2, scaling_factors, H_inv)
})

cat("\nNoise-Specific 95% Confidence Intervals for EKC Parameters:\n")
for (noise_name in names(param_CIs)) {
  cis <- param_CIs[[noise_name]]
  cat(sprintf("\n%s Noise:\n", noise_name))
  cat(sprintf("a: [%.3f, %.3f]\n", cis$a_ci[1], cis$a_ci[2]))
  cat(sprintf("l: [%.3f, %.3f] (GDP per capita)\n", cis$l_ci[1] * 1000, cis$l_ci[2] * 1000))
  cat(sprintf("s²: [%.3f, %.3f]\n", cis$s2_ci[1], cis$s2_ci[2]))
}

# ------------------------------------------------------------
# Compute Predicted Confidence Intervals for the Response
# ------------------------------------------------------------
# Prepare the model matrix for prediction:
grad_pred <- cbind(1, gdp, gdp2)

# Function to compute predicted CIs for a given f(0) value
compute_noise_specific_CIs <- function(f0_val, lad_model, grad_pred, H_inv, scaling_factors) {
  omega2 <- 1/(4 * f0_val^2)
  Sigma_beta_noise <- omega2 * diag(1/scaling_factors) %*% H_inv %*% diag(1/scaling_factors)
  predicted_log <- predict(lad_model)
  var_pred <- diag(grad_pred %*% Sigma_beta_noise %*% t(grad_pred))
  se_pred <- sqrt(var_pred)
  ci_pred_lower <- predicted_log - 1.96 * se_pred
  ci_pred_upper <- predicted_log + 1.96 * se_pred
  list(
    ci_lower = exp(ci_pred_lower),
    ci_upper = exp(ci_pred_upper)
  )
}

# Compute predicted CIs for each noise type
ci_noise <- lapply(noise_types, function(f0_val) {
  compute_noise_specific_CIs(f0_val, lad_model, grad_pred, H_inv, scaling_factors)
})

# ------------------------------------------------------------
# Determine y-axis Limits to Accommodate All Predicted CIs and Data
# ------------------------------------------------------------
all_lower <- unlist(lapply(ci_noise, function(x) x$ci_lower))
all_upper <- unlist(lapply(ci_noise, function(x) x$ci_upper))
ymin <- min(co2_gdp$CO2, all_lower)
ymax <- max(co2_gdp$CO2, all_upper)

# ------------------------------------------------------------
# Plot Observed Data, LAD Fit, and Predicted CIs (Dashed Lines for Each Noise Type)
# ------------------------------------------------------------
png("ekc_plot_with_all_CI_dashed.png", width = 900, height = 600, res = 100)
plot(co2_gdp$GDP_scaled * 1000, co2_gdp$CO2, type = "p", col = "darkgreen", pch = 16,
     main = "CO₂ Emissions vs GDP with LAD Fit and 95% CIs",
     xlab = "GDP per Capita (USD)", ylab = "CO₂ Emissions (t per capita)",
     ylim = c(ymin, ymax))

# Add LAD fit (solid line)
lines(co2_gdp$GDP_scaled * 1000, exp(predict(lad_model)), col = "orange", lwd = 2)

# Colors for noise-specific CIs
colors <- c(Laplace = "red", Gaussian = "blue", Cauchy = "gray")

# Add each noise-specific predicted CI as dashed lines
for (noise_name in names(ci_noise)) {
  lines(co2_gdp$GDP_scaled * 1000, ci_noise[[noise_name]]$ci_lower, 
        col = colors[noise_name], lty = 2, lwd = 2)
  lines(co2_gdp$GDP_scaled * 1000, ci_noise[[noise_name]]$ci_upper, 
        col = colors[noise_name], lty = 2, lwd = 2)
}

# Add legend
legend("topleft", legend = c("Observed", "LAD Fit", 
                              "Laplace CI", "Gaussian CI", "Cauchy CI"),
       col = c("darkgreen", "orange", 
               colors["Laplace"], colors["Gaussian"], colors["Cauchy"]),
       pch = c(16, NA, NA, NA, NA), lty = c(NA, 1, 2, 2, 2), lwd = c(1, 2, 2, 2, 2), bty = 'o')
dev.off()

