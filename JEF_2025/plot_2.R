library(ggplot2)
library(quantreg) # For quantile regression

# Generate synthetic data with heteroscedastic noise
set.seed(123)
n <- 200
x <- seq(0, 4, length.out = n)
y <- 2 + 1.5*x + 0.5*x^2 + rnorm(n, sd = 0.5*x)

# Fit models
ols_fit <- lm(y ~ x + I(x^2)) # Quadratic OLS
qr_05 <- rq(y ~ x + I(x^2), tau = 0.05) # Lower quantile
qr_50 <- rq(y ~ x + I(x^2), tau = 0.5) # Median
qr_95 <- rq(y ~ x + I(x^2), tau = 0.95) # Upper quantile

# Create prediction data
new_data <- data.frame(x = seq(0, 4, length.out = 300))
pred_ols <- predict(ols_fit, newdata = new_data)
pred_05 <- predict(qr_05, newdata = new_data)
pred_50 <- predict(qr_50, newdata = new_data)
pred_95 <- predict(qr_95, newdata = new_data)

# Combine predictions
plot_data <- data.frame(
  x = new_data$x,
  OLS = pred_ols,
  Q05 = pred_05,
  Q50 = pred_50,
  Q95 = pred_95
)

# Create plot
# ggplot(data.frame(x, y), aes(x, y)) +
#   geom_point(alpha = 0.6, color = "gray50") +
#   geom_line(data = plot_data, aes(x, OLS, color = "OLS"), linewidth = 1.2) +
#   geom_line(data = plot_data, aes(x, Q05, color = "τ = 0.05"), linewidth = 1.2) +
#   geom_line(data = plot_data, aes(x, Q50, color = "τ = 0.50"), linewidth = 1.2) +
#   geom_line(data = plot_data, aes(x, Q95, color = "τ = 0.95"), linewidth = 1.2) +
#   scale_color_manual(
#     name = "Regression Type",
#     values = c("OLS" = "darkgreen", 
#                "τ = 0.05" = "blue",
#                "τ = 0.50" = "black",
#                "τ = 0.95" = "red")) +
#   labs(title = "Regression Comparison: OLS vs Quantile Fits",
#        subtitle = "Quadratic model with heteroscedastic noise",
#        x = "Predictor (x)",
#        y = "Response (y)") +
#   theme_minimal() +
#   theme(legend.position = "bottom",
#         plot.title = element_text(face = "bold", size = 14),
#         legend.text = element_text(size = 10))


# Save the plot as PNG
png("regression_comparison.png", width = 900, height = 600, res = 120)

ggplot(data.frame(x, y), aes(x, y)) +
  geom_point(alpha = 0.6, color = "gray50") +
  geom_line(data = plot_data, aes(x, OLS, color = "OLS"), linewidth = 1.2) +
  geom_line(data = plot_data, aes(x, Q05, color = "τ = 0.05"), linewidth = 1.2) +
  geom_line(data = plot_data, aes(x, Q50, color = "τ = 0.50"), linewidth = 1.2) +
  geom_line(data = plot_data, aes(x, Q95, color = "τ = 0.95"), linewidth = 1.2) +
  scale_color_manual(
    name = "Regression Type",
    values = c("OLS" = "darkgreen", 
               "τ = 0.05" = "blue",
               "τ = 0.50" = "black",
               "τ = 0.95" = "red")) +
  labs(title = "Regression Comparison: OLS vs Quantile Fits",
       subtitle = "Quadratic model with heteroscedastic noise",
       x = "Predictor (x)",
       y = "Response (y)") +
  theme_minimal() +
  theme(legend.position = "bottom",
        plot.title = element_text(face = "bold", size = 14),
        legend.text = element_text(size = 10))

dev.off()
