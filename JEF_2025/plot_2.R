library(quantreg)

# Generate synthetic data with linear relationship + heteroscedastic noise
set.seed(123)
n <- 200
x <- seq(0, 4, length.out = n)
y <- 2 + 1.5*x + rnorm(n, sd = 0.5*x)  # Linear relationship

# Fit models
tau_levels <- c(0.05, 0.25, 0.5, 0.75, 0.95)
qr_fits <- lapply(tau_levels, function(t) rq(y ~ x, tau = t))
ols_fit <- lm(y ~ x)

# Create prediction data
new_x <- seq(0, 4, length.out = 300)
preds <- sapply(qr_fits, predict, newdata = data.frame(x = new_x))
ols_pred <- predict(ols_fit, newdata = data.frame(x = new_x))

# Set up color scheme
colors <- c(
  "darkgreen",   # OLS
  "blue",        # τ=0.05
  "dodgerblue",  # τ=0.25
  "black",       # τ=0.50
  "red",         # τ=0.75
  "darkred"      # τ=0.95
)

# Create plot
png("regression_comparison.png", width = 900, height = 600, res = 120)
par(mar = c(5, 4, 4, 2) + 0.1)  # Adjust margins

# Base plot
plot(x, y, col = "gray50", pch = 19, cex = 0.8,
     main = "Regression Comparison: OLS vs Quantile Fits",
     xlab = "Predictor (x)", ylab = "Response (y)",
     panel.first = grid())

# Add prediction lines
lines(new_x, ols_pred, col = colors[1], lwd = 2)
for(i in 1:ncol(preds)) {
  lines(new_x, preds[,i], col = colors[i+1], lwd = 2)
}

# Add legend
legend("topleft", 
       legend = c("OLS", paste("τ =", tau_levels)),
       col = colors, lwd = 2, cex = 0.9, bg = "white")

dev.off()
