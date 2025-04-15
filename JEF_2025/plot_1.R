# Load required library
library(ggplot2)

# Define the check function
check_loss <- function(u, tau) {
  u * (tau - as.numeric(u < 0))
}

# Sequence of u values
u_vals <- seq(-5, 5, length.out = 500)

# Tau levels to plot
tau_vals <- c(0.05, 0.5, 0.95)
colors <- c("blue", "black", "red")

png("quantile_loss.png", width = 900, height = 600, res = 120)
# Start plotting
plot(u_vals, check_loss(u_vals, tau_vals[1]), type = "l", col = colors[1],
     ylim = c(-0.1, 5), lwd = 2, xlab = expression(u), ylab = expression(rho(u)),
     main = "Quantile Regression Check Function")

# Add the other tau lines
for (i in 2:length(tau_vals)) {
  lines(u_vals, check_loss(u_vals, tau_vals[i]), col = colors[i], lwd = 2)
}

grid()

# Add a legend
legend("top", legend = paste("tau =", tau_vals),
       col = colors, lwd = 2, bty = "n")
dev.off()
