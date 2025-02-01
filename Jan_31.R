# ------------------------------------------------------------
# Load Necessary Libraries
# ------------------------------------------------------------
library(quantreg)
library(readr)
library(dplyr)

# ------------------------------------------------------------
# Process Weekly Flu Data
# ------------------------------------------------------------
# Summarize flu data by ISO week
flu_weekly_global <- flu_data %>%
  group_by(`Year-week (ISO 8601 calendar)`) %>%
  summarise(
    total_tested   = sum(`Specimen tested`, na.rm = TRUE),
    total_positive = sum(`Influenza positive`, na.rm = TRUE),
    total_negative = sum(`Influenza negative`, na.rm = TRUE),
    total_H1N1     = sum(`A (H1N1)pdm09`, na.rm = TRUE)
  ) %>%
  arrange(`Year-week (ISO 8601 calendar)`)

print(flu_weekly_global)
plot(flu_weekly_global$total_H1N1, type = 'l', 
     main = "Weekly Flu Cases", 
     xlab = "Week", ylab = "Total H1N1 Cases")

# ------------------------------------------------------------
# Process COVID-19 Data for Belgium
# ------------------------------------------------------------
# Load and filter the COVID-19 dataset for Belgium
daily_new_confirmed_covid_19_cases <- read_csv("~/Documents/Research/Azzouz/Data/daily-new-confirmed-covid-19-cases.csv")
bel_data <- daily_new_confirmed_covid_19_cases[daily_new_confirmed_covid_19_cases$Entity == "Belgium", ]
names(bel_data) <- c("Country", "Day", "Cases")
bel_data_pos <- bel_data[60:1396, ]
head(bel_data_pos)

# Extract cases and days
cases <- bel_data_pos$Cases
days <- 1:length(cases)

# Ensure all cases are positive for logarithmic transformation
if (any(cases <= 0)) {
  stop("The data contains zero or negative values, which are invalid for log transformation.")
}

# Log transform the cases and create polynomial regressors
log_cases <- log(cases)
t <- days
t2 <- t^2

# Fit the LAD model (tau=0.5 corresponds to the median)
lad_model <- rq(log_cases ~ t + t2, tau = 0.5)
print(summary(lad_model))

# Extract LAD estimates
beta_hat <- coef(lad_model)
beta_0 <- beta_hat[1]
beta_1 <- beta_hat[2]
beta_2 <- beta_hat[3]

# Bootstrap standard errors for LAD coefficients (R=1000 bootstrap replications)
lad_summary <- summary(lad_model, se = "boot", R = 1000)
beta_hat <- lad_summary$coefficients[, 1]
std_errors <- lad_summary$coefficients[, 2]

# Compute 95% confidence intervals for LAD coefficients
ci_lad_lower <- beta_hat - 1.96 * std_errors
ci_lad_upper <- beta_hat + 1.96 * std_errors
ci_lad <- cbind(ci_lad_lower, ci_lad_upper)

# Back-transform to original parameters:
#   a_hat = exp(beta_0 + beta_1^2/(4*beta_2))
#   l_hat = -beta_1/(2*beta_2)
#   s2_hat = -1/beta_2
a_hat <- exp(beta_0 + (beta_1^2) / (4 * beta_2))
l_hat <- -beta_1 / (2 * beta_2)
s2_hat <- -1 / beta_2

# Compute confidence intervals for a, l, and s^2
a_ci_lower <- exp(ci_lad_lower[1] + (ci_lad_lower[2]^2) / (4 * ci_lad_lower[3]))
a_ci_upper <- exp(ci_lad_upper[1] + (ci_lad_upper[2]^2) / (4 * ci_lad_upper[3]))
l_ci_lower <- -ci_lad_upper[2] / (2 * ci_lad_upper[3])
l_ci_upper <- -ci_lad_lower[2] / (2 * ci_lad_lower[3])
s2_ci_lower <- -1 / ci_lad_upper[3]
s2_ci_upper <- -1 / ci_lad_lower[3]

# Print COVID-19 model results
cat("COVID-19 Model Estimated Parameters and 95% Confidence Intervals:\n")
cat(sprintf("a: %.3f (95%% CI: [%.3f, %.3f])\n", a_hat, a_ci_lower, a_ci_upper))
cat(sprintf("l: %.3f (95%% CI: [%.3f, %.3f])\n", l_hat, l_ci_lower, l_ci_upper))
cat(sprintf("s^2: %.3f (95%% CI: [%.3f, %.3f])\n", s2_hat, s2_ci_lower, s2_ci_upper))

# ---------------------------
# Save COVID-19 Data and LAD Fit Plot as PNG
# ---------------------------
png("covid_cases.png", width = 800, height = 600)
fitted_values <- exp(beta_0 + beta_1 * t + beta_2 * t2)
plot(days, cases, type = "l", col = "blue", main = "COVID-19 Cases",
     xlab = "Day", ylab = "Cases")
lines(days, fitted_values, col = "red", lwd = 2)
legend("topright", legend = c("Observed", "LAD Fit"), col = c("blue", "red"), lty = 1)
dev.off()

# ------------------------------------------------------------
# Process Weekly Flu Data (H1N1)
# ------------------------------------------------------------
cases <- flu_weekly_global$total_H1N1
weeks <- 1:length(cases)

# Ensure all cases are positive for logarithmic transformation
if (any(cases <= 0)) {
  stop("The data contains zero or negative values, which are invalid for log transformation.")
}

# Log transform the flu cases and create polynomial regressors
log_cases <- log(cases)
t <- weeks
t2 <- t^2

# Fit the LAD model on flu data
lad_model <- rq(log_cases ~ t + t2, tau = 0.5)
print(summary(lad_model))

# Extract LAD estimates
beta_hat <- coef(lad_model)
beta_0 <- beta_hat[1]
beta_1 <- beta_hat[2]
beta_2 <- beta_hat[3]

# Bootstrap standard errors for flu data LAD coefficients
lad_summary <- summary(lad_model, se = "boot", R = 1000)
beta_hat <- lad_summary$coefficients[, 1]
std_errors <- lad_summary$coefficients[, 2]

# Compute 95% confidence intervals for flu LAD coefficients
ci_lad_lower <- beta_hat - 1.96 * std_errors
ci_lad_upper <- beta_hat + 1.96 * std_errors
ci_lad <- cbind(ci_lad_lower, ci_lad_upper)

# Back-transform to original parameters for flu data
a_hat <- exp(beta_0 + (beta_1^2) / (4 * beta_2))
l_hat <- -beta_1 / (2 * beta_2)
s2_hat <- -1 / beta_2

# Compute confidence intervals for a, l, and s^2 using flu data
a_ci <- exp(ci_lad[1, ] + (ci_lad[2, ]^2) / (4 * ci_lad[3, ]))
l_ci <- -ci_lad[2, ] / (2 * ci_lad[3, ])
s2_ci <- -1 / ci_lad[3, ]

# Print flu model results
cat("Flu Model Estimated Parameters and 95% Confidence Intervals:\n")
cat(sprintf("a: %.3f (95%% CI: [%.3f, %.3f])\n", a_hat, a_ci[1], a_ci[2]))
cat(sprintf("l: %.3f (95%% CI: [%.3f, %.3f])\n", l_hat, l_ci[1], l_ci[2]))
cat(sprintf("s^2: %.3f (95%% CI: [%.3f, %.3f])\n", s2_hat, s2_ci[1], s2_ci[2]))

# ---------------------------
# Save Weekly Flu Cases and LAD Fit Plot as PNG
# ---------------------------
png("weekly_flu_cases.png", width = 800, height = 600)
fitted_values <- exp(beta_0 + beta_1 * t + beta_2 * t2)
plot(weeks, cases, type = "l", col = "blue", main = "Weekly Flu Cases",
     xlab = "Week", ylab = "Cases")
lines(weeks, fitted_values, col = "red", lwd = 2)
legend("topright", legend = c("Observed", "LAD Fit"), col = c("blue", "red"), lty = 1)
dev.off()

