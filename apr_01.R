# library(quantmod)
# 
# sp500 <- new.env()
# 
# getSymbols("^GSPC", env = sp500, src = "yahoo", from = as.Date("1992-01-01"), to = as.Date("2024-12-31"))
# 
# GSPC <- sp500$GSPC
# 
# head(GSPC)
# 
# chart_Series(GSPC$GSPC.Open)
# 
# SP.we <- apply.weekly(GSPC, tail, 1)
# 
# SPC.we <- Cl(SP.we)
# 
# plot(SPC.we)
# 
# lr <- diff(log(SPC.we))
# 
# plot(lr)
# 
# getSymbols("^VIX", env = sp500, src = "yahoo", from = as.Date("1992-01-01"), to = as.Date("2024-12-31"))
# 
# VIX <- sp500$VIX
# 
# chart_Series(VIX)

#===============================================================================

# Load data (e.g., SP500 and VIX from 1990-2023)
library(quantmod)
library(tidyverse)
getSymbols(c("^GSPC", "^VIX"), from = "1992-01-01")
returns <- dailyReturn(GSPC$GSPC.Adjusted, type = 'log')
vix <- VIX$VIX.Adjusted

# Align dates and create polynomial terms
data <- merge(returns, vix) %>% na.omit()
names(data) <- c("returns","vix")
data$vix_sq <- data$vix^2
# data$vix_cu <- data$vix^3

library(quantreg)
# Quantile regression for τ = 0.05 (extreme losses)
qr_low <- rq(returns ~ vix + vix_sq, tau = 0.05, data = data)

# Quantile regression for τ = 0.95 (extreme gains)
qr_high <- rq(returns ~ vix + vix_sq, tau = 0.95, data = data)

summary(qr_low)

summary(qr_high)

#===============================================================================

r <- as.numeric(data$returns)
v <- as.numeric(data$vix)

plot(r~v)
qr_low_linear <- rq(returns ~ vix, tau = 0.05, data = data)
AIC(qr_low_linear, qr_low)  # Lower AIC = better fit

library(ggplot2)
ggplot(data, aes(x=vix, y=returns)) +
  geom_point(alpha=0.2) +
  geom_quantile(quantiles=0.01, formula=y ~ poly(x, 2), color="red") +
  geom_quantile(quantiles=0.99, formula=y ~ poly(x, 2), color="blue") +
  labs(title="Quantile Regression Fits: VIX vs. Returns")
