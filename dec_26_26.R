# =============================================================================
# hac_qr_functions.R
# Dependence-robust inference for quantile regression with a polynomial trend
# (companion to the note on STPA-D-26-00303, Section 5 / Proposition 3)
#
# Contents
#   1. Error processes: Gaussian-copula AR(1) with an arbitrary marginal law
#   2. Oracle quantities (true f(q_tau), true long-run variance omega^2_tau)
#   3. Sparsity estimators f(0): kernel (manuscript baseline) and Hall-Sheather
#   4. HAC long-run variance (Bartlett / QS), Galvao-Yoon (2024) bandwidth rule,
#      prewhitened variant, scalar and full-matrix sandwich estimators
#   5. Residual moving-block bootstrap
#   6. hac_rq(): ready-to-use inference for an rq() fit (for the applications)
#   7. One simulation replication
#
# Notation follows the note: u_t = e_t - q_tau, h_t = tau - 1{u_t < 0},
# Var(beta_hat) ~ f(0)^-2 (X'X)^-1 M (X'X)^-1,  M = Var(sum_t h_t x_t).
# With a slowly varying design (condition (D4)) M ~ omega^2 X'X, so
# Var(beta_hat) ~ (omega^2 / f(0)^2) (X'X)^-1   ("scalar" version).
# =============================================================================

suppressPackageStartupMessages({
  library(quantreg)
  library(KernSmooth)
  library(sn)
})

# -----------------------------------------------------------------------------
# 1. Error processes
# -----------------------------------------------------------------------------
# e_t = F^{-1}( Phi(g_t) ), g_t a stationary N(0,1) AR(1) with coefficient phi.
# - the marginal law of e_t is EXACTLY F (so f(q_tau) is known exactly);
# - the dependence is the Gaussian AR(1) one: a monotone transform of a
#   geometrically alpha-mixing process is again geometrically alpha-mixing;
# - the long-run variance of 1{e_t < q_tau} is available in closed form (below).

.marg_cache <- new.env()

# Skew-normal quantile function is slow: tabulate it on a grid in the
# normal-score scale z = Phi^{-1}(p) and interpolate (error ~ 1e-7).
.sn_table <- function() {
  if (is.null(.marg_cache$sn)) {
    z <- seq(-8, 8, by = 0.002)
    .marg_cache$sn <- list(z = z, q = sn::qsn(pnorm(z), xi = 0, omega = 1, alpha = 5))
  }
  .marg_cache$sn
}

# marginal law: quantile function, transform from N(0,1), density
marginal <- function(type) {
  switch(type,
         Gaussian = list(
           q   = function(p) qnorm(p),
           tr  = function(g) g,
           dens = function(x) dnorm(x)),
         Laplace = list(
           q   = function(p) ifelse(p < 0.5, log(2 * p), -log(2 * (1 - p))),
           tr  = function(g) ifelse(g <= 0, log(2 * pnorm(g)),
                                    -log(2 * pnorm(g, lower.tail = FALSE))),
           dens = function(x) 0.5 * exp(-abs(x))),
         Cauchy = list(
           q   = function(p) qcauchy(p),
           tr  = function(g) qcauchy(pnorm(g)),
           dens = function(x) dcauchy(x)),
         SkewNormal = list(
           q   = function(p) sn::qsn(p, xi = 0, omega = 1, alpha = 5),
           tr  = function(g) { tb <- .sn_table(); approx(tb$z, tb$q, xout = g, rule = 2)$y },
           dens = function(x) sn::dsn(x, xi = 0, omega = 1, alpha = 5)),
         stop("Unsupported noise type: ", type))
}

# stationary N(0,1) AR(1)
gen_gauss_ar1 <- function(n, phi) {
  if (phi == 0) return(rnorm(n))
  innov <- sqrt(1 - phi^2) * rnorm(n)
  innov[1] <- rnorm(1)                       # stationary start
  as.numeric(stats::filter(innov, phi, method = "recursive"))
}

gen_errors <- function(n, phi, mg) mg$tr(gen_gauss_ar1(n, phi))

# -----------------------------------------------------------------------------
# 2. Oracle quantities
# -----------------------------------------------------------------------------
# gamma(rho) = Cov(1{g0 <= z}, 1{g1 <= z}) for (g0,g1) standard bivariate normal
# with correlation rho and z = Phi^{-1}(tau).  By Plackett's identity
#   gamma(rho) = int_0^rho exp(-z^2/(1+s)) / (2 pi sqrt(1-s^2)) ds .
# Check against Galvao-Yoon (2024, Fig. 1): gamma(0.5)/(0.25) = 0.333 at tau=0.5.
gamma_rho <- function(rho, tau) {
  z <- qnorm(tau)
  f <- function(s) exp(-z^2 / (1 + s)) / (2 * pi * sqrt(1 - s^2))
  vapply(rho, function(r) if (r == 0) 0 else integrate(f, 0, r, rel.tol = 1e-10)$value, 0)
}

# autocovariances gamma_0..gamma_K of h_t = tau - 1{e_t < q_tau} (true values)
true_acov_h <- function(tau, phi, n, tol = 1e-10) {
  gam0 <- tau * (1 - tau)
  if (phi == 0) return(gam0)
  K <- min(n - 1, ceiling(log(tol) / log(abs(phi))))
  c(gam0, gamma_rho(abs(phi)^(1:K) * sign(phi)^(1:K), tau))
}

# true long-run variance omega^2_tau = gamma_0 + 2 sum_k gamma_k
true_omega2 <- function(tau, phi) {
  g <- true_acov_h(tau, phi, n = 1e6, tol = 1e-12)
  g[1] + 2 * sum(g[-1])
}

# -----------------------------------------------------------------------------
# 3. Sparsity (density at the tau-quantile) estimators; res = QR residuals
# -----------------------------------------------------------------------------
# (a) manuscript baseline: Gaussian kernel, Sheather-Jones bandwidth, bkde
f0_kde <- function(res) {
  h <- bw.SJ(res)
  kde <- bkde(res, bandwidth = h, kernel = "normal")
  f0 <- approx(kde$x, kde$y, xout = 0)$y
  if (is.na(f0) || f0 < 1e-10) f0 <- 1 / (length(res) * h)
  f0
}

# (b) Siddiqui / Hall-Sheather: f(0) ~ 2h / (Qhat(tau+h) - Qhat(tau-h)),
#     with Qhat the empirical quantile function of the residuals.  Quantile
#     differences do not depend on the tails, unlike a kernel on the raw scale.
f0_hs <- function(res, tau, alpha = 0.05) {
  n <- length(res)
  h <- quantreg::bandwidth.rq(tau, n, hs = TRUE, alpha = alpha)
  h <- min(h, 0.45 * min(tau, 1 - tau))      # keep tau +- h inside (0,1)
  q <- quantile(res, c(tau - h, tau + h), type = 8, names = FALSE)
  2 * h / (q[2] - q[1])
}

# -----------------------------------------------------------------------------
# 4. HAC long-run variance of h_t
# -----------------------------------------------------------------------------
kern_w <- function(x, kernel = c("bartlett", "qs")) {
  kernel <- match.arg(kernel)
  x <- abs(x)
  if (kernel == "bartlett") return(pmax(0, 1 - x))
  w <- rep(1, length(x)); nz <- x > 0
  z <- 6 * pi * x[nz] / 5
  w[nz] <- 25 / (12 * pi^2 * x[nz]^2) * (sin(z) / z - cos(z))
  w
}

# Galvao-Yoon (2024, Sec. 5) AR(1)-based MSE-optimal bandwidth, applied to h_t.
#   Bartlett: S = 1.1447 (theta1 n)^(1/3), theta1 = 4 phi^2 / ((1+phi)^2 (1-phi)^2)
#   QS      : S = 1.3221 (theta2 n)^(1/5), theta2 = 4 phi^2 / (1-phi)^4
# phi: "sample" = lag-1 sample autocorrelation of h_t;
#      "star"   = GY bias-corrected estimator (bivariate-normal approximation,
#                 computed from the autocorrelation of the residuals `res`);
#      "auto"   = "star" if n <= 100 (GY's recommendation), "sample" otherwise.
gy_phi <- function(h, res = NULL, tau = NULL, method = c("auto", "sample", "star")) {
  method <- match.arg(method)
  n <- length(h)
  if (method == "auto") method <- if (n <= 100 && !is.null(res)) "star" else "sample"
  if (method == "sample") {
    phi <- acf(h, lag.max = 1, type = "correlation", plot = FALSE)$acf[2]
  } else {
    rho <- acf(res, lag.max = 1, type = "correlation", plot = FALSE)$acf[2]
    rho <- min(max(rho, 0), 0.999)
    phi <- gamma_rho(rho, tau) / (tau * (1 - tau))
  }
  min(max(phi, 0), 0.97)                     # keep the bandwidth finite
}

gy_bandwidth <- function(phi, n, kernel = c("bartlett", "qs")) {
  kernel <- match.arg(kernel)
  S <- if (kernel == "bartlett") {
    1.1447 * (4 * phi^2 / ((1 + phi)^2 * (1 - phi)^2) * n)^(1 / 3)
  } else {
    1.3221 * (4 * phi^2 / (1 - phi)^4 * n)^(1 / 5)
  }
  min(max(S, 1), n - 2)                      # as in the GY code: S in [1, n-2]
}

# scalar long-run variance: sum_j k(j/S) gamma_hat_j, gamma_hat_j = (1/n) sum h_t h_{t+j}
lrv_kernel <- function(h, S, kernel = c("bartlett", "qs")) {
  kernel <- match.arg(kernel)
  n <- length(h)
  L <- if (kernel == "bartlett") min(n - 1, ceiling(S)) else n - 1
  gam <- acf(h, lag.max = L, type = "covariance", demean = FALSE, plot = FALSE)$acf[, 1, 1]
  gam[1] + 2 * sum(kern_w((1:L) / S, kernel) * gam[-1])
}

# prewhitened (Andrews-Monahan) Bartlett long-run variance, AR(1) filter
lrv_prewhite <- function(h, kernel = "bartlett") {
  n <- length(h)
  a <- sum(h[-1] * h[-n]) / sum(h[-n]^2)
  a <- min(max(a, -0.97), 0.97)
  v <- h[-1] - a * h[-n]
  S <- gy_bandwidth(gy_phi(v, method = "sample"), n - 1, kernel)
  lrv_kernel(v, S, kernel) / (1 - a)^2
}

# full-matrix sandwich:  f0^-2 (X'X)^-1 M (X'X)^-1,
#   M = sum_t h_t^2 x_t x_t' + sum_{j>=1} k(j/S) sum_t h_t h_{t+j} (x_t x_{t+j}' + x_{t+j} x_t').
# Needed when the design is NOT slowly varying (seasonal dummies / Fourier
# terms): there M is not proportional to X'X and the scalar shortcut fails.
sandwich_cov <- function(X, h, f0, S, kernel = "bartlett") {
  n <- nrow(X)
  Z <- X * h
  XtXi <- solve(crossprod(X))
  M <- crossprod(Z)
  L <- if (kernel == "bartlett") min(n - 1, ceiling(S)) else min(n - 1, ceiling(50 * S))
  for (j in seq_len(L)) {
    w <- kern_w(j / S, kernel)
    if (w == 0) next
    G <- crossprod(Z[1:(n - j), , drop = FALSE], Z[(1 + j):n, , drop = FALSE])
    M <- M + w * (G + t(G))
  }
  XtXi %*% M %*% XtXi / f0^2
}

# oracle finite-sample sandwich with the TRUE autocovariances of h_t
# (the benchmark: true f(q_tau) and true gamma_j, finite-sample design)
oracle_cov <- function(X, gam, f0) {
  n <- nrow(X)
  XtX <- crossprod(X)
  M <- gam[1] * XtX
  K <- length(gam) - 1
  for (j in seq_len(K)) {
    G <- crossprod(X[1:(n - j), , drop = FALSE], X[(1 + j):n, , drop = FALSE])
    M <- M + gam[j + 1] * (G + t(G))
  }
  XtXi <- solve(XtX)
  XtXi %*% M %*% XtXi / f0^2
}

# -----------------------------------------------------------------------------
# 5. Residual moving-block bootstrap (SD-based standard errors)
# -----------------------------------------------------------------------------
mbb_se <- function(X, fitted, res, tau, B = 199, len = NULL, method = "br") {
  n <- length(res)
  if (is.null(len)) len <- max(2, ceiling(n^(1/3)))
  nb <- ceiling(n / len)
  smax <- n - len + 1
  out <- matrix(NA_real_, B, ncol(X))
  for (b in seq_len(B)) {
    st <- sample.int(smax, nb, replace = TRUE)
    idx <- as.vector(outer(0:(len - 1), st, "+"))[1:n]
    ys <- fitted + res[idx]
    out[b, ] <- quantreg::rq.fit(X, ys, tau = tau, method = method)$coefficients
  }
  apply(out, 2, sd)
}

# -----------------------------------------------------------------------------
# 6. Ready-to-use inference for an rq() fit (e.g. the three applications)
# -----------------------------------------------------------------------------
# type = "scalar": se^2 = (omega_hat^2 / f0^2) diag((X'X)^-1)  -- polynomial trend only
# type = "full"  : sandwich with lag-weighted  sum h_t h_{t+j} x_t x_{t+j}'
#                  -- use it whenever the model has seasonal dummies / Fourier terms
hac_rq <- function(fit, tau = fit$tau, kernel = c("bartlett", "qs"),
                   type = c("full", "scalar"), phi_method = "auto",
                   f0 = NULL, level = 0.95) {
  kernel <- match.arg(kernel); type <- match.arg(type)
  X <- fit$x; res <- as.numeric(fit$residuals); n <- length(res)
  h <- tau - (res < 0)
  if (is.null(f0)) f0 <- f0_hs(res, tau)
  phi <- gy_phi(h, res, tau, phi_method)
  S <- gy_bandwidth(phi, n, kernel)
  if (type == "scalar") {
    V <- lrv_kernel(h, S, kernel) / f0^2 * solve(crossprod(X))
  } else {
    V <- sandwich_cov(X, h, f0, S, kernel)
  }
  se <- sqrt(diag(V)); b <- coef(fit)
  z <- qnorm(1 - (1 - level) / 2)
  out <- data.frame(estimate = b, se = se, lower = b - z * se, upper = b + z * se)
  attr(out, "info") <- list(bandwidth = S, phi = phi, f0 = f0, vcov = V, kernel = kernel, type = type)
  out
}

# -----------------------------------------------------------------------------
# 7. One simulation replication for a given cell
# -----------------------------------------------------------------------------
# cell: list(n, tau, phi, type, X, XtXi, mg, q_tau, truth, orc_se, f0_true, w2_true)
one_rep <- function(cell, cfg) {
  n <- cell$n; tau <- cell$tau
  e <- gen_errors(n, cell$phi, cell$mg)
  y <- cell$mu + e                            # mu = trend in the scaled coordinates
  fit <- quantreg::rq.fit(cell$X, y, tau = tau, method = "br")
  b <- fit$coefficients
  res <- as.numeric(fit$residuals)
  h <- tau - (res < 0)
  d <- diag(cell$XtXi)                        # diag (X'X)^-1
  
  f_kde <- f0_kde(res)
  f_hs  <- f0_hs(res, tau)
  
  phi_h <- gy_phi(h, res, tau, cfg$phi_method)
  S_b <- gy_bandwidth(phi_h, n, "bartlett")
  S_q <- gy_bandwidth(phi_h, n, "qs")
  w2_b  <- lrv_kernel(h, S_b, "bartlett")
  w2_q  <- lrv_kernel(h, S_q, "qs")
  w2_pw <- lrv_prewhite(h)
  
  se <- rbind(
    iid_kde      = sqrt(tau * (1 - tau) / f_kde^2 * d),
    iid_hs       = sqrt(tau * (1 - tau) / f_hs^2 * d),
    hac_bartlett = sqrt(w2_b / f_hs^2 * d),
    hac_qs       = sqrt(w2_q / f_hs^2 * d),
    hac_prewhite = sqrt(w2_pw / f_hs^2 * d),
    oracle       = cell$orc_se)
  if (cfg$include_full) {
    se <- rbind(se, hac_full_bartlett =
                  sqrt(diag(sandwich_cov(cell$X, h, f_hs, S_b, "bartlett"))))
  }
  for (dl in cfg$relaxed_deltas) {            # manuscript's relaxed interval (old method)
    r <- matrix(sqrt(tau * (1 - tau) / f_kde^2 * d) * n^dl, nrow = 1,
                dimnames = list(paste0("relaxed_kde_", dl), NULL))
    se <- rbind(se, r)
  }
  if (cfg$mbb_B > 0) {
    se <- rbind(se, mbb = mbb_se(cell$X, fitted = y - res, res = res, tau = tau,
                                 B = cfg$mbb_B, len = cfg$mbb_len))
  }
  list(b = b, se = se, S = c(bartlett = S_b, qs = S_q), phi = phi_h,
       f = c(kde = f_kde, hs = f_hs), w2 = c(bartlett = w2_b, qs = w2_q, prewhite = w2_pw))
}
