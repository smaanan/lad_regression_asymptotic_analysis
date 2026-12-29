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
    # qsn() is numerically unreliable beyond this range (p < 3e-6 or z > 5.4);
    # draws outside are clamped to the end points (probability ~ 3e-6 per draw).
    z <- seq(-4.5, 5.3, by = 0.002)
    .marg_cache$sn <- list(z = z, q = sn::qsn(pnorm(z), xi = 0, omega = 1, alpha = 5,
                                               solver = "RFB"))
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
      q   = function(p) sn::qsn(p, xi = 0, omega = 1, alpha = 5, solver = "RFB"),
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
# (a) Gaussian-kernel estimate evaluated DIRECTLY at zero (no bkde binning).
# If bandwidth is omitted, use bw.nrd0 (robust Silverman rule). Supplying a
# bandwidth permits the deterministic b_n used in the Step 2 theorem. Direct
# evaluation avoids a grid spanning the extreme Cauchy observations.
f0_kde <- function(res, bandwidth = NULL) {
  res <- as.numeric(res)
  res <- res[is.finite(res)]
  n <- length(res)
  if (n < 2L) return(NA_real_)
  h <- if (is.null(bandwidth)) {
    tryCatch(stats::bw.nrd0(res), error = function(e) NA_real_)
  } else as.numeric(bandwidth)[1L]
  if (!is.finite(h) || h <= 0) return(NA_real_)
  f0 <- mean(stats::dnorm(res / h)) / h
  if (!is.finite(f0) || f0 <= 0) NA_real_ else f0
}

# Quantile-regression score convention used throughout. Exact zero residuals
# are assigned to the nonnegative side; no numerical tolerance is imposed.
qr_score <- function(res, tau) tau - as.numeric(res < 0)

safe_numeric <- function(expr) {
  tryCatch({
    z <- force(expr)
    if (length(z) != 1L || !is.finite(z)) NA_real_ else as.numeric(z)
  }, error = function(e) NA_real_)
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
kern_w <- function(x, kernel = c("bartlett", "qs", "truncated")) {
  kernel <- match.arg(kernel)
  x <- abs(x)
  if (kernel == "truncated") return(as.numeric(x <= 1))
  if (kernel == "bartlett") return(pmax(0, 1 - x))
  w <- rep(1, length(x)); nz <- x > 0
  z <- 6 * pi * x[nz] / 5
  w[nz] <- 25 / (12 * pi^2 * x[nz]^2) * (sin(z) / z - cos(z))
  w
}

# ---- Ports of the helper functions of Galvao & Yoon (2024), hac_qr_fn.R ------
# gy_ar1   = ar1()       : AR(1) coefficient of a demeaned series with the
#                          finite-sample correction (n*phi + 1)/(n - 1), and the
#                          s.d. of the AR(1) residuals
# gy_band  = band()      : MSE-optimal bandwidth from the sample AR(1) coefficient(s)
#                          (one column: scalar rule; several columns: weighted rule)
# gy_band_star = band.new(): alternative rule using the bivariate-normal
#                          approximation (their phi*), recommended for n <= 100
# Kernels: "bartlett" (their ker = 2), "qs" (ker = 3), "truncated" (ker = 1, uses
# the Bartlett constants as in the original).
gy_ar1 <- function(x) {
  n <- length(x)
  x1 <- x[1:(n - 1)]; x2 <- x[2:n]
  s1 <- sum((x1 - mean(x1)) * (x2 - mean(x2)))
  s2 <- sum((x1 - mean(x1))^2)
  delta <- (s1 / s2) * n / (n - 1) + 1 / (n - 1)
  er <- x2 - mean(x2) - delta * x1
  list(delta = delta, sigma = sd(er))
}

.gy_S <- function(delta, sigma, n, kernel) {
  qs <- (kernel == "qs")
  if (length(delta) == 1) {
    ah <- if (!qs) (2 * delta / (1 - delta^2))^2 else (2 * delta / (1 - delta)^2)^2
  } else {
    if (!qs) { e1 <- 4 * delta^2 * sigma^4 / ((1 - delta)^6 * (1 + delta)^2)
               e2 <- sigma^4 / (1 - delta)^4 }
    else     { e1 <- 4 * delta^2 * sigma^4 / (1 - delta)^8
               e2 <- sigma^4 / (1 - delta)^4 }
    ah <- sum(e1) / sum(e2)
  }
  S <- if (!qs) 1.1447 * (ah * n)^(1 / 3) else 1.3221 * (ah * n)^(1 / 5)
  if (!is.finite(S)) S <- n - 2               # delta = 1 (unit root): maximal bandwidth
  min(max(round(S), 1), n - 2)                # as in hac_qr_fn.R and the GY scripts
}

gy_band <- function(Y, kernel = "bartlett") {
  Y <- as.matrix(Y)
  ar <- lapply(seq_len(ncol(Y)), function(j) gy_ar1(Y[, j]))
  .gy_S(vapply(ar, `[[`, 0, "delta"), vapply(ar, `[[`, 0, "sigma"), nrow(Y), kernel)
}

# res: QR residuals; h = tau - 1{res<0}; X: regressors (NULL = scalar rule)
gy_band_star <- function(res, tau, kernel = "bartlett", h = NULL, X = NULL) {
  n <- length(res)
  rho <- min(max(gy_ar1(res)$delta, -0.999), 0.999)
  c1 <- gamma_rho(rho, tau)                   # Phi2((0,0); mean -qnorm(tau), corr rho) - tau^2
  if (abs(c1) < 1e-8) c1 <- 0
  del_h <- c1 / (tau * (1 - tau))
  if (is.null(X)) return(.gy_S(del_h, NA, n, kernel))
  delta <- sigma <- numeric(ncol(X))
  for (j in seq_len(ncol(X))) {
    xj <- X[, j]
    del_x <- if (all(xj == xj[1])) 1 else gy_ar1(xj)$delta
    delta[j] <- del_h * del_x
    sigma[j] <- gy_ar1(h * xj)$sigma
  }
  .gy_S(delta, sigma, n, kernel)
}

# bandwidth for the SCALAR long-run variance of h_t.
# method: "sample" (gy_band on h), "star" (gy_band_star); "auto" is retained
# only for backwards compatibility and switches at n=100 (not recommended).
gy_bw_scalar <- function(h, res, tau, kernel, method = "sample") {
  n <- length(h)
  if (method == "auto") method <- if (n <= 100) "star" else "sample"
  if (method == "star") gy_band_star(res, tau, kernel) else gy_band(h, kernel)
}

# Theoretical-rate bandwidth: enforce S_n -> infinity and S_n = o(sqrt(n)).
# The particular exponents are a transparent finite-sample implementation of
# the rate restrictions used in the accompanying theorem, not a re-derivation
# of the Galvao-Yoon AMSE-optimal rule.
truncate_bandwidth <- function(S, n, lower = ceiling(log(n)), upper = floor(n^0.4)) {
  lo <- max(1L, as.integer(lower))
  hi <- min(n - 2L, max(lo, as.integer(upper)))
  if (!is.finite(S)) S <- lo
  as.integer(min(max(round(S), lo), hi))
}

gy_bw_scalar_truncated <- function(h, res, tau, kernel, method = "sample") {
  n <- length(h)
  truncate_bandwidth(gy_bw_scalar(h, res, tau, kernel, method), n)
}

# bandwidth for the FULL-MATRIX estimator: weighted rule over the columns of z_t = h_t x_t
gy_bw_full <- function(h, res, X, tau, kernel, method = "sample") {
  n <- length(h)
  if (method == "auto") method <- if (n <= 100) "star" else "sample"
  if (method == "star") gy_band_star(res, tau, kernel, h = h, X = X) else gy_band(X * h, kernel)
}

# scalar long-run variance: sum_j k(j/S) gamma_hat_j, gamma_hat_j = (1/n) sum h_t h_{t+j}
# (no demeaning, as in hac.se: h_t is a mean-zero score)
lrv_kernel <- function(h, S, kernel = "bartlett") {
  n <- length(h)
  L <- if (kernel == "qs") n - 2 else min(n - 1, ceiling(S))    # GY: QS sums lags 1..n-2
  gam <- acf(h, lag.max = L, type = "covariance", demean = FALSE, plot = FALSE)$acf[, 1, 1]
  gam[1] + 2 * sum(kern_w((1:L) / S, kernel) * gam[-1])
}

# prewhitened (Andrews-Monahan) Bartlett long-run variance, AR(1) filter
lrv_prewhite <- function(h, kernel = "bartlett") {
  n <- length(h)
  a <- sum(h[-1] * h[-n]) / sum(h[-n]^2)
  a <- min(max(a, -0.97), 0.97)
  v <- h[-1] - a * h[-n]
  S <- gy_band(v, kernel)
  lrv_kernel(v, S, kernel) / (1 - a)^2
}

# Full-matrix sandwich:  f0^-2 (X'X)^-1 M (X'X)^-1, with lagged cross-products.
# Retained as an exploratory comparison for designs that violate slow variation
# (e.g. seasonal dummies / Fourier terms). Its consistency is NOT established
# by the scalar polynomial-design result in the Step 2 note.
sandwich_cov <- function(X, h, f0 = NULL, S, kernel = "bartlett", Hinv = NULL) {
  n <- nrow(X)
  Z <- X * h
  if (is.null(Hinv)) Hinv <- solve(crossprod(X)) / f0   # (f0 X'X)^-1
  M <- crossprod(Z)
  L <- if (kernel == "bartlett" || kernel == "truncated") min(n - 1, ceiling(S)) else n - 2
  for (j in seq_len(L)) {
    w <- kern_w(j / S, kernel)
    if (w == 0) next
    G <- crossprod(Z[1:(n - j), , drop = FALSE], Z[(1 + j):n, , drop = FALSE])
    M <- M + w * (G + t(G))
  }
  Hinv %*% M %*% Hinv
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
# type = "scalar": Step 2 estimator for the slowly varying polynomial design.
# type = "full"  : exploratory matrix comparison; not covered by Step 2 for
#                  designs violating the slow-variation condition (D4).
# Defaults use a rate-truncated GY bandwidth and deterministic b_n = n^(-1/5).
hac_rq <- function(fit, tau = fit$tau, kernel = c("bartlett", "qs"),
                   type = c("scalar", "full"), phi_method = "sample",
                   density = c("kde", "hs", "nid"),
                   bandwidth = c("truncated", "gy"), kde_bandwidth = NULL,
                   level = 0.95) {
  kernel <- match.arg(kernel); type <- match.arg(type)
  density <- match.arg(density); bandwidth <- match.arg(bandwidth)
  X <- fit$x; res <- as.numeric(fit$residuals); n <- length(res)
  h <- qr_score(res, tau)
  if (density == "nid") {  # quantreg's non-iid sparsity estimate
    Hinv <- summary(fit, se = "nid", covariance = TRUE)$Hinv
    f0 <- NA_real_
  } else {
    if (density == "hs") f0 <- f0_hs(res, tau)
    else {
      b0 <- if (is.null(kde_bandwidth)) n^(-1/5) else kde_bandwidth
      f0 <- f0_kde(res, bandwidth = b0)
    }
    Hinv <- solve(crossprod(X)) / f0
  }
  if (type == "scalar") {
    S0 <- gy_bw_scalar(h, res, tau, kernel, phi_method)
    S <- if (bandwidth == "truncated") truncate_bandwidth(S0, n) else S0
    V <- lrv_kernel(h, S, kernel) * (Hinv %*% crossprod(X) %*% Hinv)
  } else {
    # Exploratory full-matrix estimator; its consistency is not established
    # by the scalar polynomial-design theorem in Step 2.
    S <- gy_bw_full(h, res, X, tau, kernel, phi_method)
    if (bandwidth == "truncated") S <- truncate_bandwidth(S, n)
    V <- sandwich_cov(X, h, S = S, kernel = kernel, Hinv = Hinv)
  }
  se <- sqrt(diag(V)); b <- coef(fit)
  z <- qnorm(1 - (1 - level) / 2)
  out <- data.frame(estimate = b, se = se, lower = b - z * se, upper = b + z * se)
  attr(out, "info") <- list(bandwidth = S, f0 = f0, vcov = V, kernel = kernel,
                            type = type, density = density, bandwidth_rule = bandwidth)
  out
}

# -----------------------------------------------------------------------------
# 7. One simulation replication for a given cell
# -----------------------------------------------------------------------------
# cell: list(n, tau, phi, type, X, XtXi, mg, q_tau, truth, orc_se, f0_true, w2_true)
one_rep <- function(cell, cfg) {
  n <- cell$n; tau <- cell$tau
  e <- gen_errors(n, cell$phi, cell$mg)
  y <- cell$mu + e
  d <- diag(cell$XtXi)

  # A failed QR fit must not abort the simulation cell. Return a shape-stable
  # record with NA estimates so vapply/rbind continue to work.
  fit <- tryCatch(quantreg::rq.fit(cell$X, y, tau = tau, method = "br"),
                  error = function(e) NULL)
  if (is.null(fit) || length(fit$coefficients) != 3L ||
      any(!is.finite(fit$coefficients)) || length(fit$residuals) != n ||
      any(!is.finite(fit$residuals))) {
    base_methods <- c("iid_kde", "iid_hs", "hac_bartlett", "hac_bartlett_kde",
      "hac_bartlett_trunc", "hac_bartlett_trunc_kde", "hac_bartlett_x1.5",
      "hac_bartlett_x2", "hac_qs", "hac_prewhite", "oracle")
    if (isTRUE(cfg$include_full)) base_methods <- c(base_methods, "hac_full_bartlett")
    if (length(cfg$relaxed_deltas)) base_methods <- c(base_methods,
      paste0("relaxed_kde_", cfg$relaxed_deltas))
    if (cfg$mbb_B > 0) base_methods <- c(base_methods, "mbb")
    return(list(b = rep(NA_real_, 3),
      se = matrix(NA_real_, nrow = length(base_methods), ncol = 3,
                  dimnames = list(base_methods, NULL)),
      S = setNames(rep(NA_real_, 5), c("bartlett", "qs", "bartlett_trunc",
                                      "bartlett_x1.5", "bartlett_x2")),
      phi = NA_real_, f = c(kde = NA_real_, kde_fixed = NA_real_, hs = NA_real_),
      w2 = setNames(rep(NA_real_, 7), c("bartlett", "qs", "prewhite", "bartlett_trunc",
        "bartlett_trunc_kde", "bartlett_x1.5", "bartlett_x2"))))
  }

  b <- as.numeric(fit$coefficients)
  res <- as.numeric(fit$residuals)
  h <- qr_score(res, tau)

  # bw.nrd0 is retained as a conventional, data-adaptive comparison. The
  # fixed n^(-1/5) bandwidth is the simulation counterpart of Step 2's b_n;
  # all simulated marginal scales are one, so its scale multiplier defaults 1.
  f_kde <- safe_numeric(f0_kde(res))
  b_fixed <- cfg$kde_bw_scale * n^(-1/5)
  f_kde_fixed <- safe_numeric(f0_kde(res, bandwidth = b_fixed))
  f_hs <- safe_numeric(f0_hs(res, tau))

  phi_h <- safe_numeric(gy_ar1(h)$delta)
  S_b <- safe_numeric(gy_bw_scalar(h, res, tau, "bartlett", cfg$phi_method))
  S_q <- safe_numeric(gy_bw_scalar(h, res, tau, "qs", cfg$phi_method))
  S_bt <- safe_numeric(gy_bw_scalar_truncated(h, res, tau, "bartlett", cfg$phi_method))
  w2_b <- if (is.finite(S_b)) safe_numeric(lrv_kernel(h, S_b, "bartlett")) else NA_real_
  w2_q <- if (is.finite(S_q)) safe_numeric(lrv_kernel(h, S_q, "qs")) else NA_real_
  w2_bt <- if (is.finite(S_bt)) safe_numeric(lrv_kernel(h, S_bt, "bartlett")) else NA_real_
  w2_pw <- safe_numeric(lrv_prewhite(h))

  # Sensitivity multipliers are applied to the raw GY bandwidth; they are
  # descriptive checks, not automatically covered by the Step 2 theorem.
  S_b15 <- if (is.finite(S_b)) min(max(round(1.5 * S_b), 1L), n - 2L) else NA_real_
  S_b2 <- if (is.finite(S_b)) min(max(round(2 * S_b), 1L), n - 2L) else NA_real_
  w2_b15 <- if (is.finite(S_b15)) safe_numeric(lrv_kernel(h, S_b15, "bartlett")) else NA_real_
  w2_b2 <- if (is.finite(S_b2)) safe_numeric(lrv_kernel(h, S_b2, "bartlett")) else NA_real_

  se <- rbind(
    iid_kde = sqrt(tau * (1 - tau) / f_kde^2 * d),
    iid_hs = sqrt(tau * (1 - tau) / f_hs^2 * d),
    hac_bartlett = sqrt(w2_b / f_hs^2 * d),
    hac_bartlett_kde = sqrt(w2_b / f_kde^2 * d),
    hac_bartlett_trunc = sqrt(w2_bt / f_hs^2 * d),
    hac_bartlett_trunc_kde = sqrt(w2_bt / f_kde_fixed^2 * d),
    hac_bartlett_x1.5 = sqrt(w2_b15 / f_hs^2 * d),
    hac_bartlett_x2 = sqrt(w2_b2 / f_hs^2 * d),
    hac_qs = sqrt(w2_q / f_hs^2 * d),
    hac_prewhite = sqrt(w2_pw / f_hs^2 * d),
    oracle = cell$orc_se)

  if (cfg$include_full) {
    # Exploratory only: Step 2 does not prove consistency of this matrix
    # estimator for designs outside the slow-variation condition (D4).
    S_full <- safe_numeric(gy_bw_full(h, res, cell$X, tau, "bartlett", cfg$phi_method))
    V_full <- if (is.finite(S_full) && is.finite(f_hs)) {
      tryCatch(sandwich_cov(cell$X, h, f_hs, S = S_full, kernel = "bartlett"),
               error = function(e) NULL)
    } else NULL
    se <- rbind(se, hac_full_bartlett = if (is.null(V_full)) rep(NA_real_, 3) else sqrt(diag(V_full)))
  }
  for (dl in cfg$relaxed_deltas) {
    r <- matrix(sqrt(tau * (1 - tau) / f_kde^2 * d) * n^dl, nrow = 1,
                dimnames = list(paste0("relaxed_kde_", dl), NULL))
    se <- rbind(se, r)
  }
  if (cfg$mbb_B > 0) {
    mbb <- tryCatch(mbb_se(cell$X, fitted = y - res, res = res, tau = tau,
                           B = cfg$mbb_B, len = cfg$mbb_len),
                    error = function(e) rep(NA_real_, 3))
    se <- rbind(se, mbb = mbb)
  }
  list(b = b, se = se,
       S = c(bartlett = S_b, qs = S_q, bartlett_trunc = S_bt,
             bartlett_x1.5 = S_b15, bartlett_x2 = S_b2),
       phi = phi_h, f = c(kde = f_kde, kde_fixed = f_kde_fixed, hs = f_hs),
       w2 = c(bartlett = w2_b, qs = w2_q, prewhite = w2_pw,
              bartlett_trunc = w2_bt, bartlett_trunc_kde = w2_bt,
              bartlett_x1.5 = w2_b15, bartlett_x2 = w2_b2))
}

