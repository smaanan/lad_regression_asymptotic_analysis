# =============================================================================
# sim_hac_polynomial.R
# Coverage AND width of confidence intervals for quantile regression with a
# quadratic trend and serially dependent errors.  Replaces the "relaxation"
# simulations (apr_19_26.R).  Requires dec_26_26.R in the same folder.
#
# DGP    y_t = b0 + b1 t + b2 t^2 + e_t,  t = 1..n  (manuscript values 2, 0.1, 0.01)
#        e_t = F^{-1}(Phi(g_t)), g_t stationary N(0,1) AR(1) with coefficient phi
#        F in {Gaussian, Laplace, Cauchy, SkewNormal(alpha=5)}   (exact marginals)
# Fit    rq() at tau on the SCALED design (1, t/n, (t/n)^2): same fitted values
#        and the same coverage as the raw design (QR is equivariant to
#        reparametrisation), but numerically stable for large n.
# Target intercept: b0 + q_tau;  slopes: b1*n and b2*n^2 (scaled coordinates).
#
# Methods (columns "method" in the output)
#   iid_kde        manuscript baseline: tau(1-tau)/f_kde^2, Gaussian kernel, bw.SJ
#   iid_hs         i.i.d. formula with the Hall-Sheather sparsity estimate
#   hac_bartlett   omega^2 by Bartlett kernel, Galvao-Yoon bandwidth, f_hs
#   hac_qs         same with the quadratic-spectral kernel
#   hac_prewhite   AR(1)-prewhitened Bartlett HAC
#   hac_full_bartlett  full-matrix sandwich (no slow-variation shortcut)
#   mbb            residual moving-block bootstrap (SD-based), if mbb_B > 0
#   relaxed_kde_d  manuscript's relaxed interval (SE x n^d), the old method
#   oracle         TRUE f(q_tau) and TRUE autocovariances of h_t (benchmark)
# =============================================================================

source("dec_26_26.R")

# ------------------------------- configuration -------------------------------
cfg <- list(
  n_values        = c(100, 200, 500, 1000, 2000),
  tau_values      = c(0.25, 0.5, 0.75),
  phi_values      = c(0, 0.3, 0.6, 0.8),
  noise_types     = c("Gaussian", "Laplace", "Cauchy", "SkewNormal"),
  R               = 1000,                 # replications per cell
  beta_raw        = c(2, 0.1, 0.01),      # manuscript parameters (raw t)
  phi_method      = "auto",               # GY: bias-corrected phi if n <= 100
  include_full    = TRUE,                 # full-matrix HAC as a robustness check
  relaxed_deltas  = 0.2,                  # old method: SE x n^0.2 (use numeric(0) to drop)
  mbb_B           = 0,                    # bootstrap replications (0 = skip; 199 is typical)
  mbb_len         = NULL,                 # block length (default ceiling(n^(1/3)))
  n_cores         = 1,                    # >1: parallel over replications
  seed            = 123,
  out_dir         = "sim_output"
)

# quick test configuration (a few minutes): uncomment
# cfg <- modifyList(cfg, list(n_values = c(200, 500), tau_values = 0.5,
#                             phi_values = c(0, 0.6), noise_types = c("Gaussian", "Cauchy"),
#                             R = 100, out_dir = "sim_output_quick"))

# ------------------------------ parallel helper ------------------------------
# par_lapply() reads the global object `cfg`; keep it named `cfg` in the global
# environment.  Linux/macOS: forked workers; Windows: a PSOCK cluster is created.
RNGkind("L'Ecuyer-CMRG"); set.seed(cfg$seed)
.cl <- NULL
if (cfg$n_cores > 1 && .Platform$OS.type == "windows") {
  .cl <- parallel::makeCluster(cfg$n_cores)
  parallel::clusterSetRNGStream(.cl, cfg$seed)
  invisible(parallel::clusterCall(.cl, source, "dec_26_26.R"))
}
par_lapply <- function(X, FUN) {
  if (cfg$n_cores <= 1) return(lapply(X, FUN))
  if (is.null(.cl)) return(parallel::mclapply(X, FUN, mc.cores = cfg$n_cores, mc.set.seed = TRUE))
  parallel::parLapply(.cl, X, FUN)
}

# --------------------------------- one cell ----------------------------------
make_cell <- function(n, tau, phi, type, beta_raw) {
  u <- (1:n) / n
  X <- cbind(1, u, u^2)
  mg <- marginal(type)
  q <- mg$q(tau)
  f0 <- mg$dens(q)
  gam <- true_acov_h(tau, phi, n)
  XtXi <- solve(crossprod(X))
  w2 <- true_omega2(tau, phi)
  bt <- c(beta_raw[1], beta_raw[2] * n, beta_raw[3] * n^2)   # scaled coordinates
  list(n = n, tau = tau, phi = phi, type = type, X = X, XtXi = XtXi, mg = mg,
       q_tau = q, f0_true = f0, w2_true = w2,
       mu = drop(X %*% bt), truth = c(bt[1] + q, bt[2], bt[3]),
       orc_se = sqrt(diag(oracle_cov(X, gam, f0))),          # finite-sample sandwich, true gamma_j
       asy_se = sqrt(w2 / f0^2 * diag(XtXi)))                # scalar formula omega^2/f^2 (X'X)^-1
}

run_cell <- function(cell, cfg) {
  reps <- par_lapply(seq_len(cfg$R), function(r) one_rep(cell, cfg))
  coefs <- c("intercept", "beta1", "beta2")
  B <- t(vapply(reps, function(r) r$b, numeric(3)))
  methods <- rownames(reps[[1]]$se)
  z95 <- qnorm(0.975)
  
  # ---- coverage / width / SE accuracy, per coefficient and method
  rows <- list()
  for (j in 1:3) {
    emp_sd <- sd(B[, j])
    for (m in methods) {
      se <- vapply(reps, function(r) r$se[m, j], 0)
      ok <- is.finite(se)
      cov <- mean(abs(B[ok, j] - cell$truth[j]) <= z95 * se[ok])
      rows[[length(rows) + 1]] <- data.frame(
        n = cell$n, tau = cell$tau, phi = cell$phi, noise = cell$type, coef = coefs[j],
        method = m, coverage = cov, mc_se = sqrt(cov * (1 - cov) / sum(ok)),
        mean_width = mean(2 * z95 * se[ok]), median_width = median(2 * z95 * se[ok]),
        rel_width = mean(2 * z95 * se[ok]) / (2 * z95 * cell$orc_se[j]),
        mean_se = mean(se[ok]), se_over_sd = mean(se[ok]) / emp_sd,
        na_rate = 1 - mean(ok), stringsAsFactors = FALSE)
    }
  }
  cover <- do.call(rbind, rows)
  
  # ---- diagnostics for the source of (under)coverage (referee 2, comment 3)
  dg <- list()
  w2 <- t(vapply(reps, function(r) r$w2, numeric(3)))
  ff <- t(vapply(reps, function(r) r$f, numeric(2)))
  SS <- t(vapply(reps, function(r) r$S, numeric(2)))
  phi_hat <- vapply(reps, function(r) r$phi, 0)
  for (j in 1:3) {
    zs <- (B[, j] - cell$truth[j]) / cell$orc_se[j]            # standardised by the ORACLE se
    dg[[j]] <- data.frame(
      n = cell$n, tau = cell$tau, phi = cell$phi, noise = cell$type, coef = coefs[j],
      bias = mean(B[, j] - cell$truth[j]), emp_sd = sd(B[, j]),
      se_oracle = cell$orc_se[j], se_asym = cell$asy_se[j],
      emp_sd_over_oracle = sd(B[, j]) / cell$orc_se[j],
      z_mean = mean(zs), z_sd = sd(zs), z_q025 = quantile(zs, .025, names = FALSE),
      z_q975 = quantile(zs, .975, names = FALSE),
      oracle_coverage = mean(abs(zs) <= z95),
      f_kde_ratio = mean(ff[, 1]) / cell$f0_true, f_hs_ratio = mean(ff[, 2]) / cell$f0_true,
      w2_bartlett_ratio = mean(w2[, 1]) / cell$w2_true, w2_qs_ratio = mean(w2[, 2]) / cell$w2_true,
      w2_prewhite_ratio = mean(w2[, 3]) / cell$w2_true,
      S_bartlett = mean(SS[, 1]), S_qs = mean(SS[, 2]), phi_hat = mean(phi_hat),
      stringsAsFactors = FALSE)
  }
  list(cover = cover, diag = do.call(rbind, dg))
}

# --------------------------------- main loop ---------------------------------
run_all <- function(cfg) {
  dir.create(cfg$out_dir, showWarnings = FALSE, recursive = TRUE)
  f_cov <- file.path(cfg$out_dir, "results_coverage.csv")
  f_dg  <- file.path(cfg$out_dir, "results_diagnostics.csv")
  done <- character(0)
  if (file.exists(f_cov)) {                       # resume an interrupted run
    old <- read.csv(f_cov)
    done <- unique(with(old, paste(n, tau, phi, noise)))
  }
  grid <- expand.grid(noise = cfg$noise_types, tau = cfg$tau_values, phi = cfg$phi_values,
                      n = cfg$n_values, stringsAsFactors = FALSE)
  for (i in seq_len(nrow(grid))) {
    g <- grid[i, ]
    key <- paste(g$n, g$tau, g$phi, g$noise)
    if (key %in% done) next
    t0 <- Sys.time()
    cell <- make_cell(g$n, g$tau, g$phi, g$noise, cfg$beta_raw)
    res <- run_cell(cell, cfg)
    write.table(res$cover, f_cov, sep = ",", row.names = FALSE,
                col.names = !file.exists(f_cov), append = file.exists(f_cov))
    write.table(res$diag, f_dg, sep = ",", row.names = FALSE,
                col.names = !file.exists(f_dg), append = file.exists(f_dg))
    cat(sprintf("[%d/%d] n=%d tau=%.2f phi=%.1f %-10s  %.1f s\n", i, nrow(grid),
                g$n, g$tau, g$phi, g$noise, as.numeric(difftime(Sys.time(), t0, units = "secs"))))
  }
  invisible(list(coverage = read.csv(f_cov), diagnostics = read.csv(f_dg)))
}

# ------------------------------ tables and plots ------------------------------
# coverage (mean relative width) in wide format for one slice
wide_table <- function(cov, tau, noise, phi, coef = "beta1",
                       methods = c("iid_kde", "iid_hs", "hac_bartlett", "hac_qs", "hac_prewhite", "oracle")) {
  d <- cov[cov$tau == tau & cov$noise == noise & cov$phi == phi &
             cov$coef == coef & cov$method %in% methods, ]
  w <- reshape(d[, c("n", "method", "coverage")], idvar = "n", timevar = "method", direction = "wide")
  names(w) <- sub("coverage.", "", names(w), fixed = TRUE)
  w[order(w$n), c("n", methods[methods %in% names(w)])]
}

plot_coverage <- function(cov, coef = "beta1", tau = 0.5,
                          methods = c("iid_kde", "iid_hs", "hac_bartlett", "hac_qs", "oracle"),
                          what = c("coverage", "rel_width"), file = NULL) {
  what <- match.arg(what)
  d <- cov[cov$coef == coef & cov$tau == tau & cov$method %in% methods, ]
  noises <- unique(d$noise); phis <- sort(unique(d$phi))
  cols <- c(iid_kde = "gray40", iid_hs = "black", hac_bartlett = "blue", hac_qs = "red",
            hac_prewhite = "darkgreen", hac_full_bartlett = "purple", mbb = "orange", oracle = "gray70")
  if (!is.null(file)) {
    if (grepl("\\.eps$", file)) { setEPS(); postscript(file, width = 9, height = 8) }
    else png(file, width = 2100, height = 1800, res = 250)
  }
  par(mfrow = c(length(phis), length(noises)), mar = c(2, 2, 2, 1), oma = c(4, 4, 3, 1), cex = 0.7)
  # ylim <- if (what == "coverage") c(0.4, 1) else c(0.5, 2)
  # Y-axis limits: one symmetric range per distribution
  ylim_by_noise <- list()
  
  if (what == "coverage") {
    ylim_by_noise <- setNames(
      rep(list(c(0.4, 1)), length(noises)), noises
    )
  } else {
    for (nz in noises) {
      y <- d[[what]][d$noise == nz]
      y <- y[is.finite(y)]
      
      half_range <- max(abs(y - 1))
      half_range <- max(1.1 * half_range, 0.05)
      
      ylim_by_noise[[nz]] <- c(1 - half_range, 1 + half_range)
    }
  }
  for (ph in phis) for (nz in noises) {
    s <- d[d$phi == ph & d$noise == nz, ]
    ylim <- ylim_by_noise[[nz]]
    
    plot(range(s$n), ylim, type = "n", log = "x", xlab = "", ylab = "",
         main = bquote(.(nz) * ", " * phi == .(ph)))
    # plot(range(s$n), ylim, type = "n", log = "x", xlab = "", ylab = "",
    #      main = bquote(.(nz) * ", " * phi == .(ph)))
    abline(h = if (what == "coverage") 0.95 else 1, lty = 2)
    for (m in methods) {
      sm <- s[s$method == m, ]; sm <- sm[order(sm$n), ]
      lines(sm$n, sm[[what]], type = "b", pch = 19, col = cols[m], lty = if (m == "oracle") 3 else 1)
    }
    if (ph == phis[1] && nz == noises[1])
      legend("bottomright", methods, col = cols[methods], lty = 1, pch = 19, bg = "white", cex = 0.8)
  }
  mtext("Sample size n", side = 1, outer = TRUE, line = 2)
  mtext(if (what == "coverage") "Empirical coverage" else "Mean width / oracle width",
        side = 2, outer = TRUE, line = 2)
  mtext(sprintf("%s, tau = %s", coef, tau), side = 3, outer = TRUE, line = 1)
  if (!is.null(file)) dev.off()
}

# ----------------------------------- run -------------------------------------
if (sys.nframe() == 0) {                  # only when the file is run as a script
  out <- run_all(cfg)
  cov <- out$coverage
  print(wide_table(cov, tau = 0.5, noise = "Gaussian", phi = 0.6, coef = "beta1"))
  plot_coverage(cov, "beta1", 0.5, what = "coverage",
                file = file.path(cfg$out_dir, "coverage_beta1_tau0.5.png"))
  plot_coverage(cov, "beta1", 0.5, what = "rel_width",
                file = file.path(cfg$out_dir, "width_beta1_tau0.5.png"))
  if (!is.null(.cl)) parallel::stopCluster(.cl)
}