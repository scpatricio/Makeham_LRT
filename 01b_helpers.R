# Manuscript: Boundary inference for the Makeham term in mortality models
# Additions for the revision, sourced by 05-10 after 01_functions.R. Kept
# separate so that 01_functions.R, whose checksum guards the saved main
# simulation, stays unchanged.
#   1. Closed-form results for the joint boundary (kappa = gamma = 0, gamma
#      estimated).
#   2. analyse_schedule(): all tests and lack-of-fit diagnostics for one
#      observed mortality schedule (used by 07 and 10).
#
# When the adjusted kappa and gamma scores are negatively correlated (rho < 0,
# which Appendix D.3 proves for a Gompertz null), the limiting statistic is the
# chi-bar-squared mixture
#   T0 ~ (1/2 + asin(rho)/(2 pi)) delta_0 + 1/2 chi2_1 + (-asin(rho)/(2 pi)) chi2_2.
# With dispersion scaling (phi_hat from the GGM fit, nu = m - 4) the law of
# T0/phi_hat is 1/4 F(1, nu) + 1/4 nu/(nu+1) F(1, nu+1) + w2 2F(2, nu) plus the
# mass at zero, under the Gaussian approximation; see joint_tail().

# Function: joint_mixture_weights
joint_mixture_weights <- function(rho) {
  stopifnot(all(rho < 0), all(rho > -1))
  w2 <- -asin(rho) / (2 * pi)
  cbind(w0 = .5 - w2, w1 = .5, w2 = w2)
}

# Function: joint_tail
# Pr(T0 > c) for the mixture; nu = Inf gives the Poisson (chi-squared) case.
joint_tail <- function(c, rho, nu = Inf) {
  w <- unname(joint_mixture_weights(rho))
  if (is.infinite(nu))
    w[, 2] * pchisq(c, 1, lower.tail = FALSE) + w[, 3] * pchisq(c, 2, lower.tail = FALSE)
  else
    # Scaled statistic T / phi_hat, phi_hat from the GGM fit with nu = m - 4.
    # The two chi2_1 branches differ: when both constraints are released on
    # the kappa side (W_2 > 0) the GGM fit is interior and the Pearson sum is
    # chi2_nu, giving F(1, nu); when the full fit is on the edge gamma = 0
    # (W_2 <= 0, W_1 > 0), the Pearson sum keeps the frailty-score component
    # and is chi2_(nu+1), giving nu/(nu+1) F(1, nu+1). The chi2_2 branch is
    # interior: 2 F(2, nu).
    .25 * pf(c, 1, nu, lower.tail = FALSE) +
      .25 * pf(c * (nu + 1) / nu, 1, nu + 1, lower.tail = FALSE) +
      w[, 3] * pf(c / 2, 2, nu, lower.tail = FALSE)
}

# Function: joint_critical
# The exact 1 - alpha quantile of the mixture, by root finding (vectorized in rho).
joint_critical <- function(rho, alpha = .05, nu = Inf) {
  vapply(seq_along(rho), function(i) {
    r <- rho[i]; v <- if (length(nu) == 1) nu else nu[i]
    uniroot(function(c) joint_tail(c, r, v) - alpha, c(1e-8, 100), tol = 1e-12)$root
  }, numeric(1))
}

# Function: joint_size_local
# Gaussian-limit rejection probability of the GG vs GGM test at cutoff `cut`,
# when the local displacements are kappa = u / sqrt(n) and gamma = tau / sqrt(n):
# W ~ N(K (u, tau)', K). `rule = "adaptive"` uses `cut` when the restricted
# frailty estimate is zero (W_2 <= 0) and `cut_positive` otherwise.
joint_size_local <- function(K, u = 0, tau = 0, cut, Z, rule = "fixed", cut_positive = NA) {
  W <- sweep(Z %*% chol(K), 2, as.vector(K %*% c(u, tau)), "+")
  T0 <- joint_statistic(W, K)
  if (rule == "adaptive") mean(T0 > ifelse(W[, 2] <= 0, cut, cut_positive)) else mean(T0 > cut)
}

# --- 2. One observed schedule: tests, dispersion and lack of fit ----------------
# Function: misfit_statistic
# Pearson discrepancy between a parametric fit (npar parameters) and a flexible
# Poisson fit with a natural spline in age (df degrees of freedom), as an F-type
# ratio scaled by the spline's dispersion. The two fits are not nested, so the
# ratio is calibrated by the parametric bootstrap in boot_misfit(), not by F.
misfit_statistic <- function(deaths, exposure, age, rate, npar, df = 8) {
  m <- length(deaths)
  smooth <- suppressWarnings(glm(deaths ~ splines::ns(age, df = df) + offset(log(exposure)),
                                 family = quasipoisson))
  X2_s <- sum(residuals(smooth, type = "pearson")^2); df_s <- smooth$df.residual
  mu <- exposure * rate
  X2 <- sum((deaths - mu)^2 / mu)
  list(F = ((X2 - X2_s) / ((m - npar) - df_s)) / (X2_s / df_s), phi_s = X2_s / df_s,
       df1 = (m - npar) - df_s, df2 = df_s)
}

# Function: boot_misfit
# Parametric bootstrap p-value for misfit_statistic(): simulate counts from the
# fitted parametric rates with gamma-Poisson dispersion phi_s (Poisson if
# phi_s <= 1), refit, and compare. Returns the p-value and the failed refits.
boot_misfit <- function(exposure, age, rate, npar, phi_s, F_obs, B, model, controls) {
  mu <- exposure * rate
  Fs <- vapply(seq_len(B), function(b) {
    y <- if (phi_s > 1) rpois(length(mu), rgamma(length(mu), shape = mu / (phi_s - 1), rate = 1 / (phi_s - 1)))
         else rpois(length(mu), mu)
    if (sum(y) == 0) return(NA_real_)
    f <- tryCatch(fit_models(y, exposure, age, joint = model == "GGM", controls = controls),
                  error = function(e) NULL)
    fit <- if (is.null(f)) NULL else if (model == "GGM") f$GGM else f$GM
    if (is.null(fit) || !isTRUE(fit$ok)) return(NA_real_)
    misfit_statistic(y, exposure, age, fit$rate, npar)$F
  }, numeric(1))
  c(p = (1 + sum(Fs >= F_obs, na.rm = TRUE)) / (1 + sum(!is.na(Fs))), failed = sum(is.na(Fs)))
}

# Function: analyse_schedule
# Fit G, GM, GG and GGM to one schedule (deaths may be fractional) and return
# one row: the GM test (Poisson and dispersion-scaled), the GG vs GGM test with
# the exact joint-boundary cutoff at the fitted rho (Poisson and scaled), slopes
# under all four fits, the detection thresholds, and lack-of-fit diagnostics.
# boot_B > 0 adds bootstrap p-values for the lack-of-fit statistics.
analyse_schedule <- function(deaths, exposure, age, controls, alpha = .05, boot_B = 0) {
  c_boundary <- qchisq(1 - 2 * alpha, 1)
  z_sum <- qnorm(1 - alpha) + qnorm(.80)
  fit <- fit_models(deaths, exposure, age, joint = TRUE, controls = controls)
  m <- length(deaths)
  g <- fit$G$parameters
  info <- information_at_null(age, exposure / sum(exposure), g[["lambda"]], g[["beta"]])
  pearson <- function(rate) { mu <- exposure * rate; (deaths - mu) / sqrt(mu) }
  acf1 <- function(r) sum(r[-1] * r[-m]) / sum(r^2)
  r_GM <- pearson(fit$GM$rate); r_GGM <- pearson(fit$GGM$rate)
  nu_GM <- m - 3; nu_GGM <- m - 4
  phi_GM <- sum(r_GM^2) / nu_GM; phi_GGM <- sum(r_GGM^2) / nu_GGM
  T_GM <- fit$GM_test$T; T_GGM <- fit$joint_test$T
  gamma_hat <- fit$GG$parameters[["gamma"]]
  # Exact joint-boundary cutoffs at the fitted rho: Poisson scale and, for
  # T_GGM / phi_GGM, the F version with nu = m - 4.
  c_joint <- joint_critical(info$rho, alpha)
  c_joint_F <- joint_critical(info$rho, alpha, nu = nu_GGM)
  k112 <- info$K[1, 1] - info$K[1, 2]^2 / info$K[2, 2]
  mis_GM <- misfit_statistic(deaths, exposure, age, fit$GM$rate, 3)
  mis_GGM <- misfit_statistic(deaths, exposure, age, fit$GGM$rate, 4)
  phi_s <- mis_GM$phi_s
  boot_GM <- boot_GGM <- c(p = NA_real_, failed = NA_real_)
  if (boot_B > 0) {
    boot_GM <- boot_misfit(exposure, age, fit$GM$rate, 3, phi_s, mis_GM$F, boot_B, "GM", controls)
    boot_GGM <- boot_misfit(exposure, age, fit$GGM$rate, 4, phi_s, mis_GGM$F, boot_B, "GGM", controls)
  }
  slope <- function(f) f$parameters[["beta"]]
  data.frame(
    deaths = sum(deaths), exposure = sum(exposure), m_first = deaths[1] / exposure[1],
    lambda_G = g[["lambda"]], beta_G = g[["beta"]], beta_GM = slope(fit$GM),
    beta_GG = slope(fit$GG), beta_GGM = slope(fit$GGM),
    kappa_GM = fit$GM$parameters[["kappa"]], kappa_GGM = fit$GGM$parameters[["kappa"]],
    gamma_GG = gamma_hat, gamma_GGM = fit$GGM$parameters[["gamma"]],
    lgb_GG = fit$GG$parameters[["lambda"]] * gamma_hat / fit$GG$parameters[["beta"]],
    # Gompertz vs Gompertz-Makeham.
    T_GM = T_GM, p_half = ifelse(T_GM <= 0, 1, .5 * pchisq(T_GM, 1, lower.tail = FALSE)),
    phi_hat = phi_GM, T_GM_scaled = T_GM / phi_GM,
    p_half_scaled = ifelse(T_GM <= 0, 1, .5 * pf(T_GM / phi_GM, 1, nu_GM, lower.tail = FALSE)),
    reject_271 = T_GM > c_boundary, reject_384 = T_GM > qchisq(1 - alpha, 1),
    c_scaled = qf(1 - 2 * alpha, 1, nu_GM),
    reject_scaled_271 = T_GM / phi_GM > qf(1 - 2 * alpha, 1, nu_GM),
    reject_scaled_384 = T_GM / phi_GM > qf(1 - alpha, 1, nu_GM),
    # Gamma-Gompertz vs gamma-Gompertz-Makeham (frailty estimated in both).
    T_GGM = T_GGM, phi_GGM = phi_GGM, T_GGM_scaled = T_GGM / phi_GGM,
    c_joint = c_joint, c_joint_F = c_joint_F,
    reject_GGM_joint = T_GGM > c_joint,
    reject_GGM_scaled_joint = T_GGM / phi_GGM > c_joint_F,
    reject_GGM_scaled_adaptive = T_GGM / phi_GGM > if (gamma_hat > 1e-12) qf(1 - 2 * alpha, 1, nu_GGM) else c_joint_F,
    reject_GGM_scaled_271 = T_GGM / phi_GGM > qf(1 - 2 * alpha, 1, nu_GGM),
    # Information and detection thresholds (Poisson scale; multiply by
    # sqrt(phi) for a dispersion-adjusted version).
    j_eff = info$j, rho = info$rho, k11_2 = k112,
    kappa_min = z_sum / sqrt(sum(exposure) * info$j),
    # Lack of fit: dispersion of a spline fit (8 df; 6 and 10 for sensitivity),
    # spline discrepancy with F-reference and bootstrap p-values, residual
    # correlation at adjacent ages.
    phi_smooth = phi_s,
    phi_smooth_df6 = misfit_statistic(deaths, exposure, age, fit$GM$rate, 3, df = 6)$phi_s,
    phi_smooth_df10 = misfit_statistic(deaths, exposure, age, fit$GM$rate, 3, df = 10)$phi_s,
    F_misfit_GM = mis_GM$F, p_misfit_GM = pf(mis_GM$F, mis_GM$df1, mis_GM$df2, lower.tail = FALSE),
    F_misfit_GGM = mis_GGM$F, p_misfit_GGM = pf(mis_GGM$F, mis_GGM$df1, mis_GGM$df2, lower.tail = FALSE),
    p_boot_GM = boot_GM[["p"]], p_boot_GGM = boot_GGM[["p"]],
    boot_failed = boot_GM[["failed"]] + boot_GGM[["failed"]],
    acf1_GM = acf1(r_GM), acf1_GGM = acf1(r_GGM),
    fits_ok = all(c(fit$G$ok, fit$GM$ok, fit$GG$ok, fit$GGM$ok)))
}

# Copy a finished figure into the manuscript folder submission/latex/figs, so
# main.tex always uses the latest version. The folder is found relative to the
# code folder (numerical_illustrations/code_V3); set MAKEHAM_LATEX_FIGS to override.
copy_to_latex <- function(file, project_dir) {
  figs <- Sys.getenv("MAKEHAM_LATEX_FIGS",
                     unset = file.path(project_dir, "..", "..", "submission", "latex", "figs"))
  if (!dir.exists(figs)) { message("LaTeX figure folder not found, not copied: ", figs); return(invisible(FALSE)) }
  ok <- file.copy(file, file.path(figs, basename(file)), overwrite = TRUE)
  message(if (ok) "Copied " else "Could not copy ", basename(file), " to ", normalizePath(figs))
  invisible(ok)
}
