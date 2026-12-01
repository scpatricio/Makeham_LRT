# Manuscript: Boundary inference for the Makeham term in mortality models
# Closed-form information calculations (no Monte Carlo of death counts).
# For a grid of Gompertz schedules, age windows and exposure patterns this
# script reports
#   j_eff        normalized efficient information for kappa (Eq. projection),
#   kappa_min    local 80%-power detection threshold at a given total exposure,
#   rho          correlation of the adjusted kappa and gamma scores,
#   mass_zero    Pr(T0 = 0) = 1/2 + asin(rho)/(2 pi) for the joint boundary,
#   c_joint      95th percentile of T0, exact from the chi-bar-squared mixture
#                (01b_helpers.R),
#   size_2.71    asymptotic rejection rate of the 2.7055 rule at gamma0 = 0 (exact),
# and the shortest window [a, 90] (or [30, b]) that detects a given kappa
# with 80% power. It also evaluates, in the Gaussian limit,
#   - the joint-boundary rule over frailty variances near zero, for every
#     window (least-favorable check across rho), and
#   - the detection threshold when frailty is estimated (joint test).
# Run: Rscript 06_information_tables.R

script_argument <- grep("^--file=", commandArgs(FALSE), value = TRUE)
project_dir <- if (length(script_argument)) dirname(normalizePath(sub("^--file=", "", script_argument[1]))) else getwd()
source(file.path(project_dir, "01_functions.R"))
source(file.path(project_dir, "01b_helpers.R"))
out <- file.path(project_dir, "results_extended")
dir.create(out, showWarnings = FALSE)

alpha <- .05
z_sum <- qnorm(1 - alpha) + qnorm(.80)
c_boundary <- qchisq(1 - 2 * alpha, 1)
joint_summary <- function(info, seed) {
  c(c_joint = unname(joint_critical(info$rho, alpha)),
    size_boundary_rule = unname(joint_tail(c_boundary, info$rho)))
}

row_for <- function(ages, lambda, beta, pattern = "survivorship", decay = NULL, n = 1e6, seed = 1) {
  d <- make_design(ages, lambda, beta, pattern, decay)
  info <- information_at_null(d$age, d$baseline_exposure, lambda, beta)
  js <- joint_summary(info, seed)
  data.frame(age_min = min(ages), age_max = max(ages), lambda = lambda, beta = beta,
             exposure = if (pattern == "survivorship") "survivorship" else paste0("exp(", decay, ")"),
             j_eff = info$j, kappa_min_n1e6 = z_sum / sqrt(n * info$j),
             rho = info$rho, mass_zero = info$mass_zero,
             c_joint = js[["c_joint"]], size_boundary_rule = js[["size_boundary_rule"]])
}

# 1. Schedules (ages 30-90, survivorship exposures).
grid <- expand.grid(lambda = c(5e-6, 2e-5, 5e-5, 1e-4), beta = c(.08, .10, .12))
schedules <- do.call(rbind, lapply(seq_len(nrow(grid)), function(i)
  row_for(30:90, grid$lambda[i], grid$beta[i], seed = i)))

# 2. Age windows (baseline schedule), survivorship and flat exposures.
windows <- list(c(20, 90), c(30, 90), c(40, 90), c(50, 90), c(60, 90),
                c(30, 100), c(50, 100), c(30, 70), c(40, 80), c(60, 80))
win <- do.call(rbind, lapply(seq_along(windows), function(i) rbind(
  row_for(windows[[i]][1]:windows[[i]][2], 2e-5, .10, seed = 100 + i),
  row_for(windows[[i]][1]:windows[[i]][2], 2e-5, .10, "exponential", 0, seed = 200 + i))))

# 3. Age-span criterion: for windows [a, 90], the smallest Makeham term detected
#    with 80% power, kappa_min(a) = z_sum / sqrt(n j_eff(a)), on a grid of n.
#    Inverting, the latest start age a* at which a term kappa is detectable.
starts <- 20:75
span <- do.call(rbind, lapply(starts, function(a) {
  d <- make_design(a:90, 2e-5, .10)
  j <- information_at_null(d$age, d$baseline_exposure, 2e-5, .10)$j
  data.frame(age_min = a, age_max = 90, j_eff = j,
             kappa_min_n1e5 = z_sum / sqrt(1e5 * j),
             kappa_min_n1e6 = z_sum / sqrt(1e6 * j),
             kappa_min_n1e7 = z_sum / sqrt(1e7 * j))
}))
latest_start <- expand.grid(kappa = c(5e-5, 1e-4, 2e-4, 5e-4), n = c(1e5, 1e6, 1e7))
latest_start$latest_start_age <- mapply(function(k, n) {
  ok <- span$age_min[z_sum / sqrt(n * span$j_eff) <= k]
  if (length(ok)) max(ok) else NA
}, latest_start$kappa, latest_start$n)

write.csv(schedules, file.path(out, "information_by_schedule.csv"), row.names = FALSE)
write.csv(win, file.path(out, "information_by_window.csv"), row.names = FALSE)
write.csv(span, file.path(out, "kappa_min_by_start_age.csv"), row.names = FALSE)
write.csv(latest_start, file.path(out, "age_span_criterion.csv"), row.names = FALSE)
print(schedules, digits = 3); print(win, digits = 3); print(latest_start)

# --- 4. Frailty near zero, every window: is gamma = 0 least favorable? ----------
# kappa = 0, gamma = h / sqrt(n k22). Rejection of the exact joint cutoff c(rho),
# of 2.71, and of the adaptive rule, in the Gaussian limit (10^6 draws).
set.seed(2026)
Z <- matrix(rnorm(2e6), ncol = 2)
h_grid <- c(seq(0, 3, by = .25), 4, 5, 6)
lf <- do.call(rbind, lapply(windows, function(w) {
  d <- make_design(w[1]:w[2], 2e-5, .10)
  info <- information_at_null(d$age, d$baseline_exposure, 2e-5, .10)
  cK <- joint_critical(info$rho, alpha)
  do.call(rbind, lapply(h_grid, function(h) {
    tau <- h / sqrt(info$K[2, 2])
    data.frame(age_min = w[1], age_max = w[2], rho = info$rho, c_joint = cK, h = h,
               always_joint = joint_size_local(info$K, 0, tau, cK, Z),
               always_271 = joint_size_local(info$K, 0, tau, c_boundary, Z),
               adaptive = joint_size_local(info$K, 0, tau, cK, Z, "adaptive", c_boundary))
  }))
}))
lf_summary <- do.call(rbind, lapply(split(lf, lf$age_min * 1000 + lf$age_max), function(x) data.frame(
  age_min = x$age_min[1], age_max = x$age_max[1], rho = x$rho[1], c_joint = x$c_joint[1],
  joint_at_0 = x$always_joint[x$h == 0], joint_max = max(x$always_joint),
  joint_nonincreasing = all(diff(x$always_joint) <= 2e-4), joint_at_6 = x$always_joint[x$h == 6],
  adaptive_max = max(x$adaptive), rule271_max = max(x$always_271))))
write.csv(lf, file.path(out, "least_favorable_by_window.csv"), row.names = FALSE)
write.csv(lf_summary, file.path(out, "least_favorable_summary.csv"), row.names = FALSE)
print(lf_summary, digits = 3)

# --- 5. Detection threshold when frailty is estimated ------------------------------
# Local alternative kappa = u / sqrt(n), gamma = h / sqrt(n k22). The joint test
# uses the exact cutoff c(rho). Find u with 80% power and report kappa_min at
# n = 10^6, next to the single-boundary threshold (gamma fixed at zero, 2.71).
# h = Inf is a frailty variance far from zero: then T is [W_1.2]_+^2 / k11.2 and
# power is Phi(u sqrt(k11.2) - sqrt(c)), with c = c(rho) or the oracle 2.71.
power_at <- function(info, u, h, cut) {
  if (is.infinite(h)) {
    k112 <- info$K[1, 1] - info$K[1, 2]^2 / info$K[2, 2]
    return(pnorm(u * sqrt(k112) - sqrt(cut)))
  }
  joint_size_local(info$K, u, h / sqrt(info$K[2, 2]), cut, Z)
}
u_for_power <- function(info, h, cut, target = .80) {
  uniroot(function(u) power_at(info, u, h, cut) - target, c(0, 10 / sqrt(info$j)),
          extendInt = "upX", tol = 1e-6)$root
}
jp <- do.call(rbind, lapply(list(c(30, 90), c(40, 90), c(50, 90), c(60, 90)), function(w) {
  d <- make_design(w[1]:w[2], 2e-5, .10)
  info <- information_at_null(d$age, d$baseline_exposure, 2e-5, .10)
  cK <- joint_critical(info$rho, alpha)
  single <- z_sum / sqrt(info$j)
  rbind(
    data.frame(age_min = w[1], age_max = w[2], rho = info$rho, frailty = "fixed at 0 (single boundary)",
               h = NA, cutoff = c_boundary, u80 = single),
    do.call(rbind, lapply(c(0, 1, 2, Inf), function(h) data.frame(
      age_min = w[1], age_max = w[2], rho = info$rho, frailty = "estimated, joint cutoff",
      h = h, cutoff = cK, u80 = u_for_power(info, h, cK)))),
    data.frame(age_min = w[1], age_max = w[2], rho = info$rho,
               frailty = "estimated, far from 0, oracle 2.71", h = Inf, cutoff = c_boundary,
               u80 = u_for_power(info, Inf, c_boundary)))
}))
jp$kappa_min_n1e6 <- jp$u80 / sqrt(1e6)
jp$ratio_to_single <- jp$u80 / ave(jp$u80, jp$age_min, FUN = function(x) x[1])
write.csv(jp, file.path(out, "joint_detection_threshold.csv"), row.names = FALSE)
print(jp, digits = 3)
