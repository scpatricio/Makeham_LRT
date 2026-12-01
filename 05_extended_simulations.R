# Manuscript: Boundary inference for the Makeham term in mortality models
# Extended simulations for the revision (Appendix "Additional designs").
#   A. Calibration under H0 for several schedules, age windows and exposure
#      patterns, including the joint-boundary test with the TRUE K and with a
#      plug-in K estimated from each sample's Gompertz fit.
#   B. Power at the local 80% detection threshold for the same designs.
#   C. Power for FIXED Makeham terms (not shrinking with n), baseline design.
#   D. Overdispersed counts (gamma-Poisson with constant dispersion phi),
#      comparing T with the dispersion-scaled statistic T / phi_hat.
#   E. Frailty variance near zero: kappa = 0 and a small true gamma, local
#      in n, to compare three cutoff rules for the GG vs GGM test (always
#      2.71, always the plug-in joint cutoff, or choose by whether the fitted
#      gamma is zero).
#   F. Overdispersed counts with frailty estimated: the scaled GG vs GGM test,
#      T_GGM / phi_hat_GGM against the exact F-mixture cutoff at the fitted rho
#      (01b_helpers.R), under kappa = gamma = 0.
#   W. Starting age: one population observed from age a to 90, a = 30, 40,
#      50, 60, with a true Makeham term of 0 to 1e-3 and no frailty. Size and
#      power of both tests, and the Gompertz slope under the four fits, by a.
#   P. No new samples: the plug-in joint cutoff and the Pearson dispersion
#      for the null samples of the MAIN simulation (results/checkpoints), so
#      the baseline design is reported from one run everywhere. The baseline
#      design is therefore not re-simulated in A and B.
# Run: MAKEHAM_B=10000 MAKEHAM_WORKERS=8 Rscript 05_extended_simulations.R
# Starting-age experiment only: MAKEHAM_EXPERIMENTS=W MAKEHAM_B=2000 Rscript 05_extended_simulations.R
# Only the new parts: MAKEHAM_EXPERIMENTS=F (finished cells are reused).
# Results go to results_extended/; each cell is saved separately so an
# interrupted run resumes where it stopped.

script_argument <- grep("^--file=", commandArgs(FALSE), value = TRUE)
project_dir <- if (length(script_argument)) dirname(normalizePath(sub("^--file=", "", script_argument[1]))) else getwd()
source(file.path(project_dir, "01_functions.R"))
source(file.path(project_dir, "01b_helpers.R"))

B <- as.integer(Sys.getenv("MAKEHAM_B", "2000"))
workers <- as.integer(Sys.getenv("MAKEHAM_WORKERS", max(1L, parallel::detectCores() - 2L)))
experiments <- strsplit(Sys.getenv("MAKEHAM_EXPERIMENTS", "A,B,C,D,E,F,G,W,P"), ",")[[1]]
out_dir <- file.path(project_dir, "results_extended", "cells")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

alpha <- .05
c_boundary <- qchisq(1 - 2 * alpha, 1)
c_usual <- qchisq(1 - alpha, 1)
threshold_delta <- qnorm(1 - alpha) + qnorm(.80)
controls <- list(max_iterations = 1000L, score_tolerance = 1e-4,
                 boundary_tolerance = 1e-9, likelihood_tolerance = 1e-6,
                 zero_tolerance = 1e-7)
exposure_totals <- c(1e4, 1e5, 1e6, 1e7)
plugin_draws <- 20000L

# --- Designs -----------------------------------------------------------------
# D1 is the main-text design. The others change one feature at a time.
designs <- list(
  D1_baseline   = list(ages = 30:90,  lambda = 2e-5, beta = .10, pattern = "survivorship", decay = NULL,
                       label = "Baseline: ages 30-90, lambda 2e-5, beta 0.10, survivorship exposures"),
  D2_high_level = list(ages = 30:90,  lambda = 1e-4, beta = .08, pattern = "survivorship", decay = NULL,
                       label = "Higher level, flatter slope: lambda 1e-4, beta 0.08"),
  D3_steep      = list(ages = 30:90,  lambda = 5e-6, beta = .12, pattern = "survivorship", decay = NULL,
                       label = "Lower level, steeper slope: lambda 5e-6, beta 0.12"),
  D4_old_window = list(ages = 50:90,  lambda = 2e-5, beta = .10, pattern = "survivorship", decay = NULL,
                       label = "Narrower window: ages 50-90"),
  D5_wide       = list(ages = 30:100, lambda = 2e-5, beta = .10, pattern = "survivorship", decay = NULL,
                       label = "Wider window: ages 30-100"),
  D6_flat       = list(ages = 30:90,  lambda = 2e-5, beta = .10, pattern = "exponential", decay = 0,
                       label = "Flat exposures (period-like, stationary)"),
  D7_decline    = list(ages = 30:90,  lambda = 2e-5, beta = .10, pattern = "exponential", decay = .03,
                       label = "Exposures declining 3% per year of age")
)
design_frame <- function(d) make_design(d$ages, d$lambda, d$beta, d$pattern, d$decay)

# --- One simulated sample ------------------------------------------------------
# Returns one row. `joint` adds the gamma-estimated test and the plug-in K rule.
# gamma > 0 generates from the gamma-Gompertz hazard with the same lambda, beta.
one_sample <- function(design, n, kappa, joint, phi = 1, gamma = 0, lambda = NA, beta = NA) {
  exposure <- n * design$baseline_exposure
  frailty_q <- if (gamma > 0) lambda / beta * expm1(beta * design$age) else 0
  mean_deaths <- exposure * (design$null_rate / (1 + gamma * frailty_q) + kappa)
  deaths <- if (phi == 1) rpois(nrow(design), mean_deaths) else
    rpois(nrow(design), rgamma(nrow(design), shape = mean_deaths / (phi - 1),
                               rate = 1 / (phi - 1)))
  fit <- tryCatch(fit_models(deaths, exposure, design$age, joint = joint,
                             controls = controls), error = identity)
  row <- data.frame(GM_T = NA_real_, joint_T = NA_real_, gamma_hat_zero = NA,
                    plugin_critical = NA_real_, phi_hat = NA_real_,
                    phi_hat_GGM = NA_real_, rho_hat = NA_real_, exact_critical_F = NA_real_,
                    kappa_hat = NA_real_, error = "")
  if (inherits(fit, "error")) { row$error <- conditionMessage(fit); return(row) }
  row$GM_T <- fit$GM_test$T
  if (isTRUE(fit$GM$ok)) {
    row$kappa_hat <- fit$GM$parameters[["kappa"]]
    # Pearson dispersion from the larger (GM) fit, m - 3 degrees of freedom.
    mu <- exposure * fit$GM$rate
    row$phi_hat <- sum((deaths - mu)^2 / mu) / (length(deaths) - 3)
  }
  if (joint) {
    row$joint_T <- fit$joint_test$T
    if (isTRUE(fit$GG$ok)) row$gamma_hat_zero <- fit$GG$parameters[["gamma"]] <= 1e-12
    if (isTRUE(fit$GGM$ok)) {
      # Pearson dispersion from the GGM fit, m - 4 degrees of freedom.
      mu <- exposure * fit$GGM$rate
      row$phi_hat_GGM <- sum((deaths - mu)^2 / mu) / (length(deaths) - 4)
    }
    # Plug-in rule of Appendix D.2: K from the Gompertz fit, then simulate T0.
    g <- fit$G$parameters
    info_hat <- tryCatch(information_at_null(design$age, design$baseline_exposure,
                                             g[["lambda"]], g[["beta"]]), error = identity)
    if (!inherits(info_hat, "error")) {
      W <- matrix(rnorm(2 * plugin_draws), ncol = 2) %*% chol(info_hat$K)
      row$plugin_critical <- unname(quantile(joint_statistic(W, info_hat$K), 1 - alpha, type = 1))
      row$rho_hat <- info_hat$rho
      if (info_hat$rho < 0)
        row$exact_critical_F <- joint_critical(info_hat$rho, alpha, nu = length(deaths) - 4)
    }
  }
  row
}

# --- One cell (design x n x alternative), saved to disk --------------------------
run_cell <- function(id, design_name, n, kappa, joint, phi = 1, delta = NA_real_, experiment,
                     gamma = 0) {
  file <- file.path(out_dir, paste0(id, ".rds"))
  if (file.exists(file)) return(readRDS(file))
  d <- designs[[design_name]]
  design <- design_frame(d)
  # Fixed seed per cell; reproducible regardless of worker count.
  seed <- sum(utf8ToInt(id) * seq_along(utf8ToInt(id))) %% .Machine$integer.max
  chunks <- split(seq_len(B), ceiling(seq_len(B) / 50))
  rows <- parallel::mclapply(seq_along(chunks), function(k) {
    set.seed(seed + k)
    do.call(rbind, lapply(chunks[[k]], function(i)
      one_sample(design, n, kappa, joint, phi, gamma, d$lambda, d$beta)))
  }, mc.cores = workers, mc.set.seed = FALSE)
  res <- do.call(rbind, rows)
  res <- cbind(experiment = experiment, design = design_name, n = n, kappa = kappa,
               delta = delta, phi = phi, gamma = gamma, res)
  saveRDS(res, file)
  message(format(Sys.time(), "%H:%M:%S"), " finished ", id)
  res
}

started <- Sys.time()
for (name in names(designs)) {
  d <- designs[[name]]; design <- design_frame(d)
  info <- information_at_null(design$age, design$baseline_exposure, d$lambda, d$beta)
  # The baseline design's A and B results come from the main simulation (see P).
  if (name == "D1_baseline") next
  for (n in exposure_totals) {
    if ("A" %in% experiments)
      run_cell(sprintf("A_%s_n%g", name, n), name, n, 0, joint = TRUE, delta = 0, experiment = "A")
    if ("B" %in% experiments)
      run_cell(sprintf("B_%s_n%g", name, n), name, n, threshold_delta / sqrt(n * info$j),
               joint = FALSE, delta = threshold_delta, experiment = "B")
  }
}
if ("C" %in% experiments) for (kappa in c(5e-5, 1e-4, 2e-4)) for (n in c(exposure_totals, 3e4, 3e5, 3e6))
  run_cell(sprintf("C_k%g_n%g", kappa, n), "D1_baseline", n, kappa, joint = FALSE, experiment = "C")
if ("D" %in% experiments) for (phi in c(1.5, 2, 4)) for (n in exposure_totals)
  run_cell(sprintf("D_phi%g_n%g", phi, n), "D1_baseline", n, 0, joint = FALSE, phi = phi, delta = 0, experiment = "D")

# --- E. Frailty variance near zero -------------------------------------------
# True gamma = h / sqrt(n * K_gamma,gamma): h is the standardized local size of
# the frailty variance (h = 0 is the joint boundary, large h is the interior).
if ("E" %in% experiments) {
  d <- designs$D1_baseline; design <- design_frame(d)
  info <- information_at_null(design$age, design$baseline_exposure, d$lambda, d$beta)
  for (n in c(1e5, 1e6)) for (h in c(0, .5, 1, 1.5, 2, 3, 5))
    run_cell(sprintf("E_h%g_n%g", h, n), "D1_baseline", n, 0, joint = TRUE, delta = h,
             experiment = "E", gamma = h / sqrt(n * info$K[2, 2]))
}

# --- F. Overdispersed counts, frailty estimated ---------------------------------
if ("F" %in% experiments) for (phi in c(2, 4)) for (n in c(1e5, 1e6))
  run_cell(sprintf("F_phi%g_n%g", phi, n), "D1_baseline", n, 0, joint = TRUE, phi = phi,
           delta = 0, experiment = "F")

# --- G. Overdispersed counts with a small positive frailty variance ------------
# Same as F, but the true frailty variance is h / sqrt(n * K_gamma,gamma), as in E.
# Checks the scaled joint cutoff away from gamma = 0 (n = 10^6 only).
if ("G" %in% experiments) {
  d <- designs$D1_baseline; design <- design_frame(d)
  info <- information_at_null(design$age, design$baseline_exposure, d$lambda, d$beta)
  for (phi in c(2, 4)) for (h in c(.5, 1, 2, 5))
    run_cell(sprintf("G_phi%g_h%g_n1e6", phi, h), "D1_baseline", 1e6, 0, joint = TRUE, phi = phi,
             delta = h, experiment = "G", gamma = h / sqrt(1e6 * info$K[2, 2]))
}

# --- W. Starting age ------------------------------------------------------------
# One population, observed from age a to 90. Its exposures at each age are those
# of the baseline design (survivorship, ages 30-90, total N person-years), so a
# later start only drops the youngest ages and the total exposure falls with it.
# The truth is Gompertz-Makeham with the baseline lambda and beta, a Makeham term
# kappa and no frailty. Each sample is fitted by all four models; we keep both
# tests (GM with 2.71; GG vs GGM with the exact joint cutoff at the fitted rho,
# and with 2.71) and the fitted Gompertz slope of each model. Each cell also
# stores the fits to the expected counts (no noise): their slopes are the
# large-sample limits, for example the slope a Gompertz fit converges to when
# the Makeham term is dropped.
window_starts <- c(30, 40, 50, 60)
window_kappas <- c(0, 1e-4, 2.5e-4, 5e-4, 1e-3)
window_totals <- c(1e6, 1e7)
slopes_of <- function(fit) sapply(c("G", "GM", "GG", "GGM"), function(m)
  if (isTRUE(fit[[m]]$ok)) fit[[m]]$parameters[["beta"]] else NA_real_)
run_window_cell <- function(start, N, kappa) {
  id <- sprintf("W_a%d_k%g_N%g", start, kappa, N)
  file <- file.path(out_dir, paste0(id, ".rds"))
  if (file.exists(file)) return(readRDS(file))
  d <- designs$D1_baseline
  full <- design_frame(d)
  design <- full[full$age >= start, ]
  exposure <- N * design$baseline_exposure
  mean_deaths <- exposure * (design$null_rate + kappa)
  info <- information_at_null(design$age, design$baseline_exposure, d$lambda, d$beta)
  limit_fit <- fit_models(mean_deaths, exposure, design$age, joint = TRUE,
                          controls = c(controls, list(allow_fractional = TRUE)))
  limit_slopes <- slopes_of(limit_fit)
  seed <- sum(utf8ToInt(id) * seq_along(utf8ToInt(id))) %% .Machine$integer.max
  chunks <- split(seq_len(B), ceiling(seq_len(B) / 50))
  rows <- parallel::mclapply(seq_along(chunks), function(k) {
    set.seed(seed + k)
    do.call(rbind, lapply(chunks[[k]], function(i) {
      deaths <- rpois(nrow(design), mean_deaths)
      fit <- tryCatch(fit_models(deaths, exposure, design$age, joint = TRUE, controls = controls),
                      error = identity)
      row <- data.frame(GM_T = NA_real_, joint_T = NA_real_, rho_hat = NA_real_, c_joint = NA_real_,
                        kappa_GM = NA_real_, kappa_GGM = NA_real_, gamma_GG = NA_real_,
                        beta_G = NA_real_, beta_GM = NA_real_, beta_GG = NA_real_, beta_GGM = NA_real_,
                        error = "")
      if (inherits(fit, "error")) { row$error <- conditionMessage(fit); return(row) }
      row$GM_T <- fit$GM_test$T; row$joint_T <- fit$joint_test$T
      if (isTRUE(fit$GM$ok)) row$kappa_GM <- fit$GM$parameters[["kappa"]]
      if (isTRUE(fit$GGM$ok)) row$kappa_GGM <- fit$GGM$parameters[["kappa"]]
      if (isTRUE(fit$GG$ok)) row$gamma_GG <- fit$GG$parameters[["gamma"]]
      row[c("beta_G", "beta_GM", "beta_GG", "beta_GGM")] <- as.list(slopes_of(fit))
      g <- fit$G$parameters
      info_hat <- tryCatch(information_at_null(design$age, design$baseline_exposure,
                                               g[["lambda"]], g[["beta"]]), error = identity)
      if (!inherits(info_hat, "error")) {
        row$rho_hat <- info_hat$rho
        if (info_hat$rho < 0) row$c_joint <- joint_critical(info_hat$rho, alpha)
      }
      row
    }))
  }, mc.cores = workers, mc.set.seed = FALSE)
  res <- do.call(rbind, rows)
  res <- cbind(experiment = "W", design = "D1_baseline", n = N, kappa = kappa, delta = NA_real_,
               phi = 1, gamma = 0, start_age = start, n_window = sum(exposure),
               kappa_min = threshold_delta / sqrt(N * info$j), rho = info$rho,
               beta_true = d$beta, beta_G_limit = limit_slopes[["G"]],
               beta_GM_limit = limit_slopes[["GM"]], beta_GG_limit = limit_slopes[["GG"]],
               beta_GGM_limit = limit_slopes[["GGM"]], res)
  saveRDS(res, file)
  message(format(Sys.time(), "%H:%M:%S"), " finished ", id)
  res
}
if ("W" %in% experiments)
  for (N in window_totals) for (start in window_starts) for (kappa in window_kappas)
    run_window_cell(start, N, kappa)

# --- P. Plug-in cutoff and dispersion for the main simulation's null samples ---
# Reads the saved death counts and fits; draws only the Gaussian limit.
plugin_file <- file.path(project_dir, "results_extended", "baseline_plugin.rds")
if ("P" %in% experiments && !file.exists(plugin_file)) {
  manifest <- readRDS(file.path(project_dir, "results", "manifest.rds"))
  design <- manifest$design
  jobs <- Filter(function(j) manifest$scenarios$delta[j$scenario] == 0, manifest$jobs)
  rows <- parallel::mclapply(jobs, function(job) {
    chunk <- readRDS(file.path(project_dir, "results", "checkpoints",
                               sprintf("chunk_%05d.rds", job$id)))
    set.seed(job$seed %% 1000000007L)
    do.call(rbind, lapply(seq_along(chunk$records), function(i) {
      rec <- chunk$records[[i]]; f <- rec$fits
      out <- data.frame(scenario = job$scenario, replicate = chunk$results$replicate[i],
                        plugin_critical = NA_real_, gamma_hat_zero = NA, phi_hat = NA_real_)
      if (is.null(f)) return(out)
      if (isTRUE(f$GM$ok)) {
        mu <- chunk$exposure * f$GM$rate
        out$phi_hat <- sum((rec$deaths - mu)^2 / mu) / (length(mu) - 3)
      }
      if (isTRUE(f$GG$ok)) out$gamma_hat_zero <- f$GG$parameters[["gamma"]] <= 1e-12
      g <- f$G$parameters
      info_hat <- tryCatch(information_at_null(design$age, design$baseline_exposure,
                                               g[["lambda"]], g[["beta"]]), error = identity)
      if (!inherits(info_hat, "error")) {
        W <- matrix(rnorm(2 * plugin_draws), ncol = 2) %*% chol(info_hat$K)
        out$plugin_critical <- unname(quantile(joint_statistic(W, info_hat$K), 1 - alpha, type = 1))
      }
      out
    }))
  }, mc.cores = workers, mc.set.seed = FALSE)
  saveRDS(do.call(rbind, rows), plugin_file)
  message(format(Sys.time(), "%H:%M:%S"), " finished P (main-run plug-in cutoffs)")
}

files <- list.files(out_dir, full.names = TRUE, pattern = "\\.rds$")
# Cells saved by earlier versions may lack newer columns: gamma = 0 there,
# NA for anything else, so every cell has the union of all columns.
all_rows <- lapply(files, function(f) { x <- readRDS(f); if (is.null(x$gamma)) x$gamma <- 0; x })
columns <- unique(unlist(lapply(all_rows, names)))
all_rows <- do.call(rbind, lapply(all_rows, function(x) {
  for (column in setdiff(columns, names(x))) x[[column]] <- NA
  x[, columns]
}))
saveRDS(all_rows, file.path(project_dir, "results_extended", "extended_replicates.rds"))
writeLines(c(capture.output(sessionInfo()), paste("Workers:", workers), paste("B:", B),
             paste("Elapsed minutes:", round(as.numeric(difftime(Sys.time(), started, units = "mins")), 1))),
           file.path(project_dir, "results_extended", "session.txt"))
message("Saved ", nrow(all_rows), " rows.")
