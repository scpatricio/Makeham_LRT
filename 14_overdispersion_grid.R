# Manuscript: Likelihood ratio testing for the Makeham term in mortality models
# with gamma frailty.
# Overdispersion grid for the scaled joint-boundary rule (Appendix, overdispersed
# counts with frailty estimated). Under kappa = 0, the gamma-Gompertz--Makeham
# test T / phi_hat (phi_hat from the GGM fit, nu = m - 4) is compared with the
# scaled joint cutoff c_{rho,nu} at the fitted rho, and with 2.71, over
#   phi    in {1, 2, 4, 8}          (gamma-Poisson counts; 1 = Poisson)
#   window in {30-90, 50-90, 60-90} (one population, later start drops ages)
#   n      in {1e5, 1e6}            (person-years in the 30-90 window)
#   omega  in {0, 1}                (true frailty variance omega / sqrt(n_w k22))
# It also reports the branch gamma_hat_GGM = 0 with kappa_hat_GGM > 0, where
# the Pearson sum contains the frailty score, separately.
# Each cell is saved to results_extended/cells_overdispersion/ so an
# interrupted run resumes. Outputs: results_extended/overdispersion_grid.csv
# Run: MAKEHAM_B=2000 MAKEHAM_WORKERS=8 Rscript 14_overdispersion_grid.R

script_argument <- grep("^--file=", commandArgs(FALSE), value = TRUE)
project_dir <- if (length(script_argument)) dirname(normalizePath(sub("^--file=", "", script_argument[1]))) else getwd()
source(file.path(project_dir, "01_functions.R"))
source(file.path(project_dir, "01b_helpers.R"))

B <- as.integer(Sys.getenv("MAKEHAM_B", "2000"))
workers <- as.integer(Sys.getenv("MAKEHAM_WORKERS", max(1L, parallel::detectCores() - 2L)))
if (.Platform$OS.type == "windows") workers <- 1L
out_dir <- file.path(project_dir, "results_extended", "cells_overdispersion")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
alpha <- .05
c_boundary <- qchisq(1 - 2 * alpha, 1)
controls <- list(max_iterations = 1000L, score_tolerance = 1e-4,
                 boundary_tolerance = 1e-9, likelihood_tolerance = 1e-6,
                 zero_tolerance = 1e-7)
lambda0 <- 2e-5; beta0 <- .10
full <- make_design(30:90, lambda0, beta0, "survivorship")

one_sample <- function(design, n, phi, gamma) {
  exposure <- n * design$baseline_exposure
  q <- if (gamma > 0) lambda0 / beta0 * expm1(beta0 * design$age) else 0
  mean_deaths <- exposure * design$null_rate / (1 + gamma * q)
  deaths <- if (phi == 1) rpois(nrow(design), mean_deaths) else
    rpois(nrow(design), rgamma(nrow(design), shape = mean_deaths / (phi - 1), rate = 1 / (phi - 1)))
  row <- data.frame(T = NA_real_, phi_hat = NA_real_, rho_hat = NA_real_, c_F = NA_real_,
                    gamma_GG = NA_real_, kappa_GGM = NA_real_, gamma_GGM = NA_real_, error = "")
  fit <- tryCatch(fit_models(deaths, exposure, design$age, joint = TRUE, controls = controls),
                  error = identity)
  if (inherits(fit, "error")) { row$error <- conditionMessage(fit); return(row) }
  row$T <- fit$joint_test$T
  if (isTRUE(fit$GG$ok)) row$gamma_GG <- fit$GG$parameters[["gamma"]]
  if (isTRUE(fit$GGM$ok)) {
    row$kappa_GGM <- fit$GGM$parameters[["kappa"]]
    row$gamma_GGM <- fit$GGM$parameters[["gamma"]]
    mu <- exposure * fit$GGM$rate
    row$phi_hat <- sum((deaths - mu)^2 / mu) / (length(deaths) - 4)
  }
  g <- fit$G$parameters
  info <- tryCatch(information_at_null(design$age, design$baseline_exposure, g[["lambda"]], g[["beta"]]),
                   error = identity)
  if (!inherits(info, "error") && info$rho < 0) {
    row$rho_hat <- info$rho
    row$c_F <- joint_critical(info$rho, alpha, nu = length(deaths) - 4)
  }
  row
}

run_cell <- function(phi, start, n, omega) {
  id <- sprintf("O_phi%g_a%d_n%g_w%g", phi, start, n, omega)
  file <- file.path(out_dir, paste0(id, ".rds"))
  if (file.exists(file)) return(readRDS(file))
  design <- full[full$age >= start, ]
  n_window <- n * sum(design$baseline_exposure)
  design$baseline_exposure <- design$baseline_exposure / sum(design$baseline_exposure)
  info <- information_at_null(design$age, design$baseline_exposure, lambda0, beta0)
  gamma <- if (omega > 0) omega / sqrt(n_window * info$K[2, 2]) else 0
  seed <- sum(utf8ToInt(id) * seq_along(utf8ToInt(id))) %% .Machine$integer.max
  chunks <- split(seq_len(B), ceiling(seq_len(B) / 50))
  rows <- parallel::mclapply(seq_along(chunks), function(k) {
    set.seed(seed + k)
    do.call(rbind, lapply(chunks[[k]], function(i) one_sample(design, n_window, phi, gamma)))
  }, mc.cores = workers, mc.set.seed = FALSE)
  res <- cbind(phi = phi, start_age = start, n = n, n_window = n_window, omega = omega,
               gamma = gamma, rho = info$rho, nu = nrow(design) - 4, do.call(rbind, rows))
  saveRDS(res, file)
  message(format(Sys.time(), "%H:%M:%S"), " finished ", id)
  res
}

grid <- expand.grid(omega = c(0, 1), n = c(1e5, 1e6), start = c(30, 50, 60), phi = c(1, 2, 4, 8))
cells <- lapply(seq_len(nrow(grid)), function(j)
  with(grid[j, ], run_cell(phi, start, n, omega)))

zero <- 1e-9
summ <- do.call(rbind, lapply(cells, function(x) {
  ok <- is.finite(x$T) & is.finite(x$phi_hat) & is.finite(x$c_F)
  y <- x[ok, ]; s <- y$T / y$phi_hat
  branch <- y$gamma_GGM <= zero & y$kappa_GGM > zero
  data.frame(phi = x$phi[1], window = sprintf("%d-90", x$start_age[1]), n = x$n[1], omega = x$omega[1],
             nu = x$nu[1], rho = x$rho[1], replicates = nrow(x), failed = sum(!ok),
             phi_hat_median = median(y$phi_hat),
             reject_scaled_cF = mean(s > y$c_F), reject_scaled_271 = mean(s > c_boundary),
             mcse = sqrt(mean(s > y$c_F) * (1 - mean(s > y$c_F)) / nrow(y)),
             share_gammahat0 = mean(y$gamma_GG <= zero),
             share_branch = mean(branch),
             reject_in_branch = if (any(branch)) mean(s[branch] > y$c_F[branch]) else NA_real_,
             reject_from_branch = mean(branch & s > y$c_F))
}))
write.csv(summ, file.path(project_dir, "results_extended", "overdispersion_grid.csv"), row.names = FALSE)
print(summ, digits = 3, row.names = FALSE)
