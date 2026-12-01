# Manuscript: Likelihood ratio testing for the Makeham term in mortality models
# with gamma frailty.
# Numbers requested by the referee reports, computed from saved outputs only
# (no refitting, no data download):
#   1. HMD: overlap of fit check, joint-test rejection and kappa_GGM <= m30;
#      slope change GG -> GGM among the analyses that pass both checks;
#      the large-drift detection threshold of the joint test;
#      zero GM estimates and rejections; passes by country and year;
#      failed fits.
#   2. Starting-age simulation (Table 3): RMSE of the Gompertz slope from all
#      four fits, so G vs GM and GG vs GGM can be compared; failed fits.
# Inputs: results_real_data/hmd_makeham_tests.rds (07_real_data.R) and
#         results_extended/cells/W_*.rds (05_extended_simulations.R).
# Outputs: results_real_data/review_numbers.txt,
#          results_real_data/review_hmd_by_window.csv,
#          results_extended/review_startage_rmse.csv
# Run: Rscript 13_review_numbers.R

script_argument <- grep("^--file=", commandArgs(FALSE), value = TRUE)
project_dir <- if (length(script_argument)) dirname(normalizePath(sub("^--file=", "", script_argument[1]))) else getwd()
out_real <- file.path(project_dir, "results_real_data")
out_ext <- file.path(project_dir, "results_extended")
log_file <- file.path(out_real, "review_numbers.txt")
sink(log_file, split = TRUE)

# ---------------------------------------------------------------- 1. HMD
r <- readRDS(file.path(out_real, "hmd_makeham_tests.rds"))
key <- paste(r$Country, r$Sex, r$Year)
m30 <- setNames(r$m_first[r$age_min == 30], key[r$age_min == 30])
r$m30 <- unname(m30[key])
r$pass <- !is.na(r$p_boot_GGM) & r$p_boot_GGM >= .05
r$reject <- r$reject_GGM_scaled_joint %in% TRUE
r$below_m30 <- r$kappa_GGM <= r$m30
r$slope_rel <- r$beta_GGM / r$beta_GG - 1
r$slope_abs <- r$beta_GGM - r$beta_GG

# Large-drift detection threshold of the joint test (Appendix, joint power):
# kappa_min * (sqrt(c_rho) + z_0.8) / {(z_0.95 + z_0.8) sqrt(1 - rho^2)}.
z80 <- qnorm(.8); z95 <- qnorm(.95)
r$kappa_min_joint <- r$kappa_min * (sqrt(r$c_joint) + z80) / ((z95 + z80) * sqrt(1 - r$rho^2))
r$joint_ratio <- r$kappa_min_joint / r$kappa_min

cat("=== HMD: analyses =", nrow(r), "\n\n")
cat("--- Overlap among analyses whose GGM pattern passes the fit check\n")
p <- r[r$pass, ]
cat("pass:", nrow(p), " reject:", sum(p$reject), " kappa_GGM <= m30:", sum(p$below_m30),
    " both (pass, <= m30, reject):", sum(p$below_m30 & p$reject), "\n")
print(table(age_min = p$age_min, below_m30 = p$below_m30, reject = p$reject))
cat("\nThe 13 (pass and kappa_GGM <= m30):\n")
print(p[p$below_m30, c("Country", "Sex", "Year", "age_min", "kappa_GGM", "m30", "reject",
                        "beta_GG", "beta_GGM", "slope_rel")], digits = 3, row.names = FALSE)

cat("\n--- Slope change GG -> GGM\n")
s <- function(x) sprintf("median rel %.1f%%, median abs %.4f, max rel %.1f%%, n = %d",
                         100 * median(x$slope_rel), median(x$slope_abs), 100 * max(x$slope_rel), nrow(x))
cat("all 41 passing:      ", s(p), "\n")
cat("13 pass & <= m30:    ", s(p[p$below_m30, ]), "\n")
cat("13, rejecting only:  ", s(p[p$below_m30 & p$reject, ]), "\n")

cat("\n--- Joint-test threshold (large drift) vs frailty-fixed kappa_min, by window\n")
tab <- do.call(rbind, lapply(split(r, r$age_min), function(x) data.frame(
  age_min = x$age_min[1], analyses = nrow(x),
  kappa_min_median = median(x$kappa_min), kappa_min_joint_median = median(x$kappa_min_joint),
  ratio_min = min(x$joint_ratio), ratio_median = median(x$joint_ratio), ratio_max = max(x$joint_ratio),
  m30_below_kappa_min = sum(x$m30 < x$kappa_min),
  m30_below_kappa_min_joint = sum(x$m30 < x$kappa_min_joint),
  rho_min = min(x$rho), rho_max = max(x$rho),
  rho_below_0878 = sum(x$rho < -0.878))))
print(tab, digits = 3, row.names = FALSE)
write.csv(tab, file.path(out_real, "review_hmd_by_window.csv"), row.names = FALSE)

cat("\n--- Zero GM estimates (kappa_GM == 0) and the joint test\n")
z <- r[r$kappa_GM <= 1e-9, ]
cat("kappa_GM = 0:", nrow(z), " of which joint test rejects:", sum(z$reject), "\n")
print(table(age_min = z$age_min, reject = z$reject))

cat("\n--- Fit check passes by country and year (all windows)\n")
print(with(r, table(Country, Year, pass)))
cat("\nSpline dispersion of passing analyses: median", round(median(p$phi_smooth), 2),
    " range", round(min(p$phi_smooth), 2), "-", round(max(p$phi_smooth), 2), "\n")
cat("Spline dispersion of failing analyses: median", round(median(r$phi_smooth[!r$pass]), 2), "\n")

cat("\n--- lambda*gamma/beta of the GG null fits (near 1 would weaken identification)\n")
print(summary(r$lgb_GG))

cat("\n--- Spline dispersion with 6, 8, 10 df: median ratio to 8 df\n")
cat("df6/df8:", round(median(r$phi_smooth_df6 / r$phi_smooth), 3),
    " df10/df8:", round(median(r$phi_smooth_df10 / r$phi_smooth), 3), "\n")

cat("\n--- Failed fits (HMD)\n")
cat("fits_ok FALSE:", sum(!(r$fits_ok %in% TRUE)), " bootstrap failures (sum):",
    sum(r$boot_failed, na.rm = TRUE), "\n")

# ------------------------------------------------- 2. Starting-age simulation
files <- list.files(file.path(out_ext, "cells"), pattern = "^W_.*\\.rds$", full.names = TRUE)
rmse <- function(b, truth) sqrt(mean((b - truth)^2, na.rm = TRUE))
# Monte Carlo standard error of an RMSE by the delta method: se(MSE) / (2 RMSE).
rmse_se <- function(b, truth) { e2 <- (b - truth)^2; e2 <- e2[is.finite(e2)]
  sd(e2) / sqrt(length(e2)) / (2 * sqrt(mean(e2))) }
w <- do.call(rbind, lapply(files, function(f) {
  x <- readRDS(f); b0 <- x$beta_true[1]
  data.frame(N = x$n[1], start_age = x$start_age[1], kappa = x$kappa[1], replicates = nrow(x),
             failed = sum(!is.finite(x$joint_T) | !is.finite(x$c_joint)),
             failed_GM = sum(!is.finite(x$GM_T)),
             reject_joint_271 = mean(x$joint_T > 2.7055, na.rm = TRUE),
             rmse_G = 1e3 * rmse(x$beta_G, b0), rmse_GM = 1e3 * rmse(x$beta_GM, b0),
             rmse_GG = 1e3 * rmse(x$beta_GG, b0), rmse_GGM = 1e3 * rmse(x$beta_GGM, b0),
             se_rmse_G = 1e3 * rmse_se(x$beta_G, b0), se_rmse_GGM = 1e3 * rmse_se(x$beta_GGM, b0),
             se_rmse_max = 1e3 * max(rmse_se(x$beta_G, b0), rmse_se(x$beta_GM, b0),
                                     rmse_se(x$beta_GG, b0), rmse_se(x$beta_GGM, b0)))
}))
w <- w[order(w$N, -w$start_age, w$kappa), ]
cat("\n=== Starting-age simulation: RMSE of the Gompertz slope (x 1e-3) and failed fits\n")
print(w, digits = 3, row.names = FALSE)
write.csv(w, file.path(out_ext, "review_startage_rmse.csv"), row.names = FALSE)
cat("\nTotal failed (joint):", sum(w$failed), "of", sum(w$replicates),
    "; max per cell:", max(w$failed), "\n")

sink()
message("Saved ", log_file)
