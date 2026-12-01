# Manuscript: Boundary inference for the Makeham term in mortality models
# Tables and figure for the revision's additional analyses:
#   - Table 1 Monte Carlo standard errors and other significance levels, from
#     the main simulation (results/replicate_results.rds),
#   - extended designs, fixed-kappa power, overdispersion and frailty near
#     zero, from results_extended/extended_replicates.rds (05_extended_simulations.R).
# The baseline design (D1) is taken from the MAIN simulation everywhere, with
# its plug-in cutoffs from results_extended/baseline_plugin.rds, so Section 3
# and the appendix report the same samples.
# Joint-boundary cutoffs are the exact chi-bar-squared mixture quantiles at
# each design's rho (01b_helpers.R), not simulated.
# Run: Rscript 09_extended_outputs.R

script_argument <- grep("^--file=", commandArgs(FALSE), value = TRUE)
project_dir <- if (length(script_argument)) dirname(normalizePath(sub("^--file=", "", script_argument[1]))) else getwd()
source(file.path(project_dir, "01_functions.R"))
source(file.path(project_dir, "01b_helpers.R"))
library(ggplot2)
out <- file.path(project_dir, "results_extended")
alpha <- .05
c_b <- qchisq(1 - 2 * alpha, 1); c_u <- qchisq(1 - alpha, 1)
mcse <- function(p, n) sqrt(p * (1 - p) / n)
rate <- function(x) { x <- x[!is.na(x)]; c(p = mean(x), se = mcse(mean(x), length(x)), n = length(x)) }
fmt <- function(p, se) sprintf("%.3f (%.3f)", p, se)

# --- 1. Main simulation: MCSEs and other levels --------------------------------
main_file <- file.path(project_dir, "results", "replicate_results.rds")
m <- readRDS(main_file)
main_limit <- readRDS(file.path(project_dir, "results", "joint_limit.rds"))
{
  null <- m[m$delta == 0, ]
  levels <- c(.01, .05, .10)
  lv <- do.call(rbind, lapply(sort(unique(null$n)), function(n) {
    x <- null$GM_T[null$n == n]; x <- x[!is.na(x)]
    data.frame(n = n, t(sapply(levels, function(a) c(
      alpha = a, corrected = mean(x > qchisq(1 - 2 * a, 1)),
      corrected_se = mcse(mean(x > qchisq(1 - 2 * a, 1)), length(x)),
      conventional = mean(x > qchisq(1 - a, 1)),
      conventional_se = mcse(mean(x > qchisq(1 - a, 1)), length(x))))))
  }))
  write.csv(lv, file.path(out, "main_size_by_level.csv"), row.names = FALSE)
  print(lv, digits = 3)
}

# --- 2. Extended designs ----------------------------------------------------------
e <- readRDS(file.path(out, "extended_replicates.rds"))
designs_info <- local({
  src <- readLines(file.path(project_dir, "05_extended_simulations.R"))
  start <- grep("^designs <- list", src); end <- grep("^design_frame <- ", src)
  eval(parse(text = src[start:end])); designs
})
true_c <- sapply(names(designs_info), function(nm) {
  d <- designs_info[[nm]]
  dd <- make_design(d$ages, d$lambda, d$beta, d$pattern, d$decay)
  info <- information_at_null(dd$age, dd$baseline_exposure, d$lambda, d$beta)
  c(c_joint = joint_critical(info$rho, alpha),
    mass_zero = unname(joint_mixture_weights(info$rho)[, "w0"]), rho = info$rho, j = info$j,
    size_271_limit = joint_tail(c_b, info$rho))
})

# Baseline from the main run: null samples (delta = 0) and threshold power.
plug <- readRDS(file.path(out, "baseline_plugin.rds"))
base <- merge(m[m$delta == 0, c("scenario", "replicate", "n", "GM_T", "joint_T")], plug,
              by = c("scenario", "replicate"))
base$design <- "D1_baseline"
cols_A <- c("design", "n", "GM_T", "joint_T", "gamma_hat_zero", "plugin_critical", "phi_hat")
A <- rbind(e[e$experiment == "A" & e$design != "D1_baseline", cols_A], base[, cols_A])
tabA <- do.call(rbind, lapply(split(A, list(A$design, A$n), drop = TRUE), function(x) {
  nm <- x$design[1]; cj <- true_c["c_joint", nm]
  g <- x$GM_T[!is.na(x$GM_T)]; jt <- x[!is.na(x$joint_T), ]
  data.frame(design = nm, n = x$n[1], B = nrow(x),
    GM_failed = sum(is.na(x$GM_T)), GM_mass_zero = mean(g == 0),
    GM_size_271 = mean(g > c_b), GM_size_271_se = mcse(mean(g > c_b), length(g)),
    GM_size_384 = mean(g > c_u),
    joint_failed = sum(is.na(x$joint_T)), joint_mass_zero = mean(jt$joint_T == 0),
    joint_mass_zero_limit = true_c["mass_zero", nm], gamma_hat_zero = mean(jt$gamma_hat_zero, na.rm = TRUE),
    joint_size_271 = mean(jt$joint_T > c_b), joint_c_true = cj,
    joint_size_true_c = mean(jt$joint_T > cj),
    joint_size_plugin = mean(jt$joint_T > jt$plugin_critical, na.rm = TRUE),
    joint_size_plugin_se = mcse(mean(jt$joint_T > jt$plugin_critical, na.rm = TRUE), nrow(jt)),
    plugin_critical_median = median(jt$plugin_critical, na.rm = TRUE),
    plugin_critical_iqr = IQR(jt$plugin_critical, na.rm = TRUE))
}))
tabA <- tabA[order(tabA$design, tabA$n), ]
write.csv(tabA, file.path(out, "extended_calibration.csv"), row.names = FALSE)

thr <- m[m$is_threshold, ]
Bx <- rbind(e[e$experiment == "B" & e$design != "D1_baseline", c("design", "n", "kappa", "GM_T")],
            data.frame(design = "D1_baseline", n = thr$n, kappa = thr$kappa, GM_T = thr$GM_T))
tabB <- do.call(rbind, lapply(split(Bx, list(Bx$design, Bx$n), drop = TRUE), function(x) {
  g <- x$GM_T[!is.na(x$GM_T)]
  data.frame(design = x$design[1], n = x$n[1], kappa = x$kappa[1], failed = sum(is.na(x$GM_T)),
             power_271 = mean(g > c_b), power_271_se = mcse(mean(g > c_b), length(g)),
             power_384 = mean(g > c_u))
}))
tabB <- tabB[order(tabB$design, tabB$n), ]
write.csv(tabB, file.path(out, "extended_threshold_power.csv"), row.names = FALSE)

Cx <- e[e$experiment == "C", ]
j1 <- true_c["j", "D1_baseline"]
tabC <- do.call(rbind, lapply(split(Cx, list(Cx$kappa, Cx$n), drop = TRUE), function(x) {
  g <- x$GM_T[!is.na(x$GM_T)]
  data.frame(kappa = x$kappa[1], n = x$n[1], failed = sum(is.na(x$GM_T)),
             power_271 = mean(g > c_b), power_271_se = mcse(mean(g > c_b), length(g)),
             power_384 = mean(g > c_u),
             local_approx_271 = pnorm(x$kappa[1] * sqrt(x$n[1] * j1) - qnorm(.95)),
             local_approx_384 = pnorm(x$kappa[1] * sqrt(x$n[1] * j1) - qnorm(.975)))
}))
tabC <- tabC[order(tabC$kappa, tabC$n), ]
write.csv(tabC, file.path(out, "fixed_kappa_power.csv"), row.names = FALSE)

Dx <- rbind(e[e$experiment == "D", c("phi", "n", "GM_T", "phi_hat")],
            data.frame(phi = 1, A[A$design == "D1_baseline", c("n", "GM_T", "phi_hat")]))
tabD <- do.call(rbind, lapply(split(Dx, list(Dx$phi, Dx$n), drop = TRUE), function(x) {
  ok <- !is.na(x$GM_T) & !is.na(x$phi_hat)
  g <- x$GM_T[ok]; s <- g / x$phi_hat[ok]
  data.frame(phi = x$phi[1], n = x$n[1], failed = sum(!ok), phi_hat_median = median(x$phi_hat[ok]),
             size_271_raw = mean(g > c_b), size_271_raw_se = mcse(mean(g > c_b), length(g)),
             size_271_scaled = mean(s > c_b),
             # Reference for T/phi_hat: 1/2 delta_0 + 1/2 F(1, 58) (61 ages, 3 parameters).
             size_F_scaled = mean(s > qf(1 - 2 * alpha, 1, 58)),
             size_F_scaled_se = mcse(mean(s > qf(1 - 2 * alpha, 1, 58)), length(s)))
}))
tabD <- tabD[order(tabD$phi, tabD$n), ]
write.csv(tabD, file.path(out, "overdispersion_size.csv"), row.names = FALSE)
write.csv(t(true_c), file.path(out, "extended_design_constants.csv"))
print(tabA, digits = 3); print(tabB, digits = 3); print(tabC, digits = 3); print(tabD, digits = 3)

# --- E. Frailty variance near zero: which cutoff rule keeps the level? ----------
# Three rules for the GG vs GGM test: always 2.71; always the plug-in joint
# cutoff; adaptive (joint cutoff if the fitted GG frailty is zero, else 2.71).
Ex <- e[e$experiment == "E", ]
tabE <- do.call(rbind, lapply(split(Ex, list(Ex$delta, Ex$n), drop = TRUE), function(x) {
  x <- x[!is.na(x$joint_T) & !is.na(x$plugin_critical) & !is.na(x$gamma_hat_zero), ]
  adaptive <- ifelse(x$gamma_hat_zero, x$plugin_critical, c_b)
  r <- function(cut) c(mean(x$joint_T > cut), mcse(mean(x$joint_T > cut), nrow(x)))
  data.frame(h = x$delta[1], n = x$n[1], gamma = x$gamma[1], used = nrow(x),
             gamma_hat_zero = mean(x$gamma_hat_zero),
             always_271 = r(c_b)[1], always_271_se = r(c_b)[2],
             always_joint = r(x$plugin_critical)[1], always_joint_se = r(x$plugin_critical)[2],
             adaptive = r(adaptive)[1], adaptive_se = r(adaptive)[2])
}))
tabE <- tabE[order(tabE$n, tabE$h), ]
# The Gaussian limit with a local frailty variance (Appendix D.4): the
# gamma-score has mean h * sqrt(K_gg), and gamma_hat = 0 exactly when W_2 <= 0.
K1 <- main_limit$K; c_K <- joint_critical(cov2cor(K1)[1, 2], alpha)
set.seed(11)
Z <- matrix(rnorm(2e6), ncol = 2) %*% chol(K1)
limE <- do.call(rbind, lapply(sort(c(unique(tabE$h), seq(0, 6, by = .25))), function(h) {
  W <- sweep(Z, 2, as.vector(K1 %*% c(0, h / sqrt(K1[2, 2]))), "+")
  T0 <- joint_statistic(W, K1)
  data.frame(h = h, gamma_hat_zero = mean(W[, 2] <= 0), always_271 = mean(T0 > c_b),
             always_joint = mean(T0 > c_K), adaptive = mean(T0 > ifelse(W[, 2] <= 0, c_K, c_b)))
}))
limE <- unique(limE)
write.csv(tabE, file.path(out, "frailty_near_zero.csv"), row.names = FALSE)
write.csv(limE, file.path(out, "frailty_near_zero_limit.csv"), row.names = FALSE)
print(tabE, digits = 3); print(limE, digits = 3)

# The three rules at h = 0 in closed form, across rho. On W_2 > 0 the limit is
# 1/4 delta_0 + 1/4 chi2_1, so the adaptive rule's size at h = 0 is
# alpha - P(chi2_1 > c_K)/4 + P(chi2_1 > 2.71)/4. Its maximum over h, which is
# not at h = 0, is simulated with unit-variance K (the statistic is invariant
# to rescaling the two coordinates).
rho_grid <- c(-.1, -.2, -.3, -.4, -.5, -.6, -.63, -.7, -.8, -.9)
set.seed(12); Z0 <- matrix(rnorm(2e6), ncol = 2)
limE_rho <- do.call(rbind, lapply(rho_grid, function(r) {
  cK <- joint_critical(r, alpha); K <- matrix(c(1, r, r, 1), 2)
  adaptive_h <- sapply(seq(0, 4, by = .25), function(h)
    joint_size_local(K, 0, h, cK, Z0, rule = "adaptive", cut_positive = c_b))
  data.frame(rho = r, c_joint = cK, mass_zero = joint_mixture_weights(r)[, "w0"],
             size_271_h0 = joint_tail(c_b, r),
             size_adaptive_h0 = alpha - pchisq(cK, 1, lower.tail = FALSE) / 4 +
               pchisq(c_b, 1, lower.tail = FALSE) / 4,
             size_adaptive_max = max(adaptive_h), h_at_max = seq(0, 4, by = .25)[which.max(adaptive_h)])
}))
write.csv(limE_rho, file.path(out, "frailty_near_zero_by_rho.csv"), row.names = FALSE)
print(limE_rho, digits = 3)

# --- F. Overdispersed counts with frailty estimated ------------------------------
# Scaled GG vs GGM statistic T / phi_hat_GGM against the exact F-mixture cutoff
# at the fitted rho (nu = m - 4), compared with the unscaled statistic.
Fx <- e[e$experiment %in% c("F", "G"), ]   # G: small positive frailty variance, h = delta
if (nrow(Fx)) {
  tabF <- do.call(rbind, lapply(split(Fx, list(Fx$phi, Fx$n, Fx$delta), drop = TRUE), function(x) {
    x <- x[!is.na(x$joint_T) & !is.na(x$phi_hat_GGM) & !is.na(x$rho_hat) & x$rho_hat < 0, ]
    # Recompute the F-version cutoff with the current joint_tail() (two
    # different chi2_1 branches); 61 ages, nu = 61 - 4.
    x$exact_critical_F <- joint_critical(x$rho_hat, alpha, nu = 57)
    s <- x$joint_T / x$phi_hat_GGM
    r <- function(z) c(mean(z), mcse(mean(z), length(z)))
    data.frame(phi = x$phi[1], n = x$n[1], h = x$delta[1], used = nrow(x),
               phi_hat_GGM_median = median(x$phi_hat_GGM), rho_hat_median = median(x$rho_hat),
               raw_joint = r(x$joint_T > true_c["c_joint", "D1_baseline"])[1],
               scaled_271 = r(s > c_b)[1],
               scaled_exact_F = r(s > x$exact_critical_F)[1],
               scaled_exact_F_se = r(s > x$exact_critical_F)[2])
  }))
  tabF <- tabF[order(tabF$phi, tabF$h, tabF$n), ]
  write.csv(tabF, file.path(out, "overdispersion_joint_size.csv"), row.names = FALSE)
  print(tabF, digits = 3)
}

# --- LaTeX tables for the appendix ---------------------------------------------------
lab <- c(D1_baseline = "Baseline", D2_high_level = "Higher level", D3_steep = "Steeper slope",
         D4_old_window = "Ages 50--90", D5_wide = "Ages 30--100", D6_flat = "Flat exposure",
         D7_decline = "Declining exposure")
pow10 <- function(n) paste0("$10^{", round(log10(n)), "}$")
tex <- c("% Generated by 09_extended_outputs.R", "\\begin{table}[ht]", "\\centering",
  "\\caption{Calibration and power across designs. Rejection probabilities with Monte Carlo standard errors in parentheses; $B=10{,}000$ samples per cell.}",
  "\\label{tab:extended}", "\\scriptsize", "\\begin{tabular}{llcccccc}", "\\hline",
  " & & \\multicolumn{2}{c}{$\\kappa=0$, $\\gamma$ fixed at 0} & \\multicolumn{3}{c}{$\\kappa=\\gamma=0$, $\\gamma$ estimated} & Power at $\\kappa_{\\min}$\\\\",
  "Design & $n$ & $T>2.71$ & $T>3.84$ & $T>2.71$ & $T>c_{\\mat K}$ & $T>c_{\\widehat{\\mat K}}$ & $T>2.71$ \\\\", "\\hline")
for (nm in names(lab)) for (n in sort(unique(tabA$n))) {
  a <- tabA[tabA$design == nm & tabA$n == n, ]; b <- tabB[tabB$design == nm & tabB$n == n, ]
  if (!nrow(a)) next
  tex <- c(tex, paste0(if (n == min(tabA$n)) lab[[nm]] else "", " & ", pow10(n), " & ",
    fmt(a$GM_size_271, a$GM_size_271_se), " & ", sprintf("%.3f", a$GM_size_384), " & ",
    sprintf("%.3f", a$joint_size_271), " & ", sprintf("%.3f", a$joint_size_true_c), " & ",
    fmt(a$joint_size_plugin, a$joint_size_plugin_se), " & ",
    if (nrow(b)) fmt(b$power_271, b$power_271_se) else "--", " \\\\"))
}
tex <- c(tex, "\\hline", "\\end{tabular}", "\\end{table}")
writeLines(tex, file.path(out, "table_extended.tex"))

# --- Figure: power at fixed kappa ---------------------------------------------------------
pc <- rbind(data.frame(tabC[, c("kappa", "n")], power = tabC$power_271, kind = "Simulated, cutoff 2.71"),
            data.frame(tabC[, c("kappa", "n")], power = tabC$power_384, kind = "Simulated, cutoff 3.84"))
grid <- expand.grid(kappa = unique(tabC$kappa), n = 10^seq(4, 7, length.out = 200))
grid$power <- pnorm(grid$kappa * sqrt(grid$n * j1) - qnorm(.95))
# Panels in increasing kappa, labelled as plotmath, e.g. kappa == 5 %*% 10^-5.
kappa_label <- function(k) {
  e <- floor(log10(k)); m <- round(k / 10^e, 6)
  ifelse(m == 1, paste0("kappa == 10^", e), paste0("kappa == ", m, " %*% 10^", e))
}
levels_k <- sort(unique(tabC$kappa))
pc$panel <- factor(kappa_label(pc$kappa), levels = kappa_label(levels_k))
grid$panel <- factor(kappa_label(grid$kappa), levels = kappa_label(levels_k))
p <- ggplot(pc, aes(n, power)) +
  geom_line(data = grid, aes(n, power), colour = "grey40") +
  geom_point(aes(shape = kind)) +
  facet_wrap(~ panel, labeller = label_parsed) +
  scale_x_log10(breaks = 10^(4:7), labels = c(expression(10^4), expression(10^5), expression(10^6), expression(10^7))) +
  scale_shape_manual(values = c(16, 1)) +
  labs(x = "Total exposure n (person-years)", y = "Rejection probability", shape = NULL) +
  theme_bw(base_size = 9) + theme(legend.position = "bottom")
ggsave(file.path(out, "figureS1_fixed_kappa_power.pdf"), p, width = 7, height = 3)
ggsave(file.path(out, "figureS1_fixed_kappa_power.png"), p, width = 7, height = 3, dpi = 200)
copy_to_latex(file.path(out, "figureS1_fixed_kappa_power.pdf"), project_dir)

# --- W. Starting age: detection and the cost of dropping the Makeham term -------
# For each start age a, true kappa and total exposure N (ages 30-90): rejection
# probability of the GG vs GGM test with the exact joint cutoff at the fitted rho
# (and with 2.71), the large-sample slope of a Gompertz fit that drops kappa,
# and the root mean squared error of the Gompertz slope for three strategies:
# drop kappa (Gompertz fit), keep it (gamma-Gompertz-Makeham fit), or let the
# joint test choose between gamma-Gompertz and gamma-Gompertz-Makeham.
Wx <- e[e$experiment == "W", ]
if (nrow(Wx)) {
  Wx$selected <- ifelse(Wx$joint_T > Wx$c_joint, Wx$beta_GGM, Wx$beta_GG)
  rmse <- function(b, truth) sqrt(mean((b - truth)^2, na.rm = TRUE))
  tabW <- do.call(rbind, lapply(split(Wx, list(Wx$start_age, Wx$kappa, Wx$n), drop = TRUE), function(x) {
    ok <- is.finite(x$joint_T) & is.finite(x$c_joint)
    b0 <- x$beta_true[1]
    data.frame(start_age = x$start_age[1], kappa = x$kappa[1], N = x$n[1], n_window = x$n_window[1],
               kappa_min = x$kappa_min[1], rho = x$rho[1], replicates = sum(ok),
               reject_joint = mean(x$joint_T[ok] > x$c_joint[ok]),
               reject_joint_se = mcse(mean(x$joint_T[ok] > x$c_joint[ok]), sum(ok)),
               reject_joint_271 = mean(x$joint_T[ok] > c_b),
               reject_GM_271 = mean(x$GM_T > c_b, na.rm = TRUE),
               kappa_GGM_median = median(x$kappa_GGM, na.rm = TRUE),
               beta_true = b0, beta_G_limit = x$beta_G_limit[1],
               bias_G_limit_pct = 100 * (x$beta_G_limit[1] / b0 - 1),
               beta_G_median = median(x$beta_G, na.rm = TRUE),
               beta_GGM_median = median(x$beta_GGM, na.rm = TRUE),
               rmse_G = rmse(x$beta_G, b0), rmse_GGM = rmse(x$beta_GGM, b0),
               rmse_selected = rmse(x$selected[ok], b0))
  }))
  tabW <- tabW[order(tabW$N, tabW$start_age, tabW$kappa), ]
  write.csv(tabW, file.path(out, "starting_age_simulation.csv"), row.names = FALSE)
  print(tabW, digits = 3)
  sci <- function(v) if (v == 0) "0" else {
    ex <- floor(log10(v)); m <- v / 10^ex
    if (abs(m - 1) < 1e-9) sprintf("$10^{%d}$", ex) else sprintf("$%g\\times10^{%d}$", signif(m, 2), ex) }
  w_table <- function(N, label) {
    x <- tabW[tabW$N == N, ]
    tex <- c(paste0("% Generated by 09_extended_outputs.R (experiment W), N = ", format(N, scientific = TRUE), "."),
      "\\begin{tabular}{rrrrrrrrr}", "\\hline",
      " & & & & & & \\multicolumn{3}{c}{RMSE of the slope $\\times10^3$} \\\\",
      "Ages & $\\kappa$ & $\\kappa_{\\min}$ & $\\Pr(\\text{reject})$ & $\\widehat\\kappa_{\\mathrm{GGM}}$ & Bias, drop & Drop & Keep & Test \\\\",
      "\\hline")
    for (i in seq_len(nrow(x))) with(x[i, ], {
      first <- kappa == min(x$kappa[x$start_age == start_age])
      tex <<- c(tex, paste0(paste(if (first) sprintf("%d--90", start_age) else "",
        sci(kappa), if (first) sci(signif(kappa_min, 2)) else "",
        sprintf("%.3f", reject_joint), sci(signif(kappa_GGM_median, 2)),
        sprintf("%.1f\\%%", bias_G_limit_pct), sprintf("%.2f", 1e3 * rmse_G),
        sprintf("%.2f", 1e3 * rmse_GGM), sprintf("%.2f", 1e3 * rmse_selected), sep = " & "), " \\\\"))
      if (start_age != max(x$start_age) && kappa == max(x$kappa)) tex <<- c(tex, "\\hline")
    })
    c(tex, "\\hline", "\\end{tabular}")
  }
  writeLines(w_table(1e6), file.path(out, "table_starting_age_N1e6.tex"))
  writeLines(w_table(1e7), file.path(out, "table_starting_age_N1e7.tex"))
}
