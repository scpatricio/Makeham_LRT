# Manuscript: Boundary inference for the Makeham term in mortality models
# Closed-form information under other count models (Supplementary Section
# "Other count models"). No Monte Carlo and no data: for the baseline Gompertz
# schedule and the four windows [a, 90] of Table 1 this script evaluates, for
# each variance function V(m) with m = e * mu,
#   j_eff      efficient information for kappa per unit exposure (n = total
#              person-years in the window),
#   rho        correlation of the adjusted kappa and gamma scores,
#   c_joint    exact 5% joint-boundary cutoff, Eq. (zero-frailty-rule),
#   kappa_min  local 80%-power threshold at n = 10^6 and n = 10^7.
# The information has weights e_i^2 g'(h_i)^2 / V(m_i) on the Poisson
# derivative directions (Supplementary proposition), so only the weights change.
# Models: Poisson; binomial with q = mu (number at risk = person-years);
# negative binomial (any mixed Poisson fitted by the NB likelihood) with known
# tau, V = m + tau m^2; Bell, V = m (1 + W0(m)).
# Run: Rscript 11_variance_functions.R

script_argument <- grep("^--file=", commandArgs(FALSE), value = TRUE)
project_dir <- if (length(script_argument)) dirname(normalizePath(sub("^--file=", "", script_argument[1]))) else getwd()
source(file.path(project_dir, "01_functions.R"))
source(file.path(project_dir, "01b_helpers.R"))
out <- file.path(project_dir, "results_extended")
dir.create(out, showWarnings = FALSE)

alpha <- .05
z_sum <- qnorm(1 - alpha) + qnorm(.80)
lambda <- 2e-5; beta <- .10

# Principal branch of the Lambert W function for x >= 0 (Newton iterations).
lambert_w0 <- function(x) {
  w <- log1p(x)
  for (k in 1:50) w <- w - (w * exp(w) - x) / (exp(w) * (1 + w))
  w
}

# Variance-to-mean ratio V(m)/m for each model (binomial uses q = mu = m / e).
models <- list(
  "Poisson"            = function(m, q) rep(1, length(m)),
  "Binomial"           = function(m, q) 1 - q,
  "NB, tau = 1e-4"     = function(m, q) 1 + 1e-4 * m,
  "NB, tau = 1e-3"     = function(m, q) 1 + 1e-3 * m,
  "Bell"               = function(m, q) 1 + lambert_w0(m)
)

# Same projection as information_at_null() in 01_functions.R, with weights
# e_i / (h_i * ratio_i) per unit of n instead of e_i / h_i.
information_weighted <- function(age, prop, h, ratio) {
  q_int <- lambda / beta * expm1(beta * age)
  root_weight <- sqrt(prop / (h * ratio))
  nuisance <- cbind(h, age * h) * root_weight
  tested <- cbind(kappa = rep(1, length(age)), gamma = -h * q_int) * root_weight
  K <- crossprod(qr.resid(qr(nuisance), tested))
  list(j = K[1, 1], rho = K[1, 2] / sqrt(K[1, 1] * K[2, 2]))
}

rows <- list()
for (a in c(30, 40, 50, 60)) {
  d <- make_design(a:90, lambda, beta)
  for (name in names(models)) {
    res <- lapply(c(1e6, 1e7), function(n) {
      m <- n * d$baseline_exposure * d$null_rate
      information_weighted(d$age, d$baseline_exposure, d$null_rate, models[[name]](m, d$null_rate))
    })
    rows[[length(rows) + 1]] <- data.frame(
      age_min = a, age_max = 90, window_length = 90 - a, h_start = lambda * exp(beta * a),
      model = name, j_eff_n1e6 = res[[1]]$j, rho_n1e6 = res[[1]]$rho,
      c_joint_n1e6 = joint_critical(res[[1]]$rho, alpha),
      kappa_min_n1e6 = z_sum / sqrt(1e6 * res[[1]]$j),
      kappa_min_n1e7 = z_sum / sqrt(1e7 * res[[2]]$j))
  }
}
tab <- do.call(rbind, rows)
tab$ratio_n1e7_n1e6 <- tab$kappa_min_n1e7 / tab$kappa_min_n1e6
write.csv(tab, file.path(out, "information_by_variance_function.csv"), row.names = FALSE)
print(tab, digits = 3)

# LaTeX rows for the supplementary table (window length L, h(a), model, ...).
sci <- function(x) {
  e <- floor(log10(x)); s <- formatC(x / 10^e, format = "f", digits = 1)
  if (s == "1.0") sprintf("$10^{%d}$", e) else sprintf("$%s\\times10^{%d}$", s, e)
}
tex <- c("\\begin{tabular}{rrlrrrrr}", "\\hline",
         "$L$ & $h(a)$ & Model & $\\rho$ & $c_\\rho$ & $\\kappa_{\\min}$ ($n=10^6$) & $\\kappa_{\\min}$ ($n=10^7$) & Ratio \\\\",
         "\\hline")
for (a in c(30, 40, 50, 60)) {
  x <- tab[tab$age_min == a, ]
  for (k in seq_len(nrow(x))) tex <- c(tex, sprintf("%s & %s & %s & $%.2f$ & %.2f & %s & %s & %.2f \\\\",
    if (k == 1) x$window_length[k] else "", if (k == 1) sci(x$h_start[k]) else "",
    sub("tau = 1e-4", "$\\\\tau=10^{-4}$", sub("tau = 1e-3", "$\\\\tau=10^{-3}$", x$model[k])),
    x$rho_n1e6[k], x$c_joint_n1e6[k], sci(x$kappa_min_n1e6[k]), sci(x$kappa_min_n1e7[k]),
    x$ratio_n1e7_n1e6[k]))
  tex <- c(tex, "\\hline")
}
tex <- c(tex, "\\end{tabular}")
writeLines(tex, file.path(out, "table_variance_functions.tex"))
cat("Wrote", file.path(out, "table_variance_functions.tex"), "\n")
