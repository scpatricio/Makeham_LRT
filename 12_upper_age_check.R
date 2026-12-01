# Manuscript: Boundary inference for the Makeham term in mortality models
# Upper-age sensitivity check (Supplementary table "Oldest fitted age 100").
#
# Refits the same HMD period schedules as 07_real_data.R (same countries,
# sexes and years) on the windows 30-100 and 60-100, and pairs them with the
# saved 30-90 and 60-90 analyses in results_real_data/hmd_makeham_tests.rds.
# For each pair it reports
#   - gamma-Gompertz null fits with gamma_hat = 0 at 90 and at 100, and how
#     many move from zero to positive and back;
#   - the scaled joint test (T/phi_hat against the F version of the exact
#     joint cutoff), and how many decisions change;
#   - the old-age fit: bootstrap lack-of-fit test of the GGM pattern and the
#     lag-1 residual correlation.
# Data are read as in 07_real_data.R (df_period.rds; credentials only from
# HMD_USERNAME and HMD_PASSWORD). Run 07_real_data.R first.
# Run: MAKEHAM_BOOT=199 MAKEHAM_WORKERS=8 Rscript 12_upper_age_check.R

script_argument <- grep("^--file=", commandArgs(FALSE), value = TRUE)
project_dir <- if (length(script_argument)) dirname(normalizePath(sub("^--file=", "", script_argument[1]))) else getwd()
source(file.path(project_dir, "01_functions.R"))
source(file.path(project_dir, "01b_helpers.R"))
out <- file.path(project_dir, "results_real_data")

candidates <- c(file.path(project_dir, "df_period.rds"),
                file.path(project_dir, "..", "..", "gm_pipeline", "df_period.rds"))
if (!any(file.exists(candidates))) stop("df_period.rds not found: run 07_real_data.R first.")
hmd <- readRDS(candidates[file.exists(candidates)][1])
hmd <- hmd[is.finite(hmd$Ex) & is.finite(hmd$Dx) & hmd$Ex > 0, ]
base <- readRDS(file.path(out, "hmd_makeham_tests.rds"))

alpha <- .05
boot_B <- as.integer(Sys.getenv("MAKEHAM_BOOT", "199"))
workers <- as.integer(Sys.getenv("MAKEHAM_WORKERS", max(1L, parallel::detectCores() - 2L)))
if (.Platform$OS.type == "windows") workers <- 1L
controls <- list(max_iterations = 1000L, score_tolerance = 1e-4,
                 boundary_tolerance = 1e-9, likelihood_tolerance = 1e-6,
                 zero_tolerance = 1e-7, allow_fractional = TRUE)
years <- c(1950, 1980, 2019)
windows <- list(c(30, 100), c(60, 100))

analyse <- function(country, sex, year, window, seed) {
  d <- hmd[hmd$Country == country & hmd$Sex == sex & hmd$Year == year &
             hmd$Age >= window[1] & hmd$Age <= window[2], ]
  d <- d[order(d$Age), ]
  if (nrow(d) != diff(window) + 1L) {
    message("Missing ages: ", country, " ", sex, " ", year, " ", window[1], "-", window[2])
    return(NULL)
  }
  set.seed(seed)
  row <- tryCatch(analyse_schedule(d$Dx, d$Ex, d$Age, controls, alpha, boot_B), error = identity)
  if (inherits(row, "error")) {
    message("Fit failed: ", country, " ", sex, " ", year, " ", window[1], "-", window[2],
            ": ", conditionMessage(row))
    return(NULL)
  }
  cbind(data.frame(Country = country, Sex = sex, Year = year,
                   age_min = window[1], age_max = window[2]), row)
}

grid <- expand.grid(Country = sort(unique(base$Country)), Sex = c("Female", "Male"),
                    Year = years, w = seq_along(windows), stringsAsFactors = FALSE)
run_one <- function(i) analyse(grid$Country[i], grid$Sex[i], grid$Year[i],
                               windows[[grid$w[i]]], seed = 30260 + i)
rows <- if (workers > 1) parallel::mclapply(seq_len(nrow(grid)), run_one, mc.cores = workers,
                                            mc.preschedule = FALSE) else lapply(seq_len(nrow(grid)), run_one)
bad <- vapply(rows, function(x) inherits(x, "try-error"), logical(1))
if (any(bad)) stop("Worker errors in rows: ", paste(which(bad), collapse = ", "))
res100 <- do.call(rbind, rows)
write.csv(res100, file.path(out, "hmd_makeham_tests_age100.csv"), row.names = FALSE)
saveRDS(res100, file.path(out, "hmd_makeham_tests_age100.rds"))

# Pair each 100-window analysis with the same schedule's 90-window analysis.
keep <- c("Country", "Sex", "Year", "age_min", "gamma_GG", "rho", "c_joint_F", "T_GGM_scaled",
          "reject_GGM_scaled_joint", "p_boot_GGM", "acf1_GGM", "kappa_GGM", "beta_GGM", "fits_ok")
b90 <- base[base$age_max == 90 & base$age_min %in% c(30, 60), keep]
b100 <- res100[, keep]
pair <- merge(b90, b100, by = c("Country", "Sex", "Year", "age_min"), suffixes = c("_90", "_100"))
pair$zero_90 <- pair$gamma_GG_90 <= 1e-12
pair$zero_100 <- pair$gamma_GG_100 <= 1e-12
write.csv(pair, file.path(out, "upper_age_pairs.csv"), row.names = FALSE)

summ <- do.call(rbind, lapply(split(pair, pair$age_min), function(x) data.frame(
  age_min = x$age_min[1], schedules = nrow(x),
  gamma_zero_90 = sum(x$zero_90), gamma_zero_100 = sum(x$zero_100),
  zero_to_positive = sum(x$zero_90 & !x$zero_100), positive_to_zero = sum(!x$zero_90 & x$zero_100),
  rho_median_90 = median(x$rho_90), rho_median_100 = median(x$rho_100),
  reject_90 = sum(x$reject_GGM_scaled_joint_90), reject_100 = sum(x$reject_GGM_scaled_joint_100),
  decision_changes = sum(x$reject_GGM_scaled_joint_90 != x$reject_GGM_scaled_joint_100),
  GGM_fits_90 = sum(x$p_boot_GGM_90 >= .05, na.rm = TRUE),
  GGM_fits_100 = sum(x$p_boot_GGM_100 >= .05, na.rm = TRUE),
  r1_median_90 = median(x$acf1_GGM_90), r1_median_100 = median(x$acf1_GGM_100))))
write.csv(summ, file.path(out, "upper_age_summary.csv"), row.names = FALSE)
print(summ, digits = 3)

tex <- c("\\begin{tabular}{lrrrrrrr}", "\\hline",
         " & \\multicolumn{2}{c}{$\\widehat\\gamma=0$} & & \\multicolumn{2}{c}{Rejects} & \\multicolumn{2}{c}{Fits} \\\\",
         "Windows & 90 & 100 & Moves ($0\\to+$, $+\\to0$) & 90 & 100 & 90 & 100 \\\\", "\\hline")
for (k in seq_len(nrow(summ))) with(summ[k, ], tex <<- c(tex, sprintf(
  "%d--90 vs %d--100 (%d) & %d & %d & %d, %d & %d & %d & %d & %d \\\\",
  age_min, age_min, schedules, gamma_zero_90, gamma_zero_100, zero_to_positive, positive_to_zero,
  reject_90, reject_100, GGM_fits_90, GGM_fits_100)))
tex <- c(tex, "\\hline", "\\end{tabular}")
writeLines(tex, file.path(out, "table_upper_age.tex"))
message("Saved ", nrow(res100), " analyses at oldest age 100 and ", nrow(pair), " pairs; decisions changed: ",
        sum(summ$decision_changes), ".")
