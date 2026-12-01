# Manuscript: Boundary inference for the Makeham term in mortality models
# Real-data application (Section "Application to national mortality data").
#
# Data: Human Mortality Database (HMD) period deaths and exposures by single
# year of age, Deaths_1x1 and Exposures_1x1, for six countries. HMD terms of
# use do not allow redistribution, so the data are NOT included. Download them
# with HMDHFDplus (see download_hmd() below) after registering at
# https://www.mortality.org, and save them as df_period.rds in this folder.
# Credentials are read from the environment variables HMD_USERNAME and
# HMD_PASSWORD; never write them into a script.
#
# For every country, sex and selected year, and for several age windows, the
# script fits Gompertz (G), Gompertz-Makeham (GM), gamma-Gompertz (GG) and
# gamma-Gompertz-Makeham (GGM) by Poisson maximum likelihood and calls
# analyse_schedule() (01b_helpers.R), which reports
#   - the G vs GM test, Poisson and dispersion-scaled (T/phi_hat, F reference);
#   - the GG vs GGM test with the exact joint-boundary cutoff at the fitted rho
#     (closed-form chi-bar-squared mixture), Poisson and scaled;
#   - the Gompertz slope under all four fits and the rate at the first age;
#   - the detection threshold kappa_min;
#   - lack of fit: Pearson dispersion of a spline fit (6, 8, 10 df), the spline
#     discrepancy with a nominal F p-value AND a parametric-bootstrap p-value
#     (the fits are not nested, so the F reference is only indicative), and the
#     lag-1 residual correlation across age.
# Run: MAKEHAM_BOOT=199 MAKEHAM_WORKERS=8 Rscript 07_real_data.R
# MAKEHAM_BOOT sets the bootstrap replicates for the lack-of-fit p-values
# (0 skips the bootstrap). On Windows the analyses run sequentially.

script_argument <- grep("^--file=", commandArgs(FALSE), value = TRUE)
project_dir <- if (length(script_argument)) dirname(normalizePath(sub("^--file=", "", script_argument[1]))) else getwd()
source(file.path(project_dir, "01_functions.R"))
source(file.path(project_dir, "01b_helpers.R"))
out <- file.path(project_dir, "results_real_data")
dir.create(out, showWarnings = FALSE)

download_hmd <- function(file = file.path(project_dir, "df_period.rds")) {
  user <- Sys.getenv("HMD_USERNAME"); pass <- Sys.getenv("HMD_PASSWORD")
  if (!nzchar(user) || !nzchar(pass)) stop("Set HMD_USERNAME and HMD_PASSWORD first.")
  codes <- c(Sweden = "SWE", France = "FRATNP", Denmark = "DNK",
             `England and Wales (Total Population)` = "GBRTENW", Italy = "ITA", Spain = "ESP")
  get_item <- function(item, value) do.call(rbind, lapply(names(codes), function(country) {
    x <- HMDHFDplus::readHMDweb(CNTRY = codes[[country]], item = item, username = user, password = pass)
    rbind(data.frame(Year = x$Year, Age = x$Age, CNTRY = codes[[country]], Country = country,
                     Sex = "Female", v = x$Female),
          data.frame(Year = x$Year, Age = x$Age, CNTRY = codes[[country]], Country = country,
                     Sex = "Male", v = x$Male)) |> setNames(c("Year", "Age", "CNTRY", "Country", "Sex", value))
  }))
  d <- merge(get_item("Exposures_1x1", "Ex"), get_item("Deaths_1x1", "Dx"))
  d$Mx <- d$Dx / d$Ex
  saveRDS(d, file)
}

# Use df_period.rds in this folder, or the copy already in ../../gm_pipeline/;
# otherwise download it (needs HMD_USERNAME and HMD_PASSWORD).
candidates <- c(file.path(project_dir, "df_period.rds"),
                file.path(project_dir, "..", "..", "gm_pipeline", "df_period.rds"))
data_file <- if (any(file.exists(candidates))) candidates[file.exists(candidates)][1] else {
  download_hmd(candidates[1]); candidates[1] }
hmd <- readRDS(data_file)
hmd <- hmd[is.finite(hmd$Ex) & is.finite(hmd$Dx) & hmd$Ex > 0, ]

alpha <- .05
boot_B <- as.integer(Sys.getenv("MAKEHAM_BOOT", "199"))
workers <- as.integer(Sys.getenv("MAKEHAM_WORKERS", max(1L, parallel::detectCores() - 2L)))
if (.Platform$OS.type == "windows") workers <- 1L
# HMD death counts are not always integers (they are split across Lexis
# triangles), so the Poisson kernel is used as a likelihood for real counts.
controls <- list(max_iterations = 1000L, score_tolerance = 1e-4,
                 boundary_tolerance = 1e-9, likelihood_tolerance = 1e-6,
                 zero_tolerance = 1e-7, allow_fractional = TRUE)
years <- c(1950, 1980, 2019)
windows <- list(c(30, 90), c(40, 90), c(50, 90), c(60, 90))

analyse <- function(country, sex, year, window, seed) {
  d <- hmd[hmd$Country == country & hmd$Sex == sex & hmd$Year == year &
             hmd$Age >= window[1] & hmd$Age <= window[2], ]
  d <- d[order(d$Age), ]
  if (nrow(d) != diff(window) + 1L) return(NULL)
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

grid <- expand.grid(Country = sort(unique(hmd$Country)), Sex = c("Female", "Male"),
                    Year = years, w = seq_along(windows), stringsAsFactors = FALSE)
run_one <- function(i) analyse(grid$Country[i], grid$Sex[i], grid$Year[i],
                               windows[[grid$w[i]]], seed = 20260 + i)
rows <- if (workers > 1) parallel::mclapply(seq_len(nrow(grid)), run_one, mc.cores = workers,
                                            mc.preschedule = FALSE) else lapply(seq_len(nrow(grid)), run_one)
bad <- vapply(rows, function(x) inherits(x, "try-error"), logical(1))
if (any(bad)) stop("Worker errors in rows: ", paste(which(bad), collapse = ", "))
res <- do.call(rbind, rows)
write.csv(res, file.path(out, "hmd_makeham_tests.csv"), row.names = FALSE)
saveRDS(res, file.path(out, "hmd_makeham_tests.rds"))
message("Saved ", nrow(res), " country-sex-year-window analyses; ",
        sum(!res$fits_ok, na.rm = TRUE), " with a fit flagged; bootstrap B = ", boot_B, ".")
