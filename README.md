# Likelihood ratio testing for the Makeham term in mortality models with gamma frailty

Silvio C. Patricio, Interdisciplinary Center on Population Dynamics, University of Southern Denmark

R code that reproduces the simulations, tables and figures of the manuscript, and its application to Human Mortality Database (HMD) period data. Release v2.0 matches the version submitted to *Lifetime Data Analysis*; earlier commits correspond to the earlier version posted on arXiv ([arXiv:2610.03685](https://arxiv.org/abs/2610.03685)). The folder `results/` holds the saved main simulation read by scripts 03, 04 and 09.

## Files

| File | What it does | Manuscript |
|---|---|---|
| `01_functions.R` | Mortality rates, Poisson likelihood fitting (G, GM, GG, GGM), information calculations, the joint-boundary statistic and checkpoint helpers. Sourced by every other script. | all |
| `01b_helpers.R` | Additions for the revision: the exact chi-bar-squared mixture for the joint boundary (weights, tail, cutoffs), the Gaussian-limit size with a local frailty variance, and `analyse_schedule()`, which runs every test and lack-of-fit diagnostic for one observed schedule. Sourced by 05–09 and 11–14. Kept separate so the checksum of `01_functions.R` that guards the saved main simulation does not change. | Sec. 2.5, 4, App. D |
| `02_run_simulations.R` | Main simulation: calibration, local power and the joint boundary for the baseline design. Parallel, with checkpoints. | Sec. 3.1–3.3 |
| `03_make_tables.R` | Table 1 and supporting summaries from `results/`. | Table 1 |
| `04_make_figures.R` | Figures 1 and 2 from `results/`. | Figs. 1–2 |
| `05_extended_simulations.R` | Six further designs (schedules, age windows, exposure patterns): calibration with the true and the plug-in joint-boundary cutoff, power at the detection threshold, power at fixed Makeham terms, overdispersed counts (with frailty fixed and with frailty estimated), a frailty variance near zero (three cutoff rules), and the starting-age experiment W (windows 30–90 to 60–90, true Makeham terms 0 to 1e-3: detection, slope bias and RMSE when the term is dropped, kept or chosen by the test). Also computes the plug-in cutoff for the main run's null samples, so the baseline design comes from one run everywhere. | Sec. 3.4, App. E |
| `06_information_tables.R` | Closed-form information, detection thresholds, score correlation and exact joint-boundary cutoffs across schedules and age windows; the age-span criterion; a numerical check that zero frailty is least favourable in every window; detection thresholds for the joint test with frailty estimated. No Monte Carlo of death counts. | Table 2, App. E.1 |
| `07_real_data.R` | HMD application: 6 countries × 2 sexes × 3 years × 4 age windows, with exact joint-boundary cutoffs, slopes under all four fits and lack-of-fit diagnostics (spline comparison with bootstrap p-values, residual autocorrelation). | Sec. 4 |
| `08_real_data_outputs.R` | Table 3, the slope table, the starting-age table and Figure 3 from `results_real_data/`. | Tables 3–4, Fig. 3 |
| `09_extended_outputs.R` | Appendix tables and figure and the starting-age simulation tables from `results_extended/`, plus Monte Carlo errors and other significance levels for Table 1. | App. E |
| `11_variance_functions.R` | Information, score correlation, joint cutoff and detection threshold under other count models (binomial, negative binomial, Bell); writes `results_extended/table_variance_functions.tex`. | Supp. S5 |
| `12_upper_age_check.R` | Upper-age check: refits the HMD schedules on 30-100 and 60-100 and pairs them with 30-90 and 60-90 (zero frailty, scaled joint test, lack of fit); writes `results_real_data/table_upper_age.tex`. Run after `07_real_data.R`. | Supp. |
| `13_review_numbers.R` | Numbers quoted in the text, from saved outputs only: overlaps of the fit check, joint-test rejection and the death rate at age 30 in the HMD analyses, slope changes, the large-drift threshold of the joint test, failed fits, and the slope RMSE of all four fits in the starting-age experiment; writes `results_real_data/review_numbers.txt`. Run after 05 and 07. | Secs. 3–4, Table S7 |
| `14_overdispersion_grid.R` | Overdispersed counts over a wider grid (dispersion 1, 2, 4 and 8; three age windows; two exposures; frailty variance zero or small): the scaled joint rule against 2.71; writes `results_extended/overdispersion_grid.csv`. | Table S6 |

Base R and the bundled `parallel` package do the calculations. Figures need `ggplot2` (3.4.0 or later). The HMD download needs `HMDHFDplus`.

## Run

Set the working directory to this folder, then:

```sh
MAKEHAM_MODE=full MAKEHAM_WORKERS=8 Rscript 02_run_simulations.R   # main simulation
Rscript 03_make_tables.R
Rscript 04_make_figures.R
MAKEHAM_B=10000 MAKEHAM_WORKERS=8 Rscript 05_extended_simulations.R
Rscript 06_information_tables.R
MAKEHAM_BOOT=199 MAKEHAM_WORKERS=8 Rscript 07_real_data.R   # needs df_period.rds or HMD credentials
Rscript 08_real_data_outputs.R
Rscript 09_extended_outputs.R
Rscript 11_variance_functions.R
MAKEHAM_BOOT=199 MAKEHAM_WORKERS=8 Rscript 12_upper_age_check.R
Rscript 13_review_numbers.R
MAKEHAM_B=2000 MAKEHAM_WORKERS=8 Rscript 14_overdispersion_grid.R
```

`MAKEHAM_MODE=smoke` or `pilot` runs a short check of the main simulation (20 or 200 samples per scenario). `MAKEHAM_B` sets the samples per cell for the extended simulations. Both simulation scripts resume from saved checkpoints after an interruption.

## Data

All death counts in Sections 3 and the appendix are simulated. The application uses HMD period deaths and exposures (`Deaths_1x1`, `Exposures_1x1`). HMD terms of use do not allow redistribution, so the data are not included. Register at <https://www.mortality.org>, then set your credentials as environment variables, never in a script:

```sh
export HMD_USERNAME="you@example.com"
export HMD_PASSWORD="..."
Rscript 07_real_data.R   # downloads and saves df_period.rds on first run
```

## Designs

The main design (Sections 3.1–3.3): ages 30–90; Gompertz lambda = 2e-5, beta = 0.10; exposures proportional to Gompertz survivorship; total exposure n = 10^4 to 10^7; 10,000 samples per scenario; 100,000 Gaussian draws for the joint-boundary limit.

The extended designs (`05_extended_simulations.R`) change one feature at a time: higher level and flatter slope (1e-4, 0.08); lower level and steeper slope (5e-6, 0.12); ages 50–90; ages 30–100; flat exposures; exposures declining 3% per year of age. Fixed Makeham terms are 5e-5, 1e-4 and 2e-4; overdispersed counts are gamma–Poisson with dispersion 1.5, 2 and 4.

## Notes on the methods

- The optimizer minimizes half the Poisson deviance, which gives the same likelihood-ratio statistic as the Poisson log-likelihood. Zero Makeham and zero frailty are attainable.
- The joint-boundary test compares **GG with GGM**, estimating frailty under both hypotheses.
- The joint-boundary cutoff evaluates the information matrix at the fitted Gompertz schedule and takes the exact quantile of the chi-bar-squared mixture at the fitted score correlation (Appendix D). `05_extended_simulations.R` also keeps the earlier simulated plug-in cutoff for comparison.
- `MAKEHAM_BOOT` sets the parametric-bootstrap replicates for the lack-of-fit p-values in 07 and 12 (0 skips them). The two spline fits are not nested in the parametric fits, so the nominal F p-value is reported only for reference.
- HMD death counts are not always integers; `07_real_data.R` sets `allow_fractional = TRUE` and uses the Poisson kernel as a quasi-likelihood.
- Failed fits are recorded as `NA`, never as non-rejections. Summaries report Monte Carlo standard errors and failure counts.
