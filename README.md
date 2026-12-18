# Loneliness, Emotional Support and Frequent Mental Distress (BRFSS 2025)

We use the 2025 Behavioral Risk Factor Surveillance System (BRFSS) to study how loneliness and receipt of needed emotional support relate to frequent mental distress (FMD: 14 or more mentally unhealthy days in the past 30 days) among U.S. adults. The research question, methods, results, limitations, contributions and use of generative AI are described in the final report, `report/final_report.pdf`. A longer version with additional analyses is `report/full_report.pdf`.

This README explains how to obtain the data and reproduce the analysis.

## Data

The data are public but are not stored in this repository (the file is large; `data/`, `*.XPT` and `*.rds` are in `.gitignore`). Put the following files in `data/` in the project root:

1. **BRFSS 2025 data** (needed by every step): download <https://www.cdc.gov/brfss/annual_data/2025/files/LLCP2025XPT.zip>, unzip it and save the file as `data/LLCP2025.XPT`. The file inside the zip sometimes ends with a trailing space; rename it if so.
2. **CDC documentation** (needed only by `analysis/validation.Rmd`, which checks the data against it), from the 2025 data page <https://www.cdc.gov/brfss/annual_data/annual_2025.html>:
   - codebook: unzip <https://www.cdc.gov/brfss/annual_data/2025/zip/codebook25_llcp-v2-508.zip> to get `codebook25_llcp-v2-508.html`;
   - `Overview_2025-508.pdf`: <https://www.cdc.gov/brfss/annual_data/2025/pdf/Overview_2025-508.pdf>;
   - `Complex-Sampling-Weights-and-Preparing-Module-Data-for-Analysis-2025-508.pdf`: <https://www.cdc.gov/brfss/annual_data/2025/pdf/Complex-Sampling-Weights-and-Preparing-Module-Data-for-Analysis-2025-508.pdf>;
   - the modules-by-state page <https://www.cdc.gov/brfss/questionnaires/modules/state2025.htm>, saved from the browser as `CDC - BRFSS - Questionnaires 2025 Modules by State by Data Set & Weight.pdf`.

The full file has 356,158 respondents. The two exposure items come from the optional Social Determinants of Health module, so the analysis is restricted to the 14 jurisdictions in which every questionnaire version asked the module (61,056 adults in the main model).

## Repository structure

```
BRFSS-625/
├── README.md
├── BRFSS-625.Rproj
├── data/                    # not tracked: put the data and documentation here
├── analysis/
│   ├── EDA.Rmd / .pdf       # data cleaning, missing data, weighted EDA
│   ├── model.Rmd / .pdf     # design-based regression models and sensitivity analyses
│   ├── benchmark.R          # timing: survey package vs our estimator (report Table 1)
│   ├── validation.Rmd / .pdf  # data, sample and estimator checks (report Table 2)
│   └── results/             # not tracked: .rds results written by the steps below
└── report/
    ├── final_report.Rmd / .pdf  # five-page final report
    ├── full_report.Rmd / .pdf   # full-length report with additional analyses
    └── proposal.pdf
```

## How to reproduce

Open `BRFSS-625.Rproj` in RStudio (file paths use `here()`), then run in this order:

1. **`analysis/EDA.Rmd`** (knit): reads the data, recodes the BRFSS special codes (7/9, 77/99, 88), studies why the module items are missing, and estimates survey-weighted FMD prevalence.
2. **`analysis/model.Rmd`** (knit): re-runs the EDA data steps (it reads the code chunks of `EDA.Rmd`), fits all models and writes `analysis/results/model_results.rds`.
3. **`analysis/benchmark.R`**: run `Rscript analysis/benchmark.R` from the project root. Writes `analysis/results/benchmark.rds`.
4. **`analysis/validation.Rmd`** (knit): reads the results of step 2 and writes `analysis/results/validation_results.rds`.
5. **`report/final_report.Rmd`** and **`report/full_report.Rmd`** (knit): read the saved results and build the reports. They do no model fitting.

Approximate run time on a laptop: about 15 minutes for the EDA and about an hour for the models (mostly the jackknife and multiple imputation). Knitr caching makes later runs faster.

### Software

- R (tested with R 4.5) and a LaTeX distribution for PDF output (for example `tinytex::install_tinytex()`).
- R packages:

``` r
install.packages(c("haven", "dplyr", "tidyr", "ggplot2", "survey", "here",
                   "knitr", "rmarkdown", "tableone", "forcats", "mice",
                   "mitools", "kableExtra", "MASS", "digest", "callr",
                   "pdftools", "xml2", "scales", "patchwork", "gridExtra"))
```

- **Windows note:** the multiple-imputation chunk (`mi-impute`) in `model.Rmd` uses `parallel::mclapply()` with `mc.cores > 1`, which is not supported on Windows. On Windows, set `mc.cores = 1` in that chunk (slower, same results).

## Computational approach

Subgroup estimates must be computed as domains of the full survey design (356,158 records, 2,090 strata), and the analysis needs many repeated variance calculations (two links per model, margins within subgroups, 10 imputations, jackknife refits). We wrote our own design-based estimator in R: weighted `glm.fit()` for the point estimates and a Taylor-linearization variance computed with vectorized `rowsum()` over PSUs and strata, with analytic gradients for standardized prevalences.

- **Speed** (`analysis/benchmark.R`): one model fit with its full covariance matrix took 0.70 s with our code vs 8.58 s with `survey::svyglm()`; standardized prevalences with standard errors took 0.18 s vs 24.80 s. For jackknife replicate refits the `survey` route was faster.
- **Correctness** (`analysis/validation.Rmd`, 39 checks): coefficients and covariance matrices match `survey::svyglm()`, margins and their standard errors match an independent computation with `svyrecvar()`, and a delete-a-group jackknife gives standard errors 0.96–1.09 times the linearized ones.
