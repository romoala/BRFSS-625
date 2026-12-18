# Loneliness, Emotional Support and Frequent Mental Distress (BRFSS 2025)

BIOSTAT 625 final project. Juanran Zhang and Yunfei Shi.

We use the 2025 Behavioral Risk Factor Surveillance System (BRFSS) to study how loneliness and receipt of needed emotional support relate to frequent mental distress (FMD: 14 or more mentally unhealthy days in the past 30 days) among U.S. adults. The research question, methods, results and limitations are described in the final report (submitted on Canvas); a longer version with all additional analyses is `report/full_report.pdf`.

This README explains how to obtain the data and reproduce the analysis.

## Data

The data are public but are **not stored in this repository** (the file is large; `data/`, `*.XPT` and `*.rds` are in `.gitignore`).

1. Download the 2025 BRFSS SAS Transport file from the CDC:
   <https://www.cdc.gov/brfss/annual_data/2025/files/LLCP2025XPT.zip>
   (data page: <https://www.cdc.gov/brfss/annual_data/annual_2025.html>)
2. Unzip it and save the file as `data/LLCP2025.XPT` in the project root. The file inside the zip sometimes ends with a trailing space; rename it if so.
3. Optional: the codebook is at <https://www.cdc.gov/brfss/annual_data/2025/zip/codebook25_llcp-v2-508.zip>.

The full file has 356,158 respondents. The two exposure items come from the optional Social Determinants of Health module, so the analysis is restricted to the 14 jurisdictions in which every questionnaire used in the state (the single questionnaire and each split version) collected module responses (61,056 adults in the main model).

## Repository structure

```
BRFSS-625/
├── README.md                # this file
├── BRFSS-625.Rproj
├── data/                    # not tracked: put LLCP2025.XPT here
├── analysis/
│   ├── EDA.Rmd              # data cleaning, missing data, weighted EDA
│   ├── EDA.pdf
│   ├── model.Rmd            # design-based regression models and sensitivity analyses
│   ├── model.pdf
│   ├── benchmark.R          # like-for-like timing: survey package vs our estimator
│   ├── validation.Rmd       # data, sample, design and estimator validation
│   ├── validation.pdf
│   └── results/             # not tracked: model_results.rds, written by model.Rmd
└── report/
    ├── full_report.Rmd      # full-length report with all additional analyses
    ├── full_report.pdf
    └── proposal.pdf
```

## How to reproduce

Open `BRFSS-625.Rproj` in RStudio (paths use `here()`, so the project root must be the working directory). Then knit in this order:

1. **`analysis/EDA.Rmd`**: reads the data, recodes BRFSS special codes (7/9, 77/99, 88), studies why the module items are missing, and estimates survey-weighted FMD prevalence.
2. **`analysis/model.Rmd`**: re-runs the EDA data steps (it reads the code chunks of `EDA.Rmd`, so both files must be present), fits all models and saves the results to `analysis/results/model_results.rds`.
3. **`report/full_report.Rmd`**: reads `model_results.rds` and builds the report. It does no model fitting.
4. Optional: **`analysis/benchmark.R`** (run with `Rscript analysis/benchmark.R`) writes the timing results, and **`analysis/validation.Rmd`** re-checks the data, the sample, the design and the estimator; both need `model.Rmd` to have been run first.

Approximate run time: about 15 minutes for the EDA; a clean run of `model.Rmd` without knitr caches took about 21 minutes on an Apple M3 Pro (mostly the jackknife, multiple imputation and the AUC replicates). Knitr caching makes later runs faster.

### Software

- R (tested with R 4.5) and a LaTeX distribution for PDF output (for example `tinytex::install_tinytex()`).
- R packages:

``` r
install.packages(c("haven", "dplyr", "tidyr", "ggplot2", "survey", "here",
                   "knitr", "rmarkdown", "tableone", "forcats", "mice", "mitools",
                   "kableExtra", "patchwork", "digest", "callr", "xml2", "pdftools"))
# splines is part of base R
```

- **Windows note:** the multiple-imputation chunk (`mi-impute`) in `model.Rmd` uses `parallel::mclapply()` with `mc.cores > 1`, which is not supported on Windows. On Windows, set `mc.cores = 1` in that chunk (slower, same results).

## Computational approach and validation

Subgroup estimates must be computed as domains of the full survey design (356,158 records, about 2,000 strata), and the project needs hundreds of model fits (interactions, sensitivity analyses, 10 imputations, 100 jackknife replicates). With `survey::svyglm()` the design-based variance step dominates the cost of each fit, so we wrote our own design-based estimator in R: weighted `glm()` for the point estimates and a Taylor-linearization variance computed with vectorized `rowsum()` over PSUs and strata, with analytic gradients for the standardized prevalences.

Details of the validation, which the report summarizes in one or two sentences (`analysis/model.Rmd`, Section 2; `report/full_report.pdf`, Appendix A; `analysis/validation.pdf`):

- coefficients and full covariance matrices compared with `survey::svyglm()`: standard errors agree to about 1e-5 in relative terms;
- standardized prevalences, their differences and ratios compared with an independent computation from `svyglm()` influence functions and `survey::svyrecvar()`;
- linearized standard errors compared with a delete-a-group jackknife (100 groups);
- `analysis/validation.pdf` extends these checks to every model and contrast in the report, checks every variable against the official codebook, re-derives the sample, tests the code on synthetic designs and confirms that a clean re-run reproduces all results;
- like-for-like timing (`analysis/benchmark.R`, design objects built once on both sides): one model fit with full covariance took 8.6 s with `svyglm()` and 0.70 s with our code, most of the difference being the variance step (7.8 s vs 0.16 s).
