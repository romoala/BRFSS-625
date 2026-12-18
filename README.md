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

The full file has 356,158 respondents. The two exposure items come from the optional Social Determinants of Health module, so the analysis is restricted to the 14 jurisdictions in which every questionnaire version asked the module (61,056 adults in the main model).

## Repository structure

```
BRFSS-625/
├── README.Rmd / README.md   # this file (edit README.Rmd, then knit)
├── BRFSS-625.Rproj
├── data/                    # not tracked: put LLCP2025.XPT here
├── analysis/
│   ├── EDA.Rmd              # data cleaning, missing data, weighted EDA
│   ├── EDA.pdf
│   ├── model.Rmd            # design-based regression models and sensitivity analyses
│   ├── model.pdf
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

Approximate run time on a laptop: about 15 minutes for the EDA and about an hour for the models (mostly the jackknife and multiple imputation). Knitr caching makes later runs faster.

### Software

- R (tested with R 4.5) and a LaTeX distribution for PDF output (for example `tinytex::install_tinytex()`).
- R packages:

``` r
install.packages(c("haven", "dplyr", "tidyr", "ggplot2", "survey", "here",
                   "knitr", "rmarkdown", "tableone", "forcats", "splines",
                   "mice", "kableExtra"))
```

- **Windows note:** the multiple-imputation chunk (`mi-impute`) in `model.Rmd` uses `parallel::mclapply()` with `mc.cores > 1`, which is not supported on Windows. On Windows, set `mc.cores = 1` in that chunk (slower, same results).

## Computational approach and validation

Subgroup estimates must be computed as domains of the full survey design (356,158 records, about 2,000 strata), and the project needs hundreds of model fits (interactions, sensitivity analyses, 10 imputations, 100 jackknife replicates). With `survey::svyglm()` each fit on the full design is slow, so we wrote our own design-based estimator in R: weighted `glm.fit()` for the point estimates and a Taylor-linearization variance computed with vectorized `rowsum()` over PSUs and strata.

Details of the validation, which the report summarizes in one or two sentences (`analysis/model.Rmd`, Section 2; `report/full_report.pdf`, Appendix A):

- coefficients and full covariance matrices compared with `survey::svyglm()`: standard errors agree to about 1e-5 in relative terms;
- standardized prevalences, their differences and ratios compared with an independent computation from `svyglm()` influence functions and `survey::svyrecvar()`;
- linearized standard errors compared with a delete-a-group jackknife (100 groups);
- in one illustrative run, the standard `survey` workflow took about 11 seconds per model and our code under 1 second.
