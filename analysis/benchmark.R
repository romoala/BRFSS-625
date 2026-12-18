# Like-for-like timing benchmark: survey package vs the project estimator.
# Both sides use the same data, model (M1), sample (61,056) and design; design
# objects are built once and excluded from the per-model timings. Times are
# medians of 3 runs (1 run for the slow survey margin route; replicate times
# are per replicate, averaged over 10). Run from the project root:
#   Rscript analysis/benchmark.R
# It reads the raw data like EDA.Rmd and writes analysis/results/benchmark.rds.
suppressPackageStartupMessages({library(haven); library(dplyr); library(tidyr); library(survey);
  library(here); library(knitr); library(forcats); library(splines)})
options(survey.lonely.psu = "adjust")
setwd(here())
chunk_code <- function(file, labels) {
  L <- readLines(file); st <- grep("^```\\{r", L); en <- grep("^```\\s*$", L)
  unlist(lapply(labels, function(lab) {
    s <- st[grepl(paste0("^```\\{r[ ,]*", lab, "[ ,}]"), L[st])]; stopifnot(length(s) == 1)
    e <- min(en[en > s]); L[(s + 1):(e - 1)] }))
}
eval(parse(text = chunk_code("analysis/EDA.Rmd", c("read","select","clean","sdoh-reason","sdoh-states","recode","svy-fast"))))
mc <- chunk_code("analysis/model.Rmd", c("sample","glm-fast"))
mc <- mc[!grepl("^kable\\(", mc) & !grepl("format.args|caption = ", mc)]
eval(parse(text = mc))
f_m1 <- as.formula(paste("fmd ~ lonely_m + support_m +", paste(covars, collapse = " + ")))
cat("rows", nrow(eda), "main sample", sum(cc_main), "\n")

tm <- function(expr, reps = 3) { e <- substitute(expr); pf <- parent.frame()
  t <- replicate(reps, { gc(); system.time(eval(e, pf))[["elapsed"]] }); median(t) }
res <- list()
# 1. design construction (done once per analysis)
res$design_survey <- tm(sd_full <- svydesign(ids = ~psu, strata = ~strata, weights = ~weight, nest = TRUE, data = eda))
res$design_fast   <- tm(des2 <- make_design(eda))
res$subset_survey <- tm(sd_cc <- subset(sd_full, cc_main))
# 2. one M1 Poisson fit with full covariance, designs prebuilt
res$fit_survey <- tm(ref <- svyglm(f_m1, design = sd_cc, family = quasipoisson()))
res$fit_fast   <- tm(mine <- svy_glm_fast(f_m1, des, cc_main, "poisson"))
stopifnot(max(abs(coef(ref) - mine$coef)) < 1e-10)
# 2b. decomposition of the project estimator
d <- des$data; ok <- mine$ok; dd <- d[ok, ]; w <- des$w[ok]; dd$.w <- w / mean(w)
res$fast_glm  <- tm(fit <- suppressWarnings(glm(f_m1, data = dd, weights = .w, family = quasipoisson())))
X <- model.matrix(fit)[, !is.na(coef(fit))]; b <- coef(fit)[!is.na(coef(fit))]; mu <- exp(drop(X %*% b))
res$fast_infl <- tm({ Ainv <- solve(crossprod(X, X * (w * mu))); Z <- matrix(0, nrow(d), ncol(X)); Z[ok, ] <- (X * (w * (fit$y - mu))) %*% Ainv })
res$fast_lincov <- tm(V1 <- lin_cov(Z, des))
# 2c. same influence matrix through survey's variance routine (domain rows only, as svyglm does)
Zd <- Z[cc_main, ]
res$svyrecvar <- tm(V2 <- svyrecvar(Zd, sd_cc$cluster, sd_cc$strata, sd_cc$fpc, postStrata = sd_cc$postStrata))
cat("lin_cov vs svyrecvar max rel diff:", max(abs(V1 - V2)) / max(abs(V1)), "\n")
# 3. standardized prevalences for loneliness (3 levels, 2 contrasts with SEs)
res$svyglm_influence <- tm(refI <- svyglm(f_m1, design = sd_cc, influence = TRUE, family = quasipoisson()), reps = 1)
dat_cc <- sd_cc$variables; w_cc <- weights(sd_cc); lv_l <- levels(eda$lonely_m)
ic <- chunk_code("analysis/model.Rmd", "glm-validate-margins")
i1 <- grep("^ind_contrasts <- function", ic); i2 <- grep("^lv_l <- levels", ic) - 1
eval(parse(text = ic[i1:i2]))
res$margins_survey <- tm(a <- ind_contrasts(refI, "lonely_m", lv_l), reps = 1)
res$margins_fast   <- tm(bm <- fast_contrasts(mine, "lonely_m", lv_l))
cat("margin SE rel diff:", max(abs(a$se_diff / bm$se_diff - 1)), "\n")
# 4. replicate refits (jackknife): per-replicate coefficient fit
set.seed(625); G <- 100
psu14 <- unique(data.frame(strata = eda$strata, psu = eda$psu)[eda$sdoh_state, ])
psu14 <- psu14[order(psu14$strata, runif(nrow(psu14))), ]; psu14$group <- (seq_len(nrow(psu14)) - 1) %% G + 1
dj <- eda[cc_main, ]; grp <- psu14$group[match(paste(dj$strata, dj$psu), paste(psu14$strata, psu14$psu))]
Xj <- model.matrix(f_m1, model.frame(f_m1, dj)); q <- qr(Xj); Xj <- Xj[, sort(q$pivot[seq_len(q$rank)])]
wj <- dj$weight; R <- 10
res$rep_glm_formula <- tm(for (r in 1:R) { dj$.w <- wj * ifelse(grp == r, 0, G/(G-1)); dj$.w <- dj$.w/mean(dj$.w)
  suppressWarnings(glm(f_m1, data = dj, weights = .w, family = quasipoisson())) }, reps = 1) / R
res$rep_glmfit_prebuilt <- tm(for (r in 1:R) { ww <- wj * ifelse(grp == r, 0, G/(G-1))
  glm.fit(Xj, dj$fmd, weights = ww/mean(ww), family = quasipoisson()) }, reps = 1) / R
rw <- sapply(1:R, function(r) ifelse(grp == r, 0, G/(G-1)))
rd <- svrepdesign(data = dj, weights = ~weight, repweights = rw, type = "JK1", scale = (G-1)/G, combined.weights = FALSE)
res$rep_svyglm_svrep <- tm(svyglm(f_m1, design = rd, family = quasipoisson()), reps = 1) / R
print(round(unlist(res), 3))
res$session <- c(R = R.version.string, survey = as.character(packageVersion("survey")),
                 cpu = system("sysctl -n machdep.cpu.brand_string", intern = TRUE))
saveRDS(res, here("analysis", "results", "benchmark.rds"))
print(res$session)
