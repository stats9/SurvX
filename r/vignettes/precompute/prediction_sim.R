## Simulation study of the vignette "prediction": the Brier score of a Cox model at t = 3 measured on the data used
## for fitting (apparent), by 5-fold cross-validation, and on 20000 new subjects (the value aimed at).
## Run from the directory r/vignettes:   Rscript precompute/prediction_sim.R
## 300 replicates per mechanism; the summary read by the vignette is precomputed/prediction_sim.csv.
library(SurvX)

one <- function(n, noise, r) {
  p <- 2L + noise
  draw <- function(m, seed) {
    cov <- stats::setNames(rep(list(sim_normal()), p), paste0("x", seq_len(p)))
    as.data.frame(sim_surv(m, causes = list(baseline = "weibull", rate = 0.2, shape = 1.2, formula = ~ x1 + x2,
                                            coef = c(0.7, 0.5)),
                           covariates = cov, censoring = cens_uniform(2, 10), seed = seed, rng = "core", truth = FALSE))
  }
  d <- draw(n, r)
  new <- draw(20000, 100000 + r)
  f <- stats::as.formula(paste("Event(time, status) ~", paste0("x", seq_len(p), collapse = " + ")))
  fit <- cox(f, d)
  brier <- function(data) {
    risk <- 1 - predict(fit, data, times = 3, type = "survival")[, 1L]
    brier_score(data$time, data$status, risk, t = 3)[["brier"]]
  }
  cv <- compare_models(f, d, models = list(model = function(formula, data) cox(formula, data)), times = 3,
                       folds = 5, seed = r, rng = "core")
  c(apparent = brier(d), "cross-validated" = as.data.frame(cv)$brier_cv[1L], "new subjects" = brier(new))
}

settings <- list("n = 1000, no noise variables" = c(1000, 0), "n = 200, no noise variables" = c(200, 0),
                 "n = 200, 10 noise variables" = c(200, 10), "n = 200, 20 noise variables" = c(200, 20))
res <- do.call(rbind, lapply(names(settings), function(k) {
  s <- settings[[k]]
  m <- vapply(seq_len(300), function(r) one(s[1L], s[2L], r), numeric(3))
  data.frame(setting = k, measure = rownames(m), mean = rowMeans(m), row.names = NULL)
}))
print(res, digits = 4, row.names = FALSE)
utils::write.csv(res, "precomputed/prediction_sim.csv", row.names = FALSE)
utils::sessionInfo()
