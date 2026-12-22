## Simulation study of the vignette "simulation-studies": bias, coverage and power of the log hazard ratio of the
## Cox model, with and without the covariate, and of an exponential model. Run from the directory r/vignettes:
##   Rscript precompute/method_eval_sim.R
## 1000 replicates per scenario; replicates are kept in precompute/method_eval_sim.rds (not part of the package) and
## the summary read by the vignette is precomputed/method_eval_sim.csv.
library(SurvX)

sc <- expand_scenarios(n = c(100, 400), shape = c(1, 2),
                       build = function(n, shape) list(
                         n = n, covariates = list(trt = sim_binary(0.5), x = sim_normal()),
                         causes = list(baseline = "weibull", rate = 0.15, shape = shape, formula = ~ trt + x,
                                       coef = c(-0.5, 0.8)),
                         censoring = cens_uniform(2, 8)))
methods <- list(
  "Cox, adjusted for x" = list(fit = "cox", formula = Event(time, status) ~ trt + x),
  "Cox, without x" = list(fit = "cox", formula = Event(time, status) ~ trt),
  "exponential model" = list(fit = "parsurv", formula = Event(time, status) ~ trt + x, baseline = "exponential"))

res <- sim_study(sc, methods, nrep = 1000, seed = 2026, rng = "core", workers = 2,
                 truth = lapply(sc, function(s) c(trt = -0.5)), file = "precompute/method_eval_sim.rds")
s <- summary(res)
s <- s[s$term == "trt", ]
keep <- intersect(c("scenario", "method", "nsim", "bias", "bias_mcse", "emp_se", "mod_se", "coverage", "rejection",
                    "failures"), names(s))
s <- s[, keep]
print(s, digits = 3, row.names = FALSE)
utils::write.csv(s, "precomputed/method_eval_sim.csv", row.names = FALSE)
utils::sessionInfo()
