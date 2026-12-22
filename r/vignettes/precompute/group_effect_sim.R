## Simulation study of the vignette "group-effect": size and power of four comparisons of two randomised arms
## when the treatment effect is absent, constant, delayed or confined to early times.
## Run from the directory r/vignettes:   Rscript precompute/group_effect_sim.R
## Replicates are kept in precompute/group_effect_sim.rds (not part of the package) and a later run continues
## from it; the summary read by the vignette is precomputed/group_effect_sim.csv.
library(SurvX)

trial <- function(coef, step = NULL) {
  cause <- list(baseline = "weibull", rate = 0.25, shape = 1.1, formula = ~ trt, coef = coef)
  if (!is.null(step)) cause$tt <- list(formula = ~ trt, g = "step", cuts = 1.5, coef = step)
  list(n = 400, covariates = list(trt = sim_binary(0.5)), causes = cause, censoring = cens_uniform(3, 6))
}
scenarios <- list("no effect"             = trial(0),
                  "constant hazard ratio" = trial(-0.35),
                  "delayed effect"        = trial(0, step = -0.6),
                  "early effect only"     = trial(-0.6, step = 0.6))

rmst_difference <- function(d) {
  r <- SurvX::rmtl_test(SurvX::Event(time, status) ~ trt, d, tau = 4)
  data.frame(term = "trt", estimate = r$difference, p = r$p.value)
}
methods <- list(
  "log-rank"            = list(fit = "logrank_test", group = "trt"),
  "Peto-Peto (rho = 1)" = list(fit = "logrank_test", group = "trt", rho = 1),
  "RMST difference, 4"  = rmst_difference)

res <- sim_study(scenarios, methods, nrep = 2000, targets = "test", seed = 2026, rng = "core", workers = 2,
                 file = "precompute/group_effect_sim.rds", progress = TRUE)
s <- summary(res)
print(s[, c("scenario", "method", "term", "nsim", "rejection", "rejection_mcse", "failures")], digits = 3)
utils::write.csv(s[, c("scenario", "method", "term", "nsim", "rejection", "rejection_mcse", "failures")],
                 "precomputed/group_effect_sim.csv", row.names = FALSE)
utils::sessionInfo()
