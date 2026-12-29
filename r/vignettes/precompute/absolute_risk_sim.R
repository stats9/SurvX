## Simulation study of the vignette "absolute-risk": error of three estimates of the cumulative incidence of
## cause 1 at x = 1: Fine-Gray, cause-specific Cox, and one minus Kaplan-Meier with competing events censored.
## Run from the directory r/vignettes:   Rscript precompute/absolute_risk_sim.R
## Replicates are kept in precompute/absolute_risk_sim.rds (not part of the package) and a later run continues
## from it; the summary read by the vignette is precomputed/absolute_risk_sim.csv.
library(SurvX)

times <- c(1, 3, 5)
design <- function(causes) list(n = 400, causes = causes, covariates = list(x = sim_binary(0.5)),
                                censoring = cens_uniform(2, 8), times = times, truth_at = data.frame(x = 1))
competing <- list(baseline = "weibull", rate = 0.15, shape = 1, formula = ~ x, coef = 0.8)
subdist <- function(tt = NULL) {
  one <- list(scale = "subdistribution", baseline = "weibull", rate = 0.3, shape = 1.2, plateau = 0.45,
              formula = ~ x, coef = 0.5)
  if (!is.null(tt)) one$tt <- list(formula = ~ x, g = "step", cuts = 1.5, coef = tt)
  design(list(one, competing))
}
scenarios <- list(
  "proportional subdistribution hazards" = subdist(),
  "proportional cause-specific hazards"  = design(list(
    list(baseline = "weibull", rate = 0.2, shape = 1.2, formula = ~ x, coef = 0.5),
    list(baseline = "weibull", rate = 0.15, shape = 1, formula = ~ x, coef = 0.8))),
  "effect that fades (neither holds)"    = subdist(tt = -1.0))

## value of every method at times 1, 3, 5 for x = 1 (the functions use no objects of the workspace, which the
## parallel workers do not have)
methods <- list(
  "Fine-Gray (fg)" = function(d) {
    fit <- fg(Event(time, status) ~ x, d, cause = 1)
    data.frame(term = paste("t =", c(1, 3, 5)),
               estimate = as.numeric(predict(fit, data.frame(x = 1), times = c(1, 3, 5))))
  },
  "cause-specific Cox (csc)" = function(d) {
    fit <- csc(Event(time, status) ~ x, d)
    data.frame(term = paste("t =", c(1, 3, 5)),
               estimate = as.numeric(predict(fit, data.frame(x = 1), times = c(1, 3, 5), cause = 1)))
  },
  "1 - Kaplan-Meier" = function(d) {
    k <- km(Event(time, status == 1) ~ 1, d[d$x == 1, ])
    data.frame(term = paste("t =", c(1, 3, 5)), estimate = 1 - summary(k, times = c(1, 3, 5))@tables[[1]]$surv)
  })
truth <- function(sim) stats::setNames(sim@truth$cif[1L, , 1L], paste("t =", c(1, 3, 5)))

res <- sim_study(scenarios, methods, nrep = 1000, truth = truth, seed = 2026, rng = "core", workers = 2,
                 file = "precompute/absolute_risk_sim.rds", progress = TRUE)
s <- summary(res)
s <- s[, c("scenario", "method", "term", "nsim", "bias", "bias_mcse", "rmse", "failures")]
print(s, digits = 3)
utils::write.csv(s, "precomputed/absolute_risk_sim.csv", row.names = FALSE)
utils::sessionInfo()
