## Simulation study of the vignette "adjusted-effect": error of four estimates of the difference in the risk of
## the event by time 3 between a treated and an untreated population, when treatment depends on two
## covariates x and z. Run from the directory r/vignettes:   Rscript precompute/adjusted_effect_sim.R
## Replicates are kept in precompute/adjusted_effect_sim.rds (not part of the package) and a later run
## continues from it; the summary read by the vignette is precomputed/adjusted_effect_sim.csv.
library(SurvX)

mechanism <- function(outcome, outcome_coef, assign, assign_coef) list(
  n = 500,
  covariates = list(x = sim_normal(), z = sim_normal(), trt = sim_binary(0.45, assign, assign_coef)),
  causes = list(baseline = "weibull", rate = 0.2, shape = 1.2, formula = outcome, coef = outcome_coef),
  censoring = cens_uniform(2, 10))
scenarios <- list(
  "both models right"       = mechanism(~ trt + x + z, c(-0.5, 0.6, 0.4), ~ x + z, c(1, 0.6)),
  "outcome model wrong"     = mechanism(~ trt + x + z + I(x^2), c(-0.5, 0.6, 0.4, 0.5), ~ x + z, c(1, 0.6)),
  "treatment model wrong"   = mechanism(~ trt + x + z, c(-0.5, 0.6, 0.4), ~ x + z + I(x^2), c(0.6, 0.4, 0.9)),
  ## u is a confounder that the analyst does not have (z is then unrelated to treatment and outcome)
  "unmeasured confounder"   = mechanism(~ trt + x + u, c(-0.5, 0.6, 0.8), ~ x + u, c(0.5, 1.2)))
scenarios[["unmeasured confounder"]]$covariates <- list(x = sim_normal(), z = sim_normal(), u = sim_normal(),
                                                        trt = sim_binary(0.45, ~ x + u, c(0.5, 1.2)))

## true difference: the covariates of a large population, everybody untreated or everybody treated, no censoring.
truth <- lapply(stats::setNames(names(scenarios), names(scenarios)), function(k) {
  m <- scenarios[[k]]
  pop <- as.data.frame(sim_surv(n = 4e5, causes = m$causes, covariates = m$covariates, seed = 1, rng = "core", truth = FALSE))
  risk <- vapply(0:1, function(a) {
    pop$trt <- a
    y <- as.data.frame(sim_surv(causes = m$causes, data = pop[, setdiff(names(pop), c("time", "status"))], seed = 2, rng = "core", truth = FALSE))
    mean(y$time <= 3)
  }, numeric(1))
  stats::setNames(rep(risk[2L] - risk[1L], 4L), c("crude", "g-formula", "IPW", "AIPTW"))
})

## the analyst's models are linear in x and z
methods <- list(
  "crude" = function(d) {
    s <- summary(km(Event(time, status) ~ trt, d), times = 3)@tables
    data.frame(term = "crude", estimate = s[[1]]$surv - s[[2]]$surv)
  },
  "adjusted_risk" = function(d) {
    d$trt <- factor(d$trt)
    a <- adjusted_risk(cox(Event(time, status) ~ trt + x + z, d), d, "trt", times = 3, method = "all", B = 0,
                       ps_formula = trt ~ x + z)
    u <- as.data.frame(a)
    one <- function(m) u$risk[u$method == m & u$level == "1"] - u$risk[u$method == m & u$level == "0"]
    data.frame(term = c("g-formula", "IPW", "AIPTW"), estimate = c(one("gformula"), one("ipw"), one("aiptw")))
  })

res <- sim_study(scenarios, methods, nrep = 500, truth = truth, seed = 2026, rng = "core", workers = 2,
                 file = "precompute/adjusted_effect_sim.rds", progress = TRUE)
s <- summary(res)
s <- s[, c("scenario", "method", "term", "nsim", "bias", "bias_mcse", "rmse", "failures")]
print(s, digits = 3)
print(vapply(truth, function(v) v[1L], numeric(1)))
utils::write.csv(s, "precomputed/adjusted_effect_sim.csv", row.names = FALSE)
utils::sessionInfo()
