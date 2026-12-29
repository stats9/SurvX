## Simulation study of the vignette "directcif": three data-generating mechanisms with known cumulative
## incidence, one that satisfies the direct parametric model and two that do not.
## Run from the directory r/vignettes:   Rscript precompute/directcif_sim.R
## The replicates are kept in precompute/directcif_sim.rds (not part of the package); a later run continues from
## it. The summary read by the vignette is written to precomputed/directcif_sim.csv.
## sim_study(): performance measures of Morris, White and Crowther (2019).
library(SurvX)

times <- c(1, 3, 6, 12)                 # censoring ends at 8: 12 is an extrapolation
at <- data.frame(x = c(0, 1))
design <- function(causes) list(n = 400, causes = causes, covariates = list(x = sim_binary(0.5)),
                                censoring = cens_uniform(1, 8), times = times, truth_at = at)

scenarios <- list(
  ## the joint direct model with Gompertz baselines holds
  "direct model holds" = design(list(
    list(scale = "cif", baseline = "gompertz", rho = -0.3, tau = 0.12, formula = ~ x, coef = 0.6),
    list(scale = "cif", baseline = "gompertz", rho = -0.3, tau = 0.10, formula = ~ x, coef = -0.3))),
  ## proportional subdistribution hazards, baseline not a Gompertz curve (Fine and Gray model holds)
  "other baseline shape" = design(list(
    list(scale = "subdistribution", baseline = "lognormal", location = 0.7, shape = 0.6, plateau = 0.45,
         formula = ~ x, coef = 0.6),
    list(baseline = "weibull", rate = 0.15, shape = 1, formula = ~ x, coef = -0.3))),
  ## proportional cause-specific hazards (the cause-specific model holds)
  "cause-specific model holds" = design(list(
    list(baseline = "weibull", rate = 0.05, shape = 1.8, formula = ~ x, coef = 0.6),
    list(baseline = "weibull", rate = 0.30, shape = 0.7, formula = ~ x, coef = 1.0))))

f <- Event(time, status) ~ x
methods <- list(
  "directcif, joint"    = list(fit = "directcif", formula = f),
  "directcif, weighted" = list(fit = "directcif", formula = f, estimation = "weighted", cause = 1),
  "directcif, spline"   = list(fit = "directcif", formula = f, baseline = "spline"),
  "fg"                  = list(fit = "fg", formula = f, cause = 1),
  "csc"                 = list(fit = "csc", formula = f))

dir.create("precomputed", showWarnings = FALSE)
res <- sim_study(scenarios, methods, nrep = 1000, targets = "cif", cause = 1, seed = 2026, rng = "core",
                 workers = 2, file = "precompute/directcif_sim.rds", progress = TRUE)
s <- summary(res)
keep <- c("scenario", "method", "term", "nsim", "bias", "bias_mcse", "rmse", "coverage", "failures", "converged")
utils::write.csv(s[, keep], "precomputed/directcif_sim.csv", row.names = FALSE)
print(s[, keep], digits = 3)
utils::sessionInfo()
