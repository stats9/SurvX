## Simulation study of the vignette "monitoring": what an unplanned look and an unplanned enlargement of a trial do to the error rate.
## Run from the directory r/vignettes:   Rscript precompute/monitoring_sim.R      (about two minutes on 6 processes)
## 20000 trials without an effect and 5000 with one; the summary read by the vignette is precomputed/monitoring_sim.csv.
## The look is at 112 events, the planned end at 224. "Enlarged": when the look is disappointing (0 < z < 1.2) the trial goes on to 560 events.
library(SurvX)

one <- function(r, hr, bound) {
  library(SurvX)
  events <- c(112, 224, 560)
  d <- sim_surv(n = 800, covariates = list(arm = sim_binary(0.5)),
                causes = list(baseline = "exponential", rate = log(2) / 24, formula = ~ arm, coef = log(hr)),
                trial = sim_trial(accrual = 12, followup = 240, events = events), seed = r, rng = "core", truth = FALSE)
  z <- vapply(1:3, function(k) {                                              # positive: fewer events in the new arm
    x <- sim_look(d, k)
    t <- logrank_test(x$time, x$status, x$arm)
    sign(t$expected[2L] - t$observed[2L]) * sqrt(t$statistic)
  }, 0)
  k <- if (z[1L] > 0 && z[1L] < 1.2) 3L else 2L
  comb <- adaptive_logrank(lr = c(z[1L], z[k]), events = c(events[1L], events[k]), planned_events = events[1:2])$z_combined[2L]
  c(z[2L] > 1.96, z[1L] > 1.96 || z[2L] > 1.96, z[1L] > bound[1L] || z[2L] > bound[2L],
    z[1L] > 1.96 || z[k] > 1.96, z[1L] > bound[1L] || comb > bound[2L])
}
plan <- gs_design(hr = 0.7, power = 0.9, alpha = 0.05, sides = 2, k = 2)       # the boundaries depend on the fractions 1/2 and 1 only
rules <- c("no look", "look, 1.96 both times", "look, planned boundaries", "look, 1.96 both times, enlarged",
           "look, planned boundaries, enlarged, combination test")
cl <- parallel::makeCluster(6)
res <- do.call(rbind, lapply(c(1, 0.75), function(hr) {
  e <- parallel::parSapply(cl, seq_len(if (hr == 1) 20000 else 5000), one, hr = hr, bound = as.data.frame(plan)$z_efficacy)
  data.frame(hr = hr, rule = rules, reject = rowMeans(e), mcse = sqrt(rowMeans(e) * (1 - rowMeans(e)) / ncol(e)))
}))
parallel::stopCluster(cl)
print(res, digits = 3, row.names = FALSE)
utils::write.csv(res, "precomputed/monitoring_sim.csv", row.names = FALSE)
utils::sessionInfo()
