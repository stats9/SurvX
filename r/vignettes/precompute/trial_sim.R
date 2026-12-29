## Simulation study of the vignette "trial-design": the operating characteristics of a three-look group-sequential
## log-rank design when its assumptions hold and when they do not.
## Run from the directory r/vignettes:   Rscript precompute/trial_sim.R
## 2000 trials per mechanism; the summary read by the vignette is precomputed/trial_sim.csv.
library(SurvX)

g <- gs_design(hr = 0.7, power = 0.9, alpha = 0.05, sides = 2, k = 3, survival = list(rate = log(2) / 24),
               accrual = 12, followup = 24)
bounds <- as.data.frame(g)$z_efficacy
events <- ceiling(as.data.frame(g)$events)
n <- ceiling(g@result$n_total)

base <- list(baseline = "exponential", rate = log(2) / 24, formula = ~ arm, coef = log(0.7))
mechanisms <- list(
  "no effect" = within(base, coef <- 0),
  "hazard ratio 0.7 (as planned)" = base,
  "effect starts after 6 months" = list(baseline = "exponential", rate = log(2) / 24,
                                        tt = list(formula = ~ arm, g = "step", cuts = 6, coef = log(0.6))))

one <- function(m, r) {
  d <- sim_surv(n = n, covariates = list(arm = sim_binary(0.5)), causes = m,
                trial = sim_trial(accrual = 12, followup = 48, events = events), seed = r, rng = "core", truth = FALSE)
  for (k in 1:3) {
    look <- sim_look(d, k)
    t <- logrank_test(look$time, look$status, look$arm)
    if (sqrt(t$statistic) >= bounds[k])
      return(c(stopped_at = k, reject = 1, months = d@settings$trial$looks$calendar[k]))
  }
  c(stopped_at = 3, reject = 0, months = d@settings$trial$looks$calendar[3L])
}

res <- do.call(rbind, lapply(names(mechanisms), function(k) {
  e <- vapply(seq_len(2000), function(r) one(mechanisms[[k]], r), numeric(3))
  data.frame(mechanism = k, reject = mean(e["reject", ]), stop_first = mean(e["stopped_at", ] == 1),
             stop_second = mean(e["stopped_at", ] == 2), mean_months = mean(e["months", ]))
}))
print(res, digits = 3, row.names = FALSE)
utils::write.csv(res, "precomputed/trial_sim.csv", row.names = FALSE)
utils::sessionInfo()
