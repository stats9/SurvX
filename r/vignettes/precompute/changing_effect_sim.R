## Simulation study of the vignette "changing-effect": one hazard ratio against a hazard ratio that may change, in three trials
## with a known hazard ratio at every time.
## Run from the directory r/vignettes:   Rscript precompute/changing_effect_sim.R
## 1000 trials per mechanism; the summary read by the vignette is precomputed/changing_effect_sim.csv.
library(SurvX)

times <- c(0.5, 4)
base <- list(baseline = "exponential", rate = 0.2, formula = ~ arm)
mechanisms <- list(
  "constant (HR 0.6)" = list(cause = c(base, list(coef = log(0.6))), truth = log(c(0.6, 0.6))),
  "fades after 1.5 (0.4, then 1)" = list(cause = c(base, list(coef = log(0.4), tt = list(formula = ~ arm, g = "step", cuts = 1.5,
                                         coef = -log(0.4)))), truth = c(log(0.4), 0)),
  "crosses 1 at 2 (0.6 t^0.74)" = list(cause = c(base, list(coef = log(0.6), tt = list(formula = ~ arm, g = "log", coef = 0.737))),
                                       truth = log(0.6) + 0.737 * log(times)))
one <- function(m, r) {
  d <- as.data.frame(sim_surv(n = 500, covariates = list(arm = sim_binary(0.5)), causes = m$cause,
                              censoring = cens_uniform(3, 8), seed = r, rng = "core", truth = FALSE))
  fit <- cox(Event(time, status) ~ arm, d)
  e <- as.data.frame(time_effects(fit, times = times))
  b <- unname(coef(fit)); s <- sqrt(vcov(fit)[1L, 1L]); q <- stats::qnorm(0.975)
  c(changing = as.numeric(e$form[1L] != "constant"), one = rep(b, 2L), hit = abs(b - m$truth) <= q * s,
    te = e$log_hr, cover = log(e$lower) <= m$truth & m$truth <= log(e$upper))
}
res <- do.call(rbind, lapply(names(mechanisms), function(k) {
  m <- mechanisms[[k]]
  e <- vapply(seq_len(1000), function(r) one(m, r), numeric(9))
  data.frame(mechanism = k, time = times, true_hr = exp(m$truth), found_change = mean(e[1L, ]),
             one_hr = exp(rowMeans(e[2:3, ])), one_coverage = rowMeans(e[4:5, ]),
             te_hr = exp(rowMeans(e[6:7, ])), te_coverage = rowMeans(e[8:9, ]))
}))
print(res, digits = 3, row.names = FALSE)
utils::write.csv(res, "precomputed/changing_effect_sim.csv", row.names = FALSE)
utils::sessionInfo()
