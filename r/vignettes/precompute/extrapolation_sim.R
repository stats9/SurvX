## Simulation study of the vignette "beyond-follow-up": survival at time 10 estimated from data followed up to
## time 5. Run from the directory r/vignettes:   Rscript precompute/extrapolation_sim.R
## 300 data sets of 500 subjects per mechanism; the summary read by the vignette is precomputed/extrapolation_sim.csv.
library(SurvX)

mechanisms <- list(
  "Weibull" = list(causes = list(baseline = "weibull", rate = 0.15, shape = 1.2), cure = NULL),
  "log-normal" = list(causes = list(baseline = "lognormal", location = 1.5, shape = 1.2), cure = NULL),
  "30% cured, Weibull for the others" = list(causes = list(baseline = "weibull", rate = 0.3, shape = 1.3),
                                             cure = list(fraction = 0.3)))

draw <- function(m, n, tau, seed)
  sim_surv(n, causes = m$causes, covariates = list(x = sim_normal()), cure = m$cure, tau = tau, seed = seed,
           rng = "core", truth = FALSE)

one <- function(m, r) {
  d <- as.data.frame(draw(m, 500, 5, r))
  s10 <- function(fit) predict(fit, newdata = data.frame(row = 1), times = 10, type = "survival")[1L]
  k <- summary(km(Event(time, status) ~ 1, d), times = 4.999)@tables[[1L]]$surv
  c("Kaplan-Meier at the end of follow-up" = k,
    "Weibull" = s10(parsurv(Event(time, status) ~ 1, d, baseline = "weibull")),
    "log-normal" = s10(parsurv(Event(time, status) ~ 1, d, baseline = "lognormal")),
    "mixture cure, Weibull" = tryCatch(s10(cure(Event(time, status) ~ 1, d, baseline = "weibull")),
                                       error = function(e) NA_real_))
}

res <- do.call(rbind, lapply(names(mechanisms), function(k) {
  m <- mechanisms[[k]]
  truth <- mean(as.data.frame(draw(m, 1e6, 100, 999999))$time > 10)
  e <- vapply(seq_len(300), function(r) one(m, r), numeric(4))
  data.frame(mechanism = k, method = rownames(e), truth = truth, mean = rowMeans(e, na.rm = TRUE),
             rmse = sqrt(rowMeans((e - truth)^2, na.rm = TRUE)), failed = rowSums(is.na(e)), row.names = NULL)
}))
print(res, digits = 3, row.names = FALSE)
utils::write.csv(res, "precomputed/extrapolation_sim.csv", row.names = FALSE)
utils::sessionInfo()
