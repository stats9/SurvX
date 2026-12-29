## Simulation study of the vignette "incomplete-data": what ignoring the way the data were observed does.
## Run from the directory r/vignettes:   Rscript precompute/incomplete_sim.R
## 500 data sets per question; the summary read by the vignette is precomputed/incomplete_sim.csv.
library(SurvX)
true_surv <- function(t) exp(-0.1 * t^1.5)      # Weibull event times of every mechanism without covariates
base <- list(baseline = "weibull", rate = 0.1, shape = 1.5)

## 1. delayed entry: survival at time 3, with and without the entry times
entry <- function(r) {
  d <- as.data.frame(sim_surv(400, causes = base, covariates = list(x = sim_normal()), entry = cens_uniform(0, 4),
                              censoring = cens_uniform(2, 10), seed = r, rng = "core", truth = FALSE))
  s <- function(a) 1 - summary(a, times = 3)@tables[[1L]][["cif.1"]]
  c("entry ignored" = s(aj(Event(time, status) ~ 1, d)),
    "entry used" = s(aj(Event(time, status, entry = entry) ~ 1, d)))
}

## 2. interval censoring: survival at time 3 from visits at times 2, 4, 6, 8
interval <- function(r) {
  d <- as.data.frame(sim_surv(400, causes = base, covariates = list(x = sim_normal()), censoring = cens_uniform(5, 12),
                              interval = list(visits = c(2, 4, 6, 8)), seed = r, rng = "core", truth = FALSE))
  d$mid <- ifelse(is.finite(d$right), (d$left + d$right) / 2, d$left)
  d$seen <- as.integer(is.finite(d$right))
  p <- parsurv(Interval(left, right) ~ 1, d)
  c("midpoint imputed, Kaplan-Meier" = summary(km(Event(mid, seen) ~ 1, d), times = 3)@tables[[1L]]$surv,
    "interval-censored likelihood (Weibull)" = predict(p, newdata = data.frame(row = 1), times = 3,
                                                       type = "survival")[1L])
}

## 3. clustered data: coverage of the 95% interval of a log hazard ratio constant within clusters
cluster <- function(r) {
  d <- as.data.frame(sim_surv(causes = list(baseline = "weibull", rate = 0.1, shape = 1.5, formula = ~ g, coef = 0.5),
                              covariates = list(g = sim_binary(0.5)), cluster = c(60, 10),
                              frailty = list(dist = "gamma", variance = 0.5), censoring = cens_uniform(2, 10),
                              seed = r, rng = "core", truth = FALSE))
  d$g <- d$g[match(d$cluster, d$cluster)]       # the whole cluster has one value
  d <- as.data.frame(sim_surv(causes = list(baseline = "weibull", rate = 0.1, shape = 1.5, formula = ~ g, coef = 0),
                              data = d[, c("cluster", "g")], seed = r + 5000L, rng = "core", truth = FALSE))
  z <- stats::rgamma(60, 2, 2)[d$cluster]
  d$time <- d$time * z^(-1 / 1.5); d$status <- as.integer(d$time <= 8); d$time <- pmin(d$time, 8)
  covers <- function(f) { e <- estimates(f); as.numeric(e$lower[1L] <= 0 && e$upper[1L] >= 0) }
  c("clustering ignored" = covers(cox(Event(time, status) ~ g, d)),
    "robust standard error, cluster()" = covers(cox(Event(time, status) ~ g + cluster(cluster), d)))
}

summarise <- function(question, fun, truth) {
  set.seed(1)
  m <- vapply(seq_len(500), fun, numeric(2))
  data.frame(question = question, method = rownames(m), estimate = rowMeans(m), truth = truth, row.names = NULL)
}
res <- rbind(summarise("delayed entry: survival at time 3", entry, true_surv(3)),
             summarise("interval censoring: survival at time 3", interval, true_surv(3)),
             summarise("clusters: coverage of the 95% interval", cluster, 0.95))
print(res, digits = 3, row.names = FALSE)
utils::write.csv(res, "precomputed/incomplete_sim.csv", row.names = FALSE)
utils::sessionInfo()
