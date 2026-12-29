## Simulation study of the vignette "marker-accuracy": the AUC of a marker for events by time 3 when censoring
## does or does not depend on the marker. Run from the directory r/vignettes:   Rscript precompute/roc_sim.R
## 500 data sets of 500 subjects per mechanism; the summary read by the vignette is precomputed/roc_sim.csv.
library(SurvX)

event <- list(baseline = "weibull", rate = 0.15, shape = 1.3, formula = ~ x, coef = 0.8)
censoring <- list(
  "censoring unrelated to the marker" = cens_exponential(0.15),
  "censoring depends on the marker" = cens_dependent(~ x, coef = 1.2, rate = 0.15))

draw <- function(n, cens, seed) as.data.frame(sim_surv(n, causes = event, covariates = list(x = sim_normal()),
                                                       censoring = cens, seed = seed, rng = "core", truth = FALSE))
## value aimed at: a large population without censoring
pop <- draw(2e5, NULL, 999999)
truth <- roc_curve(pop$x, time = pop$time, status = pop$status, times = 3, se = "conservative",
                   interval = "none")@auc$auc
cat("AUC without censoring:", truth, "\n")

one <- function(cens, r) {
  d <- draw(500, cens, r)
  auc <- function(...) roc_curve(d$x, time = d$time, status = d$status, times = 3, data = d, ...)@auc$auc
  known <- d$time > 3 | d$status == 1          # status at time 3 is known
  c("censored subjects dropped" = roc_curve(d$x[known], outcome = as.integer(d$time[known] <= 3),
                                            interval = "none")@auc$auc[1L],
    "weights ignoring the marker" = auc(),
    "weights from a model of censoring" = auc(censoring = ~ x))
}

res <- do.call(rbind, lapply(names(censoring), function(k) {
  m <- vapply(seq_len(500), function(r) one(censoring[[k]], r), numeric(3))
  data.frame(mechanism = k, method = rownames(m), bias = rowMeans(m) - truth,
             rmse = sqrt(rowMeans((m - truth)^2)), row.names = NULL)
}))
print(res, digits = 3, row.names = FALSE)
utils::write.csv(res, "precomputed/roc_sim.csv", row.names = FALSE)
utils::sessionInfo()
