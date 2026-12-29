## Simulation study of the vignette "model-choice": which family model_scan() ranks first when the truth is known.
## Run from the directory r/vignettes:   Rscript precompute/model_choice_sim.R
## 300 data sets of 500 subjects per mechanism; the summary read by the vignette is
## precomputed/model_choice_sim.csv.
library(SurvX)

truths <- list(
  "Weibull, proportional hazards" =
    list(baseline = "weibull", rate = 0.2, shape = 1.6, formula = ~ x + z, coef = c(0.6, 0.4)),
  "log-normal, accelerated failure time" =
    list(baseline = "lognormal", location = 1.2, shape = 1, formula = ~ x + z, coef = c(0.6, 0.4)),
  "effect of x appears after time 2" =
    list(baseline = "weibull", rate = 0.2, shape = 1.2, formula = ~ z, coef = 0.4,
         tt = list(formula = ~ x, g = "step", cuts = 2, coef = 1.4)))

one <- function(cause, seed) {
  d <- as.data.frame(sim_surv(500, causes = cause, covariates = list(x = sim_binary(0.5), z = sim_normal()),
                              censoring = cens_uniform(2, 12), seed = seed, rng = "core", truth = FALSE))
  t <- model_scan(Event(time, status) ~ x + z, d, depth = "quick", seed = seed, rng = "core")@table
  best <- t$model[which.min(t$ibs_cv)]
  data.frame(model = t$model, first = as.integer(t$model == best), equivalent = as.integer(t$equivalent %in% TRUE))
}

res <- do.call(rbind, lapply(names(truths), function(k) {
  r <- do.call(rbind, lapply(seq_len(300), function(i) one(truths[[k]], i)))
  a <- stats::aggregate(cbind(first, equivalent) ~ model, r, mean)
  data.frame(truth = k, a)
}))
print(res, digits = 3, row.names = FALSE)
utils::write.csv(res, "precomputed/model_choice_sim.csv", row.names = FALSE)
utils::sessionInfo()
