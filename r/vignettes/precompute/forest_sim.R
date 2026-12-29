## Simulation study of the vignette "many-covariates": Brier score at time 3 on new subjects of a Cox model and of a
## survival forest. Run from the directory r/vignettes:   Rscript precompute/forest_sim.R
## 100 data sets of 600 subjects per mechanism; the summary read by the vignette is precomputed/forest_sim.csv.
library(SurvX)

covariates <- stats::setNames(rep(list(sim_normal()), 6), paste0("x", 1:6))
mechanisms <- list(
  "linear effects" = list(formula = ~ x1 + x2 + x3, coef = c(0.7, 0.5, -0.5)),
  "U-shaped effect" = list(formula = ~ I(x1^2) + x2, coef = c(0.6, 0.4)),
  "interaction of two covariates" = list(formula = ~ I(x1 * x2) + x3, coef = c(1, 0.4)))
f <- Event(time, status) ~ x1 + x2 + x3 + x4 + x5 + x6

one <- function(m, r) {
  draw <- function(n, seed) as.data.frame(sim_surv(n, causes = c(list(baseline = "weibull", rate = 0.2, shape = 1.2), m),
                                                   covariates = covariates, censoring = cens_uniform(2, 10),
                                                   seed = seed, rng = "core", truth = FALSE))
  d <- draw(600, r); new <- draw(5000, 100000 + r)
  brier <- function(fit) {
    risk <- 1 - predict(fit, new, times = 3, type = "survival")
    brier_score(new$time, new$status, as.vector(risk)[seq_len(nrow(new))], t = 3)[["brier"]]
  }
  c("Cox, linear terms" = brier(cox(f, d)), "survival forest" = brier(rforest(f, d, seed = r, rng = "core")))
}

res <- do.call(rbind, lapply(names(mechanisms), function(k) {
  e <- vapply(seq_len(100), function(r) one(mechanisms[[k]], r), numeric(2))
  data.frame(mechanism = k, method = rownames(e), brier = rowMeans(e), row.names = NULL)
}))
print(res, digits = 3, row.names = FALSE)
utils::write.csv(res, "precomputed/forest_sim.csv", row.names = FALSE)
utils::sessionInfo()
