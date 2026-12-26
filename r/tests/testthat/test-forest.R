# Random forests (plan R8d): exact identities with the package's own estimators, known truth, reproducibility and messages.
skip_on_cran()   # long-running file: run with NOT_CRAN=true (tools/run_tests.R does)

.rf_data_test <- function(n = 300) {
  set.seed(1)
  d <- data.frame(x1 = rnorm(n), x2 = runif(n), g = factor(sample(c("a", "b", "c"), n, TRUE)), z = rnorm(n))
  t1 <- rexp(n, exp(d$x1 + (d$g == "b"))); t2 <- rexp(n, exp(d$x2)); cc <- runif(n, 0, 3)
  d$time <- pmin(t1, cc); d$status <- as.integer(t1 <= cc)
  d$tcr <- pmin(t1, t2, cc); d$scr <- ifelse(d$tcr == cc, 0L, ifelse(d$tcr == t1, 1L, 2L))
  d$y <- d$x1^2 + d$x2 + rnorm(n, 0, 0.3)
  d$cl <- factor(ifelse(d$x1 + rnorm(n) > 0, "yes", "no"))
  d
}

test_that("one tree without sampling and without splits gives the Kaplan-Meier and Aalen-Johansen estimates", {
  d <- .rf_data_test()
  nd <- d[1:3, ]; times <- c(0.1, 0.5, 1)
  f <- rforest(Event(time, status) ~ x1 + x2, d, ntree = 1, sample = "none", nodesize = 1000, seed = 1, rng = "core")
  k <- as.data.frame(km(Event(time, status) ~ 1, data = d))
  expect_equal(unname(predict(f, nd, times = times)[1, ]), c(1, k$surv)[findInterval(times, k$time) + 1], tolerance = 1e-12)
  fc <- rforest(Event(tcr, scr) ~ x1 + x2, d, ntree = 1, sample = "none", nodesize = 1000, seed = 1, rng = "core")
  a <- .aj_frame(d$tcr, d$scr, 0.95)
  for (cause in 1:2)
    expect_equal(unname(predict(fc, nd, times = times, cause = cause)[1, ]),
                 c(0, a$cif[, cause])[findInterval(times, a$time) + 1], tolerance = 1e-12)
})

test_that("forests find the active covariates and do not depend on the number of threads", {
  d <- .rf_data_test()
  f <- rforest(Event(time, status) ~ x1 + x2 + g + z, d, ntree = 200, seed = 1, rng = "core")
  i <- importance(f)
  expect_setequal(i$variable[order(i$importance, decreasing = TRUE)][1:2], c("x1", "g"))
  expect_lt(f@error[[1]], 0.35)
  g <- rforest(Event(time, status) ~ x1 + x2 + g + z, d, ntree = 200, seed = 1, rng = "core", threads = 2)
  expect_identical(f@oob, g@oob)
  expect_identical(rforest(y ~ x1 + x2, d, ntree = 20, seed = 4)@oob, rforest(y ~ x1 + x2, d, ntree = 20, seed = 4)@oob)
})

test_that("every family fits, predicts, prints and draws", {
  d <- .rf_data_test(200)
  d$o <- factor(cut(d$y, c(-Inf, 0.8, 1.6, Inf), labels = c("low", "mid", "high")), ordered = TRUE)
  fits <- list(
    surv = rforest(Event(time, status) ~ x1 + x2 + g, d, ntree = 60, seed = 1, rng = "core"),
    cr = rforest(Event(tcr, scr) ~ x1 + x2 + g, d, ntree = 60, seed = 1, rng = "core"),
    reg = rforest(y ~ x1 + x2 + g, d, ntree = 60, seed = 1, rng = "core"),
    class = rforest(cl ~ x1 + x2 + g, d, ntree = 60, seed = 1, rng = "core"),
    ordinal = rforest(o ~ x1 + x2, d, ntree = 60, seed = 1, rng = "core"),
    multi = rforest(mixed(y, cl) ~ x1 + x2, d, ntree = 60, seed = 1, rng = "core"),
    unsup = rforest(~ x1 + x2 + g, d, ntree = 60, seed = 1, rng = "core"),
    quantile = rforest(y ~ x1 + x2, d, ntree = 60, seed = 1, rng = "core", splitrule = "quantile"))
  for (nm in names(fits)) {
    f <- fits[[nm]]
    expect_no_error(utils::capture.output(print(f), summary(f), sx_references(f)))
    expect_no_error(predict(f, d[1:4, ]))
    expect_no_error(with_null_device(plot(f)))
    for (g in list(stats::coef, stats::vcov, stats::confint, stats::logLik)) expect_error(g(f), "not defined for a forest")
    expect_equal(nobs(f), 200)
  }
  expect_gt(length(unique(predict(fits$ordinal))), 2)
  s <- predict(fits$surv, d[1:4, ], times = c(0.2, 0.5), se.fit = TRUE)
  # a point without a standard error has NA limits, never limits of zero width
  expect_true(all(s$lower <= s$fit & s$fit <= s$upper, na.rm = TRUE))
  expect_true(all(is.na(s$se) | s$se > 0 | s$fit %in% c(0, 1)))
  # with many trees the infinitesimal jackknife gives standard errors (its Monte Carlo correction uses the variance of the
  # in-bag counts, 0.23 and not 1 for subsamples of 0.632 n)
  big <- rforest(y ~ x1 + x2, d, ntree = 2000, seed = 1, rng = "core")
  se <- suppressWarnings(predict(big, d[1:50, ], se.fit = TRUE))$se
  expect_gt(mean(!is.na(se)), 0.8)
  for (rule in c("logrankscore", "maxstat", "cindex", "bs.gradient", "conserve", "ctree"))
    expect_no_error(rforest(Event(time, status) ~ x1 + x2, d, ntree = 10, seed = 1, rng = "core", splitrule = rule))
  expect_no_error(rforest(Event(time, status) ~ x1 + x2, d, ntree = 10, seed = 1, rng = "core", splitmethod = "oblique"))
  expect_no_error(rforest(Event(tcr, scr) ~ x1 + x2, d, ntree = 10, seed = 1, rng = "core", splitrule = "logrankcr"))
})

test_that("every figure of a forest is drawn by both engines and its optional parts can be switched off", {
  d <- .rf_data_test(200)
  f <- rforest(Event(time, status) ~ x1 + x2 + g, d, ntree = 60, seed = 1, rng = "core")
  whats <- c("error", "importance", "depth", "map", "partial", "surface", "curves", "calibration", "groups", "performance",
             "risk", "proximity")
  for (w in whats) expect_no_error(with_null_device(plot(f, w)))
  with_null_device({
    expect_no_error(plot(f, "calibration", hide = c("rug", "reference", "legend"), title = NULL, caption = "note", colors = "black"))
    expect_error(plot(f, "calibration", hide = "nothing"), "optional parts")
  })
  skip_if_not_installed("ggplot2")
  for (w in whats) expect_no_warning(ggplot2::ggplot_build(ggplot2::autoplot(f, w)))
})

test_that("importance, partial dependence and imputation", {
  d <- .rf_data_test(200)
  f <- rforest(Event(time, status) ~ x1 + x2 + g, d, ntree = 40, seed = 1, rng = "core")
  for (type in c("permute", "random", "anti", "conditional", "split", "holdout")) expect_equal(nrow(importance(f, type = type)), 3)
  i <- importance(f, se = "delete_d", B = 10)
  expect_true(all(i$lower <= i$importance & i$importance <= i$upper))
  expect_equal(nrow(importance(f, groups = list(both = c("x1", "g")))), 1)
  p <- partial_dependence(f, variable = "x1", ice = TRUE)
  expect_equal(nrow(p$average), length(p$x))
  expect_no_error(partial_dependence(f, variable = c("x1", "g")))
  d$x1[1:20] <- NA
  expect_error(rforest(Event(time, status) ~ x1 + x2, d, ntree = 10), "missing values in x1")
  fi <- rforest(Event(time, status) ~ x1 + x2, d, ntree = 40, seed = 1, rng = "core", na_action = "impute")
  expect_false(anyNA(fi@extra$imputed))
})

test_that("causal forests recover a known effect", {
  set.seed(3); n <- 800
  d <- data.frame(x1 = runif(n), x2 = runif(n)); d$a <- rbinom(n, 1, plogis(d$x2 - 0.5))
  tau <- ifelse(d$x1 > 0.5, 2, 0); d$y <- d$x2 + tau * d$a + rnorm(n)
  f <- causal_forest(y ~ x1 + x2, d, "a", ntree = 500, seed = 1, rng = "core")
  a <- average_effect(f)
  expect_lt(abs(a$estimate - mean(tau)), 3 * a$se)
  expect_gt(cor(predict(f), tau), 0.9)
  h <- exp(0.5 * d$x2 - 1.2 * d$a * (d$x1 > 0.5)); t1 <- rexp(n, h); cc <- runif(n, 0, 4)
  d$time <- pmin(t1, cc); d$status <- as.integer(t1 <= cc)
  fs <- causal_forest(Event(time, status) ~ x1 + x2, d, "a", horizon = 1.5, ntree = 500, seed = 1, rng = "core")
  rmst <- function(h) (1 - exp(-h * 1.5)) / h
  truth <- rmst(exp(0.5 * d$x2 - 1.2 * (d$x1 > 0.5))) - rmst(exp(0.5 * d$x2))
  as_ <- average_effect(fs)
  expect_lt(abs(as_$estimate - mean(truth)), 3 * as_$se)
  for (w in c("effects", "groups", "covariate", "overlap", "importance")) expect_no_error(with_null_device(plot(fs, w)))
  expect_no_error(utils::capture.output(print(fs), summary(fs), sx_references(fs)))
})

test_that("adjusted_risk() takes a forest and messages name what to use", {
  d <- .rf_data_test(200)
  d$arm <- factor(sample(c("ctl", "trt"), 200, TRUE))
  f <- rforest(Event(time, status) ~ arm + x1 + x2, d, ntree = 60, seed = 1, rng = "core")
  r <- adjusted_risk(f, d, "arm", times = c(0.3, 0.6), B = 0)
  expect_no_error(utils::capture.output(print(r)))
  expect_error(adjusted_risk(rforest(y ~ x1 + x2, d, ntree = 10), d, "arm"), "Event")
  expect_error(rforest(Event(time, status) ~ x1 + x2 + strata(g), d), "cluster =")
  expect_error(rforest(Event(time, status) ~ x1 * x2, d), "interaction")
  expect_error(predict(f, d, type = "prob"), "must be one of")
  expect_error(rforest(Event(time, status) ~ x1, d, splitrule = "gini"), "must be one of")
})

test_that("evaluators receive the risk, not the survival probability", {
  d <- .rf_data_test(200)
  f <- rforest(Event(time, status) ~ x1 + x2, d, ntree = 60, seed = 1, rng = "core")
  expect_equal(predict(f, d, times = 0.5, cause = 1), predict(f, d, times = 0.5, type = "risk"))
  a <- as.data.frame(assess(f, data = d, times = 0.5))
  b <- as.data.frame(assess(risk_input(predict(f, d, times = 0.5, type = "risk"), times = 0.5), time = d$time, status = d$status))
  expect_equal(a[sapply(a, is.numeric)], b[sapply(b, is.numeric)])
})

test_that("importance, depth and partial dependence are drawn by both engines; oblique splits use a fitted direction", {
  d <- .rf_data_test(300)
  d$lin <- d$x1 + d$z + rnorm(300, 0, 0.3)
  f <- rforest(lin ~ x1 + x2 + z, d, ntree = 100, seed = 1, rng = "core")
  res <- list(importance(f), min_depth(f), partial_dependence(f, variable = "x1"))
  for (r in res) expect_no_error(with_null_device(plot(r)))
  skip_if_not_installed("ggplot2")
  for (r in res) expect_no_warning(ggplot2::ggplot_build(ggplot2::autoplot(r)))
  # an effect along a linear combination: splits on a least-squares direction must do better than splits on one covariate
  o <- rforest(lin ~ x1 + x2 + z, d, ntree = 100, splitmethod = "oblique", seed = 1, rng = "core")
  expect_lt(o@error, f@error)
})

test_that("the integrated Brier score of the importance equals that of the evaluator core", {
  set.seed(8)
  n <- 120L
  time <- rexp(n); status <- rbinom(n, 1, 0.7); risk <- matrix(runif(n * 4), n, 4)
  times <- as.double(stats::quantile(time[status == 1], c(0.2, 0.4, 0.6, 0.8), type = 1))
  w <- .C(SurvX:::SX_ipcw_weights, n, time, as.integer(status), 0L, 0L, double(1), 0L, integer(1), 4L, times,
          W = double(n * 4), gown = double(n), 0L, double(1), rc = integer(1), PACKAGE = "SurvX")$W
  y <- SurvX:::.rf_C("SX_rf_brier_data", n, time, as.integer(status), 1L, 4L, times, w, 0L, out = double(2 * n * 4))$out
  ibs <- SurvX:::.rf_C("SX_rf_error", n, 4L, SurvX:::.rm(risk), 8L, y, 5L, 0L, 0L, 4L, 1L, out = double(1))$out
  # independent evaluation: weights and states written out, trapezoidal rule over the range of the times
  z <- outer(time, times, "<=") & status == 1
  bs <- colMeans(matrix(w, n, 4) * (z - risk)^2)
  by_hand <- sum(diff(times) * (bs[-1] + bs[-4]) / 2) / (times[4] - times[1])
  expect_equal(ibs, by_hand, tolerance = 1e-12)
  a <- SurvX:::.sx_measures(time, status, risk, times, 1L)
  expect_equal(bs, unname(a[, "brier"]), tolerance = 1e-12)
})

test_that("Brier importance, class rules, balanced sampling and several pseudo-value horizons", {
  set.seed(3)
  n <- 300
  d <- data.frame(x1 = rnorm(n), x2 = rnorm(n))
  d$time <- rexp(n, exp(d$x1)); d$status <- rbinom(n, 1, 0.8)
  d$cl <- factor(ifelse(runif(n) < plogis(-2.5 + 2 * d$x1), "rare", "common"), levels = c("common", "rare"))
  f <- rforest(Event(time, status) ~ x1 + x2, d, ntree = 60, seed = 1, rng = "core")
  v <- importance(f, measure = "brier")
  expect_identical(unique(v$outcome), "integrated Brier score")
  expect_gt(v$importance[1], v$importance[2])
  expect_false(isTRUE(all.equal(v$importance, importance(f)$importance)))
  expect_no_error(importance(f, measure = "brier", type = "holdout"))

  g <- rforest(cl ~ x1 + x2, d, ntree = 60, seed = 1, rng = "core", class_rule = "rfq")
  p <- predict(g, type = "prob")
  share <- mean(d$cl == "rare")
  expect_equal(predict(g, type = "class") == "rare", p[, "rare"] >= share)
  expect_identical(predict(rforest(cl ~ x1 + x2, d, ntree = 60, seed = 1, rng = "core"), type = "prob"), p)
  hat <- predict(g, type = "class")
  rates <- tapply(hat == d$cl, d$cl, mean)
  expect_equal(unname(g@error), c(mean(hat != d$cl), 1 - sqrt(prod(rates))), tolerance = 1e-12)
  expect_identical(unique(importance(g)$outcome), "1 - G-mean")

  b <- rforest(cl ~ x1 + x2, d, ntree = 20, seed = 1, rng = "core", sample = "balanced")
  inbag <- matrix(b@inbag, n, 20)
  least <- min(table(d$cl))
  expect_true(all(colSums(inbag * (d$cl == "rare")) == least) && all(colSums(inbag * (d$cl == "common")) == least))

  m <- rforest(Event(time, status) ~ x1 + x2, d, ntree = 60, seed = 1, rng = "core", pseudo_time = c(1, 0.3))
  expect_identical(colnames(predict(m)), c("t = 0.3", "t = 1.0"))
  expect_equal(unname(m@Y), unname(SurvX:::.pseudo_obs_core(d$time, d$status, 1L, 1L, "cuminc", c(0.3, 1))$theta))
  expect_identical(nrow(as.data.frame(partial_dependence(m, variable = "x1", ngrid = 5))), 10L)
  expect_no_error({ pdf(NULL); plot(m, "observed"); plot(m, "error"); plot(g, "confusion"); dev.off() })

  expect_error(rforest(x2 ~ x1, d, sample = "balanced"), "for classification")
  expect_error(rforest(cl ~ x1, d, sample = "balanced", class_rule = "rfq"), "use one of them")
  expect_error(rforest(x2 ~ x1, d, class_rule = "rfq"), "for classification")
  expect_error(importance(f, measure = "gmean"), "for classes")
})

test_that("update() and simulate() of a causal forest", {
  set.seed(5)
  d <- data.frame(x1 = rnorm(120), x2 = rnorm(120), a = rbinom(120, 1, 0.5))
  d$y <- d$x1 + d$a + rnorm(120)
  f <- causal_forest(y ~ x1 + x2, d, treatment = "a", ntree = 100, seed = 1, rng = "core")
  expect_identical(update(f, ntree = 60)@forest@ntree, 60L)
  expect_error(simulate(f), "causal forest")
})

test_that("intervals of a subject with unchanged covariates give the same tree as one row (time-varying covariates, id)", {
  set.seed(6)
  n <- 150L
  d <- data.frame(x1 = rnorm(n), x2 = rnorm(n), id = seq_len(n))
  d$time <- rexp(n, exp(d$x1)); d$status <- rbinom(n, 1, 0.8)
  cutat <- d$time * runif(n, 0.2, 0.8)
  long <- rbind(data.frame(d[c("x1", "x2", "id")], start = 0, stop = cutat, status = 0L),
                data.frame(d[c("x1", "x2", "id")], start = cutat, stop = d$time, status = d$status))
  one <- function(formula, data, ...) rforest(formula, data, ntree = 1, sample = "none", mtry = 2, nsplit = 0, nodesize = 1,
                                              nodedepth = 1, ntime = NULL, seed = 1, rng = "core", ...)
  a <- one(Event(time, status) ~ x1 + x2, d)
  b <- one(Event(stop, status, entry = start) ~ x1 + x2, long, id = long$id)
  expect_identical(a@trees$var, b@trees$var)
  expect_equal(a@trees$cut, b@trees$cut)
  expect_equal(unname(predict(a, d, times = a@grid)), unname(predict(b, d, times = a@grid)), tolerance = 1e-12)
})

test_that("a group of one covariate has the importance of that covariate", {
  set.seed(1)
  n <- 150L
  d <- data.frame(x1 = rnorm(n), x2 = rnorm(n))
  d$y <- d$x1 + rnorm(n)
  f <- rforest(y ~ x1 + x2, d, ntree = 100, seed = 1, rng = "core")
  expect_identical(importance(f, seed = 2)$importance,
                   importance(f, seed = 2, groups = list(x1 = "x1", x2 = "x2"))$importance)
})

test_that("ordinal forest: plurality voting of the trees and equal class weights", {
  set.seed(11)
  n <- 300L
  d <- data.frame(x1 = runif(n), x2 = runif(n))
  d$y <- factor(findInterval(d$x1 * 4 + rlogis(n, 0, 0.3), c(1, 2, 3)), levels = 0:3, ordered = TRUE)
  a <- rforest(y ~ x1 + x2, d, ntree = 101, seed = 1, rng = "core")
  v <- rforest(y ~ x1 + x2, d, ntree = 101, seed = 1, rng = "core", class_rule = "vote")
  # the trees and the scores are the same; only the class is read in another way
  expect_identical(predict(a, d, type = "score"), predict(v, d, type = "score"))
  new <- d[1:40, ]
  leaf <- predict(v, new, type = "leaf")
  start <- v@trees$tree_start
  value <- .rf_values(v, 6L)$value
  z <- matrix(value[start[rep(seq_len(101L), each = nrow(new))] + as.vector(leaf) + 1L], nrow(new))
  border <- v@extra$ordinal$border
  cls <- matrix(findInterval(z, qnorm(border[2:4])) + 1L, nrow(new))
  byhand <- apply(cls, 1L, function(k) which.max(tabulate(k, 4L)))
  expect_identical(as.integer(predict(v, new)), byhand)
  expect_identical(v@extra$ordinal$border, a@extra$ordinal$border)
  expect_false(anyNA(predict(v)))
  expect_output(print(v), "class most trees predict")
  e <- rforest(y ~ x1 + x2, d, ntree = 101, seed = 1, rng = "core", ordinal_performance = "equal")
  expect_length(e@extra$ordinal$border, 5L)
  expect_error(rforest(x1 ~ x2, d, seed = 1, rng = "core", class_rule = "vote"), "it is for ordinal forests")
  d$g <- factor(d$x1 > 0.5)
  expect_error(rforest(g ~ x2, d, seed = 1, rng = "core", class_rule = "vote"), "ordinal")
  expect_error(rforest(y ~ x1, d, seed = 1, rng = "core", class_rule = "rfq"), "it is for classification")
})

test_that("the refits of importance() keep the weights of the causes", {
  set.seed(3); n <- 200; d <- data.frame(x = rnorm(n), z = rnorm(n), v = rnorm(n)); t1 <- rexp(n, exp(d$x)); t2 <- rexp(n, exp(d$z)); d$time <- pmin(t1, t2, 2); d$s <- ifelse(d$time == 2, 0L, ifelse(t1 < t2, 1L, 2L))
  g <- function(w, f = Event(time, s) ~ x + z + v) rforest(f, d, ntree = 40, seed = 1, rng = "core", cause_weights = w, mtry = 2)
  a <- g(c(1, 0)); h <- importance(a, type = "holdout")
  # the forest without v grown by hand with the same weights gives the same difference of the errors
  expect_equal(h$importance[h$variable == "v"], unname(g(c(1, 0), Event(time, s) ~ x + z)@error - a@error), tolerance = 1e-10)
  expect_false(isTRUE(all.equal(importance(a, se = "delete_d", B = 10)$se, importance(g(c(1, 1)), se = "delete_d", B = 10)$se)))
})

test_that("the order of the proximity figure is that of average linkage", {
  set.seed(3)
  for (n in c(2L, 5L, 40L)) for (digits in c(1L, 8L)) {
    D <- as.matrix(stats::dist(matrix(round(rnorm(3 * n), digits), n)))
    r <- .C(SurvX:::SX_rf_linkage_order, n, as.double(D), order = integer(n), rc = integer(1), PACKAGE = "SurvX")
    expect_identical(r$rc, 0L)
    expect_identical(r$order + 1L, stats::hclust(stats::as.dist(D), method = "average")$order)
  }
})

test_that("figures of forests: colours of heat maps, the splitting rule, no out-of-bag predictions", {
  set.seed(4); d <- data.frame(x = rnorm(80), z = rnorm(80)); d$time <- rexp(80, exp(d$x)); d$st <- rbinom(80, 1, 0.7)
  f <- rforest(Event(time, st) ~ x + z, d, ntree = 20, seed = 1, rng = "core")
  expect_match(SurvX:::.rf_figure(f, "error")$lb$sub, "logrank splits")
  skip_if_not_installed("ggplot2")
  fills <- function(...) unique(unlist(lapply(ggplot2::ggplot_build(ggplot2::autoplot(f, "proximity", ...))$data, function(l) l$fill)))
  expect_false(setequal(fills(), fills(colors = c("white", "black"))))
  all <- rforest(Event(time, st) ~ x + z, d, ntree = 20, sample = "none", seed = 1, rng = "core")
  expect_error(ggplot2::autoplot(all, "proximity"), "needs out-of-bag predictions")
})

test_that("a causal forest: rows in every sample have no standard error, unused and wrong arguments are refused", {
  set.seed(5); n <- 60L; d <- data.frame(x = rnorm(n), a = rep(0:1, n / 2)); d$y <- rnorm(n)
  f <- suppressWarnings(causal_forest(y ~ x, d, "a", ntree = 60, nuisance_trees = 100, bags = 30, propensity = 0.5, seed = 1, rng = "core"))
  expect_true(anyNA(f@tau))
  expect_identical(is.na(f@tau), is.na(f@tau) & is.na(f@variance))
  one <- function(...) causal_forest(y ~ x, d, "a", ntree = 60, nuisance_trees = 60, seed = 1, rng = "core", ...)
  for (p in list(1:2 / 4, 1, "a", NA)) expect_error(one(propensity = p), "propensity must be")
  expect_error(importance(f, groups = list(a = "x")), "groups is not used")
  expect_error(importance(f, measure = "brier"), "measure is not used")
  r <- rforest(y ~ x, d, ntree = 20, seed = 1, rng = "core")
  expect_error(forest_tree(r, times = 1), "times applies to")
  expect_error(representative_tree(r, times = 1), "times applies to")
  expect_false(any(grepl("NA", capture.output(print(forest_tree(r, 1))))))
})

test_that("forests in the other functions: out-of-bag concordance, delayed entry, forests without a risk", {
  set.seed(8); n <- 150
  d <- data.frame(x = rnorm(n), z = rnorm(n), arm = factor(rep(c("a", "b"), n / 2)))
  d$time <- rexp(n, exp(d$x)) + 0.01; d$st <- rbinom(n, 1, 0.8); d$start <- d$time / 3; d$y <- rnorm(n)
  one <- function(f, ...) rforest(f, d, ntree = 40, seed = 1, rng = "core", ...)
  f <- one(Event(time, st) ~ x + z + arm)
  m <- unname(stats::quantile(d$time, 0.5))
  expect_equal(cindex(f)$concordance, cindex(as.double(predict(f, type = "risk", times = m)), d$time, d$st)$concordance)
  expect_gt(cindex(f, newdata = d)$concordance, cindex(f)$concordance)
  e <- one(Event(time, st, entry = start) ~ x + z + arm)
  expect_equal(e@entry, d$start); expect_null(f@entry)
  expect_error(cindex(e), "delayed entry")
  ipw <- function(fit) as.data.frame(adjusted_risk(fit, d, "arm", times = 0.5, method = "ipw", B = 0))$risk
  expect_equal(ipw(e), ipw(cox(Event(time, st, entry = start) ~ x + z + arm, d)))
  r <- one(y ~ x + z)
  for (k in list(function() cindex(r), function() assess(r, times = 0.5), function() roc_curve(r, data = d, times = 0.5)))
    expect_error(k(), "a regression forest predicts no risk of an event")
  g <- rforest(y ~ ., d[c("y", "x", "z")], ntree = 20, seed = 1, rng = "core")
  expect_identical(formula(g), y ~ x + z, ignore_attr = TRUE)
})

test_that("the bootstrap sample has n rows; the threshold of the minimal depth counts split nodes", {
  set.seed(9); d <- data.frame(x = rnorm(80), z = rnorm(80)); d$y <- d$x + rnorm(80)
  size <- function(...) colSums(matrix(rforest(y ~ x + z, d, ntree = 4, sample = "bootstrap", seed = 1, rng = "core", ...)@inbag, 80))
  expect_equal(size(), rep(80, 4)); expect_equal(size(sample_fraction = 0.5), rep(40, 4))
  f <- rforest(y ~ x + z, d, ntree = 1, sample = "none", nodesize = 12, seed = 1, rng = "core")
  t <- forest_tree(f, 1); D <- max(t$depth); inner <- t$depth[!t$leaf]
  p <- vapply(seq_len(D) - 1, function(k) 0.5^sum(inner < k) * (1 - 0.5^sum(inner == k)), 0)
  expect_equal(attr(min_depth(f), "threshold"), sum((seq_len(D) - 1) * p) + D * (1 - sum(p)))
})

test_that("a forest does not depend on the unit of the data", {
  set.seed(10); d <- data.frame(x = rnorm(80), z = rnorm(80), s = rep(0:2, length.out = 80), t = rexp(80), same = 0.1); d$y <- d$x + rnorm(80)
  k <- 2^-40; d$u <- d$y * k; d$v <- d$z * k
  fit <- function(f, ...) rforest(f, d, ntree = 10, seed = 1, rng = "core", ...)
  expect_identical(predict(fit(u ~ x + z), d) / k, predict(fit(y ~ x + z), d))
  expect_equal(unname(predict(fit(y ~ x + v), d)), unname(predict(fit(y ~ x + z), d)), tolerance = 0)
  expect_equal(predict(fit(Event(t, s) ~ x + z, cause_weights = c(k, 2 * k)), d, type = "cif", cause = 1), predict(fit(Event(t, s) ~ x + z, cause_weights = 1:2), d, type = "cif", cause = 1))
  expect_equal(nrow(forest_tree(fit(same ~ x + z), 1)), 1L)
})
