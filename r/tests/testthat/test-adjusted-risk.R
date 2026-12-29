skip_on_cran()   # time on CRAN; the continuous integration runs every test file
# adjusted_risk(): standardisation, inverse probability weighting, bootstrap and output

ar_data <- function(seed = 2, n = 400) {
  set.seed(seed)
  age <- rnorm(n)
  trt <- rbinom(n, 1, plogis(0.8 * age))
  t1 <- rexp(n, 0.2 * exp(-0.5 * trt + 0.7 * age)); t2 <- rexp(n, 0.1); cens <- runif(n, 0, 8)
  data.frame(time = pmin(t1, t2, cens), status = ifelse(cens < pmin(t1, t2), 0L, ifelse(t1 < t2, 1L, 2L)),
             dead = as.integer(pmin(t1, cens) == t1), time1 = pmin(t1, cens),
             trt = factor(trt, 0:1, c("control", "treated")), age = age)
}

test_that("the g-formula is the average of the predictions with the treatment set", {
  d <- ar_data()
  fit <- cox(Event(time1, dead) ~ trt + age, data = d)
  ar <- adjusted_risk(fit, d, "trt", times = c(1, 3), B = 0)
  for (l in c("control", "treated")) {
    nd <- d; nd$trt <- factor(l, levels = levels(d$trt))
    ref <- colMeans(1 - predict(fit, nd, times = c(1, 3), type = "survival"))
    expect_close(ar@risk$risk[ar@risk$level == l], ref, 1e-10)
  }
  cc <- ar@contrast
  expect_close(cc$difference, ar@risk$risk[ar@risk$level == "treated"] - ar@risk$risk[ar@risk$level == "control"], 1e-12)
  expect_true(all(cc$difference < 0))                 # treatment lowers the risk
})

test_that("IPW without covariates is Kaplan-Meier / Aalen-Johansen by group; weighted estimates agree with survival", {
  skip_if_not_installed("survival")
  d <- ar_data(3)
  fit <- cox(Event(time1, dead) ~ trt + age, data = d)
  ar <- adjusted_risk(fit, d, "trt", times = c(1, 3), method = "ipw", ps_formula = trt ~ 1, B = 0)
  for (l in c("control", "treated")) {
    s <- survival::survfit(survival::Surv(time1, dead) ~ 1, data = d[d$trt == l, ])
    expect_close(ar@risk$risk[ar@risk$level == l], 1 - summary(s, times = c(1, 3))$surv, 1e-10)
  }
  set.seed(1); w <- runif(nrow(d), 0.5, 2)
  s <- survival::survfit(survival::Surv(time1, dead) ~ 1, data = d, weights = w)
  expect_close(SurvX:::.ar_wcif(d$time1, d$dead, NULL, w, 1L, c(0.5, 1, 2, 4)), 1 - summary(s, times = c(0.5, 1, 2, 4))$surv, 1e-10)
  s2 <- survival::survfit(survival::Surv(time, factor(status, 0:2)) ~ 1, data = d, weights = w)
  ss <- summary(s2, times = c(0.5, 1, 2, 4))
  for (k in 1:2) expect_close(SurvX:::.ar_wcif(d$time, d$status, NULL, w, k, c(0.5, 1, 2, 4)), ss$pstate[, k + 1L], 1e-10)
})

test_that("the treatment model is logistic regression for two values", {
  d <- ar_data(4)
  X <- model.matrix(~ age, d)
  P <- SurvX:::.ar_mlogit(X, d$trt)
  g <- glm(trt ~ age, binomial, data = d)
  expect_close(P[, "treated"], fitted(g), 1e-6)
  expect_close(rowSums(P), rep(1, nrow(d)), 1e-12)
  d$arm <- factor(sample(c("a", "b", "c"), nrow(d), TRUE))
  P3 <- SurvX:::.ar_mlogit(model.matrix(~ age, d), d$arm)
  expect_close(colMeans(P3), as.numeric(table(d$arm)) / nrow(d), 1e-6)   # score equations: fitted = observed shares
})

test_that("both methods, competing risks, time_effects fits and balance", {
  d <- ar_data(5)
  fit <- cox(Event(time1, dead) ~ trt + age, data = d)
  ar <- adjusted_risk(fit, d, "trt", times = c(1, 3), method = "both", B = 0)
  expect_setequal(unique(ar@risk$method), c("gformula", "ipw"))
  expect_true(max(abs(ar@risk$risk[ar@risk$method == "gformula"] - ar@risk$risk[ar@risk$method == "ipw"])) < 0.1)
  b <- as.data.frame(ar, what = "balance")
  expect_true(abs(b$after[b$covariate == "age"]) < abs(b$before[b$covariate == "age"]))
  expect_output(print(ar), "Risk difference")
  expect_output(summary(ar), "No unmeasured confounding")
  for (f in list(fg(Event(time, status) ~ trt + age, data = d, cause = 1), csc(Event(time, status) ~ trt + age, data = d))) {
    a2 <- adjusted_risk(f, d, "trt", times = c(1, 3), B = 0)
    expect_identical(a2@kind, "competing")
    expect_true(all(a2@risk$risk >= 0 & a2@risk$risk <= 1))
  }
  te <- time_effects(fit, fix = list(trt = "log"))
  a3 <- adjusted_risk(te, d, "trt", times = c(1, 3), B = 0)
  nd <- d; nd$trt <- factor("treated", levels = levels(d$trt))
  expect_close(a3@risk$risk[a3@risk$level == "treated"], colMeans(1 - predict(te, nd, times = c(1, 3))), 1e-10)
  with_null_device(expect_no_error(plot(ar)))
  html <- tempfile(fileext = ".html")
  expect_message(report(ar, file = html), "report written")
  expect_true(any(grepl("g-formula", readLines(html))))
})

test_that("the bootstrap refits the model, is reproducible and leaves the RNG alone", {
  d <- ar_data(6, 250)
  fit <- cox(Event(time1, dead) ~ trt + age, data = d)
  set.seed(9); before <- runif(1); set.seed(9)
  a <- adjusted_risk(fit, d, "trt", times = c(1, 3), B = 30, seed = 4)
  expect_identical(runif(1), before)
  b <- adjusted_risk(fit, d, "trt", times = c(1, 3), B = 30, seed = 4)
  expect_identical(a@risk, b@risk)
  expect_identical(a@ok, 30L)
  expect_true(all(a@risk$lower <= a@risk$risk & a@risk$risk <= a@risk$upper))
  expect_true(all(is.finite(a@contrast$p)))
})

test_that("adjusted_risk() refuses what it cannot do", {
  d <- ar_data()
  fit <- cox(Event(time1, dead) ~ trt + age, data = d)
  expect_error(adjusted_risk(fit, d, "arm"), "column of data")
  expect_error(adjusted_risk(fit, d[1:100, ], "trt"), "does not match")
  expect_error(adjusted_risk(fit, d, "age"), "more than 10 values")
  expect_error(adjusted_risk(fit, d, "trt", B = 5), "at least 20")
  expect_error(adjusted_risk(km(Event(time1, dead) ~ 1, d), d, "trt"), "takes a model")
  d$other <- factor(sample(c("x", "y"), nrow(d), TRUE))
  expect_error(adjusted_risk(fit, d, "other"), "not a covariate")
})

test_that("a cap of the incidences at late times of the plotted curve is reported once and says the requested times are unaffected", {
  d <- survival::mgus2
  d$years <- ifelse(d$pstat == 0, d$futime, d$ptime) / 12
  d$status <- ifelse(d$pstat == 1, 1L, 2L * d$death)
  d$age10 <- (d$age - 60) / 10
  d <- d[complete.cases(d[, c("years", "status", "age10", "sex", "hgb", "mspike")]), ]
  fit <- csc(Event(years, status) ~ age10 + sex + hgb + mspike, d)
  w <- character()
  r <- withCallingHandlers(adjusted_risk(fit, d, treatment = "sex", times = c(5, 10), cause = 1, B = 0),
                           warning = function(x) { w <<- c(w, conditionMessage(x)); invokeRestart("muffleWarning") })
  expect_length(w, 1L)
  expect_match(w, "late times of the plotted curve")
  expect_match(w, "requested times are not affected")
  expect_true(all(is.finite(r@risk$risk)) || is.data.frame(r@risk))
})

test_that("a Fine-Gray model with frailty() is standardised and weighted for its own cause", {
  d <- ar_data(7, 300); d$id <- rep(1:60, 5)
  for (k in 1:2) {
    f <- fg(Event(time, status) ~ trt + age + frailty(id), data = d, cause = k)
    a <- adjusted_risk(f, d, "trt", times = c(1, 3), method = "both", B = 0)
    expect_identical(a@kind, "competing"); expect_identical(a@cause, as.integer(k))
    b <- adjusted_risk(fg(Event(time, status) ~ trt + age, data = d, cause = k), d, "trt", times = c(1, 3), method = "ipw", B = 0)
    expect_close(a@risk$risk[a@risk$method == "ipw"], b@risk$risk, 1e-12)
    nd <- d; nd$trt <- factor("treated", levels = levels(d$trt))
    expect_close(a@risk$risk[a@risk$method == "gformula" & a@risk$level == "treated"], colMeans(as.matrix(predict(f, nd, times = c(1, 3)))), 1e-10)
  }
})

test_that("a treatment model that separates the treatment values is named", {
  d <- ar_data(8, 200); d$q <- as.integer(d$trt) + d$age / 1000
  f <- cox(Event(time1, dead) ~ trt + age, data = d)
  expect_warning(adjusted_risk(f, d, "trt", times = 2, method = "ipw", ps_formula = trt ~ q, B = 0), "separate the treatment values completely")
  expect_error(adjusted_risk(f, d, "trt", times = 2, method = "ipw", ps_formula = trt ~ nope, B = 0), "ps_formula: not a column of data: nope")
})

test_that("a model with frailty() keeps its outcome and its case weights", {
  d <- ar_data(9, 300); d$id <- rep(1:60, 5); d$w <- rep(1:3, 100)
  for (k in 1:2) {
    f <- fg(Event(time, status) ~ trt + age + frailty(id), data = d, cause = k)
    expect_identical(f@status, as.integer(d$status)); expect_identical(f@nevent, sum(d$status == k))
    expect_close(cindex(f, times = 3, cause = k)$concordance, cindex(f, times = 3, cause = k, newdata = d)$concordance, 1e-12)
    expect_close(sum(as.data.frame(f, what = "frailty")$events), sum(d$status == k), 1e-12)
  }
  p <- parsurv(Event(time1, dead) ~ trt + age + frailty(id), data = d, weights = d$w)
  expect_identical(p@weights, as.double(d$w))
  rows <- sample(300)
  r <- SurvX:::.ar_refit(p, d[rows, ], environment(), rows)         # the weights follow the rows: the same data in another order
  expect_close(coef(r), coef(p), 1e-5)
})

test_that("the treatment model does not depend on the units of the covariates", {
  d <- ar_data(9, 300)
  go <- function(z) { d$age <- z; f <- cox(Event(time1, dead) ~ trt + age, data = d); adjusted_risk(f, d, "trt", times = 3, method = "ipw", B = 0)@risk$risk }
  want <- go(d$age)
  for (z in list(d$age * 1e-8, d$age * 1e8, d$age + 1e6)) expect_close(go(z), want, 1e-9)
})

test_that("a covariate that separates the treatment without a gap is named", {
  d <- ar_data(9, 300); d$trt <- as.integer(d$age > median(d$age))
  f <- cox(Event(time1, dead) ~ trt + age, data = d)
  expect_warning(adjusted_risk(f, d, "trt", times = 3, method = "ipw", B = 0), "separate the treatment values completely")
})

# ---- other target populations ----
.ar_data <- function(n = 300) {
  set.seed(8)
  d <- data.frame(z = rnorm(n), id = rep(seq_len(n / 5), each = 5))
  d$g <- factor(ifelse(runif(n) < plogis(0.8 * d$z), "b", "a")); d$arm <- factor(sample(c("low", "mid", "high"), n, TRUE), levels = c("low", "mid", "high"))
  t <- rexp(n, 0.25 * exp(0.4 * d$z - 0.4 * (d$g == "b"))); u <- rexp(n, 0.1); c <- runif(n, 1, 9)
  d$time <- pmin(t, u, c); d$status <- ifelse(c < pmin(t, u), 0L, ifelse(t < u, 1L, 2L)); d$any <- as.integer(d$status > 0)
  d
}

test_that("balancing weights, weighted estimates and the g-formula follow their definitions", {
  d <- .ar_data(); f <- csc(Event(time, status) ~ g + z, data = d); e <- fitted(glm(g ~ z, binomial, d, epsilon = 1e-14)); b <- d$g == "b"
  h <- list(ATT = e, ATC = 1 - e, overlap = e * (1 - e), matching = pmin(e, 1 - e))
  for (k in names(h)) {
    x <- adjusted_risk(f, d, "g", times = 3, method = "both", B = 0, estimand = k)
    w <- unname(h[[k]] / ifelse(b, e, 1 - e))
    expect_equal(weights(x), w, tolerance = 1e-8)
    s <- survival::survfit(survival::Surv(time, factor(status, 0:2)) ~ g, data = d, weights = w)
    want <- summary(s, times = 3)$pstate[, 2]
    expect_equal(x@risk$risk[x@risk$method == "ipw"], want, tolerance = 1e-8)
    who <- if (k == "ATT") as.numeric(b) else if (k == "ATC") as.numeric(!b) else h[[k]]
    m <- vapply(c("a", "b"), function(v) weighted.mean(predict(f, newdata = transform(d, g = factor(v, levels = c("a", "b"))), times = 3, cause = 1)[, 1], who), 0)
    expect_equal(x@risk$risk[x@risk$method == "gformula"], unname(m), tolerance = 1e-8)
    expect_true(all(is.finite(x@risk$se[x@risk$method == "ipw"])))
    expect_match(paste(capture.output(print(x)), collapse = " "), "Target population: the subjects")
  }
  expect_lt(max(abs(adjusted_risk(f, d, "g", times = 3, method = "ipw", B = 0, estimand = "overlap")@ps$smd$after)), 1e-10)
})

test_that("the weights go into other models, with the rows that the model did not use", {
  d <- .ar_data(); d$z[c(4, 9)] <- NA
  x <- adjusted_risk(cox(Event(time, any) ~ g + z, d), d, "g", times = 3, method = "ipw", B = 0, estimand = "overlap")
  d$w <- weights(x)
  expect_identical(which(is.na(d$w)), c(4L, 9L))
  expect_true(is.finite(coef(cox(Event(time, any) ~ g + z + cluster(id), d, weights = d$w))[1L]))
  a <- as.data.frame(x, what = "weights")
  expect_named(a, c("row", "level", "ps_a", "ps_b", "weight")); expect_equal(a$ps_a + a$ps_b, rep(1, 298))
})

test_that("the bootstrap standard error of every target population is near the analytic one", {
  skip_on_cran()
  d <- .ar_data(); f <- cox(Event(time, any) ~ g + z, d)
  for (k in c("ATE", "ATT", "overlap", "matching")) {
    a <- adjusted_risk(f, d, "g", times = 3, method = "ipw", B = 0, estimand = k); b <- adjusted_risk(f, d, "g", times = 3, method = "ipw", B = 300, seed = 1, rng = "core", estimand = k)
    expect_equal(a@contrast$difference, b@contrast$difference, tolerance = 1e-12)
    expect_lt(abs(a@contrast$se / b@contrast$se - 1), 0.15)
  }
})

test_that("figures of the treatment model draw with both engines and every part can be left out", {
  d <- .ar_data(); grDevices::pdf(NULL); on.exit(grDevices::dev.off())
  two <- adjusted_risk(cox(Event(time, any) ~ g + z, d), d, "g", times = 3, method = "ipw", B = 0, estimand = "matching")
  three <- adjusted_risk(cox(Event(time, any) ~ arm + z + g, d, weights = rep(1:2, 150)), d, "arm", times = 3, method = "all", B = 0, estimand = "ATT", focal = "mid")
  for (x in list(two, three)) for (w in c("propensity", "balance")) {
    expect_no_error(plot(x, which = w))
    expect_no_error(plot(x, which = w, reference = FALSE, legend = FALSE, title = "T", subtitle = NULL, xlab = "u", ylab = NULL, caption = NULL, col = c("red", "blue"), lwd = 1))
    if (requireNamespace("ggplot2", quietly = TRUE)) {
      expect_s3_class(ggplot2::autoplot(x, which = w), "ggplot")
      expect_no_error(ggplot2::ggplot_build(ggplot2::autoplot(x, which = w, reference = FALSE, legend = FALSE, caption = NULL)))
    }
  }
  expect_no_error(plot(three)); f <- tempfile(fileext = ".html"); report(three, file = f)
  expect_match(paste(readLines(f), collapse = " "), "the subjects with arm = mid")
})

test_that("calls that have no meaning for the target population are refused with the reason", {
  d <- .ar_data(); f <- cox(Event(time, any) ~ g + arm + z, d); call <- function(...) adjusted_risk(f, d, ..., times = 3, B = 0)
  expect_error(call("g", focal = "b"), "it has no meaning with estimand = \"ATE\"")
  expect_error(call("g", estimand = "ATT", focal = "k"), "focal must be one of: a, b")
  expect_error(call("arm", estimand = "ATT"), "needs focal")
  expect_error(call("g", estimand = "overlap", method = "ipw", trim = 0.01), "no extreme values to truncate")
  x <- call("g")
  expect_error(weights(x), "no treatment model"); expect_error(as.data.frame(x, what = "weights"), "no treatment model"); expect_error(plot(x, which = "balance"), "this result has none")
})
