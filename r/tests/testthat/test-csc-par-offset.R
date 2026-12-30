# offset(), cause_offset, strata(), cluster() and robust = TRUE in csc() with a parametric baseline (ADR-026 addendum; decision of
# 2026-12-05). Oracle: survival::survreg per cause with the offset of that cause (shared + cause-specific) on the accelerated failure
# time scale, strata as `g + strata(g)` (a separate location and scale per stratum) and cluster(id); identities and an independent
# integral of the cumulative incidence need no oracle. Combinations with the other functions of the package: project rule 13.
skip_on_cran()   # long-running file: run with NOT_CRAN=true (tools/run_tests.R does)
skip_if_not_installed("survival")

par_off_data <- function(n = 300, seed = 5) {
  set.seed(seed)
  d <- data.frame(x = rnorm(n), g = factor(sample(c("a", "b"), n, TRUE)), o = runif(n, -0.5, 0.5), o2 = rnorm(n, 0, 0.3))
  t1 <- rweibull(n, 1.3, exp(1 - 0.5 * d$x - d$o)); t2 <- rweibull(n, 0.9, exp(1.5 + 0.3 * d$x - d$o2))
  cs <- runif(n, 0, 6)
  d$time <- pmin(t1, t2, cs)
  d$status <- ifelse(cs < pmin(t1, t2), 0L, ifelse(t1 < t2, 1L, 2L))
  d$entry <- pmin(0.3 * d$time, 0.4)
  d
}

test_that("offsets per cause agree with survreg (AFT Weibull and log-normal)", {
  d <- par_off_data()
  for (b in c("weibull", "lognormal")) {
    f <- csc(Event(time, status) ~ x + g + offset(o), d, baseline = b, scale = "AFT", cause_offset = list("2" = ~ o2))
    s1 <- survival::survreg(survival::Surv(time, status == 1) ~ x + g + offset(o), d, dist = b)
    s2 <- survival::survreg(survival::Surv(time, status == 2) ~ x + g + offset(o + o2), d, dist = b)
    for (k in 1:2) {
      s <- list(s1, s2)[[k]]
      expect_equal(unname(coef(f)[[k]][1:3]), unname(coef(s)), tolerance = 1e-7)
      expect_equal(f@models[[k]]@loglik, s$loglik[2L], tolerance = 1e-9)
      expect_equal(unname(sqrt(diag(vcov(f)[[k]]))[1:3]), unname(sqrt(diag(vcov(s)))[1:3]), tolerance = 1e-6)
    }
  }
})

test_that("offset 0 equals no offset; an offset x b0 equals the coefficient fixed at b0", {
  d <- par_off_data(); d$zero <- 0; d$xb <- 0.4 * d$x
  f0 <- csc(Event(time, status) ~ x, d, baseline = "weibull")
  fz <- csc(Event(time, status) ~ x + offset(zero), d, baseline = "weibull", cause_offset = list("1" = ~ zero))
  expect_identical(unname(unlist(coef(f0))), unname(unlist(coef(fz))))
  expect_identical(unname(predict(f0, d[1:4, ], times = c(1, 2))), unname(predict(fz, d[1:4, ], times = c(1, 2))))
  # the cumulative incidence with offset x b0 = an integral written from the Weibull PH hazards
  fo <- csc(Event(time, status) ~ offset(xb), d, baseline = "weibull")
  pr <- predict(fo, d[1:3, ], times = c(0.5, 2, 4), cause = 1)
  hz <- function(m, u, lp) { b <- m@coefficients; s <- exp(b[2]); exp(b[1] + lp) * s * u^(s - 1) }
  H <- function(m, u, lp) { b <- m@coefficients; s <- exp(b[2]); exp(b[1] + lp) * u^s }
  ref <- t(vapply(1:3, function(i) vapply(c(0.5, 2, 4), function(tt) stats::integrate(function(u)
    hz(fo@models[[1]], u, d$xb[i]) * exp(-H(fo@models[[1]], u, d$xb[i]) - H(fo@models[[2]], u, d$xb[i])), 0, tt,
    rel.tol = 1e-12)$value, numeric(1)), numeric(3)))
  expect_equal(unname(pr), ref, tolerance = 1e-5)
})

test_that("predictions need the offset variables in newdata and use them", {
  d <- par_off_data()
  f <- csc(Event(time, status) ~ x + offset(o), d, baseline = "gompertz", cause_offset = list("2" = ~ o2))
  expect_error(predict(f, d[1:2, c("x", "o")], times = 1), "offset of cause 2")
  expect_error(predict(f, d[1:2, c("x", "o2")], times = 1), "offset")
  nd <- d[1:2, ]; nd2 <- nd; nd2$o <- nd2$o + 1
  expect_false(isTRUE(all.equal(predict(f, nd, times = 2), predict(f, nd2, times = 2))))
  # the fitted rows use the offsets of the fit
  expect_equal(predict(f, times = 2)[1:2, ], predict(f, nd, times = 2)[1:2, ], tolerance = 1e-12)
  # cause-specific offset only (no shared offset): curves, plots
  g <- csc(Event(time, status) ~ x, d, baseline = "pwexp", cause_offset = list("1" = ~ o))
  expect_no_error(cif_data(g, newdata = d[1:2, ], times = c(1, 2)))
  cp <- cif_data(g, type = "profile", times = c(1, 2))
  expect_match(attr(cp, "description"), "offset at its sample mean")
  expect_no_error(with_null_device(hazard_plot(g)))
  expect_no_error(with_null_device(hazard_plot(g, type = "survival", newdata = d[1:2, ])))
  expect_no_error(with_null_device(cif_plot(g)))
})

test_that("parametric csc() with offsets works with the functions it meets (rule 13)", {
  d <- par_off_data()
  f <- csc(Event(time, status, entry = entry) ~ x + g + offset(o), d, baseline = c("weibull", "rp"),
           cause_offset = list("2" = ~ o2))
  out <- utils::capture.output(print(f))
  expect_true(any(grepl("Offset: offset(o) (all causes); cause 2: o2", out, fixed = TRUE)))
  expect_no_error(utils::capture.output(summary(f)))
  expect_length(residuals(f, type = "martingale"), 2L)
  # the marginal curve uses the offsets of the sample: equal to the mean of the predictions of the fitted rows
  cm <- cif_data(f, type = "marginal", times = c(1, 2), conf.int = FALSE)
  expect_equal(cm$cif[cm$cause == 1], unname(colMeans(predict(f, d, times = c(1, 2), cause = 1))), tolerance = 1e-12)
  expect_no_warning(cif_data(f, newdata = d[1:2, ], times = c(1, 2)))
  expect_no_error(cif_data(f, type = "unadjusted", times = c(1, 2)))
  expect_no_error(with_null_device(hazard_plot(f, type = "cumhaz", newdata = d[1:2, ])))
  expect_no_error(with_null_device(dist_plot(f)))
  expect_no_error(suppressWarnings(adjusted_risk(f, treatment = "g", times = 2, data = d, B = 20, seed = 1)))
  expect_error(cindex(f, times = 2, cause = 1), "delayed entry")
  expect_error(assess(f, times = 2, cause = 1), "landmark = s")      # delayed entry: measures from a later time
  expect_no_error(assess(f, data = d, times = 2, cause = 1, landmark = 1, measures = "brier"))
  expect_identical(class(update(f)), class(f))
  expect_error(time_effects(f), "Cox baseline")
  expect_error(ph_test(f), "Cox baseline")
  expect_error(csc(Event(time, status) ~ x, d, baseline = "weibull", cause_offset = list("3" = ~ o)), "causes")
  expect_error(csc(Event(time, status) ~ x + tt(x), d, baseline = "weibull"), "tt\\(\\)")
})

test_that("Cox csc with a cause-specific offset only and delayed entry gives curves (exact list matching)", {
  d <- par_off_data()
  f <- csc(Event(time, status, entry = entry) ~ x, d, cause_offset = list("1" = ~ o))
  expect_no_error(cif_data(f, type = "profile", times = c(1, 2), B = 0))
  expect_no_error(cif_data(f, newdata = d[1:2, ], times = c(1, 2), B = 0))
})

test_that("strata and clusters per cause agree with survreg (g + strata(g), cluster(id))", {
  d <- par_off_data(400, 7); set.seed(7)
  d$g3 <- factor(sample(c("a", "b", "c"), nrow(d), TRUE)); d$id <- sample(1:100, nrow(d), TRUE)
  f <- csc(Event(time, status) ~ x + offset(o) + strata(g3) + cluster(id), d, baseline = "weibull", scale = "AFT",
           cause_offset = list("2" = ~ o2))
  expect_true(f@robust)
  s <- list(survival::survreg(survival::Surv(time, status == 1) ~ x + g3 + strata(g3) + cluster(id) + offset(o), d, dist = "weibull"),
            survival::survreg(survival::Surv(time, status == 2) ~ x + g3 + strata(g3) + cluster(id) + offset(o + o2), d, dist = "weibull"))
  for (k in 1:2) {
    m <- f@models[[k]]; sk <- s[[k]]
    expect_equal(unname(coef(m)[c("x", "strata(g3)=b", "strata(g3)=c")]), unname(coef(sk)[c("x", "g3b", "g3c")]), tolerance = 1e-7)
    expect_equal(m@loglik, sk$loglik[2L], tolerance = 1e-9)
    expect_equal(sqrt(vcov(m)["x", "x"]), sqrt(vcov(sk)["x", "x"]), tolerance = 1e-7)            # robust, over the clusters
    expect_equal(sqrt(m@vcov_model["x", "x"]), sqrt(sk$naive.var[2L, 2L]), tolerance = 1e-7)    # model-based
  }
  out <- utils::capture.output(print(f))
  expect_true(any(grepl("Strata: strata(g3) (3 levels", out, fixed = TRUE)))
  expect_true(any(grepl("clustered on", out, fixed = TRUE)))
  expect_true(csc(Event(time, status) ~ x, d, baseline = "weibull", robust = TRUE)@robust)
  expect_error(csc(Event(time, status) ~ x, d, baseline = "weibull", robust = NA), "TRUE or FALSE")
})

test_that("parametric csc() with strata predicts per stratum and works with the functions it meets (rule 13)", {
  d <- par_off_data(); set.seed(9); d$g3 <- factor(sample(c("a", "b", "c"), nrow(d), TRUE))
  f <- csc(Event(time, status, entry = entry) ~ x + g + offset(o) + strata(g3), d, baseline = c("rp", "exponential"))
  # one cause alone equals parsurv() with the same strata and offset
  d$s1 <- as.integer(d$status == 1L)
  p1 <- parsurv(Event(time, s1, entry = entry) ~ x + g + offset(o) + strata(g3), d, baseline = "rp")
  expect_equal(unname(coef(f)[[1]]), unname(coef(p1)), tolerance = 1e-8)
  # the fitted rows and the same rows as newdata agree; the stratum changes the prediction
  expect_equal(predict(f, times = 2)[1:4, 1], predict(f, d[1:4, ], times = 2)[, 1], tolerance = 1e-12)
  nd <- d[1:2, ]; nd2 <- nd; nd2$g3 <- factor(ifelse(nd$g3 == "a", "b", "a"), levels = levels(d$g3))
  expect_false(isTRUE(all.equal(predict(f, nd, times = 2), predict(f, nd2, times = 2))))
  expect_error(predict(f, d[1:2, c("x", "g", "o")], times = 1), "strata variable")
  cp <- cif_data(f, times = c(1, 2))
  expect_equal(length(unique(cp$profile)), 3L)                                          # one typical profile per stratum
  cm <- cif_data(f, type = "marginal", times = c(1, 2), conf.int = FALSE)
  expect_equal(cm$cif[cm$cause == 2], unname(colMeans(predict(f, d, times = c(1, 2), cause = 2))), tolerance = 1e-12)
  expect_warning(cif_data(f, newdata = d[1:2, ], times = c(1, 2)), "did not converge")   # the spline baseline of cause 1
  expect_no_error(cif_data(f, type = "unadjusted", times = c(1, 2)))
  expect_length(residuals(f), 2L)
  expect_no_error(with_null_device(hazard_plot(f)))
  expect_no_error(with_null_device(hazard_plot(f, type = "survival", newdata = d[1:2, ])))
  expect_no_error(with_null_device(dist_plot(f)))
  expect_no_error(suppressWarnings(adjusted_risk(f, treatment = "g", times = 2, data = d, B = 20, seed = 1)))
  expect_error(assess(f, times = 2, cause = 1), "landmark = s")      # delayed entry: measures from a later time
  # this model (entry depends on the time in these data) gives some subjects probability 1 by time 1
  expect_error(assess(f, data = d, times = 2, cause = 1, landmark = 1, measures = "brier"), "no probability of being event-free")
  expect_error(cindex(f, times = 2, cause = 1), "delayed entry")
  expect_identical(class(update(f)), class(f))
})
