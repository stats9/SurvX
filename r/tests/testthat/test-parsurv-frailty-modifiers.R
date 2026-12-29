# parsurv(... + frailty(id)) with case weights, offset(), strata() and covariates of the shape parameters (anc), fitted by the
# core sc_par_frailty2: identity with the former path without modifiers, whole-number weights equal to replicated rows, an
# offset equal to a fixed coefficient, the marginal likelihood (Klein 1992) evaluated independently at the estimates, and
# predictions of a new cluster against (1 + theta H)^(-1/theta).
skip_on_cran()   # long-running file: run with NOT_CRAN=true (tools/run_tests.R does)

pfm_data <- function() {
  set.seed(31); C <- 80; m <- 5; n <- C * m
  cl <- rep(0:(C - 1), each = m); z <- rgamma(C, 1 / 0.6, 1 / 0.6)[cl + 1]
  d <- data.frame(x1 = rnorm(n), x2 = rbinom(n, 1, 0.5), g = factor(rbinom(n, 1, 0.5)), cl = cl)
  k <- ifelse(d$g == "1", 1.6, 1.1); lam <- 0.1 * ifelse(d$g == "1", 1.5, 1)
  t <- (-log(runif(n)) / (lam * z * exp(0.5 * d$x1 - 0.4 * d$x2)))^(1 / k); cn <- runif(n, 1, 9)
  d$time <- pmin(t, cn); d$status <- as.integer(t <= cn); d$w <- 1L + (seq_len(n) %% 3L); d$o <- 0.3 * d$x2
  d
}

test_that("without modifiers the fit is bit-identical to the former sc_par_frailty path", {
  d <- pfm_data(); X <- as.matrix(d[, c("x1", "x2")]); C <- 80L
  for (cs in list(c("weibull", "PH"), c("lognormal", "AFT"), c("rp", "PH"))) {
    f <- parsurv(Event(time, status) ~ x1 + x2 + frailty(cl), d, baseline = cs[1], scale = cs[2])
    kn <- f@base@knots
    b0 <- SurvX:::.par_fit(d$time, d$status, NULL, X, cs[1], cs[2], NULL, 200L, 1e-10, kn)
    init <- c(unname(b0$theta), log(0.5)); P <- length(init)
    r <- .C(SurvX:::SX_par_frailty, nrow(d), 2L, SurvX:::.par_dists[[cs[1]]], as.integer(cs[2] == "AFT"), length(kn),
            if (length(kn)) kn else double(1), d$time, d$status, as.double(t(X)), as.integer(d$cl), C, init, 200L, 1e-10,
            theta = double(P), var = double(P * P), info_d = double(3), info_i = integer(4), shape = double(C), rate = double(C),
            rc = integer(1), NAOK = TRUE, PACKAGE = "SurvX")
    expect_identical(r$theta[seq_len(P - 1L)], unname(f@coefficients), info = cs[1])
    expect_identical(r$var, as.double(t(unname(f@vcov_full))), info = cs[1])
    expect_identical(r$info_d[2L], f@loglik)
    expect_identical(c(r$shape, r$rate), c(f@shape, f@rate))
  }
})

test_that("whole-number weights equal replicated rows; an offset equals a fixed coefficient", {
  d <- pfm_data(); dr <- d[rep(seq_len(nrow(d)), d$w), ]
  for (cs in list(c("weibull", "PH"), c("loglogistic", "AFT"), c("pwexp", "PH"))) {
    fw <- parsurv(Event(time, status) ~ x1 + x2 + frailty(cl), d, baseline = cs[1], scale = cs[2], weights = d$w,
                  cuts = c(1, 2.5))
    fr <- parsurv(Event(time, status) ~ x1 + x2 + frailty(cl), dr, baseline = cs[1], scale = cs[2], cuts = c(1, 2.5))
    expect_equal(fw@coefficients, fr@coefficients, tolerance = 1e-8)
    expect_equal(fw@theta, fr@theta, tolerance = 1e-8)
    expect_equal(fw@vcov_full, fr@vcov_full, tolerance = 1e-7)
    expect_equal(fw@loglik, fr@loglik, tolerance = 1e-10)
    expect_equal(predict(fw, d[1:4, ], times = c(1, 3)), predict(fr, d[1:4, ], times = c(1, 3)), tolerance = 1e-8)
    f0 <- parsurv(Event(time, status) ~ x1 + x2 + frailty(cl), d, baseline = cs[1], scale = cs[2], cuts = c(1, 2.5))
    d$ob <- f0@coefficients[["x2"]] * d$x2
    fo <- parsurv(Event(time, status) ~ x1 + offset(ob) + frailty(cl), d, baseline = cs[1], scale = cs[2], cuts = c(1, 2.5))
    expect_equal(fo@coefficients, f0@coefficients[names(fo@coefficients)], tolerance = 1e-7)
    expect_equal(fo@loglik, f0@loglik, tolerance = 1e-9)
    expect_equal(predict(fo, d[1:4, ], times = c(1, 3)), predict(f0, d[1:4, ], times = c(1, 3)), tolerance = 1e-7)
  }
})

test_that("strata, shape covariates, offset and non-integer weights: the marginal likelihood at the estimates", {
  d <- pfm_data(); n <- nrow(d)
  set.seed(4); wf <- runif(n, 0.2, 2.5); gi <- as.integer(d$g == "1")
  # Weibull PH: H = exp(u) t^k, u = b0 + b1 x1 + offset + gam g, log k = s + z1 x2 + z2 g (Klein 1992, the frailty integrated out)
  nll <- function(th, w) {
    u <- th[1] + th[2] * d$x1 + d$o + th[3] * gi; k <- exp(th[4] + th[5] * d$x2 + th[6] * gi); theta <- exp(th[7])
    H <- exp(u) * d$time^k; logh <- u + log(k) + (k - 1) * log(d$time)
    Lam <- tapply(w * H, d$cl, sum); D <- tapply(w * d$status, d$cl, sum)
    -(sum(w * d$status * logh) + sum(D * log(theta) + lgamma(1 / theta + D) - lgamma(1 / theta)) - sum((1 / theta + D) * log1p(theta * Lam)))
  }
  for (w in list(NULL, wf)) {
    f <- parsurv(Event(time, status) ~ x1 + offset(o) + strata(g) + frailty(cl), d, weights = w, anc = list(shape = ~ x2))
    expect_identical(names(f@coefficients), c("(Intercept)", "x1", "strata(g)=1", "log(shape)", "log(shape):x2", "log(shape):strata(g)=1"))
    th <- c(unname(f@coefficients), log(f@theta))
    ww <- if (is.null(w)) rep(1, n) else w
    expect_equal(-nll(th, ww), f@loglik, tolerance = 1e-10)
    gr <- vapply(seq_along(th), function(j) { h <- 1e-5; e <- replace(numeric(7), j, h); (nll(th + e, ww) - nll(th - e, ww)) / (2 * h) }, 0)
    expect_lt(max(abs(gr)), 1e-4)
    # a new cluster: S = (1 + theta H)^(-1/theta), H of the stratum, shape covariate and offset of the row
    nd <- data.frame(x1 = c(0.2, -1), x2 = c(1, 0), o = c(0.1, 0), g = c("0", "1"), cl = c(3, 7))
    u <- th[1] + th[2] * nd$x1 + nd$o + th[3] * (nd$g == "1"); k <- exp(th[4] + th[5] * nd$x2 + th[6] * (nd$g == "1"))
    H <- exp(u) * cbind(1^k, 3^k)
    expect_equal(unname(predict(f, nd, times = c(1, 3))), (1 + f@theta * H)^(-1 / f@theta), tolerance = 1e-10)
    expect_equal(unname(predict(f, nd, times = c(1, 3), frailty = "conditional")), exp(-H), tolerance = 1e-10)
    # the frame of the clusters: weighted events; posterior shape 1/theta + weighted events
    fr <- as.data.frame(f, what = "frailty")
    expect_equal(fr$events, unname(as.vector(tapply(ww * d$status, d$cl, sum))), tolerance = 1e-12)
    expect_equal(fr$n, unname(as.vector(table(d$cl))))
    expect_equal(f@shape, 1 / f@theta + fr$events, tolerance = 1e-9)
    expect_equal(fr$frailty, f@shape / f@rate, tolerance = 1e-12)
    ki <- match(as.character(nd$cl), f@cluster)
    expect_equal(unname(predict(f, nd, times = c(1, 3), frailty = "cluster")), (f@rate[ki] / (f@rate[ki] + H))^f@shape[ki],
                 tolerance = 1e-10)
  }
})

test_that("printing, generics, update and messages of a frailty model with modifiers", {
  d <- pfm_data()
  f <- parsurv(Event(time, status) ~ x1 + x2 + offset(o) + strata(g) + frailty(cl), d, weights = d$w, anc = list(shape = ~ x1))
  out <- utils::capture.output(print(f))
  expect_true(any(grepl("Model includes: case weights (the posterior frailties use the weighted events); offset(o); covariates of the shape parameter shape", out, fixed = TRUE)))
  expect_true(any(grepl("Strata and covariates of the shape parameters", out, fixed = TRUE)))
  expect_no_error(utils::capture.output(summary(f)))
  expect_equal(attr(logLik(f), "df"), length(coef(f)) + 1L)
  expect_s3_class(as.data.frame(f, what = "frailty"), "data.frame")
  u <- update(f, . ~ . - x2)
  expect_true(S7::S7_inherits(u, SurvX:::FrailtyFit))
  expect_identical(names(u@coefficients), setdiff(names(f@coefficients), "x2"))
  expect_error(predict(f, data.frame(x1 = 0, x2 = 1, g = "0"), times = 1), "offset(o)", fixed = TRUE)
  expect_error(predict(f, data.frame(x1 = 0, x2 = 1, o = 0, g = "5"), times = 1), "strata that are not in the data", fixed = TRUE)
  expect_error(predict(f, data.frame(x1 = 0, x2 = 1, o = 0, g = "0", cl = 999), times = 1, frailty = "cluster"),
               "unknown cluster(s) in newdata", fixed = TRUE)
  expect_error(plot(f, which = "survival"), "needs newdata for a model with an offset()", fixed = TRUE)
  expect_no_error(with_null_device(plot(f, which = "survival", newdata = d[1, ])))
  expect_error(cif_data(f), "does not take a model with frailty()", fixed = TRUE)
  expect_error(ph_test(f), "not available for models with frailty()", fixed = TRUE)
  expect_no_error(utils::capture.output(adjusted_risk(f, d, treatment = "x2", times = 3)))
  expect_no_error(cindex(f, times = 3))
  expect_error(parsurv(Event(time, status) ~ x1 + frailty(cl), d, robust = TRUE), "cannot be combined with robust = TRUE", fixed = TRUE)
  expect_error(parsurv(Event(time, status, entry = time / 3) ~ x1 + frailty(cl), d), "cannot be combined with delayed entry", fixed = TRUE)
  expect_error(parsurv(Event(time, status) ~ x1 + frailty(cl), d, baseline = "exponential", anc = list(shape = ~ x1)),
               "the exponential model has no shape parameter", fixed = TRUE)
})

test_that("update() keeps strata(), cluster() and frailty() terms of the formula", {
  d <- pfm_data()
  fc <- cox(Event(time, status) ~ x1 + x2 + strata(g), d)
  u <- update(fc, . ~ . - x2)
  expect_identical(u@strata_levels, fc@strata_levels)
  expect_identical(names(coef(u)), "x1")
  ff <- cox(Event(time, status) ~ x1 + x2 + frailty(cl), d)
  expect_true(S7::S7_inherits(update(ff, . ~ . - x2), SurvX:::FrailtyFit))
  fn <- function() { dd <- d; m <- cox(Event(time, status) ~ x1 + cluster(cl), dd); update(m, . ~ . + x2) }
  expect_true(isTRUE(fn()@robust))
  expect_identical(update(fc, ties = "breslow", evaluate = FALSE)$ties, "breslow")
})
