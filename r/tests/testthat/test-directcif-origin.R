skip_on_cran()   # time on CRAN; the continuous integration runs every test file
# Covariates far from 0, missing values in newdata and the checks of directcif().

origin_data <- function(n = 300, seed = 5) {
  set.seed(seed)
  x <- rnorm(n); s <- sample(c("u", "v"), n, TRUE)
  t1 <- rexp(n, 0.12 * exp(0.4 * x)); t2 <- rexp(n, 0.1); cc <- runif(n, 2, 20); time <- pmin(t1, t2, cc)
  st <- ifelse(time == cc, 0L, ifelse(time == t1, 1L, 2L))
  st3 <- ifelse(st == 2L & runif(n) < 0.5, 3L, st)
  data.frame(time, st, st3, x, z = rnorm(n), s, en = time * runif(n, 0, 0.4), w = runif(n, 0.5, 2), id = rep(1:60, length.out = n), o = rnorm(n, 0, 0.1))
}

test_that("a covariate far from 0 gives the fit of the centred covariate", {
  d <- origin_data(800); far <- d; far$x <- d$x + 1e4
  near <- d[1:4, ]; nf <- far[1:4, ]
  calls <- list(
    function(d) directcif(Event(time, st) ~ x + z, d),
    function(d) directcif(Event(time, st) ~ x + z, d, link = "GOR", baseline = c("gompertz", "weibull")),
    function(d) directcif(Event(time, st) ~ x + z, d, link = "PO", baseline = "spline", tvc = ~ x),
    function(d) directcif(Event(time, st) ~ x + strata(s), d, baseline = "weibull"),
    function(d) directcif(Event(time, st, entry = en) ~ x + z + strata(s) + cluster(id) + offset(o), d, weights = d$w),
    function(d) directcif(Event(time, st) ~ x + z, d, estimation = "weighted", link = "PO"),
    function(d) directcif(Event(time, st, entry = en) ~ x + strata(s) + cluster(id), d, estimation = "weighted", baseline = "weibull", weights = d$w),
    function(d) directcif(Event(time, st) ~ x + z, d, estimation = "weighted", baseline = "spline", tvc = ~ x, censoring = ~ z),
    function(d) directcif(Event(time, st) ~ x + z, d, estimation = "constrained", cond = "weibull"),
    function(d) directcif(Event(time, st3) ~ x + z, d, estimation = "constrained", cond = "weibull", timing = ~ x, robust = TRUE))
  for (i in seq_along(calls)) {
    a <- calls[[i]](d); b <- calls[[i]](far)
    expect_true(a@converged && b@converged, info = paste("call", i))
    expect_equal(b@loglik, a@loglik, tolerance = 1e-10, info = paste("call", i))
    j <- grep(":(x|z)$", names(coef(a)))
    j <- j[!grepl("gamma|time_|shape_", names(coef(a))[j])]
    if (i != 3 && i != 8) {                       # with tvc the coefficient of x is the effect at gamma's origin
      expect_equal(coef(b)[j], coef(a)[j], tolerance = 1e-6, info = paste("call", i))
      expect_equal(vcov(b)[j, j], vcov(a)[j, j], tolerance = 1e-5, info = paste("call", i))
    }
    pa <- predict(a, near, times = c(2, 8), se = TRUE); pb <- predict(b, nf, times = c(2, 8), se = TRUE)
    expect_equal(pb$cif, pa$cif, tolerance = 1e-6, info = paste("call", i))
    expect_equal(pb$se, pa$se, tolerance = 1e-4, info = paste("call", i))
  }
})

test_that("the maximum for far covariates is the shifted maximum, with the variance of the shifted baseline", {
  d <- origin_data(); far <- d; far$x <- d$x + 1000
  a <- directcif(Event(time, st) ~ x, d); b <- directcif(Event(time, st) ~ x, far)
  J <- diag(6); J[2, 3] <- -1000; J[5, 6] <- -1000        # log_tau = log_tau_c - 1000 beta
  expect_equal(unname(coef(b)), drop(J %*% coef(a)), tolerance = 1e-7)
  expect_equal(unname(vcov(b)), J %*% unname(vcov(a)) %*% t(J), tolerance = 1e-6)
  b2 <- directcif(Event(time, st) ~ x, far, init = coef(b))    # starting values on the scale of the covariate itself
  expect_lte(b2@iterations, 2L); expect_equal(b2@loglik, b@loglik, tolerance = 1e-12)
})

test_that("baselines that depend on the origin give a warning", {
  d <- origin_data(); d$year <- 2000 + d$x
  expect_warning(directcif(Event(time, st) ~ year, d, baseline = "mix_weibull"), "year lies far from 0")
  expect_warning(directcif(Event(time, st) ~ year, d, baseline = c("mix_weibull", "gompertz"), estimation = "constrained", cond = "weibull"), "year lies far from 0")
  expect_no_warning(directcif(Event(time, st) ~ x, d, baseline = "mix_weibull"))
  expect_no_warning(directcif(Event(time, st) ~ year, d))
})

test_that("a missing covariate gives a missing prediction", {
  d <- origin_data(); nd <- data.frame(x = c(NA, 1), z = 0)
  fits <- list(directcif(Event(time, st) ~ x + z, d), directcif(Event(time, st) ~ x + z, d, baseline = "spline", tvc = ~ x),
               directcif(Event(time, st) ~ x + z, d, estimation = "weighted", baseline = "weibull"),
               directcif(Event(time, st) ~ x + z, d, estimation = "constrained", cond = "weibull"),
               directcif(Event(time, st3) ~ x + z, d, estimation = "constrained", cond = "weibull", timing = ~ x))
  for (f in fits) for (ty in c("cif", "rmtl")) {
    p <- predict(f, nd, times = c(1, 5), type = ty, se = TRUE)
    expect_true(all(is.na(p[[1]][1, ])) && all(is.na(p$se[1, ])))
    expect_true(all(is.finite(p[[1]][2, ])) && all(is.finite(p$se[2, ])))
  }
})

test_that("invalid input is refused with its reason", {
  d <- origin_data(); F <- Event(time, st) ~ x
  D <- function(...) directcif(F, d, ...)
  gap <- d; gap$st[gap$st == 2L] <- 3L
  expect_error(directcif(F, gap), "no events of cause 2; number the causes")
  expect_true(directcif(F, gap, estimation = "weighted", cause = 3)@converged)
  expect_error(D(weights = rep(0, nrow(d))), "weights: the events of cause 1, 2 have the weight 0")
  expect_error(D(baseline = mean), "baseline must be the name of a baseline")
  expect_error(D(link = data.frame(a = 1)), "link must be")
  for (e in c("weighted", "constrained")) {
    expect_error(D(link = c("PH", "PO", "PH"), estimation = e), "link must be one value for all causes or one per cause")
    expect_error(D(baseline = rep("gompertz", 3), estimation = e), "baseline must be one name for all causes or one per cause")
    expect_error(do.call(directcif, list(F, d, estimation = e, cause = 1.5)), "cause must be a whole number")
  }
  expect_error(D(baseline = "spline", knots = c(2, 1, 0), estimation = "weighted"), "knots must be two or more log times")
  expect_error(D(cond = "zz", estimation = "constrained"), "cond must be one of")
  expect_error(D(cond = c("weibull", "weibull"), estimation = "constrained"), "cond must be one name")
  f <- D()
  expect_error(predict(f, times = 1, cause = 1:2), "number of one cause")
  expect_error(predict(f, times = 1, cause = 1:2, type = "rmtl"), "number of one cause")
  expect_error(predict(f, d[0, ], times = 1), "newdata has no rows")
  expect_error(cif_data(f, d[0, ]), "newdata has no rows")
  expect_error(predict(parsurv(Event(time, st == 1) ~ x, d), d[0, ], times = 1), "newdata has no rows")
})

test_that("anova() compares nested direct models only", {
  d <- origin_data(); D <- function(f = Event(time, st) ~ x, ...) directcif(f, d, ...); big <- Event(time, st) ~ x + z
  expect_equal(anova(D(), D(big))$Df[2L], 2)
  a <- anova(D(), D(baseline = "gompertz3"))
  expect_true(a$Df[2L] == 2 && a$Chisq[2L] >= 0)
  expect_no_error(anova(D(baseline = "weibull"), D(baseline = "spline")))
  C <- function(...) D(estimation = "constrained", ...)
  expect_no_error(anova(C(cond = "weibull"), C(cond = "weibull", timing = ~ x)))
  expect_error(anova(D(), D(big, baseline = "weibull")), "gompertz/gompertz distribution is not a special case")
  expect_error(anova(D(baseline = "spline", df = 2), D(big, baseline = "spline")), "different knots")
  expect_error(anova(C(cond = "weibull"), C(big, cond = "lognormal")), "different time distributions \\(cond\\)")
  expect_error(anova(D(baseline = "spline", tvc = ~ x), D(big, baseline = "spline")), "are missing from the larger model")
})

test_that("the curve of another cause of a weighted fit has the offset of that cause", {
  d <- origin_data(); d$o <- d$z / 10; d$w <- 1 + d$z^2
  D <- function(...) directcif(Event(time, st) ~ x + offset(o), d, estimation = "weighted", ...)
  one <- D(cause_offset = list("1" = ~ log(w))); two <- D(cause = 2)
  for (nd in list(NULL, data.frame(x = c(0, 1), o = 0.1, w = c(2, 3))))
    expect_equal(cif_data(one, nd, cause = 2, times = c(1, 5))$cif, cif_data(two, nd, cause = 2, times = c(1, 5))$cif, tolerance = 1e-6)
})

test_that("nearly collinear covariates and the unit of time do not change the model", {
  d <- origin_data(); set.seed(1); d$e <- rnorm(nrow(d)); d$y <- d$x + 1e-5 * d$e; far <- d; far$time <- d$time * 1e12
  for (a in list(list(), list(estimation = "weighted"), list(estimation = "constrained", cond = "weibull"))) {
    D <- function(f, data) do.call(directcif, c(list(f, data), a))
    f <- D(Event(time, st) ~ x + e, d); g <- D(Event(time, st) ~ x + y, d); h <- D(Event(time, st) ~ x + e, far)
    expect_true(g@converged && h@converged)
    expect_equal(g@loglik, f@loglik, tolerance = 1e-10)
    expect_equal(unname(coef(g)["1:y"]) * 1e-5, unname(coef(f)["1:e"]), tolerance = 1e-5)
    expect_equal(sqrt(vcov(g)["1:y", "1:y"]) * 1e-5, sqrt(vcov(f)["1:e", "1:e"]), tolerance = 1e-4)
    expect_equal(coef(h)["1:x"], coef(f)["1:x"], tolerance = 1e-7)
  }
})
