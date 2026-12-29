# covariates on very large or very small scales, and collinear covariates

sc_data <- function(n = 400, seed = 21) {
  set.seed(seed)
  x1 <- rnorm(n); x2 <- rbinom(n, 1, 0.5)
  t1 <- rexp(n, 0.3 * exp(0.5 * x1 - 0.4 * x2)); t2 <- rexp(n, 0.2); cen <- runif(n, 0, 6)
  time <- pmin(t1, t2, cen); status <- ifelse(time == cen, 0L, ifelse(time == t1, 1L, 2L))
  data.frame(time = time, status = status, dead = as.integer(status > 0), x1 = x1, x2 = x2)
}

test_that("fits do not depend on the scale of a covariate", {
  d <- sc_data()
  for (k in c(1e6, 1e-6, 37)) {
    dk <- transform(d, x1 = x1 * k)
    a <- cox(Event(time, dead) ~ x1 + x2, d); b <- cox(Event(time, dead) ~ x1 + x2, dk)
    expect_true(b@converged)
    expect_equal(unname(coef(b)) * c(k, 1), unname(coef(a)), tolerance = 1e-8)
    expect_equal(unname(sqrt(diag(vcov(b)))) * c(k, 1), unname(sqrt(diag(vcov(a)))), tolerance = 1e-8)
    a <- fg(Event(time, status) ~ x1 + x2, d); b <- fg(Event(time, status) ~ x1 + x2, dk)
    expect_equal(unname(coef(b)) * c(k, 1), unname(coef(a)), tolerance = 1e-8)
    for (bl in c("weibull", "lognormal", "gengamma")) {
      a <- parsurv(Event(time, dead) ~ x1 + x2, d, baseline = bl); b <- parsurv(Event(time, dead) ~ x1 + x2, dk, baseline = bl)
      expect_true(b@converged)
      expect_equal(b@loglik, a@loglik, tolerance = 1e-8)
      expect_equal(predict(b, dk[1:8, ], times = c(1, 2)), predict(a, d[1:8, ], times = c(1, 2)), tolerance = 1e-6)
    }
    a <- cure(Event(time, dead) ~ x1, d, cure = ~ x1); b <- cure(Event(time, dead) ~ x1, dk, cure = ~ x1)
    expect_equal(b@loglik, a@loglik, tolerance = 1e-8)
    expect_equal(predict(b, dk[1:8, ], times = c(1, 2)), predict(a, d[1:8, ], times = c(1, 2)), tolerance = 1e-6)
  }
})

test_that("collinear or constant covariates stop with a clear message", {
  d <- sc_data(); d$x3 <- 2 * d$x1; d$one <- 1
  expect_error(cox(Event(time, dead) ~ x1 + x3, d), "linear combination.*x3")
  expect_error(parsurv(Event(time, dead) ~ x1 + x3 + x2, d), "x3")
  expect_error(cox(Event(time, dead) ~ x1 + one, d), "constant.*one")
  expect_error(cure(Event(time, dead) ~ x1, d, cure = ~ x1 + x3), "cured fraction.*x3")
  expect_no_error(cox(Event(time, dead) ~ x1 + x2, d))
})

# conditioning of the covariates and of the time unit (scaling.hpp condition_columns(), parametric.hpp ParUnit)
hard_data <- function() {
  set.seed(4); n <- 300L
  x <- rnorm(n); z <- rnorm(n); id <- rep(1:30, 10)
  t <- rexp(n, exp(0.4 * x - 0.2 * z + 0.6 * rnorm(30)[id])); cc <- rexp(n, 0.4)
  data.frame(t = pmin(t, cc) + 0.01, e = as.integer(t <= cc), s = ifelse(t <= cc, sample(1:2, n, TRUE), 0L), x = x, z = z, id = id)
}
hard_fits <- list(
  cox = function(f, d) cox(as.formula(paste("Event(t, e) ~", f)), d), fg = function(f, d) fg(as.formula(paste("Event(t, s) ~", f)), d),
  weibull = function(f, d) parsurv(as.formula(paste("Event(t, e) ~", f)), d),
  gompertz = function(f, d) parsurv(as.formula(paste("Event(t, e) ~", f)), d, baseline = "gompertz"),
  cox_frailty = function(f, d) cox(as.formula(paste("Event(t, e) ~", f, "+ frailty(id)")), d),
  par_frailty = function(f, d) parsurv(as.formula(paste("Event(t, e) ~", f, "+ frailty(id)")), d))
test_that("a shift or a change of unit of a covariate leaves its effect and standard error unchanged", {
  d <- hard_data()
  for (m in names(hard_fits)) {
    a <- hard_fits[[m]]("x + z", d)
    for (k in c(1e3, 1e6, 1e8)) {
      b <- hard_fits[[m]]("x + z", transform(d, x = x + k))
      expect_equal(coef(b)[c("x", "z")], coef(a)[c("x", "z")], tolerance = 1e-6, info = paste(m, k))
      expect_equal(vcov(b)[c("x", "z"), c("x", "z")], vcov(a)[c("x", "z"), c("x", "z")], tolerance = 1e-5, info = paste(m, k))
    }
    for (k in c(1e-8, 1e8)) {
      b <- hard_fits[[m]]("x + z", transform(d, x = x * k))
      expect_equal(coef(b)[["x"]] * k, coef(a)[["x"]], tolerance = 1e-5, info = paste(m, k))
      expect_equal(vcov(b)["x", "x"] * k^2, vcov(a)["x", "x"], tolerance = 1e-5, info = paste(m, k))
    }
  }
})
test_that("nearly collinear covariates that are accepted are fitted accurately", {
  d <- hard_data()
  for (m in names(hard_fits)) {
    a <- hard_fits[[m]]("x + z", d)
    for (eps in c(1e-3, 1e-5, 1e-6)) {
      b <- hard_fits[[m]]("x + y", transform(d, y = x + eps * z))
      expect_equal(coef(b)[["y"]] * eps, coef(a)[["z"]], tolerance = 1e-6, info = paste(m, eps))
      expect_equal(vcov(b)["y", "y"] * eps^2, vcov(a)["z", "z"], tolerance = 1e-6, info = paste(m, eps))
    }
  }
})
test_that("a Gompertz fit does not depend on the unit of time", {
  d <- hard_data()
  a <- parsurv(Event(t, e) ~ x + z, d, baseline = "gompertz")
  for (k in c(365.25, 1e6, 1e12)) {
    b <- parsurv(Event(t, e) ~ x + z, transform(d, t = t * k), baseline = "gompertz")
    expect_true(b@converged)
    expect_equal(coef(b)[c("x", "z")], coef(a)[c("x", "z")], tolerance = 1e-7)
    expect_equal(coef(b)[[4]] * k, coef(a)[[4]], tolerance = 1e-7)
    expect_equal(sqrt(vcov(b)[4, 4]) * k, sqrt(vcov(a)[4, 4]), tolerance = 1e-7)
    expect_equal(as.numeric(logLik(b)) + sum(d$e) * log(k), as.numeric(logLik(a)), tolerance = 1e-9)
  }
})
test_that("an interval whose upper survival is zero in double precision does not stop the fit", {
  set.seed(10); n <- 60L
  x <- rnorm(n); lo <- c(rep(0, 40), runif(20, 1, 3)); up <- c(rexp(40, 0.05) + 3, lo[41:60] + runif(20, 0.5, 2)); up[60] <- 4000
  h <- data.frame(lo = lo, up = up, x = x)
  f <- parsurv(Interval(lo, up) ~ x, h, baseline = "gompertz")
  expect_true(f@converged)
  nll <- function(p) { H <- function(t) exp(p[1] + p[2] * x) * expm1(pmin(p[3] * t, 700)) / p[3]; -sum(log(exp(-H(lo)) - exp(-H(up)))) }
  expect_equal(-nll(coef(f)), as.numeric(logLik(f)), tolerance = 1e-8)
  expect_true(all(vapply(1:3, function(j) nll(coef(f) + 1e-3 * (1:3 == j)) >= nll(coef(f)) - 1e-7, NA)))
})
test_that("a very large ratio is printed in scientific notation", {
  expect_identical(SurvX:::.num(c(1.5, 1e6, 3164334596.6, -2e9, Inf), 2L), c("1.50", "1000000.00", "3.16e+09", "-2.00e+09", "-"))
})
