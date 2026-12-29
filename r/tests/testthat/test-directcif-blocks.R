# Sums over blocks of subjects (from 2048 subjects on, two threads) and the closed form of the variance with the censoring term under
# proportional hazards.

dcb_data <- function(n, seed) {
  set.seed(seed)
  x <- rnorm(n); z <- rbinom(n, 1, 0.5)
  a <- rexp(n, 0.15 * exp(0.3 * x)); b <- rexp(n, 0.1 * exp(-0.3 * z)); cc <- runif(n, 2, 12)
  data.frame(x = x, z = z, time = pmin(a, b, cc), status = ifelse(cc < pmin(a, b), 0L, ifelse(a < b, 1L, 2L)), w = runif(n, 0.5, 1.5),
             e = 0.4 * pmin(a, b, cc) * rbinom(n, 1, 0.4) * runif(n), g = rep_len(1:2, n))
}

test_that("fits of large data do not depend on the order of the subjects and equal the sums of the scores", {
  d <- dcb_data(2600, 1); s <- d[sample(nrow(d)), ]
  for (est in c("joint", "weighted", "constrained")) {
    f <- function(data) directcif(Event(time, status) ~ x + z, data, baseline = "gompertz", estimation = est, cond = "weibull")
    a <- f(d); b <- f(s)
    expect_true(a@converged)
    expect_equal(coef(a), coef(b), tolerance = 1e-9)
    expect_equal(vcov(a), vcov(b), tolerance = 1e-7)
    expect_equal(as.numeric(logLik(a)), as.numeric(logLik(b)), tolerance = 1e-12)
  }
})

test_that("the number of threads does not change the results, and cond is weibull by default", {
  d <- dcb_data(3000, 3)
  for (est in c("joint", "weighted", "constrained")) {
    f <- function(k) directcif(Event(time, status) ~ x + z, d, baseline = "gompertz", estimation = est, threads = k)
    a <- f(1); b <- f(5)
    expect_identical(coef(a), coef(b)); expect_identical(vcov(a), vcov(b)); expect_identical(logLik(a), logLik(b))
  }
  expect_identical(f(2)@cond, "weibull")
  d$time[1L] <- 0; d$status[1L] <- 0L
  expect_error(f(2), "a time of 0 is not possible with cond = \"weibull\"")
  expect_error(f(0), "threads"); expect_error(f(1.5), "threads"); expect_error(f(2000), "threads")
})

test_that("the closed form of the ipcw variance under PH equals the sum over all pairs (link parameter close to 0)", {
  d <- dcb_data(300, 2)
  for (bl in c("gompertz", "spline")) {
    f <- function(link, ...) directcif(Event(time, status) ~ x + z, d, baseline = bl, link = link, estimation = "weighted", ...)
    expect_equal(vcov(f("PH")), vcov(f(1e-9)), tolerance = 1e-6)
    expect_equal(vcov(f("PH", weights = d$w, censoring_strata = ~ g)), vcov(f(1e-9, weights = d$w, censoring_strata = ~ g)), tolerance = 1e-6)
    h <- function(link, ew) directcif(Event(time, status, entry = e) ~ x + z, d, baseline = bl, link = link, estimation = "weighted", entry_weights = ew)
    expect_equal(vcov(h("PH", "geskus")), vcov(h(1e-9, "geskus")), tolerance = 1e-6)
  }
})
