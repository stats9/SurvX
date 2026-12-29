# seeds of random steps, the intervals of hazard_np() and the batch fits of time_effects()
.sr_data <- function(n = 200) {
  set.seed(9)
  d <- data.frame(x = rnorm(n), z = rnorm(n), g = factor(sample(c("a", "b"), n, TRUE)))
  t1 <- rexp(n, 0.1 * exp(0.5 * d$x)); t2 <- rexp(n, 0.05); cc <- runif(n, 1, 25)
  d$time <- pmin(t1, t2, cc); d$status <- ifelse(d$time == cc, 0L, ifelse(d$time == t1, 1L, 2L)); d$ev <- as.integer(d$status == 1L)
  d$y <- rbinom(n, 1, plogis(d$x)); d
}

test_that("a drawn seed is kept and reproduces the result", {
  d <- .sr_data()
  m <- cox(Event(time, ev) ~ x, d)
  a <- roc_curve(d$x, outcome = d$y); b <- roc_curve(d$z, outcome = d$y)
  calls <- list(function(s) area_test(d$time, d$status, d$g, B = 100, seed = s),
                function(s) roc_compare(a, b, B = 100, seed = s),
                function(s) simulate(m, seed = s, newdata = d),
                function(s) calibration(d$time, d$ev, plogis(d$x - 1), 5, band = 100, seed = s),
                function(s) cif_data(csc(Event(time, status) ~ x, d), B = 30, seed = s))
  for (f in calls) {
    u <- f(NULL); s <- attr(u, "seed")
    expect_true(is.integer(s))
    expect_equal(f(s), u, ignore_attr = TRUE)
  }
  for (test in c("ks", "area")) {
    k <- aj(Event(time, status) ~ g, d, test = test, B = 100)
    expect_false(is.null(k@settings$args$seed))
    expect_equal(aj(Event(time, status) ~ g, d, test = test, B = 100, seed = k@settings$args$seed)@tests, k@tests)
  }
})

test_that("hazard_np(): linear intervals by default, the log ones on request", {
  d <- .sr_data()
  a <- hazard_np(Event(time, ev) ~ 1, d, bw = 2)@hazard[[1L]]
  b <- hazard_np(Event(time, ev) ~ 1, d, bw = 2, conf.type = "log")@hazard[[1L]]
  z <- qnorm(0.975); ok <- a$hazard > 0
  expect_equal(a$hazard, b$hazard)
  expect_equal(a$upper[ok], (a$hazard + z * a$se)[ok])
  expect_equal(a$lower[ok], pmax(a$hazard - z * a$se, 0)[ok])
  expect_equal(b$upper[ok], (b$hazard * exp(z * b$se / b$hazard))[ok])
  expect_true(all(is.na(a$upper[!ok])))
})

test_that("time_effects(): the batch of the core equals one fit per design and does not depend on threads", {
  d <- .sr_data(150)
  fit <- cox(Event(time, ev) ~ x + z, d)
  a <- time_effects(fit, threads = 1); b <- time_effects(fit, threads = if (identical(Sys.getenv("NOT_CRAN"), "true")) 4 else 2)
  expect_equal(a@units[[1L]]$comparison, b@units[[1L]]$comparison)
  expect_equal(a@units[[1L]]$effects, b@units[[1L]]$effects)
  # the log form of x alone, fitted by cox() with tt() on the same event times
  u <- a@units[[1L]]$comparison
  et <- sort(d$time[d$ev == 1L]); tm <- median(et)
  one <- cox(Event(time, ev) ~ x + z + tt(x), d, tt = function(t) log(t / tm))
  expect_equal(u$loglik[u$term == "x" & u$form == "log"], as.numeric(logLik(one)), tolerance = 1e-8)
  expect_error(time_effects(fit, threads = 0), "whole number")
})

test_that("methods_used() gives the seed of plain tables and lists, and NULL where nothing was drawn", {
  d <- .sr_data()
  m <- cox(Event(time, ev) ~ x, d)
  a <- roc_curve(d$x, outcome = d$y); b <- roc_curve(d$z, outcome = d$y)
  cs <- csc(Event(time, status) ~ x, d)
  res <- list(area = area_test(d$time, d$status, d$g, B = 100), compare = roc_compare(a, b, B = 100),
              simulate = simulate(m, newdata = d), calibration = calibration(d$time, d$ev, plogis(d$x - 1), 5, band = 100),
              cif = cif_data(cs, B = 30), rmtl = rmtl_test(Event(time, status) ~ g, d, tau = c(5, 10), variance = "ij", B = 1000))
  value <- function(x, row) { t <- methods_used(x)@table; t$object[t$setting == row] }
  for (r in res) {
    expect_equal(value(r, "seed"), as.character(attr(r, "seed")))
    expect_match(value(r, "seed chosen by"), "^the call")
  }
  expect_match(value(roc_compare(a, b, B = 100, seed = 4), "seed chosen by"), "the user")
  expect_s3_class(as.data.frame(methods_used(res)), "data.frame")
  for (r in list(km(Event(time, ev) ~ g, d), cif_data(cs, conf.int = FALSE), calibration(d$time, d$ev, plogis(d$x - 1), 5))) {
    expect_equal(value(r, "seed"), "NULL")
    expect_match(value(r, "seed chosen by"), "no random numbers")
  }
  f <- rforest(Event(time, ev) ~ x + z, d, ntree = 30, seed = 3)
  expect_equal(value(importance(f, type = "random"), "seed"), "3")
})
