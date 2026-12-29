skip_on_cran()   # time on CRAN; the continuous integration runs every test file
# cif_data() and predictions: corrections of the stage in which cif_data() was compared with other implementations.
sample_cif <- function(n = 300, seed = 1) {
  set.seed(seed)
  d <- data.frame(x = rnorm(n), g = rep(c("a", "b"), length.out = n)); d$time <- rexp(n, exp(.5 * d$x)); d$status <- sample(0:2, n, TRUE)
  d$en <- d$time * runif(n, 0, .3); d
}
d <- sample_cif(); at <- c(.1, .5, 1, 2)

test_that("predictions and residuals do not depend on the origin of a covariate", {
  far <- transform(d, x = x + 1e6); new <- data.frame(x = c(-1, 1), g = "a", en = 0); newfar <- transform(new, x = x + 1e6)
  fits <- list(function(d) cox(Event(time, status > 0) ~ x, d), function(d) cox(Event(time, status > 0) ~ x + strata(g), d), function(d) cox(Event(time, status > 0, en) ~ x, d),
               function(d) fg(Event(time, status) ~ x, d), function(d) fg(Event(time, status) ~ x + strata(g), d), function(d) fg(Event(time, status, en) ~ x, d),
               function(d) fg(Event(time, status) ~ g, d, censoring = ~ x), function(d) csc(Event(time, status) ~ x + strata(g), d), function(d) csc(Event(time, status, en) ~ x, d))
  for (f in fits) {
    a <- predict(f(d), new, times = at); b <- predict(f(far), newfar, times = at)
    expect_true(all(is.finite(b)))
    expect_lt(max(abs(a - b)), 1e-9)
  }
  for (type in c("martingale", "deviance", "coxsnell"))
    expect_equal(unlist(residuals(fits[[8]](far), type)), unlist(residuals(fits[[8]](d), type)), tolerance = 1e-8)
  fr <- cox(Event(time, status > 0) ~ x + frailty(g), far)
  expect_error(predict(fr, newfar, times = at), "measure them from a central value")
})

test_that("time_effects() does not depend on the origin of a covariate", {
  far <- transform(d, x = x + 1e6); new <- data.frame(x = c(-1, 1)); newfar <- transform(new, x = x + 1e6)
  for (f in list(function(d) cox(Event(time, status > 0) ~ x, d), function(d) csc(Event(time, status) ~ x, d), function(d) fg(Event(time, status) ~ x, d))) {
    a <- time_effects(f(d), forms = "log", screen = "all"); b <- time_effects(f(far), forms = "log", screen = "all")
    expect_lt(max(abs(predict(a, new, times = at) - predict(b, newfar, times = at))), 1e-7)
  }
})

test_that("a covariate value far outside the data gives the limit of the incidence, not a missing number", {
  for (f in list(csc(Event(time, status) ~ x, d), csc(Event(time, status) ~ x + strata(g), d))) {
    p <- lapply(1:2, function(k) suppressWarnings(predict(f, data.frame(x = c(-3000, 3000), g = "a"), times = c(0, 2), cause = k)))
    expect_true(all(is.finite(unlist(p))))
    s <- p[[1]] + p[[2]]
    expect_equal(as.vector(s), c(0, 0, 0, 1), tolerance = 1e-12)
  }
})

test_that("a Fine-Gray model with extensions gives the curves of every cause", {
  a <- cif_data(fg(Event(time, status, en) ~ x, d), data.frame(x = 0), times = at, conf.int = FALSE)
  expect_equal(sort(unique(a$cause)), 1:2)
  for (k in 1:2) expect_equal(a$cif[a$cause == k], as.vector(predict(fg(Event(time, status, en) ~ x, d, cause = k), data.frame(x = 0), times = at)), tolerance = 1e-12)
})

test_that("aj() alone honours conf.int, refuses newdata and takes no random number", {
  f <- aj(Event(time, status) ~ 1, d)
  expect_true(all(is.na(cif_data(f, times = at, conf.int = FALSE)$lower)))
  expect_error(cif_data(f, newdata = data.frame(x = 0)), "newdata")
  set.seed(9); before <- .Random.seed; cif_data(f, times = at); expect_identical(.Random.seed, before)
})

test_that("names, event types and times are checked", {
  f <- fg(Event(time, status) ~ x, d); g <- csc(Event(time, status) ~ x, d)
  expect_error(cif_data(list(a = f, a = g), data.frame(x = 0)), "name")
  one <- transform(d, status = ifelse(status == 2, 0L, status))
  expect_error(cif_data(list(f, csc(Event(time, status) ~ x, one)), data.frame(x = 0)), "event type|causes")
  a <- cif_data(f, data.frame(x = 0), times = rev(at), conf.int = FALSE); b <- cif_data(f, data.frame(x = 0), times = at, conf.int = FALSE)
  expect_equal(sort(a$cif), sort(b$cif))
})

test_that("a missing value in newdata stops cif_data() and the figures; predict() returns it as missing", {
  na <- data.frame(x = c(0, NA), g = "a")
  pdf(NULL); on.exit(dev.off())
  for (f in list(cox(Event(time, status > 0) ~ x, d), fg(Event(time, status) ~ x, d), csc(Event(time, status) ~ x, d), parsurv(Event(time, status > 0) ~ x, d))) {
    expect_error(plot(f, newdata = na), "missing")
    p <- predict(f, na, times = 1); if (is.list(p) && !is.data.frame(p)) p <- p[[1]]
    expect_true(is.na(as.matrix(p)[2, 1]))
  }
  expect_error(cif_data(fg(Event(time, status) ~ x, d), na), "missing")
})

test_that("a stratum without events has incidence 0", {
  e <- transform(d, status = ifelse(g == "b", 0L, status))
  a <- cif_data(csc(Event(time, status) ~ x + strata(g), e), data.frame(x = 0, g = "b"), times = at, conf.int = FALSE)
  expect_equal(a$cif, rep(0, nrow(a)))
})
