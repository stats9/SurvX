skip_on_cran()   # time on CRAN; the continuous integration runs every test file
# Random numbers and seeds (ADR-008): rng = "R" (default, seed = NULL) and rng = "core".

core_seed <- function(s) structure(as.integer(s), core = TRUE)

test_that("seed = NULL: set.seed() governs, and a call without random numbers draws nothing", {
  d <- sim_cr(150, 3)
  fit <- csc(Event(time, status) ~ x, d)
  set.seed(1); a <- cif_data(fit, times = 1, B = 30)
  set.seed(1); b <- cif_data(fit, times = 1, B = 30)
  set.seed(2); e <- cif_data(fit, times = 1, B = 30)
  expect_identical(a, b)
  expect_false(identical(a, e))
  # a number reproduces the result whatever the session's generator is, and leaves it as it was
  set.seed(9); before <- .Random.seed
  s1 <- cif_data(fit, times = 1, B = 30, seed = 4)
  expect_identical(.Random.seed, before)
  set.seed(77); s2 <- cif_data(fit, times = 1, B = 30, seed = 4)
  expect_identical(s1, s2)
  # calls that need no random numbers do not touch the session's generator
  set.seed(5); before <- .Random.seed
  invisible(fg(Event(time, status) ~ x + z, d))
  invisible(cif_data(fit, times = 1, conf.int = FALSE))
  invisible(compare_models(Event(time, status) ~ x + z, d, times = 1, folds = 0))
  expect_identical(.Random.seed, before)
})

test_that("rng = \"core\": a seed is required, R's generator is left alone, the draws are those of the core", {
  expect_error(SurvX:::.resolve_seed(NULL, "core"), "needs a whole number")
  expect_error(SurvX:::.resolve_seed(1L, "mt"))
  expect_true(SurvX:::.seed_core(SurvX:::.resolve_seed(3, "core")))
  expect_false(SurvX:::.seed_core(SurvX:::.resolve_seed(3, "R")))
  set.seed(8); before <- .Random.seed
  m <- SurvX:::.sx_resample(9L, 3L, core_seed(42))
  expect_identical(.Random.seed, before)
  # the same draws as the Python package (sc_resample(42, 9, 3) and sc_stratified_folds(..., seed = 7)):
  # the generator of the core is the same in both
  expect_identical(m, rbind(c(2L, 2L, 1L, 1L, 8L, 7L, 2L, 6L, 2L),
                            c(3L, 9L, 8L, 6L, 2L, 9L, 3L, 6L, 1L),
                            c(7L, 1L, 7L, 5L, 7L, 2L, 3L, 1L, 2L)))
  st <- c(1, 0, 1, 1, 0, 2, 1, 0, 2, 1, 1)
  expect_identical(SurvX:::.sx_folds(st, 3L, core_seed(7)), c(1L, 2L, 2L, 3L, 1L, 2L, 1L, 3L, 1L, 3L, 2L))
  # not the draws of R's generator
  expect_false(identical(m, SurvX:::.sx_resample(9L, 3L, 42L)))
  expect_identical(SurvX:::.seed_plus(core_seed(5), 0), core_seed(5))
})

test_that("streams of neighbouring seeds are not shared (ADR-038)", {
  s <- as.integer(1:20)
  k <- c(1L, 2L, 3L, 101L, 401L, 600L, 1000L, 7000L, 30001L)
  all <- unlist(lapply(s, function(a) vapply(k, function(j) as.integer(SurvX:::.seed_plus(a, j)), integer(1))))
  expect_false(anyDuplicated(c(all, s)) > 0L)
  null <- list(baseline = "weibull", rate = 0.2, shape = 1.2)
  for (rng in c("core", "R")) {
    x <- as.data.frame(sim_surv(n = 5000, causes = null, covariates = list(x = sim_normal()), seed = 1, rng = rng, truth = FALSE))
    for (next_seed in c(2, 3, 101)) {
      y <- as.data.frame(sim_surv(causes = null, data = x["x"], seed = next_seed, rng = rng, truth = FALSE))
      expect_lt(abs(stats::cor(x$x, y$time, method = "spearman")), 0.05)
    }
  }
})

test_that("rng = \"core\" in the functions that resample", {
  d <- sim_cr(150, 3)
  fit <- csc(Event(time, status) ~ x, d)
  expect_error(cif_data(fit, times = 1, B = 10, rng = "core"), "needs a whole number")
  set.seed(1); before <- .Random.seed
  a <- cif_data(fit, times = 1, B = 30, seed = 4, rng = "core")
  b <- cif_data(fit, times = 1, B = 30, seed = 4, rng = "core")
  expect_identical(a, b)
  expect_identical(.Random.seed, before)
  expect_false(identical(a, cif_data(fit, times = 1, B = 30, seed = 4)))      # "R": other draws
  expect_false(identical(a, cif_data(fit, times = 1, B = 30, seed = 5, rng = "core")))
  # cif_plot() hands the choice on to cif_data()
  with_null_device({
    p1 <- cif_plot(fit, times = 1, B = 30, seed = 4, rng = "core")
    expect_error(cif_plot(fit, times = 1, B = 30, rng = "core"), "needs a whole number")
  })
  # compare_models() and turnbull()
  cm1 <- compare_models(Event(time, status) ~ x + z, d, times = 1, folds = 3, seed = 3, rng = "core")
  cm2 <- compare_models(Event(time, status) ~ x + z, d, times = 1, folds = 3, seed = 3, rng = "core")
  expect_identical(cm1, cm2)
  di <- data.frame(L = c(0, 1, 2, 2, 3, 0, 4, 1), R = c(2, 3, Inf, 4, 5, 1, Inf, 2), g = rep(c("a", "b"), 4))
  t1 <- turnbull(Interval(L, R) ~ g, di, B = 20, seed = 2, rng = "core", test = FALSE)
  t2 <- turnbull(Interval(L, R) ~ g, di, B = 20, seed = 2, rng = "core", test = FALSE)
  t3 <- turnbull(Interval(L, R) ~ g, di, B = 20, seed = 2, test = FALSE)
  expect_identical(t1@boot, t2@boot)
  expect_false(identical(t1@boot, t3@boot))
})

test_that("model_scan() records the generator", {
  set.seed(1); n <- 240
  d <- data.frame(x = rbinom(n, 1, 0.5), z = rnorm(n))
  tt <- rweibull(n, 1.4, exp(1 - 0.5 * d$x + 0.3 * d$z)); cens <- runif(n, 0, 5)
  d$time <- pmin(tt, cens); d$status <- as.integer(tt <= cens)
  sc <- model_scan(Event(time, status) ~ x + z, d, depth = "quick", folds = 3, seed = 1)
  expect_identical(sc@rng, "R")
  sc2 <- model_scan(Event(time, status) ~ x + z, d, depth = "quick", folds = 3, seed = 1, rng = "core")
  expect_identical(sc2@rng, "core")
  # the HTML report states the seed, and the generator when it is not R's
  f1 <- tempfile(fileext = ".html"); f2 <- tempfile(fileext = ".html")
  on.exit(unlink(c(f1, f2)), add = TRUE)
  suppressMessages({ report(sc, f1); report(sc2, f2) })
  expect_false(any(grepl("generator of the C++ core", readLines(f1, warn = FALSE), fixed = TRUE)))
  expect_true(any(grepl("generator of the C++ core", readLines(f2, warn = FALSE), fixed = TRUE)))
})
