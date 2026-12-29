skip_on_cran()   # time on CRAN; the continuous integration runs every test file
# Checks of arguments, tests between models and curves of csc() corrected in version 1.0.1

csc_data <- function(n = 240) {
  set.seed(8); d <- data.frame(id = rep(seq_len(n / 4), each = 4), x = stats::rnorm(n), g = rep(c("a", "b"), n / 2)); u <- rep(stats::rgamma(n / 4, 1), each = 4)
  t1 <- stats::rexp(n, 0.15 * u * exp(0.4 * d$x)); t2 <- stats::rexp(n, 0.1); cc <- stats::runif(n, 1, 12)
  d$time <- round(pmin(t1, t2, cc) + 0.05, 1) + 0.1; d$status <- ifelse(pmin(t1, t2) > cc, 0L, ifelse(t1 < t2, 1L, 2L)); d$entry <- ifelse(seq_len(n) %% 3L == 0L, d$time * 0.3, 0); d
}

test_that("impossible causes, baselines and scales are refused by name", {
  d <- csc_data(); d$none <- 0L; d$gap <- d$status * 2L; f <- csc(Event(time, status) ~ x, d); p <- csc(Event(time, status) ~ x, d, baseline = "weibull")
  for (b in list(NULL, "weibull")) {
    expect_error(csc(Event(time, none) ~ x, d, baseline = if (is.null(b)) "cox" else b), "no events")
    expect_error(csc(Event(time, gap) ~ x, d, baseline = if (is.null(b)) "cox" else b), "cause 1: no events of this cause")
  }
  for (m in list(f, p)) expect_error(predict(m, d[1:2, ], times = 1, cause = 3), "cause 3")
  expect_error(csc(Event(time, status) ~ x, d, baseline = rep("weibull", 3L)), "baseline")
  expect_error(csc(Event(time, status) ~ x, d, baseline = "weibull", scale = rep("PH", 3L)), "scale")
  expect_error(csc(Event(time, status) ~ x, d, baseline = "rp", knots = list(1, 2)), "knots")
})

test_that("max_iter reaches the Cox fits of the causes", {
  d <- csc_data(); one <- suppressWarnings(csc(Event(time, status) ~ x, d, max_iter = 1L)); expect_true(all(vapply(one@models, function(m) m$iterations, 1) <= 1))
})

test_that("anova() of csc(): outcome, knots, scale and cause_offset are compared", {
  d <- csc_data(); d$other <- ifelse(d$status == 0L, 0L, 3L - d$status)
  expect_error(anova(csc(Event(time, status) ~ 1 + x, d), csc(Event(time, other) ~ x + g, d)))
  expect_error(anova(csc(Event(time, status) ~ x, d, baseline = "rp", df = 2L), csc(Event(time, status) ~ x + g, d, baseline = "rp", df = 3L)), "knots")
  expect_s3_class(as.data.frame(anova(csc(Event(time, status) ~ x, d, baseline = "weibull"), csc(Event(time, status) ~ x, d, baseline = "rp", df = 2L))), "data.frame")
  expect_error(anova(csc(Event(time, status) ~ x, d, cause_offset = list("1" = ~ x)), csc(Event(time, status) ~ x + g, d)), "cause_offset")
  expect_warning(anova(csc(Event(time, status) ~ x, d, robust = TRUE), csc(Event(time, status) ~ x + g, d, robust = TRUE)), "robust")
})

test_that("unadjusted curves equal aj() with delayed entry and strata", {
  d <- csc_data(); tt <- c(1, 3, 6)
  for (g in list(c("x", "1"), c("x + strata(g)", "g"))) {                          # with strata() one curve per stratum
    a <- cif_data(aj(stats::as.formula(paste("Event(time, status, entry) ~", g[2L])), d), times = tt)
    u <- cif_data(csc(stats::as.formula(paste("Event(time, status, entry) ~", g[1L])), d), type = "unadjusted", times = tt, B = 0)
    for (k in 1:2) expect_equal(u$cif[u$cause == k], a$cif[a$cause == k], tolerance = 1e-12)
  }
})

test_that("clustered fits resample whole clusters", {
  d <- csc_data(); f <- csc(Event(time, status) ~ x + cluster(id), d); g <- csc(Event(time, status) ~ x, d)
  a <- cif_data(f, times = 4, cause = 1L, B = 300, seed = 1, rng = "core"); b <- cif_data(g, times = 4, cause = 1L, B = 300, seed = 1, rng = "core")
  expect_equal(a$cif, b$cif); expect_gt(a$se, 1.1 * b$se)                          # shared frailty: the clusters carry less information
  sets <- split(seq_len(nrow(d)), d$id); set.seed(2)                               # an independent bootstrap of clusters
  v <- replicate(300, { i <- unlist(sets[sample(length(sets), replace = TRUE)]); predict(csc(Event(time, status) ~ x, d[i, ]), data.frame(x = mean(d$x)), times = 4) })
  expect_equal(a$se, stats::sd(v), tolerance = 0.15)
})
