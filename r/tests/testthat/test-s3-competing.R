# R9 S3, audit of the new measures with competing events (project rule 13): what works, what is refused and how
set.seed(11); n <- 300
d <- data.frame(x1 = rnorm(n), x2 = rnorm(n), g = sample(1:60, n, TRUE), w = runif(n, 0.5, 2))
t1 <- rexp(n, 0.15 * exp(0.8 * d$x1)); t2 <- rexp(n, 0.1 * exp(0.4 * d$x2)); cens <- runif(n, 0, 8)
d$time <- pmin(t1, t2, cens); d$status <- ifelse(d$time == cens, 0L, ifelse(t1 < t2, 1L, 2L))
f <- fg(Event(time, status) ~ x1 + x2, d)
cs <- csc(Event(time, status) ~ x1 + x2, d)
fitf <- function(data) fg(Event(time, status) ~ x1 + x2, data)

test_that("D and R2_D are refused with competing events, in assess() and compare_models()", {
  expect_error(assess(f, data = d, times = 3, measures = "d"), "no published definition exists for competing risks")
  expect_error(assess(cs, data = d, times = 3, measures = "d"), "one type of event")
  expect_error(compare_models(Event(time, status) ~ x1 + x2, d, times = 3, folds = 0, measures = "d"), "one type of event")
  one <- d; one$status <- as.integer(d$status == 1L)
  expect_error(assess(cox(Event(time, status) ~ x1, one), data = one, times = 3, measures = "d", weights = "w"), "weights")
  expect_error(compare_models(Event(time, status) ~ x1, d, times = 3, folds = 0, measures = "threshold"), "needs cutoffs")
  expect_error(compare_models(Event(time, status) ~ x1, d, times = 3, folds = 0, cutoffs = 0.2), "only with")
})

test_that("values at cutoffs with competing events: prevalence = Aalen-Johansen, curve = roc_curve()", {
  skip_if_not_installed("cmprsk")
  a <- assess(f, data = d, times = 3, measures = "threshold", cutoffs = c(0.1, 0.3), B = 20, seed = 1)
  th <- as.data.frame(a, what = "threshold")
  p <- cmprsk::timepoints(cmprsk::cuminc(d$time, d$status), 3)$est[1L, 1L]
  expect_equal(th$ppv, th$sensitivity * p / (th$sensitivity * p + (1 - th$specificity) * (1 - p)), tolerance = 1e-6)
  expect_equal(th$npv, th$specificity * (1 - p) / ((1 - th$sensitivity) * p + th$specificity * (1 - p)), tolerance = 1e-6)
  rc <- as.data.frame(roc_curve(a@risks[[1L]][, 1L], d$time, d$status, times = 3, cause = 1), what = "curves")
  k <- which.min(ifelse(rc$threshold >= 0.1, rc$threshold, Inf))
  expect_equal(c(th$sensitivity[1L], th$specificity[1L]), c(rc$sensitivity[k], rc$specificity[k]), tolerance = 1e-10)
  expect_true(any(grepl("Blanche et al. 2013 with competing risks", a@notes)))
})

test_that("the measures work, with the cause, weights, clusters, several sources and as risk_input()", {
  expect_error(assess(f, data = d, times = 3, measures = c("slope", "cindex", "threshold"), cutoffs = 0.2, B = 20, seed = 1), NA)
  expect_error(assess(list(a = f, b = cs), data = d, times = c(2, 4), measures = "threshold", cutoffs = c(0.1, 0.3), B = 20, seed = 1), NA)
  expect_error(assess(f, data = d, times = 3, measures = "threshold", cutoffs = 0.2, weights = "w", B = 20, seed = 1), NA)
  expect_error(assess(f, data = d, times = 3, measures = "threshold", cutoffs = 0.2, cluster = "g", B = 20, seed = 1), NA)
  ri <- risk_input(predict(f, d, times = 3), times = 3)
  expect_error(assess(ri, time = d$time, status = d$status, measures = "threshold", cutoffs = 0.2, B = 20, seed = 1), NA)
  expect_error(assess(f, data = d, times = 3, measures = "threshold", cutoffs = 2), "between 0 and 1")
  expect_error(assess(f, data = d, times = 3, measures = "threshold"), "needs cutoffs")
})

test_that("validation of the new measures with competing events", {
  for (v in c("cv", "bootstrap")) {
    a <- assess(f, data = d, times = 3, measures = c("calibration", "slope", "cindex", "threshold"), cutoffs = c(0.1, 0.3), fit = fitf, validation = v, folds = 3, B = 20, seed = 1)
    vt <- as.data.frame(a, what = "validation")
    expect_true(all(c("oe_validated", "slope_validated", "cindex_validated") %in% names(vt)))
    expect_false("d_validated" %in% names(vt))
    expect_true(all(is.finite(as.data.frame(a, what = "validation_threshold")$ppv_validated)))
  }
})

test_that("compare_models(measures = 'threshold'): values at risk cutoffs of every model, apparent and cross-validated", {
  cm <- compare_models(Event(time, status) ~ x1 + x2, d, models = list(fg = sx_model("fg"), csc = sx_model("csc")), times = c(2, 4), folds = 3, seed = 1, rng = "core",
                       measures = c("brier", "threshold"), cutoffs = c(0.1, 0.3))
  th <- as.data.frame(cm, what = "threshold")
  expect_equal(nrow(th), 2L * 2L * 2L)
  expect_true(all(c("positive", "sensitivity", "ppv_cv", "npv_cv", "positive_cv") %in% names(th)))
  a <- assess(list(fg = fg(Event(time, status) ~ x1 + x2, d)), data = d, times = c(2, 4), measures = "threshold", cutoffs = c(0.1, 0.3), B = 20, seed = 1)
  ta <- as.data.frame(a, what = "threshold")
  k <- th$model == "fg"
  expect_equal(th$sensitivity[k][order(th$time[k], th$cutoff[k])], ta$sensitivity[order(ta$time, ta$cutoff)], tolerance = 1e-10)
  expect_true(all(th$positive >= 0 & th$positive <= 1))
  expect_output(print(cm), "At risk cutoffs")
  expect_error(as.data.frame(compare_models(Event(time, status) ~ x1, d, times = 2, folds = 0), what = "threshold"), "not computed")
})
