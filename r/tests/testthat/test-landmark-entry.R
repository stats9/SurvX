# assess() and compare_models() from a time s (landmark = s), with and without delayed entry
.le_data <- function(n = 700) {
  set.seed(3)
  x <- rnorm(n); t1 <- rweibull(n, 1.4, 10 * exp(-0.5 * x)); t2 <- rexp(n, 0.04); en <- runif(n, 0, 8)
  tt <- pmin(t1, t2); cc <- en + runif(n, 0, 25)
  d <- data.frame(x = x, en = en, time = pmin(tt, cc), status = ifelse(cc < tt, 0L, ifelse(t1 < t2, 1L, 2L)))
  d <- d[d$time > d$en, ]; d$ev <- as.integer(d$status == 1L); d
}

test_that("measures from time 0 are refused with delayed entry", {
  d <- .le_data()
  m <- cox(Event(time, ev, entry = en) ~ x, d)
  expect_error(assess(m, data = d, times = 3), "landmark = s")
  expect_error(cindex(m), "delayed entry")
  expect_error(compare_models(Event(time, ev, entry = en) ~ x, d, times = 3, folds = 2, seed = 1), "give landmark = s")
})

test_that("the subjects at risk are kept and the window risk is the conditional risk", {
  d <- .le_data()
  m <- cox(Event(time, ev, entry = en) ~ x, d)
  a <- assess(m, data = d, times = c(2, 4), landmark = 5, measures = c("brier", "auc"))
  k <- which(d$time > 5 & d$en <= 5)
  expect_equal(a@n, length(k))
  F <- 1 - as.matrix(predict(m, d[k, ], times = c(5, 7, 9), type = "survival"))
  r <- (F[, -1L] - F[, 1L]) / (1 - F[, 1L])
  b <- assess(risk_input(r, times = c(2, 4)), time = d$time[k] - 5, status = d$ev[k], times = c(2, 4), measures = c("brier", "auc"))
  expect_equal(a@table$brier, b@table$brier, tolerance = 1e-10)
  expect_equal(a@table$auc, b@table$auc, tolerance = 1e-10)

  cs <- csc(Event(time, status, entry = en) ~ x, d)
  a <- assess(cs, data = d, times = 4, landmark = 5, measures = "brier")
  F1 <- as.matrix(predict(cs, newdata = d[k, ], times = c(5, 9), cause = 1L)); F2 <- as.matrix(predict(cs, newdata = d[k, ], times = c(5, 9), cause = 2L))
  r <- (F1[, 2L] - F1[, 1L]) / (1 - F1[, 1L] - F2[, 1L])
  b <- assess(risk_input(matrix(r), times = 4), time = d$time[k] - 5, status = d$status[k], times = 4, measures = "brier")
  expect_equal(a@table$brier, b@table$brier, tolerance = 1e-10)
  f1 <- fg(Event(time, status, entry = en) ~ x, d); f2 <- fg(Event(time, status, entry = en) ~ x, d, cause = 2)
  a <- assess(f1, data = d, times = 4, landmark = 5, measures = "brier")
  e <- cif_coherent(f1, f2, newdata = d[k, ], times = c(5, 9), interval = FALSE)@estimates
  F <- function(cause, t) e$coherent[e$cause == cause & e$time == t]
  r <- (F(1, 9) - F(1, 5)) / (1 - F(1, 5) - F(2, 5))
  b <- assess(risk_input(matrix(r), times = 4), time = d$time[k] - 5, status = d$status[k], times = 4, measures = "brier")
  expect_equal(a@table$brier, b@table$brier, tolerance = 1e-10)
  expect_true(any(grepl("other causes were fitted", a@notes)))
  other <- d; other$x <- other$x + 0.1
  lost <- local({ dd <- d; fg(Event(time, status, entry = en) ~ x, dd) })
  expect_error(assess(lost, data = other, times = 4, landmark = 5), "data of the fit")
})

test_that("landmark = 0 without delayed entry is the evaluation from time 0, and compare_models agrees with assess", {
  d <- .le_data(); d$en <- 0
  m <- cox(Event(time, ev) ~ x, d)
  expect_equal(assess(m, data = d, times = 3, landmark = 0)@table, assess(m, data = d, times = 3)@table)
  d <- .le_data()
  cm <- compare_models(Event(time, ev, entry = en) ~ x, d, models = list(cox = sx_model("cox")), times = 3, landmark = 5, folds = 3, seed = 1, rng = "core")
  a <- assess(cox(Event(time, ev, entry = en) ~ x, d), data = d, times = 3, landmark = 5, measures = "brier")
  expect_equal(as.data.frame(cm)$brier, a@table$brier, tolerance = 1e-10)
  expect_true(any(grepl("From the landmark 5", utils::capture.output(print(cm)))))
  expect_error(compare_models(Event(time, ev, entry = en) ~ x, d, times = 3, landmark = 60, folds = 2, seed = 1), "at least 20")
})

test_that("a call that draws its own seed records it and the number reproduces the result", {
  d <- .le_data(300); d$en <- NULL
  m <- cox(Event(time, ev) ~ x, d)
  a <- assess(m, data = d, times = 3, validation = "bootstrap", B = 30, measures = "brier")
  b <- assess(m, data = d, times = 3, validation = "bootstrap", B = 30, measures = "brier", seed = a@settings$args$seed)
  expect_equal(a@validation, b@validation)
  u <- utils::capture.output(print(methods_used(a)))
  expect_true(any(grepl("seed chosen by", u)) && any(grepl("the call", u)))
})

test_that("model_guide passes depth and families to the scan, and refuses them without it", {
  d <- .le_data(300); d$en <- NULL
  g <- model_guide(Event(time, ev) ~ x, d, goal = "prediction", times = 3, scan = TRUE, families = "cox", folds = 2, seed = 1, rng = "core")
  expect_true(all(grepl("cox", g@scan@table$model, ignore.case = TRUE)))
  expect_error(model_guide(Event(time, ev) ~ x, d, goal = "prediction", depth = "full"), "only with scan = TRUE")
  g <- model_guide(Event(time, ev) ~ 1, d, goal = "prediction", times = 3, scan = TRUE, folds = 2, seed = 1, rng = "core")
  expect_true(any(grepl("scan = TRUE did not run", g@notes)))
})
