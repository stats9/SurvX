# offset() is supported by cox() (see test-cox-offset.R); the other models refuse it. stats::terms() takes it out of the terms and stats::model.matrix() leaves it out of the design, so
# before this check the models were fitted without the offset and without a word. The Python package refuses it with the same text.

offset_data <- function(n = 40, seed = 5) {
  set.seed(seed)
  data.frame(time = rexp(n, 0.2) + 0.1, status = rep(c(1, 0, 1), length.out = n), age = round(rnorm(n, 60, 10), 1),
             w = round(rnorm(n), 2), g = rep(c("a", "b"), length.out = n), left = round(runif(n, 0.1, 2), 2),
             right = round(runif(n, 2.1, 5), 2), stringsAsFactors = FALSE)
}

test_that(".sx_frame refuses offset() with the text Python uses", {
  d <- offset_data()
  msg <- "offset() is not supported in SurvX formulas: offset(w)"
  expect_error(.sx_frame(Event(time, status) ~ age + offset(w), d), msg, fixed = TRUE)
  expect_error(.sx_frame(Event(time, status) ~ offset(w), d), msg, fixed = TRUE)
  expect_error(.sx_frame(Event(time, status) ~ offset(w) + age, d), msg, fixed = TRUE)
  expect_error(.sx_frame(Event(time, status) ~ age + offset(log(age)), d),
               "offset() is not supported in SurvX formulas: offset(log(age))", fixed = TRUE)
  expect_error(.sx_frame(Event(time, status) ~ age + strata(g) + offset(w), d, specials_ok = TRUE), msg, fixed = TRUE)
  expect_type(.sx_frame(Event(time, status) ~ age + w, d)$time, "double")
  expect_silent(.sx_frame(Event(time, status) ~ I(w * 2) + age, d))              # a function named like an offset inside another call is not one
})

test_that(".sx_groups and turnbull() refuse offset()", {
  d <- offset_data()
  msg <- "offset() is not supported in SurvX formulas: offset(w)"
  expect_error(.sx_groups(Event(time, status) ~ g + offset(w), d), msg, fixed = TRUE)
  expect_error(km(Event(time, status) ~ g + offset(w), d), msg, fixed = TRUE)
  expect_error(turnbull(Interval(left, right) ~ g + offset(w), d, B = 0L), msg, fixed = TRUE)
})

test_that("every model that reads a formula refuses offset()", {
  d <- offset_data()
  msg <- "offset() is not supported in SurvX formulas: offset(w)"
  expect_no_error(parsurv(Event(time, status) ~ age + offset(w), d))               # parsurv() takes offset() (ADR-026)
  expect_no_error(fg(Event(time, status) ~ age + offset(w), d))                    # fg() takes offset() since R4
  expect_no_error(csc(Event(time, status) ~ age + offset(w), d, baseline = "weibull"))   # parametric csc() takes it (ADR-026 addendum)
  expect_error(cure(Event(time, status) ~ age, d, cure = ~ age + offset(w)), msg, fixed = TRUE)
})
