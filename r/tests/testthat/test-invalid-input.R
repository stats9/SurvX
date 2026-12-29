# Values without a meaning that were once accepted, or refused with a message that did not name the argument (sweep of 2026-12-25,
# validation/suite/invalid_inputs.R). Every message names the argument. The Python file tests/test_invalid_input.py holds the same cases.

ii_data <- function() {
  set.seed(1)
  n <- 120
  x <- rnorm(n); time <- rexp(n, 0.2 * exp(0.5 * x))
  data.frame(time = time, status = sample(0:2, n, TRUE), event = rbinom(n, 1, 0.7), x = x, z = rnorm(n), g = rep(c("a", "b"), n / 2), risk = plogis(x), y = rbinom(n, 1, plogis(x)))
}

test_that("a value that the core cannot take is refused with the limit", {
  d <- ii_data()
  one <- Event(time, event) ~ x; two <- Event(time, status) ~ x
  expect_error(gray_test(d$time, d$status, d$g, cause = 1e10), "cause must be a whole number")
  expect_error(cox(one, d, max_iter = 1e10), "max_iter must be a whole number")
  expect_error(fg(two, d, max_iter = 0), "max_iter must be a whole number, 1 or larger")
  expect_error(parsurv(one, d, baseline = "spline", df = 1e10), "df must be a whole number, 1 or larger (at most 10000)", fixed = TRUE)
  expect_error(rforest(one, d, ntree = 5, threads = 1e10, seed = 1), "threads must be a whole number, 1 or larger (at most 1024)", fixed = TRUE)
  expect_error(rforest(one, d, ntree = 5, nodedepth = 1e10, seed = 1), "nodedepth must be")
  expect_error(rforest(one, d, ntree = 5, nodesize = 1e10, seed = 1), "nodesize must be")
  expect_error(hazard_np(one, d, grid = 1e10), "grid must be")
  expect_error(time_effects(cox(one, d), bootstrap = 1e10, seed = 1), "bootstrap must be")
  expect_error(sim_categorical(1e10), "levels' must be|levels must be")
  expect_error(sim_surv(n = 1e10, causes = list(baseline = "exponential", rate = 1), seed = 1), "'n' (one positive whole number, at most 1e8)", fixed = TRUE)
})

test_that("a name that is no column is reported with its argument", {
  d <- ii_data(); r <- risk_input(d$risk, times = 2)
  expect_error(assess(r, time = "zzz", status = "event", data = d), "time = 'zzz' is not a column of data")
  expect_error(assess(r, time = "time", status = "zzz", data = d), "status = 'zzz' is not a column of data")
  expect_error(assess(d$risk, outcome = "zzz", data = d), "outcome = 'zzz' is not a column of data")
  expect_error(assess(d$risk, outcome = "zzz"), "outcome = 'zzz' is not a column of data (no data was given)", fixed = TRUE)
  expect_error(roc_curve("x", time = "zzz", status = "event", data = d, times = 2), "time = 'zzz' is not a column of data")
  expect_error(roc_curve("zzz", time = "time", status = "event", data = d, times = 2), "x = 'zzz' is not a column of data")
  expect_error(roc_multiclass("x", outcome = "zzz", data = d), "outcome = 'zzz' is not a column of data")
})

test_that("the evaluators name what is wrong", {
  d <- ii_data(); m <- cox(Event(time, event) ~ x, d); r <- risk_input(d$risk, times = 2)
  expect_error(assess(r, time = d$time, status = d$event, score = 1:5), "score must have one value for each of the 120 subjects")
  expect_error(decision_curve(list(m = m), time = d$time, t = 2, data = d), "both time and status")
  expect_error(decision_curve(list(m = m), status = d$event, t = 2, data = d), "both time and status")
  expect_error(cindex(m, newdata = d, times = 0), "times must be positive")
  expect_error(auc_t(d$time[1:5], d$event, d$risk, 2), "time, status and risk")
  expect_error(auc_t(d$time, d$event, d$risk, 2, se = TRUE, level = 5), "level must be")
  expect_error(cif_data(csc(Event(time, status) ~ x, d), level = 5), "level must be")
  expect_error(report(assess(r, time = d$time, status = d$event), tempfile(fileext = ".html"), width = 1e10), "width must be")
  expect_error(report(assess(r, time = d$time, status = d$event), tempfile(fileext = ".html"), height = -1), "height must be")
})

test_that("the models name what is wrong", {
  d <- ii_data(); two <- Event(time, status) ~ x; one <- Event(time, event) ~ x
  expect_error(csc(two, d, scale = "zzz"), "scale must be")
  expect_error(csc(two, d, baseline = function(t) t), "baseline must be")
  expect_error(directcif(two, d, estimation = "weighted", constraint = TRUE), "constraint = TRUE is used only with estimation = \"joint\"", fixed = TRUE)
  expect_error(parsurv(one, d, baseline = "spline", knots = list()), "knots must be")
  expect_error(cox(one, d, ties = "zzz"), "ties must be one of \"efron\", \"breslow\", not \"zzz\"", fixed = TRUE)
  expect_error(model_guide(one, d, goal = "effect", scan = TRUE, depth = "zzz", seed = 1), "depth must be one of")
  expect_error(model_guide(one, d, goal = "effect", cause = 0), "cause must be")
  expect_error(rforest(one, d, ntree = 5, pseudo_time = -1, seed = 1), "pseudo_time must be")
  expect_error(rmtl_test(two, transform(d, x = g), tau = c(1, 2), B = 0), "B must be a whole number >= 100")
  expect_error(sx_references(c("cox", "km")), "x must be one name")
})

test_that("tests and designs name what is wrong", {
  d <- ii_data()
  expect_error(logrank_test(d$time, d$event, rep(1, 120)), "group: at least two groups are needed")
  expect_error(logrank_test(d$time[1], d$event, d$g), "time, status and group must have the same length")
  expect_error(logrank_test(matrix(d$time, 60), d$event, d$g), "time must be a vector")
  expect_error(area_test(d$time, d$status, d$g, t1 = 1e10, seed = 1), "t1 must be earlier than the last observed time")
  expect_error(area_test(d$time, d$status, d$g, t2 = 0, seed = 1), "t2 must be later than t1")
  expect_error(gs_design(hr = 0.7, k = 3, spending = "hsd", spending_par = NaN), "spending_par")
  expect_error(gs_design(hr = 0.7, k = 3, boundary = "obf", boundary_par = 1), "boundary_par")
  a <- adaptive_design()
  expect_error(adaptive_analysis(a, p1 = 0.1, info2 = 1, theta = 0.1, cp = 0.8, info2_min = 9, info2_max = 5), "'info2_max' is below 'info2_min'")
  expect_error(adaptive_analysis(a, p1 = 0.1, info1 = c(1, 2), info2 = 1), "info1")
  expect_error(adaptive_inference(a, est1 = 1e10, se1 = 1), "'est1' is too large for 'se1'")
})

test_that("weights() of adjusted_risk() gives the weights of the treatment model", {
  d <- ii_data()
  x <- adjusted_risk(cox(Event(time, event) ~ g + x, d), d, "g", times = 2, method = "ipw", ps_formula = g ~ x, B = 0)
  expect_length(weights(x), 120L)
})
