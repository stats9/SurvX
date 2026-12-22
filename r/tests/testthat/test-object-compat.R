# Objects of the package against its methods and functions: a cause or an argument that a model does not have, a covariate of
# another type in newdata, functions given an object of another kind, and the result of sim_surv() where data are expected.
set.seed(3)
n <- 250
d <- data.frame(x = rnorm(n), g = factor(sample(c("a", "b"), n, TRUE)), id = sample(1:40, n, TRUE))
t1 <- rexp(n, .1 * exp(.6 * d$x)); t2 <- rexp(n, .06); cc <- runif(n, 1, 25)
d$time <- pmin(t1, t2, cc); d$status <- ifelse(d$time == cc, 0, ifelse(d$time == t1, 1, 2)); d$ev <- as.integer(d$status == 1)
fs <- Event(time, ev) ~ x + g; fc <- Event(time, status) ~ x + g; nd <- d[1:3, ]

test_that("predict() refuses a cause the model cannot give and an argument it does not have", {
  one <- list(cox = cox(fs, d), parsurv = parsurv(fs, d), cure = cure(fs, d), frailty = cox(Event(time, ev) ~ x + frailty(id), d))
  for (nm in names(one)) {
    expect_identical(predict(one[[nm]], newdata = nd, times = 5, cause = 1), predict(one[[nm]], newdata = nd, times = 5), info = nm)
    expect_error(predict(one[[nm]], newdata = nd, times = 5, cause = 2), "one event type", info = nm)
    expect_error(predict(one[[nm]], newdata = nd, times = 5, tims = 9), "no argument 'tims'", info = nm)
  }
  two <- list(fg = fg(fc, d, cause = 2), directcif = directcif(fc, d, cause = 2, estimation = "weighted"),
              pseudo = pseudo_glm(fc, d, cause = 2, times = 5), fg_path = fg_path(fc, d, cause = 2, seed = 1, nlambda = 5))
  for (nm in names(two)) {
    expect_error(predict(two[[nm]], newdata = nd, times = 5, cause = 1), "fitted for cause 2", info = nm)
    expect_error(predict(two[[nm]], newdata = nd, times = 5, tims = 9), "no argument", info = nm)
    expect_error(coef(two[[nm]], cause = 1), "cause 2|every cause", info = nm)
  }
  bin <- cifreg_binom(fc, d, cause = 2, time = 5)
  expect_error(predict(bin, newdata = nd, cause = 1), "fitted for cause 2")
  expect_error(predict(bin, newdata = nd, times = 9), "at time 5 only")
  m <- csc(fc, d)
  expect_error(predict(m, newdata = nd, times = 5, foo = 1), "no argument 'foo'")
  expect_error(coef(m, cause = 1), "every cause")
  expect_error(confint(m, parm = "zzz"), "no coefficient 'zzz'")
  expect_equal(nrow(confint(m, parm = "x")[[1L]]), 1L)
  te <- time_effects(cox(fs, d))
  expect_error(predict(te, newdata = nd, times = 5, cause = 2), "one event type")
  expect_error(predict(km(Event(time, ev) ~ g, d), times = 5, cause = 2), "one event type")
  expect_error(predict(aj(Event(time, status) ~ g, d), times = 5, cause = 2), "every cause")
})

test_that("newdata with a covariate of another type is refused", {
  fits <- list(cox = cox(fs, d), fg = fg(fc, d), parsurv = parsurv(fs, d))
  for (nm in names(fits)) {
    expect_error(predict(fits[[nm]], newdata = data.frame(x = "a", g = "a"), times = 5), "'x' was numeric", info = nm)
    expect_error(predict(fits[[nm]], newdata = data.frame(x = 0, g = 2), times = 5), "'g' was categorical", info = nm)
  }
  rf <- rforest(fs, d, ntree = 30, seed = 1)
  expect_error(predict(rf, newdata = data.frame(x = "a", g = "a"), times = 5), "'x' was numeric")
  expect_error(predict(rf, newdata = nd, times = 5, foo = 1), "no argument 'foo'")
  expect_error(as.data.frame(rf, cause = 2), "one event type")
})

test_that("a function given an object it has no meaning for says so", {
  m <- cox(fs, d)
  for (f in list(importance, min_depth, proximity, forest_tree, representative_tree, partial_dependence, average_effect))
    expect_error(f(m), "takes a (random|causal) forest")
  expect_error(simulate(assess(risk_input(plogis(d$x), times = 5), time = d$time, status = d$ev)), "not a model of the event times")
  expect_error(predictive_bound(m, d, horizon = 5), "predictive_bound")
  s <- landmark(Event(time, status) ~ x, d, landmarks = c(1, 2), horizon = 3, model = "csc")
  for (f in list(cif_data, cif_plot, dist_plot, ph_test)) expect_error(f(s), "landmark supermodel")
})

test_that("the result of sim_surv() is accepted where a data frame is expected", {
  sm <- sim_surv(250, causes = list(list(baseline = "weibull", rate = 0.1, shape = 1, formula = ~ x, coef = 0.6),
                                    list(baseline = "exponential", rate = 0.05)),
                 covariates = list(x = sim_normal()), censoring = cens_uniform(1, 25), seed = 1)
  df <- as.data.frame(sm); f <- Event(time, status) ~ x; m <- csc(f, df)
  expect_equal(assess(m, data = sm, times = 5, measures = "brier")@table, assess(m, data = df, times = 5, measures = "brier")@table)
  expect_equal(predict(m, newdata = sm, times = 5), predict(m, newdata = df, times = 5))
  expect_s3_class(cindex(m, newdata = sm), "SurvXConcordance")
  expect_no_error(decision_curve(m, data = sm, t = 5))
  expect_no_error(compare_models(f, sm, models = list(a = sx_model("csc")), times = 5, folds = 2, seed = 1))
  expect_no_error(model_scan(f, sm, times = 5, folds = 2, seed = 1, families = "csc"))
  expect_no_error(rforest(f, sm, ntree = 20, seed = 1))
  expect_no_error(predictive_bound(m, sm, horizon = 5))
  expect_no_error(utils::capture.output(print(term_value(m, times = 5, folds = 2, seed = 1))))
})
