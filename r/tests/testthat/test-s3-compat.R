skip_on_cran()   # time on CRAN; the continuous integration runs every test file
# Every model class works with the usual S3 generics, or stops with a precise message where the generic has no meaning
# (no likelihood for an estimating equation, no residuals of a direct model).
skip_if_not_installed("survival")

test_that("model classes answer the usual S3 generics", {
  d <- sim_cr(250, seed = 11); d$ev <- as.integer(d$status == 1L)
  set.seed(3); d$g <- factor(sample(c("a", "b"), nrow(d), TRUE)); d$id <- rep(1:50, length.out = nrow(d))
  nd <- d[1:5, ]
  fits <- list(
    cox = cox(Event(time, ev) ~ x + z, data = d),
    fg = fg(Event(time, status) ~ x + z, data = d, cause = 1),
    csc = csc(Event(time, status) ~ x + z, data = d),
    csc_par = csc(Event(time, status) ~ x + z, data = d, baseline = "weibull"),
    csc_par_off = csc(Event(time, status) ~ x + offset(0.1 * z), data = d, baseline = c("weibull", "lognormal"),
                      cause_offset = list("2" = ~ 0.2 * z)),
    csc_par_strata = csc(Event(time, status) ~ x + strata(g) + cluster(rep(1:50, length.out = nrow(d))), data = d,
                         baseline = c("gompertz", "rp")),
    binreg = cifreg_binom(Event(time, status) ~ x + z, data = d, cause = 1, time = 1),
    binjoint = cifreg_binom(Event(time, status) ~ x + z, data = d, time = c(0.5, 1), exposure = "g"),
    directcif = directcif(Event(time, status) ~ x + z, data = d, cause = 1),
    pseudo = pseudo_glm(Event(time, status) ~ x + z, data = d, times = c(0.5, 1)),
    parsurv = parsurv(Event(time, ev) ~ x + z, data = d, baseline = "weibull"),
    parsurv_mod = parsurv(Event(time, ev) ~ x + offset(0.1 * z) + strata(g), data = d, anc = list(shape = ~ z),
                          weights = rep(c(1, 2), length.out = nrow(d)), robust = TRUE),
    frailty = cox(Event(time, ev) ~ x + frailty(g), data = d),
    par_frailty_mod = parsurv(Event(time, ev) ~ x + offset(0.1 * z) + strata(g) + frailty(id), data = d, anc = list(shape = ~ z),
                              weights = rep(c(1, 2), length.out = nrow(d))),
    fg_frailty = fg(Event(time, status) ~ x + frailty(g), data = d, cause = 1),
    cure = cure(Event(time, ev) ~ x, data = d),
    cure_mod = cure(Event(time, ev) ~ x + cluster(id), data = d, cure = ~ z, weights = rep(c(1, 2), length.out = nrow(d))))
  generics <- list(
    print = function(o) utils::capture.output(print(o)),
    summary = function(o) utils::capture.output(print(summary(o))),
    plot = function(o) with_null_device(plot(o)),
    coef = coef, vcov = vcov, confint = confint, nobs = nobs, formula = formula, update = update,
    as.data.frame = as.data.frame, model.matrix = model.matrix,
    predict = function(o) tryCatch(predict(o, newdata = nd, times = c(0.5, 1)), error = function(e) predict(o, newdata = nd)))
  for (nm in names(fits)) for (g in names(generics))
    expect_no_error(suppressWarnings(generics[[g]](fits[[nm]])), message = paste(nm, g))
  # no likelihood: a clear message, not NA or a cryptic error
  for (g in list(stats::logLik, stats::AIC, stats::BIC)) expect_error(g(fits$binreg), "no likelihood")
  for (g in list(stats::logLik, stats::AIC, stats::BIC)) expect_error(g(fits$binjoint), "no likelihood")
  # no residuals by design
  expect_error(residuals(fits$directcif), "not defined for directcif")
  expect_error(residuals(fits$pseudo), "not defined for pseudo_glm")
  for (g in list(stats::logLik, stats::AIC, stats::BIC)) expect_error(g(fits$pseudo), "no likelihood")
  expect_error(residuals(fits$frailty), "frailty")
  expect_error(residuals(fits$par_frailty_mod), "frailty")
  # residuals where defined
  for (nm in c("cox", "csc", "csc_par", "csc_par_off", "csc_par_strata", "parsurv", "parsurv_mod", "cure", "cure_mod")) expect_no_error(residuals(fits[[nm]]))
  expect_equal(dim(residuals(fits$fg)), c(nrow(d), 2L))
  expect_equal(dim(residuals(fits$binreg)), c(nrow(d), 3L))
})

test_that("result objects that are not regression fits stop with a precise message", {
  d <- sim_cr(200, seed = 5); d$ev <- as.integer(d$status == 1L)
  objs <- list(km = km(Event(time, ev) ~ x, data = d), aj = aj(Event(time, status) ~ x, data = d),
               rmtl = rmtl(Event(time, status) ~ x, data = d, tau = 1),
               risk = risk_input(runif(nrow(d), 0, 0.5), times = 1),
               assessed = assess(risk_input(runif(nrow(d), 0, 0.5), times = 1), time = d$time, status = d$status, measures = "brier"),
               assessed_binary = assess(plogis(d$z), outcome = d$ev, measures = "brier"),
               hazard = hazard_np(Event(time, ev) ~ x, data = d),
               phtest = ph_test(cox(Event(time, ev) ~ x + z, data = d)),
               phtest_fg = ph_test(fg(Event(time, status) ~ x + z, data = d)),
               linktest = link_test(directcif(Event(time, status) ~ x + z, sim_dc_joint(400), link = "GOR")),
               cumres = cum_resid_test(directcif(Event(time, status) ~ x + z, sim_dc_joint(400, al = c(0, 0)), link = "PH"), B = 100, seed = 1, rng = "core", max_grid = 10L),
               power = sample_size_surv(0.8, hr = 0.7, followup = 2, survival = 0.3),
               gsdesign = gs_design(hr = 0.7, power = 0.9, k = 3, survival = 0.1, accrual = 2, followup = 3),
               adaptive = adaptive_design("fisher", alpha = 0.05, futility = 0.5),
               adaptive_an = adaptive_analysis(adaptive_design("fisher", alpha = 0.05, futility = 0.5), p1 = 0.1, info1 = 10, info2 = 10, theta = 0.2),
               simulated = sim_surv(n = 50, causes = list(baseline = "weibull", rate = 0.3, shape = 1.2), seed = 1, rng = "core"),
               simstudy = sim_study(list(a = list(n = 40, causes = list(baseline = "weibull", rate = 0.3, shape = 1.2))), list(km = list(fit = "km", formula = Event(time, status) ~ 1)),
                                    nrep = 2, targets = "survival", times = 2, seed = 1, rng = "core"),
               simdesc = sim_describe(sim_surv(n = 50, causes = list(baseline = "weibull", rate = 0.3, shape = 1.2), seed = 1, rng = "core")),
               power_sim = power_surv(n = 100, hr = 0.7, followup = 2, survival = 0.3, method = "simulation", nsim = 20, seed = 1),
               power_rmst = sample_size_surv(0.8, hr = 0.7, type = "rmst", followup = 2, accrual = 1, survival = 0.3, tau = 2,
                                             phi_size = 500, phi_reps = 5, seed = 1),
               separable = separable_effects(Event(time, status) ~ z, d, "x", breaks = c(0, 0.5, 1, 1.5, 2, 3), B = 0))
  for (nm in names(objs)) for (g in list(stats::coef, stats::vcov, stats::confint, stats::logLik, stats::AIC, stats::nobs,
                                         stats::residuals, stats::formula, stats::model.matrix))
    if (!(nm == "rmtl" && identical(g, stats::vcov))) expect_error(g(objs[[nm]]), "is not defined for the result of", info = nm)   # vcov() of rmtl() is the covariance of the areas
  expect_error(predict(objs$hazard), "is not defined for the result of")
  expect_error(predict(objs$separable), "is not defined for the result of separable_effects")
  expect_named(as.data.frame(objs$hazard), c("group", "cause", "time", "hazard", "se", "lower", "upper"))
  expect_error(predict(objs$linktest), "is not defined for the result of link_test")
  expect_error(update(objs$linktest), "is not defined for the result of link_test")
  expect_error(plot(objs$linktest), "plot\\(\\) is not defined for the result of link_test")
  expect_s3_class(as.data.frame(objs$linktest), "data.frame")
  expect_error(plot(objs$simulated), "plot\\(\\) is not defined for the result of sim_surv")
  expect_error(predict(objs$simulated), "is not defined for the result of sim_surv")
  expect_error(predict(objs$cumres), "is not defined for the result of cum_resid_test")
  expect_error(plot(objs$simdesc), "plot[(][)] is not defined for the result of sim_describe")
  expect_error(update(objs$simdesc), "is not defined for the result of sim_describe")
  expect_s3_class(as.data.frame(objs$simdesc), "data.frame")
  expect_no_error(utils::capture.output(print(summary(objs$simdesc))))
  expect_type(as.character(objs$simdesc), "character")
  expect_error(predict(objs$simstudy), "is not defined for the result of sim_study")
  expect_error(update(objs$simstudy), "is not defined for the result of sim_study")
  expect_s3_class(as.data.frame(objs$simstudy), "data.frame")
  expect_no_error(utils::capture.output(print(summary(objs$simstudy))))
  expect_error(update(objs$cumres), "is not defined for the result of cum_resid_test")
  expect_s3_class(as.data.frame(objs$cumres), "data.frame")
  expect_no_error(utils::capture.output(print(summary(objs$cumres))))
  expect_no_error(utils::capture.output(print(summary(objs$linktest))))
})

test_that("predict() of km() and aj() gives the estimates at chosen times", {
  d <- sim_cr(200, seed = 5); d$ev <- as.integer(d$status == 1L)
  k <- km(Event(time, ev) ~ x, data = d); a <- aj(Event(time, status) ~ x, data = d)
  tt <- c(0, 0.5, 1, 2)
  pk <- predict(k, times = tt); pa <- predict(a, times = tt)
  expect_equal(nrow(pk), 2L * length(tt)); expect_equal(nrow(pa), 2L * length(tt))
  expect_identical(pk$surv[pk$group == names(k@curves)[1] & pk$time == 0], 1)
  sm <- summary(k, times = tt)@tables[[1]]
  expect_equal(pk[pk$group == names(k@curves)[1], c("surv", "se", "lower", "upper")], sm[c("surv", "se", "lower", "upper")], ignore_attr = TRUE)
  expect_true(all(c("cif.1", "cif.2", "lower.1", "upper.2") %in% names(pa)))
  s1 <- survival::survfit(survival::Surv(time, ev) ~ x, data = d)
  ref <- summary(s1, times = tt, extend = TRUE)$surv
  expect_close(pk$surv, ref, 1e-12)
  expect_error(predict(k, times = -1), "non-negative")
})

test_that("a penalised path answers the S3 generics, or stops with a precise message", {
  d <- sim_cr(200, seed = 6)
  f <- fg_path(Event(time, status) ~ x + z, data = d, seed = 1, nlambda = 10)
  for (g in list(function(o) utils::capture.output(print(o)), function(o) utils::capture.output(summary(o)),
                 function(o) with_null_device(plot(o)), coef, nobs, formula, update, as.data.frame, model.matrix, logLik, AIC, BIC,
                 function(o) predict(o, newdata = d[1:3, ], times = 1)))
    expect_no_error(g(f))
  for (g in list(stats::vcov, stats::confint, stats::residuals)) expect_error(g(f), "not defined for fg_path")
})

test_that("the result of roc_curve() answers the usual generics or stops with a message", {
  d <- sim_cr(150, seed = 4)
  r <- roc_curve(list(x = d$x, z = d$z), time = d$time, status = d$status, times = 0.5)
  for (f in list(print, summary, as.data.frame, confint)) expect_no_error(utils::capture.output(f(r)))
  with_null_device(expect_no_error(plot(r)))
  for (g in list(coef, vcov, logLik, AIC, BIC, nobs, formula, update, model.matrix, predict, residuals))
    expect_error(g(r), "result of roc_curve|no likelihood")
})

test_that("the results of roc_multiclass() and roc_reg() answer the usual generics or stop with a message", {
  set.seed(4)
  d <- data.frame(y = rep(0:1, 75), age = rnorm(150))
  d$x <- d$y + 0.3 * d$age + rnorm(150)
  m <- roc_multiclass(d$x, cut(d$age, 3), B = 0)
  r <- roc_reg(x ~ age, d, outcome = "y", B = 100, seed = 1)
  for (o in list(m, r)) {
    for (f in list(print, summary, as.data.frame)) expect_no_error(utils::capture.output(f(o)))
    with_null_device(expect_no_error(plot(o)))
    for (g in list(vcov, logLik, AIC, BIC, nobs, formula, update, model.matrix, residuals))
      expect_error(g(o), "result of roc_|no likelihood")
  }
  expect_no_error(confint(r))
  expect_length(coef(r), 6L)
})

test_that("forests answer the usual S3 generics or stop with a message", {
  set.seed(1)
  d <- data.frame(x = rnorm(120), z = rnorm(120), a = rbinom(120, 1, 0.5))
  t1 <- rexp(120, exp(d$x)); cc <- runif(120, 0, 3)
  d$time <- pmin(t1, cc); d$ev <- as.integer(t1 <= cc); d$y <- d$x + rnorm(120)
  fits <- list(forest = rforest(Event(time, ev) ~ x + z, d, ntree = 50, seed = 1, rng = "core"),
               regression = rforest(y ~ x + z, d, ntree = 50, seed = 1, rng = "core"),
               causal = causal_forest(y ~ x + z, d, "a", ntree = 100, nuisance_trees = 100, seed = 1, rng = "core"))
  for (nm in names(fits)) {
    f <- fits[[nm]]
    expect_no_error(utils::capture.output(print(f)))
    expect_no_error(utils::capture.output(summary(f)))
    expect_no_error(with_null_device(plot(f)))
    for (g in list(nobs, formula, as.data.frame, stats::model.matrix, predict)) expect_no_error(g(f))
    for (g in list(stats::coef, stats::vcov, stats::confint, stats::logLik)) expect_error(g(f), "not defined for a forest")
    for (g in list(stats::AIC, stats::BIC)) expect_error(g(f))
  }
  expect_no_error(residuals(fits$regression))
  expect_no_error(update(fits$regression, ntree = 20))
})

test_that("the result of cif_coherent() answers the usual S3 generics or stops with a message", {
  d <- sim_cr(200, seed = 5)
  res <- cif_coherent(fg(Event(time, status) ~ x + z, data = d, cause = 1), fg(Event(time, status) ~ x, data = d, cause = 2),
                      newdata = d[1:2, ], times = c(0.5, 1), B = 100, seed = 1)
  expect_no_error(utils::capture.output(print(res)))
  expect_no_error(summary(res))
  expect_no_error(with_null_device(plot(res)))
  for (g in list(as.data.frame, confint)) expect_no_error(g(res))
  for (g in list(stats::coef, stats::vcov, stats::logLik, stats::predict, stats::residuals, stats::nobs, stats::formula, stats::update, stats::model.matrix))
    expect_error(g(res), "coherent incidences")
  expect_error(adjusted_risk(res, d, "x"), "cif_coherent")
})

test_that("the result of predictive_bound() answers the usual S3 generics or stops with a message", {
  d <- sim_cr(300, seed = 6); d2 <- sim_cr(300, seed = 16)
  pb <- predictive_bound(csc(Event(time, status) ~ x + z, data = d), d2, horizon = 1.5)
  expect_no_error(utils::capture.output(print(pb)))
  expect_no_error(summary(pb)); expect_no_error(as.data.frame(pb)); expect_equal(nobs(pb), 300L)
  expect_length(predict(pb, d[1:4, ]), 4L)
  expect_no_error(with_null_device(plot(pb)))
  for (g in list(stats::coef, stats::vcov, stats::confint, stats::logLik, stats::residuals, stats::update, stats::model.matrix, stats::AIC, stats::BIC))
    expect_error(g(pb), "predictive bound")
  expect_error(assess(pb, data = d2, times = 1), "predictive_bound")
  expect_error(adjusted_risk(pb, d2, "x"), "predictive_bound|SurvXPredictiveBound")
  expect_error(time_effects(pb), "SurvXPredictiveBound")
  expect_error(report(pb), "no report")
  expect_error(cindex(pb), "carries no outcome")
  expect_true(all(grepl("", utils::capture.output(sx_references(pb)))))
})

test_that("the result of model_guide() answers the usual S3 generics or stops with a message", {
  d <- sim_cr(300, seed = 6); d$ev <- as.integer(d$status == 1L)
  g <- model_guide(Event(time, ev) ~ x + z, d, goal = "extrapolation")
  expect_no_error(utils::capture.output(print(g)))
  expect_no_error(utils::capture.output(summary(g))); expect_no_error(as.data.frame(g)); expect_equal(nobs(g), 300L)
  for (g1 in list(stats::coef, stats::vcov, stats::confint, stats::logLik, stats::residuals, stats::update, stats::model.matrix, stats::formula, stats::predict, stats::AIC, stats::BIC))
    expect_error(g1(g), "model_guide")
  expect_error(assess(g, data = d, times = 1), "model_guide")
  expect_error(adjusted_risk(g, d, "x"), "model_guide|SurvXModelGuide")
  expect_error(time_effects(g), "SurvXModelGuide")
  expect_message(report(g, tempfile(fileext = ".html")), "report written")
  expect_error(cindex(g), "carries no outcome")
  expect_error(compare_models(Event(time, ev) ~ x, d, models = list(a = g), times = 1), "must be a list")
  expect_true(all(grepl("", utils::capture.output(sx_references(g)))))
  expect_error(term_value(g), "give a model fitted by")
})

test_that("the result of methods_used() answers the usual S3 generics or stops with a message", {
  d <- sim_cr(200, seed = 6); d$ev <- as.integer(d$status == 1L)
  mu <- methods_used(cox(Event(time, ev) ~ x + z, data = d))
  expect_no_error(utils::capture.output(print(mu))); expect_no_error(utils::capture.output(summary(mu))); expect_no_error(as.data.frame(mu))
  for (g1 in list(stats::coef, stats::vcov, stats::confint, stats::logLik, stats::residuals, stats::update, stats::model.matrix, stats::formula, stats::predict, stats::AIC, stats::BIC, stats::nobs))
    expect_error(g1(mu), "methods_used")
  expect_error(assess(mu, data = d, times = 1), "methods_used|SurvXMethodsUsed|object of class")
  expect_error(adjusted_risk(mu, d, "x"), "methods_used|SurvXMethodsUsed|object of class")
  expect_error(time_effects(mu), "SurvXMethodsUsed|object of class")
  expect_error(report(mu), "no report|SurvXMethodsUsed|object of class")
  expect_error(compare_models(Event(time, ev) ~ x, d, models = list(a = mu), times = 1), "must be a list|SurvXMethodsUsed|object of class")
  expect_error(term_value(mu), "give a model fitted by|SurvXMethodsUsed|object of class")
  expect_error(methods_used(mu), "SurvX fit or result|methods_used")
  expect_true(all(grepl("", utils::capture.output(sx_references(mu)))))
})

test_that("the result of term_value() answers the usual S3 generics or stops with a message", {
  d <- sim_cr(300, seed = 6); d$ev <- as.integer(d$status == 1L)
  tv <- term_value(cox(Event(time, ev) ~ x + z, data = d), folds = 0)
  expect_no_error(utils::capture.output(print(tv)))
  expect_no_error(summary(tv)); expect_no_error(as.data.frame(tv)); expect_equal(nobs(tv), 300L)
  expect_no_error(with_null_device(plot(tv)))
  for (g in list(stats::coef, stats::vcov, stats::confint, stats::logLik, stats::residuals, stats::update, stats::model.matrix, stats::formula, stats::AIC, stats::BIC))
    expect_error(g(tv), "value of terms")
  expect_error(assess(tv, data = d, times = 1), "term_value")
  expect_error(adjusted_risk(tv, d, "x"), "term_value|SurvXTermValue")
  expect_error(time_effects(tv), "SurvXTermValue")
  expect_error(report(tv), "no report")
  expect_error(cindex(tv), "carries no outcome")
  expect_error(compare_models(Event(time, ev) ~ x, d, models = list(a = tv), times = 1), "must be a list")
  expect_true(all(grepl("", utils::capture.output(sx_references(tv)))))
  expect_error(term_value(tv), "give a model fitted by")
  for (m in list(fg_path(Event(time, status) ~ x + z, d, cause = 1), rforest(Event(time, ev) ~ x + z, d, ntree = 20, seed = 1)))
    expect_error(term_value(m), "cannot be used|give a model fitted by")
})

# The evaluators against every class (design note R9 S2, section 7): a cell answers, or stops with the reason and what to
# use instead. compare_models() leaves a model it cannot score out with a warning that gives the reason.
test_that("compare_models, assess, adjusted_risk and time_effects answer or refuse every model class", {
  d <- sim_cr(300, seed = 7); d$ev <- as.integer(d$status == 1L); d$z <- as.integer(d$z > 0); d$site <- rep(1:20, length.out = nrow(d))
  f1 <- Event(time, ev) ~ x + z; f2 <- Event(time, status) ~ x + z; t0 <- 0.8
  fits <- list(
    cox = cox(f1, d), fg = fg(f2, d, cause = 1), csc = csc(f2, d), directcif = directcif(f2, d, cause = 1),
    parsurv = parsurv(f1, d, baseline = "weibull"), csc_par = csc(f2, d, baseline = "weibull"), cure = cure(f1, d),
    cox_frailty = cox(Event(time, ev) ~ x + z + frailty(site), d),
    fg_frailty = fg(Event(time, status) ~ x + z + frailty(site), d, cause = 1),
    fg_path = fg_path(f2, d, seed = 1, nlambda = 10),
    forest = rforest(f2, d, ntree = 30, seed = 1, rng = "core"),
    binreg = cifreg_binom(f2, d, cause = 1, time = t0),
    binjoint = cifreg_binom(Event(time, status) ~ x, d, time = t0, exposure = "z"),
    pseudo = pseudo_glm(f2, d, cause = 1, times = t0, link = "cloglog"))
  single <- c("cox", "parsurv", "cure", "cox_frailty")
  with_adjusted <- c("cox", "fg", "csc", "directcif", "parsurv", "csc_par", "cure", "cox_frailty", "fg_frailty", "forest", "binreg", "binjoint")
  with_time_effects <- c("cox", "fg", "csc")
  for (nm in names(fits)) {
    fit <- fits[[nm]]; one <- function(formula, data) fit
    form <- if (nm %in% single) f1 else f2
    expect_no_warning(cm <- compare_models(form, d, models = list(m = one), times = t0, folds = 0))
    expect_true(is.finite(cm@table$brier[1L]), info = nm)
    expect_true(is.finite(assess(fit, data = d, times = t0)@table$brier[1L]), info = nm)
    if (nm %in% with_adjusted) expect_s3_class(as.data.frame(adjusted_risk(fit, d, "z", times = t0, B = 0)), "data.frame")
    else expect_error(adjusted_risk(fit, d, "z", times = t0, B = 0), "takes a model fitted by.*object of class|does not take a pseudo_glm\\(\\) fit", info = nm)
    if (nm %in% with_time_effects) expect_s3_class(time_effects(fit, forms = c("constant", "log")), "SurvX::TimeEffects")
    else expect_error(time_effects(fit, forms = c("constant", "log")), if (grepl("frailty", nm)) "without frailty" else "takes a model fitted by", info = nm)
  }
  for (nm in c("fg", "fg_frailty", "fg_path", "binreg", "pseudo"))
    expect_error(assess(fits[[nm]], data = d, times = t0, cause = 2), "cause", info = nm)
  identity <- pseudo_glm(f2, d, cause = 1, times = t0)
  if (any(predict(identity, d, times = t0) < 0)) {
    expect_error(assess(identity, data = d, times = t0), "outside \\[0, 1\\]")
    expect_warning(compare_models(f2, d, models = list(m = function(formula, data) identity), times = t0, folds = 0), "outside \\[0, 1\\]")
  }
})

test_that("a model that is left out does not stop print(); a plain list is named as such", {
  d <- sim_cr(200, seed = 9)
  f2 <- Event(time, status) ~ x + z
  m <- list(fg = sx_model("fg"), tab = function(formula, data) logrank_test(data$time, as.integer(data$status > 0), data$z > 0))
  expect_warning(cm <- compare_models(f2, d, models = m, times = 0.5, folds = 0), "plain list")
  expect_output(print(cm), "left out")
  for (measure in c("auc", "brier", "calibration")) expect_no_error(with_null_device(plot(cm, measure = measure)))
  for (what in c("table", "fit")) expect_s3_class(as.data.frame(cm, what = what), "data.frame")
  expect_error(as.data.frame(cm, what = "differences"), "two or more models")      # one model was scored
})

test_that("landmark results, curves, designs and simulated data are refused by the evaluators with the reason", {
  d <- sim_cr(300, seed = 8); d$z <- as.integer(d$z > 0)
  f2 <- Event(time, status) ~ x + z
  super <- lapply(stats::setNames(nm = c("fg", "csc", "binom")), function(m) landmark(f2, d, landmarks = c(0, 0.3), horizon = 0.7, model = m))
  others <- list(landmark_aj = landmark(f2, d, landmarks = c(0, 0.3), horizon = 0.7), km = km(Event(time, status > 0) ~ z, d), aj = aj(f2, d),
                 rmtl = rmtl(f2, d, tau = 1), gs = gs_design(hr = 0.7),
                 sim = sim_surv(50, causes = list(list(baseline = "exponential", rate = 1)), seed = 1))
  for (nm in names(super)) {
    fit <- super[[nm]]
    expect_error(compare_models(f2, d, models = list(m = function(formula, data) fit), times = 0.5, folds = 0),
                 "no model could be compared.*landmark", info = nm)
    expect_error(assess(fit, data = d, times = 0.5), "landmark", info = nm)
    expect_error(adjusted_risk(fit, d, "z", times = 0.5, B = 0), "does not take a landmark", info = nm)
    expect_error(time_effects(fit), "does not take a landmark supermodel", info = nm)
  }
  for (nm in names(others)) {
    obj <- others[[nm]]
    expect_error(compare_models(f2, d, models = list(m = function(formula, data) obj), times = 0.5, folds = 0), "no model could be compared", info = nm)
    expect_error(assess(obj, data = d, times = 0.5), if (nm == "landmark_aj") "landmark" else "element 1 of x", info = nm)
    expect_error(adjusted_risk(obj, d, "z", times = 0.5, B = 0), if (nm == "landmark_aj") "landmark" else "object of class", info = nm)
    expect_error(time_effects(obj), "object of class", info = nm)
  }
})

test_that("the results of the tests print without their internal record", {
  d <- sim_cr(200, seed = 21); set.seed(4); d$g <- factor(sample(c("a", "b"), nrow(d), TRUE))
  res <- list(logrank_test(d$time, d$status > 0, d$g), gray_test(d$time, d$status, d$g),
              pepe_mori_test(d$time, d$status, d$g), fixed_time_test(d$time, d$status, d$g, t0 = 0.5),
              area_test(d$time, d$status, d$g, B = 50, seed = 1),
              rmtl_test(Event(time, status) ~ g, d, tau = 1, seed = 1),
              rmtl_test(Event(time, status) ~ g, d, tau = c(0.5, 1), B = 200, seed = 1))
  for (r in res) {
    out <- utils::capture.output(back <- print(r))
    expect_s3_class(r, "SurvXTest")
    expect_identical(back, r)
    expect_identical(out[1L], r$method)
    expect_false(any(grepl("sx_record|attr\\(|\\$boot", out)))
    expect_lt(length(out), 25L)
    expect_true(is.numeric(r$p.value))
  }
  expect_s3_class(methods_used(res[[5L]]), "SurvX::SurvXMethodsUsed")
})

test_that("parsurv() refuses several baselines with a precise message", {
  d <- sim_cr(100, seed = 3); d$ev <- as.integer(d$status > 0)
  expect_error(parsurv(Event(time, ev) ~ x, d, baseline = c("weibull", "lognormal")), "baseline must be one name")
})

test_that("tests on vectors refuse vectors of unequal length", {
  time <- c(1, 2, 3, 4, 5, 6); status <- c(1, 0, 1, 1, 0, 1); g <- rep(c("a", "b"), 3)
  for (f in list(logrank_test, gray_test)) {
    expect_error(f(time, 1, g), "same length")
    expect_error(f(time, status[1:3], g), "same length")
    expect_error(f(time[1:3], status, g), "same length")
    expect_error(f(time, status, g[1:2]), "same length")
    expect_error(f(time, status, g, strata = 1), "same length")
    expect_error(f(time, as.character(status), g), "status must be numeric")
  }
})

test_that("predict() of a Cox fit does not ignore times", {
  d <- data.frame(time = c(2, 3, 5, 7, 8, 9, 11, 12), status = c(1, 1, 0, 1, 1, 0, 1, 0), x = c(1, 0, 1, 1, 0, 0, 1, 0))
  fit <- cox(Event(time, status) ~ x, d)
  nd <- data.frame(x = 0:1)
  expect_equal(predict(fit, nd, times = c(3, 8)), predict(fit, nd, times = c(3, 8), type = "survival"))
  expect_equal(predict(fit, nd), predict(fit, nd, type = "lp"))
  expect_error(predict(fit, nd, times = 3, type = "lp"), "does not depend on time")
  for (f in list(logrank_test, gray_test))
    for (rho in list(NULL, NA, c(0, 1), "a")) expect_error(f(d$time, d$status, d$x, rho = rho), "rho must be one")
})

test_that("arguments of the wrong kind are refused by name", {
  d <- data.frame(time = c(2, 3, 5, 7, 8, 9, 11, 12), status = c(1, 1, 0, 1, 1, 0, 1, 0), x = c(1, 0, 1, 1, 0, 0, 1, 0))
  f <- Event(time, status) ~ x
  expect_error(cox(f, NULL), "data must be a data frame")
  expect_error(km(f, d[0, ]), "data has no rows")
  expect_error(cox(f, d, robust = NA), "robust must be TRUE or FALSE")
  expect_error(cox(f, d, max_iter = 2.5), "max_iter must be a whole number")
  expect_error(cox(f, d, tol = c(1, 2)), "tol must be one positive number")
  expect_error(cure(f, d, cure = 1), "one-sided formula")
  expect_error(parsurv(f, d, scale = list()), "scale must be text")
  expect_error(hazard_np(f, d, grid = c(1, 2)), "grid must be")
})

test_that("weights() gives the case weights of a model and is refused by name for other results", {
  set.seed(2); d <- data.frame(t = rexp(80), e = rbinom(80, 1, 0.7), x = rnorm(80), w = runif(80, 1, 2))
  expect_equal(as.numeric(weights(cox(Event(t, e) ~ x, d, weights = d$w))), d$w); expect_null(weights(cox(Event(t, e) ~ x, d)))
  expect_error(weights(assess(cox(Event(t, e) ~ x, d), times = 0.5)), "weights[(][)] is not defined for the result of assess")
  expect_error(weights(km(Event(t, e) ~ 1, d)), "is not defined for the result of")
})
