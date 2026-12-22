# Joint directcif() with delayed entry, case weights, clusters, strata, offsets and time-varying effects (ADR-027, ADR-026):
# exact identities, refusals of the constrained model (strata, tvc, offsets), and the functions that take a fit (project rule 13).

dcm_data <- function(n = 400, seed = 5) {
  set.seed(seed)
  d <- data.frame(x = rbinom(n, 1, 0.5), z = rnorm(n), g = sample(c("a", "b"), n, TRUE), id = rep(seq_len(n / 4), 4))
  t1 <- rexp(n, 0.4 * exp(0.6 * d$x)); t2 <- rexp(n, 0.3); cs <- runif(n, 0, 4)
  d$time <- pmin(t1, t2, cs)
  d$status <- ifelse(d$time == cs, 0L, ifelse(t1 < t2, 1L, 2L))
  d$e <- pmin(runif(n, 0, 0.3), d$time / 2); d$o <- 0.2 * d$z; d$w <- sample(1:3, n, TRUE)
  d
}

test_that("integer case weights equal replicated rows", {
  d <- dcm_data()
  fw <- directcif(Event(time, status) ~ x + z, d, weights = d$w)
  fr <- directcif(Event(time, status) ~ x + z, d[rep(seq_len(nrow(d)), d$w), ])
  expect_equal(coef(fw), coef(fr), tolerance = 1e-9)
  expect_equal(vcov(fw), vcov(fr), tolerance = 1e-9)
  expect_equal(fw@loglik, fr@loglik, tolerance = 1e-9)
  expect_error(directcif(Event(time, status) ~ x, d, weights = -d$w), "non-negative")
})

test_that("entry 0 equals no entry, and entry changes the fit", {
  d <- dcm_data()
  f0 <- directcif(Event(time, status) ~ x, d)
  fz <- directcif(Event(time, status, entry = rep(0, nrow(d))) ~ x, d)
  expect_identical(coef(f0), coef(fz))
  fe <- directcif(Event(time, status, entry = e) ~ x, d)
  expect_true(fe@converged)
  expect_false(isTRUE(all.equal(coef(f0), coef(fe))))
  expect_true(any(grepl("Delayed entry", capture.output(print(fe)))))
  expect_true("klein2003" %in% SurvX:::.method_keys(fe))
})

test_that("an offset b0 * z equals the coefficient of z moved by b0; cause_offset acts on one cause", {
  d <- dcm_data()
  f1 <- directcif(Event(time, status) ~ x + z, d, link = "PO")
  f2 <- directcif(Event(time, status) ~ x + z + offset(0.5 * z), d, link = "PO")
  expect_equal(unname(coef(f2)[c("1:z", "2:z")]), unname(coef(f1)[c("1:z", "2:z")]) - 0.5, tolerance = 1e-6)
  expect_equal(f1@loglik, f2@loglik, tolerance = 1e-8)
  f3 <- directcif(Event(time, status) ~ x + z, d, link = "PO", cause_offset = list("2" = ~ 0.5 * z))
  expect_equal(unname(coef(f3)["2:z"]), unname(coef(f1)["2:z"]) - 0.5, tolerance = 1e-6)
  expect_equal(unname(coef(f3)["1:z"]), unname(coef(f1)["1:z"]), tolerance = 1e-6)
  # the offset of new data: its variables must be there (never a silent 0)
  expect_error(predict(f2, data.frame(x = 0:1), times = 1), "offset")
  p2 <- predict(f2, data.frame(x = 0, z = 1), times = 1)
  p1 <- predict(f1, data.frame(x = 0, z = 1), times = 1)
  expect_equal(p1, p2, tolerance = 1e-6)
})

test_that("strata give each stratum its own baseline; one cluster per subject equals robust = TRUE", {
  d <- dcm_data()
  fs <- directcif(Event(time, status) ~ x + strata(g), d)
  ix <- fs@index
  expect_equal(sort(unique(ix$role)), c("baseline", "beta", "strata"))
  expect_true(all(c("1:rho:strata(g)=b", "2:log_tau:strata(g)=b") %in% names(coef(fs))))
  pa <- predict(fs, data.frame(x = 0, g = "a"), times = 2)
  pb <- predict(fs, data.frame(x = 0, g = "b"), times = 2)
  expect_false(isTRUE(all.equal(pa, pb)))
  expect_error(predict(fs, data.frame(x = 0), times = 2), "strata")
  cd <- cif_data(fs, times = c(1, 2))
  expect_true(all(c("typical covariate values, stratum a", "typical covariate values, stratum b") %in% cd$profile))
  d$one <- seq_len(nrow(d))
  fr <- directcif(Event(time, status) ~ x, d, robust = TRUE)
  fc <- directcif(Event(time, status) ~ x + cluster(one), d)
  expect_equal(vcov(fr), vcov(fc), tolerance = 1e-12)
  expect_true(isTRUE(fr@robust) && !is.null(fr@vcov_model))
  fk <- directcif(Event(time, status) ~ x + cluster(id), d)
  expect_equal(coef(fk), coef(fr), tolerance = 1e-12)
  w <- capture_warnings(anova(directcif(Event(time, status) ~ 1 + cluster(id), d), fk))
  expect_true(length(w) > 0L && all(grepl("clustering", w)))
})

test_that("time-varying effects: spline baseline only, gamma_1 onwards, terms of the model", {
  d <- dcm_data()
  ft <- directcif(Event(time, status) ~ x + z, d, baseline = "spline", tvc = list("1" = ~ x))
  zt <- ft@index$term[ft@index$role == "tvc"]
  expect_equal(zt, c("gamma1:x", "gamma2:x", "gamma3:x"))
  expect_true(all(ft@index$cause[ft@index$role == "tvc"] == 1L))
  expect_true("mozumder2018" %in% SurvX:::.method_keys(ft))
  expect_error(directcif(Event(time, status) ~ x, d, tvc = ~ x), "spline")
  expect_error(directcif(Event(time, status) ~ x, d, baseline = "spline", tvc = ~ z), "term of the model formula")
  expect_error(directcif(Event(time, status) ~ x, d, baseline = "spline", tvc = list("3" = ~ x)), "causes of the data")
  m <- cif_data(ft, type = "marginal", times = c(1, 2))
  expect_true(all(is.finite(m$cif)))
})

test_that("strata, tvc and offsets are refused by the constrained model, with the reason", {
  d <- dcm_data()
  expect_error(directcif(Event(time, status) ~ x + strata(g), d, estimation = "constrained", cond = "weibull"),
               "estimation = \"joint\" or \"weighted\" only")
  expect_error(directcif(Event(time, status) ~ x, d, estimation = "constrained", cond = "weibull", baseline = "gompertz", tvc = ~ x),
               "estimation = \"joint\" or \"weighted\" only")
  expect_error(directcif(Event(time, status) ~ x + offset(o), d, estimation = "constrained", cond = "weibull"),
               "not available with estimation = \"constrained\"")
  expect_error(directcif(Event(time, status) ~ x, d, estimation = "constrained", cond = "weibull", cause_offset = list("1" = ~ z)),
               "not available with estimation = \"constrained\"")
})

test_that("fits with modifiers work with the functions that take a direct model", {
  d <- dcm_data()
  fits <- list(directcif(Event(time, status, entry = e) ~ x + z, d),
               directcif(Event(time, status) ~ x + z, d, weights = d$w),
               directcif(Event(time, status) ~ x + z + strata(g) + cluster(id), d),
               directcif(Event(time, status) ~ x + offset(o), d, cause_offset = list("1" = ~ z)),
               directcif(Event(time, status) ~ x + z, d, baseline = "spline", tvc = ~ x))
  for (f in fits) {
    expect_true(f@converged)
    expect_s3_class(estimates(f), "data.frame")
    expect_true(all(is.finite(confint(f))))
    expect_true(is.finite(AIC(f)))
    expect_equal(dim(predict(f, d[1:3, ], times = c(1, 2), cause = 2)), c(3L, 2L))
    for (ty in c("profile", "marginal", "unadjusted")) expect_true(all(is.finite(cif_data(f, type = ty, times = c(1, 2))$cif)))
    if (grepl("entry = ", paste(deparse(f@model_call), collapse = ""))) {   # measures from time 0 refuse delayed entry
      expect_error(assess(f, times = 2, cause = 1), "delayed entry")
    } else expect_true(is.finite(assess(f, times = 2, cause = 1)@table$brier[1L]))
    expect_s3_class(as.data.frame(adjusted_risk(f, d, treatment = "x", times = 2, cause = 1, B = 0)), "data.frame")
    expect_error(residuals(f), "not defined")
    expect_error(ph_test(f), "ph_test")
    expect_true(length(capture.output(summary(f))) > 5L)
  }
})
