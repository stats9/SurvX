# Weighted directcif() (estimation = "weighted") with delayed entry, case weights, clusters, strata, offsets, time-varying
# effects, censoring groups and Cox models for the censoring and entry times (ADR-028): identities, the same nuisance fits as
# fg(), refusals, and the functions that take a fit (project rule 13).
skip_on_cran()   # long-running file: run with NOT_CRAN=true (tools/run_tests.R does)

dwm_data <- function(n = 400, seed = 11) {
  set.seed(seed)
  d <- data.frame(x = rbinom(n, 1, 0.5), z = rnorm(n), g = sample(c("a", "b"), n, TRUE), id = rep(seq_len(n / 4), 4))
  t1 <- rexp(n, 0.4 * exp(0.6 * d$x)); t2 <- rexp(n, 0.3); cs <- runif(n, 0, 4)
  d$time <- pmin(t1, t2, cs)
  d$status <- ifelse(d$time == cs, 0L, ifelse(t1 < t2, 1L, 2L))
  d$e <- pmin(runif(n, 0, 0.3), d$time / 2); d$o <- 0.2 * d$z; d$w <- sample(1:3, n, TRUE)
  d
}

test_that("without modifiers the weighted fit equals the earlier estimator (A = B)", {
  d <- dwm_data()
  for (b in c("gompertz", "spline")) for (lk in list("PH", "GOR")) {
    f <- directcif(Event(time, status) ~ x + z, d, estimation = "weighted", baseline = b, link = lk)
    X <- f@X; P <- length(coef(f)); n <- nrow(d)
    r <- .C(SurvX:::SX_subdist_fit, as.integer(n), ncol(X), as.double(d$time), as.integer(d$status), SurvX:::.rm(X), 1L,
            f@alpha_free, as.double(f@alpha_value), f@base_code, f@n_knots, as.double(unlist(f@knots)), 0L,
            0L, double(P), 500L, 1e-10, theta = double(P), var = double(P * P), var_model = double(P * P),
            info_d = double(3), info_i = integer(4), n_support = integer(1), rc = integer(1), NAOK = TRUE, PACKAGE = "SurvX")
    q <- .C(SurvX:::SX_subdist_var_ipcw, as.integer(n), ncol(X), as.double(d$time), as.integer(d$status), SurvX:::.rm(X), 1L,
            f@alpha_free, as.double(f@alpha_value), f@base_code, f@n_knots, as.double(unlist(f@knots)),
            as.double(r$theta), as.double(r$var_model), var = double(P * P), rc = integer(1), NAOK = TRUE, PACKAGE = "SurvX")
    expect_equal(unname(coef(f)), r$theta, tolerance = 1e-9)
    expect_equal(f@loglik, r$info_d[2L], tolerance = 1e-9)
    expect_equal(as.vector(f@vcov_model), r$var_model, tolerance = 1e-7)
    expect_equal(as.vector(f@diagnostics$vcov_robust), r$var, tolerance = 1e-7)
    expect_equal(as.vector(vcov(f)), q$var, tolerance = 1e-7)
  }
})

test_that("identities: integer weights, entry 0, one cluster per subject, default censoring groups", {
  d <- dwm_data()
  fw <- directcif(Event(time, status) ~ x + z, d, estimation = "weighted", weights = d$w)
  fr <- directcif(Event(time, status) ~ x + z, d[rep(seq_len(nrow(d)), d$w), ], estimation = "weighted")
  expect_equal(coef(fw), coef(fr), tolerance = 1e-8)
  expect_equal(fw@vcov_model, fr@vcov_model, tolerance = 1e-7)
  f0 <- directcif(Event(time, status) ~ x + z, d, estimation = "weighted")
  for (ew in c("zhang", "geskus")) {
    fz <- directcif(Event(time, status, entry = rep(0, nrow(d))) ~ x + z, d, estimation = "weighted", entry_weights = ew)
    expect_equal(coef(fz), coef(f0), tolerance = 1e-10)
  }
  d$one <- seq_len(nrow(d))
  fc <- directcif(Event(time, status) ~ x + z + cluster(one), d, estimation = "weighted")
  expect_equal(vcov(fc), vcov(f0), tolerance = 1e-9)
  fs <- directcif(Event(time, status) ~ x + z + strata(g), d, estimation = "weighted")
  fg2 <- directcif(Event(time, status) ~ x + z + strata(g), d, estimation = "weighted", censoring_strata = ~ g)
  expect_equal(coef(fs), coef(fg2), tolerance = 1e-12)
  expect_identical(fs@cens_group, fg2@cens_group)
  fo <- directcif(Event(time, status) ~ x + z + offset(rep(0, nrow(d))), d, estimation = "weighted")
  expect_equal(coef(fo), coef(f0), tolerance = 1e-10)
  # every variance is finite in every combination
  fe <- directcif(Event(time, status, entry = e) ~ x + z + strata(g) + cluster(id), d, estimation = "weighted",
                  weights = d$w, entry_weights = "geskus", censoring_grid = 10L)
  expect_true(fe@converged)
  expect_true(all(is.finite(fe@diagnostics$vcov_ipcw)) && all(is.finite(fe@diagnostics$vcov_robust)))
})

test_that("the Cox models for censoring and entry are those of fg()", {
  d <- dwm_data()
  f <- directcif(Event(time, status) ~ x + z, d, estimation = "weighted", censoring = ~ z + x, weights = d$w)
  g <- fg(Event(time, status) ~ x + z, d, censoring = ~ z + x, weights = d$w)
  expect_equal(f@cens_coefficients, g@cens_coefficients, tolerance = 1e-10)
  expect_equal(f@cens_vcov, g@cens_vcov, tolerance = 1e-10)
  fe <- directcif(Event(time, status, entry = e) ~ x + z, d, estimation = "weighted", censoring = ~ z, truncation = ~ x)
  ge <- fg(Event(time, status, entry = e) ~ x + z, d, censoring = ~ z, truncation = ~ x)
  expect_equal(fe@cens_coefficients, ge@cens_coefficients, tolerance = 1e-10)
  expect_equal(fe@trunc_coefficients, ge@trunc_coefficients, tolerance = 1e-10)
  expect_null(fe@entry_weights)
  expect_true(any(grepl("Cox model for the entry time", capture.output(print(fe)))))
})

test_that("refusals of the weighted estimator name the argument and the reason", {
  d <- dwm_data()
  expect_error(directcif(Event(time, status) ~ x, d, censoring = ~ z), "for estimation = \"weighted\"")
  expect_error(directcif(Event(time, status) ~ x, d, entry_weights = "geskus"), "entry_weights is for estimation")
  expect_error(directcif(Event(time, status) ~ x, d, estimation = "weighted", robust = TRUE), "robust = TRUE is for")
  expect_error(directcif(Event(time, status) ~ x, d, estimation = "weighted", censoring = ~ z, truncation = ~ x),
               "needs delayed entry")
  expect_error(directcif(Event(time, status, entry = e) ~ x, d, estimation = "weighted", truncation = ~ x),
               "needs a censoring model")
  expect_error(directcif(Event(time, status, entry = e) ~ x + strata(g), d, estimation = "weighted", censoring = ~ z),
               "not available with model strata")
  expect_error(directcif(Event(time, status) ~ x, d, estimation = "weighted", cause_offset = list("2" = ~ z)),
               "only cause 1 is modelled")
  expect_error(directcif(Event(time, status) ~ x, d, estimation = "weighted", baseline = "spline", tvc = list("2" = ~ x)),
               "only cause 1 is modelled")
  expect_error(directcif(Event(time, status) ~ x, d, estimation = "weighted", tvc = ~ x), "spline")
  expect_error(directcif(Event(time, status) ~ x, d, estimation = "weighted", censoring_strata = "g"), "one-sided formula")
})

test_that("weighted fits with modifiers work with the functions that take a direct model", {
  d <- dwm_data()
  fits <- list(directcif(Event(time, status, entry = e) ~ x + z, d, estimation = "weighted"),
               directcif(Event(time, status, entry = e) ~ x + z, d, estimation = "weighted", entry_weights = "geskus"),
               directcif(Event(time, status) ~ x + z, d, estimation = "weighted", weights = d$w),
               directcif(Event(time, status) ~ x + z + strata(g) + cluster(id), d, estimation = "weighted"),
               directcif(Event(time, status) ~ x + offset(o), d, estimation = "weighted", cause_offset = list("1" = ~ z)),
               directcif(Event(time, status) ~ x + z, d, estimation = "weighted", baseline = "spline", tvc = ~ x),
               directcif(Event(time, status) ~ x + z, d, estimation = "weighted", censoring = ~ z, link = "PO"),
               directcif(Event(time, status, entry = e) ~ x + z, d, estimation = "weighted", censoring = ~ z, truncation = ~ x),
               directcif(Event(time, status) ~ x + z, d, estimation = "weighted", censoring_strata = ~ g, censoring_grid = 15L))
  for (f in fits) {
    expect_true(f@converged)
    expect_s3_class(estimates(f), "data.frame")
    expect_true(all(is.finite(confint(f))))
    expect_equal(dim(predict(f, d[1:3, ], times = c(1, 2))), c(3L, 2L))
    expect_error(predict(f, d[1:3, ], times = 1, cause = 2), "fitted for cause 1 only")
    for (ty in c("profile", "marginal", "unadjusted"))
      expect_true(all(is.finite(cif_data(f, type = ty, times = c(1, 2), B = 0)$cif)))
    if (grepl("entry = ", paste(deparse(f@model_call), collapse = ""))) {   # measures from time 0 refuse delayed entry
      expect_error(assess(f, times = 2, cause = 1), "delayed entry")
    } else expect_true(is.finite(assess(f, times = 2, cause = 1)@table$brier[1L]))
    expect_s3_class(as.data.frame(adjusted_risk(f, d, treatment = "x", times = 2, cause = 1, B = 0)), "data.frame")
    expect_error(residuals(f), "not defined")
    expect_error(ph_test(f), "ph_test")
    expect_equal(coef(update(f)), coef(f))
    expect_true(length(capture.output(summary(f))) > 5L)
    expect_true(length(capture.output(sx_references(f))) > 5L)
  }
})

test_that("the weights end with the last observation of the censoring group: log-likelihood and standard errors", {
  set.seed(21); n <- 90
  d <- data.frame(x = rnorm(n), g = rep(1:3, length.out = n), w = rep(c(1, 0.7, 1.9, 1.3), length.out = n))
  t1 <- rexp(n, 0.2 * exp(0.5 * d$x)); t2 <- rexp(n, 0.15); cs <- runif(n, 1, c(6, 10, 14)[d$g])
  d$time <- pmin(t1, t2, cs); d$status <- ifelse(d$time == cs, 0L, ifelse(t1 < t2, 1L, 2L))
  d <- d[!(d$g == 1 & d$time > max(d$time[d$g == 1 & d$status > 0])), ]; n <- nrow(d)          # the last observation of group 1 is an event
  last <- tapply(d$time, d$g, max)
  expect_lt(last[["1"]], max(d$time[d$status == 1]))
  for (cox in c(FALSE, TRUE)) {
    f <- if (cox) directcif(Event(time, status) ~ x, d, estimation = "weighted", weights = d$w, censoring_strata = ~ g, censoring = ~ x)
         else directcif(Event(time, status) ~ x, d, estimation = "weighted", weights = d$w, censoring_strata = ~ g)
    m <- if (cox) survival::coxph(survival::Surv(time, status == 0) ~ x + strata(g), d, weights = d$w, ties = "breslow", control = survival::coxph.control(eps = 1e-14))
    G <- function(i, t, left) {                          # censoring distribution of the group of subject i, failures before censorings
      own <- d$g == d$g[i]; ct <- sort(unique(d$time[own & d$status == 0])); ct <- if (left) ct[ct < t] else ct[ct <= t]
      risk <- if (cox) d$w * exp(coef(m) * d$x) else d$w
      a <- vapply(ct, function(c) sum(d$w[own & d$status == 0 & d$time == c]) / sum(risk[own & (d$time > c | (d$time == c & (cox | d$status == 0)))]), 0)
      if (cox) exp(-exp(coef(m) * d$x[i]) * sum(a)) else prod(1 - a)
    }
    F1 <- function(i, t) as.vector(predict(f, d[i, ], times = t))
    ll <- 0
    for (i in seq_len(n)) {
      t <- d$time[i]; h <- 1e-4
      ll <- ll + d$w[i] * switch(d$status[i] + 1L, log(1 - F1(i, t)), log((8 * (F1(i, t + h) - F1(i, t - h)) - (F1(i, t + 2 * h) - F1(i, t - 2 * h))) / (12 * h)), {
        end <- last[[as.character(d$g[i])]]
        ct <- sort(unique(d$time[d$g == d$g[i] & d$status == 0 & d$time >= t & d$time < end])); c0 <- c(ct, end)
        mass <- c(vapply(ct, function(c) G(i, c, TRUE) - G(i, c, FALSE), 0), G(i, end, TRUE)) / G(i, t, TRUE)
        sum(mass * log(1 - vapply(c0, function(c) F1(i, c), 0)))
      })
    }
    expect_equal(f@loglik, ll, tolerance = 1e-7)
  }
})
