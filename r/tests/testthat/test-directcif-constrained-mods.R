# Constrained directcif() with delayed entry, case weights, robust variance and clusters (ADR-029): exact identities through
# the R interface, refusals, printed lines, and the functions that take a fit (project rule 13).

dcc_data <- function(n = 400, seed = 11, K = 2) {
  set.seed(seed)
  d <- data.frame(x = rbinom(n, 1, 0.5), z = runif(n, -1, 1), id = rep(seq_len(n / 4), 4))
  # cause 1 with a plateau (Gompertz PH), competing causes with Weibull times (Shi, Cheng & Jeong 2013 eq. (7))
  E <- exp(0.5 * d$x + 0.3 * d$z); F1 <- 1 - exp(-E * 0.3 / 0.5)
  c1 <- runif(n) < F1
  t1 <- log1p(-0.5 * (-log1p(-runif(n) * F1) / E) / 0.3) / -0.5
  k <- if (K == 3) ifelse(runif(n) < 0.4, 3L, 2L) else rep(2L, n)
  t2 <- exp(log(-log(runif(n))) / 1.5 + log(3) + 0.3 * d$x * (k == 2))
  tt <- ifelse(c1, t1, t2); cause <- ifelse(c1, 1L, k)
  d$e <- runif(n, 0, 0.6) * (runif(n) < 0.7)
  keep <- tt > d$e
  d <- d[keep, ]; tt <- tt[keep]; cause <- cause[keep]
  cs <- d$e + runif(nrow(d), 0, 6)
  d$time <- pmin(tt, cs); d$status <- ifelse(tt <= cs, cause, 0L)
  d$w <- sample(1:3, nrow(d), TRUE)
  d
}

test_that("entry 0 equals no entry; integer weights equal replicated rows; entry changes the fit", {
  d <- dcc_data()
  f0 <- directcif(Event(time, status) ~ x + z, d, estimation = "constrained", cond = "weibull")
  fz <- directcif(Event(time, status, entry = rep(0, nrow(d))) ~ x + z, d, estimation = "constrained", cond = "weibull")
  expect_equal(coef(fz), coef(f0), tolerance = 1e-9)
  expect_equal(vcov(fz), vcov(f0), tolerance = 1e-9)
  fe <- directcif(Event(time, status, entry = e) ~ x + z, d, estimation = "constrained", cond = "weibull")
  expect_true(fe@converged)
  expect_false(isTRUE(all.equal(coef(f0), coef(fe))))
  fw <- directcif(Event(time, status, entry = e) ~ x + z, d, estimation = "constrained", cond = "weibull", weights = d$w)
  fr <- directcif(Event(time, status, entry = e) ~ x + z, d[rep(seq_len(nrow(d)), d$w), ], estimation = "constrained", cond = "weibull")
  expect_equal(coef(fw), coef(fr), tolerance = 1e-8)
  expect_equal(vcov(fw), vcov(fr), tolerance = 1e-8)
  expect_equal(fw@loglik, fr@loglik, tolerance = 1e-9)
  expect_error(directcif(Event(time, status) ~ x, d, estimation = "constrained", cond = "weibull", weights = -d$w), "non-negative")
})

test_that("cluster() and robust = TRUE give the sandwich; the model variance is kept", {
  d <- dcc_data()
  fe <- directcif(Event(time, status, entry = e) ~ x + z, d, estimation = "constrained", cond = "weibull")
  fr <- directcif(Event(time, status, entry = e) ~ x + z, d, estimation = "constrained", cond = "weibull", robust = TRUE)
  fo <- directcif(Event(time, status, entry = e) ~ x + z + cluster(seq_len(nrow(d))), d, estimation = "constrained", cond = "weibull")
  fc <- directcif(Event(time, status, entry = e) ~ x + z + cluster(id), d, estimation = "constrained", cond = "weibull")
  expect_null(fe@vcov_model)
  expect_false(fe@robust)
  expect_true(fr@robust && fc@robust)
  expect_identical(coef(fr), coef(fe))
  expect_equal(fr@vcov_model, vcov(fe), tolerance = 1e-12)
  expect_equal(vcov(fo), vcov(fr), tolerance = 1e-12)          # own-id clusters = robust over subjects
  expect_false(isTRUE(all.equal(vcov(fc), vcov(fr))))
  out <- capture.output(print(fc))
  expect_true(any(grepl("Delayed entry", out)))
  expect_true(any(grepl("robust sandwich over clusters", out)))
  expect_true(all(c("klein2003", "lin_wei1989") %in% SurvX:::.method_keys(fc)))
})

test_that("three causes with a timing covariate, entry, weights and clusters", {
  d <- dcc_data(n = 800, K = 3)
  f <- directcif(Event(time, status, entry = e) ~ x + z + cluster(id), d, estimation = "constrained", cond = "weibull",
                 timing = list("2" = ~ x), weights = d$w)
  expect_true(f@converged)
  expect_true("2:time_x" %in% names(coef(f)))
  expect_true(all(is.finite(sqrt(diag(vcov(f))))))
})

test_that("strata, tvc and offsets stay refused; weighted-estimator arguments are refused", {
  d <- dcc_data()
  d$g <- rep(c("a", "b"), length.out = nrow(d)); d$o <- 0.1 * d$z
  expect_error(directcif(Event(time, status) ~ x + strata(g), d, estimation = "constrained", cond = "weibull"), "strata")
  expect_error(directcif(Event(time, status) ~ x + offset(o), d, estimation = "constrained", cond = "weibull"), "offset")
  expect_error(directcif(Event(time, status, entry = e) ~ x, d, estimation = "constrained", cond = "weibull", entry_weights = "geskus"),
               "estimation = \"weighted\"")
})

test_that("constrained fits with modifiers work with the functions that take a direct model", {
  d <- dcc_data()
  fits <- list(directcif(Event(time, status, entry = e) ~ x + z, d, estimation = "constrained", cond = "weibull"),
               directcif(Event(time, status) ~ x + z, d, estimation = "constrained", cond = "weibull", weights = d$w),
               directcif(Event(time, status, entry = e) ~ x + z + cluster(id), d, estimation = "constrained", cond = "weibull",
                         weights = d$w))
  for (f in fits) {
    expect_true(f@converged)
    expect_s3_class(estimates(f), "data.frame")
    expect_true(all(is.finite(confint(f))))
    expect_true(is.finite(AIC(f)) && is.finite(BIC(f)) && is.finite(logLik(f)))
    expect_equal(nobs(f), nrow(d))
    expect_equal(dim(predict(f, d[1:3, ], times = c(1, 2), cause = 2)), c(3L, 2L))
    for (ty in c("profile", "marginal", "unadjusted")) expect_true(all(is.finite(cif_data(f, type = ty, times = c(1, 2))$cif)))
    if (grepl("entry = ", paste(deparse(f@model_call), collapse = ""))) {   # measures from time 0 refuse delayed entry
      expect_error(assess(f, times = 2, cause = 1), "delayed entry")
    } else expect_true(is.finite(assess(f, times = 2, cause = 1)@table$brier[1L]))
    expect_s3_class(as.data.frame(adjusted_risk(f, d, treatment = "x", times = 2, cause = 1, B = 0)), "data.frame")
    expect_error(residuals(f), "not defined")
    expect_true(length(capture.output(summary(f))) > 5L)
    expect_s3_class(as.data.frame(f), "data.frame")
    expect_true(length(capture.output(sx_references(f))) > 0L)
    pdf(NULL); expect_silent(plot(f)); dev.off()
    expect_error(report(f), "has no report")
    u <- update(f, . ~ . - z)
    expect_false("1:z" %in% names(coef(u)))
    expect_identical(u@robust, f@robust)
    expect_identical(is.null(u@weights), is.null(f@weights))
  }
})

test_that("a constrained fit that does not converge names the parameters of the other causes and suggests another cond", {
  set.seed(1); n <- 500; x <- rnorm(n)
  d <- data.frame(x = x, time = round(rexp(n, 0.3 * exp(0.3 * x)) + 0.05, 2))   # both causes with an almost exponential timing
  d$status <- ifelse(runif(n) < 0.3, 0L, sample(1:2, n, TRUE))
  m <- suppressWarnings(directcif(Event(time, status) ~ x, d, baseline = "gompertz", link = "PO", estimation = "constrained", cond = "logistic"))
  expect_false(m@converged)
  out <- utils::capture.output(print(m))
  expect_true(any(grepl("parameters of the time distribution of the other causes: 2:log_b", out)))
  expect_true(any(grepl("2:c runs to minus infinity: the timing of cause 2 is close to exponential", out, fixed = TRUE)))
  expect_true(any(grepl("use cond = \"weibull\"", out)))
  # at its limit the modified logistic distribution is the exponential distribution, a Weibull distribution with log_kappa = 0: the
  # Weibull maximum is at least as high
  w <- directcif(Event(time, status) ~ x, d, baseline = "gompertz", link = "PO", estimation = "constrained", cond = "weibull")
  expect_gte(as.numeric(logLik(w)), as.numeric(logLik(m)) - 1e-6)
  # a fit that converges, or a joint fit, says nothing of the kind
  m2 <- directcif(Event(time, status) ~ x, d, baseline = "gompertz", link = "PO", estimation = "constrained", cond = "weibull")
  expect_true(m2@converged); expect_false(any(grepl("other causes: ", utils::capture.output(print(m2)))))
})

