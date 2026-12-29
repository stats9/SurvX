# cure() with case weights, robust = TRUE and cluster() (sc_cure_fit2)
skip_on_cran()   # long-running file: run with NOT_CRAN=true (tools/run_tests.R does)

sim_cure_mod <- function(n = 400, seed = 7) {
  set.seed(seed)
  d <- data.frame(x = rnorm(n), z = rbinom(n, 1, 0.5), id = rep(seq_len(n / 4), each = 4))
  cured <- runif(n) < plogis(-0.4 + 1.0 * d$z)
  t <- ifelse(cured, Inf, rweibull(n, 1.3, 2 * exp(-0.4 * d$x)))
  cens <- runif(n, 0, 8)
  d$time <- pmin(t, cens); d$status <- as.integer(t <= cens)
  d$entry <- ifelse(runif(n) < 0.3, d$time * runif(n) * 0.5, 0)
  d$wi <- 1L + (seq_len(n) %% 3L); d$w <- 0.4 + runif(n)
  d
}

# independent contributions of the Weibull PH mixture / promotion-time likelihood with entry, theta = (b0, b_x, s, g0, g_z)
ref_cure_contrib <- function(th, d, mixture) {
  u <- th[1] + th[2] * d$x; k <- exp(th[3]); pi <- plogis(th[4] + th[5] * d$z)
  Su <- function(t) exp(-exp(u) * t^k)
  lf <- u + log(k) + (k - 1) * log(d$time) + log(Su(d$time))
  S <- if (mixture) function(t) pi + (1 - pi) * Su(t) else function(t) exp(log(pi) * (1 - Su(t)))
  l <- if (mixture) ifelse(d$status == 1, log(1 - pi) + lf, log(S(d$time)))
       else ifelse(d$status == 1, log(-log(pi)) + lf, 0) + log(S(d$time))
  l - log(S(d$entry))
}

test_that("whole-number weights give the fit of replicated rows; zero weights drop rows", {
  d <- sim_cure_mod(); dr <- d[rep(seq_len(nrow(d)), d$wi), ]
  for (ty in c("mixture", "nonmixture")) {
    fw <- cure(Event(time, status, entry = entry) ~ x, d, cure = ~ z, type = ty, weights = d$wi)
    fr <- cure(Event(time, status, entry = entry) ~ x, dr, cure = ~ z, type = ty)
    expect_equal(coef(fw), coef(fr), tolerance = 1e-8)
    expect_equal(vcov(fw), vcov(fr), tolerance = 1e-7)
    expect_equal(as.numeric(logLik(fw)), as.numeric(logLik(fr)), tolerance = 1e-10)
    w0 <- as.numeric(seq_len(nrow(d)) %% 5L != 0L)
    f0 <- cure(Event(time, status, entry = entry) ~ x, d, cure = ~ z, type = ty, weights = w0)
    fs <- cure(Event(time, status, entry = entry) ~ x, d[w0 == 1, ], cure = ~ z, type = ty)
    expect_equal(coef(f0), coef(fs), tolerance = 1e-8)
  }
  # no weights and unit weights: the same fit
  expect_equal(coef(cure(Event(time, status) ~ x, d, cure = ~ z, weights = rep(1, nrow(d)))),
               coef(cure(Event(time, status) ~ x, d, cure = ~ z)), tolerance = 1e-12)
})

test_that("weighted likelihood and the clustered sandwich agree with independent code", {
  d <- sim_cure_mod()
  for (ty in c("mixture", "nonmixture")) {
    fit <- cure(Event(time, status, entry = entry) ~ x + cluster(id), d, cure = ~ z, type = ty, weights = d$w)
    th <- unname(coef(fit)); mix <- ty == "mixture"
    ll <- function(p) sum(d$w * ref_cure_contrib(p, d, mix))
    expect_equal(as.numeric(logLik(fit)), ll(th), tolerance = 1e-12)
    # scores and information by central differences of the independent contributions
    h <- 1e-5; P <- length(th)
    U <- sapply(seq_len(P), function(j) { e <- replace(numeric(P), j, h)
      d$w * (ref_cure_contrib(th + e, d, mix) - ref_cure_contrib(th - e, d, mix)) / (2 * h) })
    expect_lt(max(abs(colSums(U))), 1e-4)
    A <- -sapply(seq_len(P), function(j) { e <- replace(numeric(P), j, h)
      vapply(seq_len(P), function(k) { f <- replace(numeric(P), k, h)
        sum(d$w * (ref_cure_contrib(th + e + f, d, mix) - ref_cure_contrib(th + e - f, d, mix) -
                   ref_cure_contrib(th - e + f, d, mix) + ref_cure_contrib(th - e - f, d, mix))) / (4 * h * h) }, 0) })
    Ai <- solve(A)
    expect_equal(unname(fit@vcov_model), Ai, tolerance = 1e-4)
    expect_equal(unname(vcov(fit)), Ai %*% crossprod(rowsum(U, d$id)) %*% Ai, tolerance = 1e-4)
    expect_true(isTRUE(fit@robust))
  }
  # robust = TRUE without cluster(): every row its own cluster; the estimates do not change
  f1 <- cure(Event(time, status) ~ x, d, cure = ~ z, robust = TRUE)
  f2 <- cure(Event(time, status) ~ x, d, cure = ~ z)
  expect_identical(coef(f1), coef(f2)); expect_equal(f1@vcov_model, vcov(f2))
  expect_false(isTRUE(all.equal(vcov(f1), vcov(f2))))
})

test_that("cure() with weights and clusters: output, generics and other functions", {
  d <- sim_cure_mod()
  fit <- cure(Event(time, status) ~ x + cluster(id), d, cure = ~ z, weights = d$w)
  out <- capture.output(print(fit))
  expect_true(any(grepl("Model includes: case weights", out, fixed = TRUE)))
  expect_true(any(grepl("Standard errors: robust, clustered on 100 clusters (Lin & Wei 1989)", out, fixed = TRUE)))
  expect_true(any(grepl("Lin & Wei (1989)", out, fixed = TRUE)))
  expect_true(any(grepl("Lin DY, Wei LJ (1989)", capture.output(sx_references(fit)), fixed = TRUE)))
  out2 <- capture.output(print(cure(Event(time, status) ~ x, d, cure = ~ z, robust = TRUE)))
  expect_true(any(grepl("Standard errors: robust sandwich (Lin & Wei 1989)", out2, fixed = TRUE)))
  expect_no_error(capture.output(print(summary(fit))))
  expect_equal(sqrt(diag(vcov(fit))), estimates(fit)$se, ignore_attr = TRUE)
  ci <- confint(fit); expect_equal(dim(ci), c(5L, 2L))
  nd <- data.frame(x = c(0, 1), z = 0:1)
  p <- predict(fit, nd, times = c(1, 3), se = TRUE)
  expect_true(all(is.finite(p$se)))
  expect_equal(dim(predict(fit, nd, type = "cured")), c(2L, 1L))
  expect_length(residuals(fit), nrow(d))
  # update keeps cluster(), the weights and the cure formula
  fu <- update(fit, . ~ . - x)
  expect_true(isTRUE(fu@robust)); expect_false(is.null(fu@cluster)); expect_identical(fu@weights, fit@weights)
  expect_named(coef(fu), c("(Intercept)", "log(shape)", "cure: (Intercept)", "cure: z"))
  expect_no_error(with_null_device(plot(fit)))
  fz <- cure(Event(time, status) ~ x + z + cluster(id), d, cure = ~ z, weights = d$w)
  expect_no_error(capture.output(adjusted_risk(fz, d, treatment = "z", times = 2, B = 20, seed = 1, rng = "core")))
  expect_no_error(cindex(fit, times = 2))
  expect_no_error(capture.output(assess(fit, times = 2)))
  expect_error(cif_data(fit), "one event")
})

test_that("cure(): messages for strata(), specials in the cure formula, weights and robust", {
  d <- sim_cure_mod()
  expect_error(cure(Event(time, status) ~ x + strata(z), d), "strata() is not available in cure()", fixed = TRUE)
  expect_error(cure(Event(time, status) ~ x, d, cure = ~ cluster(id)), "ordinary covariates only", fixed = TRUE)
  expect_error(cure(Event(time, status) ~ x, d, cure = ~ z + strata(id)), "ordinary covariates only", fixed = TRUE)
  expect_error(cure(Event(time, status) ~ x + frailty(id), d), "frailty()", fixed = TRUE)
  expect_error(cure(Event(time, status) ~ x + offset(z), d), "offset()", fixed = TRUE)
  expect_error(cure(Event(time, status) ~ x, d, weights = -d$w), "finite and non-negative")
  expect_error(cure(Event(time, status) ~ x, d, weights = d$w[-1]), "one value per row")
  expect_error(cure(Event(time, status) ~ x, d, weights = "a"), "numeric")
  expect_error(cure(Event(time, status) ~ x, d, robust = NA), "robust must be TRUE or FALSE")
  expect_error(cure(Event(time, status) ~ x, d, init = 1:3), "init must have 5 values")
})

test_that("adjusted_risk() of cure(): a treatment of the cured fraction only, with case weights", {
  d <- sim_cure_mod(); d$v <- rnorm(nrow(d))
  fit <- cure(Event(time, status) ~ x, d, cure = ~ z + v, weights = d$w)
  ar <- adjusted_risk(fit, d, treatment = "z", times = c(1, 3), B = 0)
  # standardisation by hand: weighted mean over the subjects of 1 - S(t | x_i, z = l, v_i), Weibull PH mixture
  b <- unname(coef(fit))
  for (l in 0:1) for (t in c(1, 3)) {
    pi <- plogis(b[4] + b[5] * l + b[6] * d$v)
    S <- pi + (1 - pi) * exp(-exp(b[1] + b[2] * d$x) * t^exp(b[3]))
    r <- ar@risk$risk[ar@risk$level == as.character(l) & ar@risk$time == t & ar@risk$method == "gformula"]
    expect_equal(r, sum(d$w * (1 - S)) / sum(d$w), tolerance = 1e-12)
  }
  # the default treatment model and censoring model contain the covariates of both formulas
  ai <- adjusted_risk(fit, d, treatment = "z", times = 2, B = 0, method = "all")
  expect_identical(attr(stats::terms(ai@ps_formula), "term.labels"), c("x", "v"))
  expect_true(all(is.finite(ai@risk$risk)))
  # a treatment in neither formula is still refused
  expect_error(adjusted_risk(fit, transform(d, u = rbinom(nrow(d), 1, 0.5)), treatment = "u", times = 2, B = 0),
               "is not a covariate of the model")
})
