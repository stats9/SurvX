# parametric cure models

sim_cure <- function(n = 500, seed = 61, entry = FALSE) {
  set.seed(seed)
  x <- rnorm(n); z <- rbinom(n, 1, 0.5)
  pi <- plogis(-0.5 + 1.0 * z)
  cured <- runif(n) < pi
  t <- ifelse(cured, Inf, rweibull(n, 1.3, 2 * exp(-0.4 * x)))
  cens <- runif(n, 0, 8)
  d <- data.frame(time = pmin(t, cens), status = as.integer(t <= cens), x = x, z = z)
  if (entry) { d$entry <- runif(n, 0, 0.3) * d$time }
  d
}

# independent R code of the log-likelihood (Weibull PH latency)
ref_cure_ll <- function(th, d, mixture) {
  u <- th[1] + th[2] * d$x; k <- exp(th[3]); c <- th[4] + th[5] * d$z; pi <- plogis(c)
  H <- function(t) exp(u) * t^k
  lf <- u + log(k) + (k - 1) * log(d$time) - H(d$time)
  Su <- exp(-H(d$time)); Se <- if (is.null(d$entry)) 1 else exp(-H(d$entry))
  if (mixture) {
    ll <- ifelse(d$status == 1, log(1 - pi) + lf, log(pi + (1 - pi) * Su)) - log(pi + (1 - pi) * Se)
  } else {
    th_c <- -log(pi)
    ll <- ifelse(d$status == 1, log(th_c) + lf, 0) - th_c * (1 - Su) + th_c * (1 - Se)
  }
  sum(ll)
}

test_that("cure() maximises the mixture and non-mixture likelihoods", {
  for (en in c(FALSE, TRUE)) for (ty in c("mixture", "nonmixture")) {
    d <- sim_cure(entry = en)
    f <- if (en) cure(Event(time, status, entry = entry) ~ x, d, cure = ~ z, type = ty)
         else cure(Event(time, status) ~ x, d, cure = ~ z, type = ty)
    expect_true(f@converged)
    expect_close(as.numeric(logLik(f)), ref_cure_ll(coef(f), d, ty == "mixture"), 1e-10)
    opt <- stats::optim(coef(f) + 0.1, function(th) -ref_cure_ll(th, d, ty == "mixture"), method = "BFGS",
                        control = list(reltol = 1e-14, maxit = 1000))
    expect_lte(as.numeric(logLik(f)) + opt$value, 1e-6)          # no better optimum
    expect_close(coef(f), opt$par, 1e-3)
  }
})

test_that("cure() agrees with flexsurvcure", {
  skip_if_not_installed("flexsurvcure")
  d <- sim_cure()
  for (mix in c(TRUE, FALSE)) {
    f <- cure(Event(time, status) ~ x, d, cure = ~ z, type = if (mix) "mixture" else "nonmixture")
    r <- flexsurvcure::flexsurvcure(survival::Surv(time, status) ~ z, data = d, dist = "weibullPH", mixture = mix,
                                    anc = list(scale = ~ x))
    expect_close(as.numeric(logLik(f)), r$loglik, 1e-5)
    nd <- data.frame(x = c(0, 1), z = c(0, 1))
    tt <- c(0.5, 2, 6)
    for (i in 1:2) {
      ref <- summary(r, newdata = nd[i, , drop = FALSE], t = tt, type = "survival", tidy = TRUE)$est
      expect_close(predict(f, nd[i, , drop = FALSE], times = tt), ref, 1e-3)
    }
  }
})

test_that("cure(): predictions, output and generics", {
  d <- sim_cure()
  f <- cure(Event(time, status) ~ x, d, cure = ~ z)
  pc <- predict(f, data.frame(x = 0, z = 0:1), type = "cured", se = TRUE)
  expect_close(pc$est, plogis(coef(f)[4] + coef(f)[5] * 0:1), 1e-12)
  expect_true(all(pc$lower < pc$est & pc$est < pc$upper))
  s <- predict(f, data.frame(x = 0, z = 1), times = c(1, 50))
  expect_close(s[1, 2], pc$est[2], 1e-6)                          # the survival levels off at the cured fraction
  expect_output(print(f), "Cured fraction")
  expect_output(print(f), "odds ratio of being cured")
  expect_output(print(f), "Farewell \\(1982\\)")
  expect_output(print(summary(f)), "Latency distribution")
  expect_length(residuals(f, "coxsnell"), nrow(d))
  with_null_device(expect_no_error(plot(f)))
  e <- estimates(f)
  expect_setequal(unique(e$role), c("baseline", "beta", "shape", "cure_baseline", "cure"))
  expect_s3_class(update(f, type = "nonmixture"), "SurvX::CureFit")
  # default: the cured fraction uses the latency covariates; ~ 1: a common fraction
  expect_length(coef(cure(Event(time, status) ~ x, d)), 5L)
  expect_length(coef(cure(Event(time, status) ~ x, d, cure = ~ 1)), 4L)
  # other latency distributions
  for (b in c("lognormal", "loglogistic", "exponential"))
    expect_true(cure(Event(time, status) ~ x, d, cure = ~ z, baseline = b)@converged, info = b)
})

test_that("cure() keeps the best converged fit of several starting points", {
  set.seed(8006); n <- 600; x <- rnorm(n)
  t0 <- rweibull(n, 1.2, 4 * exp(-0.4 * x)); cured <- rbinom(n, 1, plogis(-1 + 0.3 * x)); cens <- rexp(n, 0.15)
  d <- data.frame(time = pmin(ifelse(cured == 1, Inf, t0), cens), x = x); d$status <- as.integer(is.finite(ifelse(cured == 1, Inf, t0)) & t0 <= cens)
  f <- cure(Event(time, status) ~ x, d, cure = ~ x)
  b <- as.numeric(coef(f)); P <- length(b)
  for (ci in c(-6, -3, 0)) for (cc in c(-2, 0, 2)) {
    ini <- b; ini[P - 1L] <- ci; ini[P] <- cc
    g <- cure(Event(time, status) ~ x, d, cure = ~ x, init = ini)
    if (g@converged) expect_lte(g@loglik, f@loglik + 1e-6)
  }
})

cure_sample <- function(n = 400, seed = 8010) {
  set.seed(seed)
  d <- data.frame(x = rnorm(n), z = rbinom(n, 1, 0.5), w = rep(c(1, 2, 0.5, 1.5), length.out = n))
  t0 <- ifelse(runif(n) < plogis(-0.6 + 0.8 * d$z), Inf, 2 * (rexp(n) * exp(-0.5 * d$x))^(1 / 1.4)); cens <- runif(n, 1, 10)
  d$time <- pmin(t0, cens); d$status <- as.integer(t0 <= cens)
  d
}

test_that("cure(): units of time and far or nearly collinear covariates change nothing", {
  d <- cure_sample()
  for (b in c("weibull", "gompertz", "gengamma")) {
    f <- cure(Event(time, status) ~ x, d, cure = ~ z, baseline = b)
    for (u in c(1e-9, 1e9)) {
      g <- cure(Event(time, status) ~ x, transform(d, time = time * u), cure = ~ z, baseline = b)
      expect_equal(g@loglik, f@loglik - sum(d$status) * log(u), tolerance = 1e-9)
      expect_equal(coef(g)[c("x", "cure: z")], coef(f)[c("x", "cure: z")], tolerance = 1e-4)
    }
    g <- cure(Event(time, status) ~ x, transform(d, x = x + 1e6, z = z + 1e6), cure = ~ z, baseline = b)
    expect_equal(g@loglik, f@loglik, tolerance = 1e-10)
    expect_equal(coef(g)[c("x", "cure: z")], coef(f)[c("x", "cure: z")], tolerance = 1e-4)
  }
  set.seed(1); v <- rnorm(nrow(d))
  a <- cure(Event(time, status) ~ x + v, cbind(d, v = v), cure = ~ z); b <- cure(Event(time, status) ~ x + v, cbind(d, v = d$x + 1e-5 * v), cure = ~ z)
  expect_equal(b@loglik, a@loglik, tolerance = 1e-10)
  expect_equal(coef(b)[["v"]], coef(a)[["v"]] * 1e5, tolerance = 1e-4)
})

test_that("cure(): limits at time 0 and at infinity, bases that depend on the data, rows with missing covariates of the cured fraction", {
  d <- cure_sample(); th <- coef(f <- cure(Event(time, status) ~ x, d, cure = ~ z)); nd <- data.frame(x = c(-1, 1), z = 0:1)
  expect_equal(unname(as.matrix(predict(f, nd, times = c(0, Inf)))), unname(cbind(1, plogis(th[["cure: (Intercept)"]] + th[["cure: z"]] * nd$z))), tolerance = 1e-12)
  e <- cure(Event(time, status) ~ 1, d, baseline = "exponential")
  expect_equal(as.numeric(predict(e, d[1, ], times = c(0, Inf), type = "hazard")), c(plogis(-coef(e)[[2L]]) * exp(coef(e)[[1L]]), 0), tolerance = 1e-12)
  s <- cure(Event(time, status) ~ x, d, cure = ~ splines::ns(x, 2))
  expect_equal(as.numeric(predict(s, d[1:3, ], times = 1)), as.numeric(predict(s, times = 1))[1:3], tolerance = 1e-12)
  m <- d; m$z[c(3, 9)] <- NA
  a <- cure(Event(time, status) ~ x, m, cure = ~ z, weights = d$w); b <- cure(Event(time, status) ~ x, d[-c(3, 9), ], cure = ~ z, weights = d$w[-c(3, 9)])
  expect_identical(a@n, b@n); expect_equal(coef(a), coef(b), tolerance = 1e-12)
})

test_that("cure(): a fit without information on the cured fraction, and input without a meaning", {
  d <- cure_sample(); f <- cure(Event(time, status) ~ x, d, cure = ~ z)
  # nobody is cured and the follow-up ends early: the likelihood increases as the cured fraction goes to 0
  set.seed(1); short <- data.frame(x = rnorm(400), z = rbinom(400, 1, 0.5)); t0 <- 2 * rexp(400) * exp(-0.5 * short$x + short$z)
  short$time <- pmin(t0, 0.7); short$status <- as.integer(t0 <= 0.7)
  expect_output(print(cure(Event(time, status) ~ x, short, cure = ~ 1)), "a parameter is diverging")
  expect_error(cure(Event(time, status) ~ x, transform(d, status = 1L)), "every subject has the event")
  expect_error(cure(Event(time, status) ~ x, d, cure = ~ .), "cure")
  expect_error(cure(Event(time, status) ~ x, d, weights = rep(1, 2 * nrow(d))), "weights")
  expect_error(predict(f, transform(d[1, ], z = "a"), times = 1), "z")
  small <- cure(Event(time, status) ~ x, d, cure = ~ 1)
  expect_equal(anova(small, f)$Chisq[2L], 2 * (f@loglik - small@loglik), tolerance = 1e-10)
  expect_error(anova(f, cure(Event(time, status) ~ x, d, cure = ~ x)), "not nested")
  expect_error(anova(f, cure(Event(time, status) ~ x, d, cure = ~ z, type = "nonmixture")))
  grDevices::pdf(NULL); on.exit(grDevices::dev.off())
  expect_silent(plot(f, cured = FALSE)); expect_error(plot(f, times = 0), "times"); expect_error(plot(f, newdata = d[1, ]), "newdata"); expect_error(plot(f, cured = 2), "cured")
  skip_if_not_installed("ggplot2")
  expect_length(ggplot2::autoplot(f, cured = FALSE)$layers, length(ggplot2::autoplot(f)$layers) - 1L)
})

test_that("cure() in a large sample finds the maximum that other starting values find", {
  d <- cure_sample(6000, 8011); f <- cure(Event(time, status) ~ x, d, cure = ~ z); b <- as.numeric(coef(f))
  for (ci in c(-6, 0)) for (cc in c(-2, 2)) {
    g <- cure(Event(time, status) ~ x, d, cure = ~ z, init = c(b[1:3], ci, cc))
    if (g@converged) expect_lte(g@loglik, f@loglik + 1e-6)
  }
})
