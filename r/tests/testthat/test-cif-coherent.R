skip_on_cran()   # time on CRAN; the continuous integration runs every test file
# cif_coherent() and predict.fg(se = TRUE) (ADR-036)
coh_data <- function(n = 250, seed = 1) {
  set.seed(seed)
  d <- data.frame(x = rnorm(n), z = rbinom(n, 1, 0.5), s = sample(1:2, n, TRUE), id = rep(1:50, length.out = n))
  t1 <- rexp(n, 0.15 * exp(0.8 * d$x)); t2 <- rexp(n, 0.10 * exp(-0.5 * d$x)); cs <- runif(n, 0, 15)
  d$time <- pmin(t1, t2, cs)
  d$status <- ifelse(d$time == cs, 0L, ifelse(t1 < t2, 1L, 2L))
  d$entry <- ifelse(runif(n) < 0.4, d$time * runif(n, 0, 0.5), 0)
  d
}

test_that("influence of the baseline and coefficients equals the numerical infinitesimal jackknife", {
  d <- coh_data(80, 3); d$time <- round(d$time, 1) + 0.1; d$entry <- d$entry / 2
  n <- nrow(d); w <- 0.5 + (seq_len(n) %% 7) / 7
  fits <- list(fg(Event(time, status) ~ x + z + strata(s), d, weights = w),
               fg(Event(time, status, entry = entry) ~ x + z, d),
               fg(Event(time, status) ~ x + z, d, censoring = ~ z),
               fg(Event(time, status, entry = entry) ~ x + z, d, censoring = ~ z, truncation = ~ x))
  for (fit in fits) {
    inf <- SurvX:::.fg_influence(fit)
    X <- sweep(fit@X, 2L, inf$zref)
    wt <- if (is.null(fit@weights)) rep(1, n) else fit@weights
    refit <- function(v) {
      r <- SurvX:::.fg_fit_core(fit@time, fit@status, X, fit@cause, fit@entry, v, fit@offset, fit@strata, fit@cens_group, NULL,
                                fit@entry_weights %||% "zhang", max_iter = 100L, tol = 1e-13, cens_z = fit@cens_z, trunc_z = fit@trunc_z)
      SurvX:::.fg_fit_baseline(fit@time, fit@status, X, r$coefficients, fit@cause, fit@entry, v, fit@offset, fit@strata,
                               fit@cens_group, fit@entry_weights %||% "zhang", cens_z = fit@cens_z, trunc_z = fit@trunc_z)$cumhaz
    }
    DH <- matrix(inf$infl_cumhaz, inf$n_cl, inf$m, byrow = TRUE)
    k <- which(fit@status == 2L)[1L]
    h <- 1e-4; up <- wt; dn <- wt; up[k] <- wt[k] * (1 + h); dn[k] <- wt[k] * (1 - h)
    expect_lt(max(abs((refit(up) - refit(dn)) / (2 * h) - DH[k, ])), 1e-8)
  }
})

test_that("a stratum without events of the cause has incidence and standard error zero", {
  d <- coh_data(120, 5); d$status[d$s == 2 & d$status == 1L] <- 0L
  f1 <- fg(Event(time, status) ~ x + strata(s), d); f2 <- fg(Event(time, status) ~ x + strata(s), d, cause = 2)
  nd <- data.frame(x = c(0.3, 0.3), s = 1:2)
  p <- predict(f1, nd, c(2, 6), se = TRUE)
  expect_equal(p$cif, predict(f1, nd, c(2, 6)))
  expect_true(all(p$cif[1, ] > 0 & p$se[1, ] > 0))
  expect_true(all(p$cif[2, ] == 0 & p$se[2, ] == 0))
  e <- as.data.frame(cif_coherent(f1, f2, newdata = nd, times = c(2, 6), B = 100, seed = 1, rng = "core"))
  expect_true(all(e$cif[e$cause == 1 & e$subject == 2] == 0) && all(e$cif[e$cause == 2] > 0))
})

test_that("the coherent curves are min(F, c), add up to at most one and leave coherent subjects unchanged", {
  d <- coh_data()
  f1 <- fg(Event(time, status) ~ x, d, cause = 1); f2 <- fg(Event(time, status) ~ x + z, d, cause = 2)
  nd <- data.frame(x = c(0, 3), z = 0)
  res <- cif_coherent(f2, f1, newdata = nd, times = 1:12, B = 200, seed = 1, rng = "core")
  e <- as.data.frame(res)
  expect_identical(res@causes, 1:2)
  expect_equal(e$cif[e$cause == 1 & e$subject == 2], as.numeric(predict(f1, nd[2, , drop = FALSE], 1:12)), tolerance = 1e-8)
  for (i in 1:2) {
    a <- e[e$subject == i & e$cause == 1, ]; b <- e[e$subject == i & e$cause == 2, ]
    expect_true(all(a$coherent + b$coherent <= 1 + 1e-12))
    expect_equal(a$coherent, pmin(a$cif, res@levels[i, 1L]), tolerance = 1e-12)
  }
  expect_identical(res@removed > 0, c(FALSE, TRUE))
  expect_equal(e$coherent[e$subject == 1], e$cif[e$subject == 1])
  expect_true(all(e$coherent_lower <= e$coherent + 1e-12 & e$coherent_upper >= e$coherent - 1e-12))
  expect_identical(res, cif_coherent(f2, f1, newdata = nd, times = 1:12, B = 200, seed = 1, rng = "core"))
  set.seed(2); s0 <- .Random.seed
  invisible(cif_coherent(f1, f2, newdata = nd, times = 3, B = 100, seed = 1, rng = "core"))
  expect_identical(.Random.seed, s0)
  p <- predict(f1, nd, c(2, 6), se = TRUE)
  expect_equal(p$cif, predict(f1, nd, c(2, 6)))
  expect_true(all(p$se > 0 & p$lower < p$cif & p$upper > p$cif))
})

test_that("the results do not depend on the number of threads", {
  d <- coh_data(); d$entry <- d$entry / 2
  nd <- data.frame(x = c(0, 3), z = 0); run <- function(k) {
    f1 <- fg(Event(time, status, entry = entry) ~ x, d, cause = 1); f2 <- fg(Event(time, status, entry = entry) ~ x, d, cause = 2)
    list(as.data.frame(cif_coherent(f1, f2, newdata = nd, times = c(2, 6), B = 201, seed = 1, rng = "core", threads = k)),
         predict(f1, nd, c(2, 6), se = TRUE, threads = k))
  }
  expect_identical(run(1L), run(3L))
  expect_error(run(0), "threads")
})

test_that("other models are accepted without intervals", {
  d <- coh_data()
  f1 <- fg(Event(time, status) ~ x, d, cause = 1)
  nd <- data.frame(x = c(0, 3), z = 0)
  others <- list(csc(Event(time, status) ~ x, d), directcif(Event(time, status) ~ x, d, cause = 2),
                 csc(Event(time, status) ~ x, d, baseline = "weibull"),
                 fg(Event(time, status) ~ x + frailty(id), d, cause = 2),
                 fg_path(Event(time, status) ~ x + z, d, cause = 2),
                 rforest(Event(time, status) ~ x + z, d, ntree = 30, seed = 1, rng = "core"))
  for (m in others) {
    res <- cif_coherent(f1, "2" = m, newdata = nd, times = c(2, 6))
    expect_false(res@interval)
    e <- as.data.frame(res)
    expect_true(all(e$coherent <= e$cif + 1e-12) && !anyNA(e$coherent))
    expect_true(all(rowsum(e$coherent, paste(e$subject, e$time)) <= 1 + 1e-12))
  }
})

test_that("messages, generics and plots of the result", {
  d <- coh_data()
  f1 <- fg(Event(time, status) ~ x, d, cause = 1); f2 <- fg(Event(time, status) ~ x, d, cause = 2)
  nd <- data.frame(x = c(0, 3))
  res <- cif_coherent(f1, f2, newdata = nd, times = c(1, 5, 10), B = 200, seed = 1)
  expect_output(print(res), "1 of 2 subject")
  expect_identical(nrow(summary(res)), 2L)
  expect_identical(nrow(confint(res)), 12L)
  expect_gt(length(sx_references(res)), 3L)
  for (g in list(coef, vcov, logLik, predict, residuals, nobs)) expect_error(g(res), "coherent incidences")
  expect_error(cif_coherent(f1, newdata = nd, times = 1), "at least two causes")
  expect_error(cif_coherent(f1, f1, newdata = nd, times = 1), "once only")
  expect_error(cif_coherent("2" = f1, f2, newdata = nd, times = 1), "fitted for cause 1")
  expect_error(cif_coherent(f1, f2, newdata = nd, times = c(1, 5), tau = 2), "tau")
  expect_error(cif_coherent(f1, fg(Event(time, status) ~ x, d[-1, ], cause = 2), newdata = nd, times = 1), "same subjects")
  expect_error(cif_coherent(f1, cox(Event(time, status == 2) ~ x, d), newdata = nd, times = 1), "not one")
  expect_error(cif_coherent(f1, csc(Event(time, status) ~ x, d), newdata = nd, times = 1), "once only")
  expect_error(predict(fg(Event(time, status) ~ x + frailty(x > 0), d, cause = 1), nd, 1, se = TRUE), "frailty")
  with_null_device({
    plot(res, 2)
    plot(res, 2, conf.int = FALSE, original = FALSE, total = FALSE, legend = FALSE, reference = FALSE, title = NULL,
         subtitle = NULL, xlab = "t", ylab = NULL, caption = NULL, col = c("red", "blue"), lty = c(1, 3, 2), lwd = 1)
    plot(cif_coherent(f1, f2, newdata = nd, times = 5, B = 100, seed = 1))
  })
  if (requireNamespace("ggplot2", quietly = TRUE)) {
    expect_no_error(ggplot2::ggplot_build(ggplot2::autoplot(res, 2)))
    expect_no_error(ggplot2::ggplot_build(ggplot2::autoplot(res, 2, conf.int = FALSE, total = FALSE, legend = FALSE)))
  }
})

# every class of model that gives cumulative incidences, in every pair and in rotated triples of classes (claim: one operator for all of them)
coh3_data <- function(n = 300, seed = 11) {
  set.seed(seed)
  d <- data.frame(x = rnorm(n), z = rbinom(n, 1, 0.5), id = rep(1:60, length.out = n))
  t1 <- rexp(n, 0.12 * exp(0.6 * d$x)); t2 <- rexp(n, 0.09 * exp(-0.4 * d$x)); t3 <- rexp(n, 0.06); cs <- runif(n, 0, 15)
  d$time <- pmin(t1, t2, t3, cs)
  d$status <- ifelse(d$time == cs, 0L, ifelse(d$time == t1, 1L, ifelse(d$time == t2, 2L, 3L)))
  d
}
# the fit of one class that provides cause k (a multi-cause class provides all causes, the name of the argument selects one)
coh_providers <- function(d, k, shared) {
  list(
    fg = fg(Event(time, status) ~ x, d, cause = k),
    fg_frailty = fg(Event(time, status) ~ x + frailty(id), d, cause = k),
    fg_path = fg_path(Event(time, status) ~ x + z, d, cause = k),
    directcif = directcif(Event(time, status) ~ x, d, cause = k),
    csc_cox = shared$csc_cox, csc_weibull = shared$csc_weibull, rforest = shared$rforest)
}

test_that("cif_coherent accepts every class of model of cumulative incidences in every pair and in rotated triples", {
  skip_on_cran()
  d <- coh3_data(); nd <- data.frame(x = c(-1, 2), z = 0)
  shared <- list(csc_cox = csc(Event(time, status) ~ x, d), csc_weibull = csc(Event(time, status) ~ x, d, baseline = "weibull"),
                 rforest = rforest(Event(time, status) ~ x + z, d, ntree = 30, seed = 1, rng = "core"))
  prov <- lapply(1:3, function(k) coh_providers(d, k, shared))
  classes <- names(prov[[1L]])
  check <- function(models, label) {
    names(models) <- as.character(seq_along(models))
    res <- tryCatch(do.call(cif_coherent, c(models, list(newdata = nd, times = c(2, 6)))), error = function(e) stop(label, ": ", conditionMessage(e), call. = FALSE))
    e <- as.data.frame(res)
    expect_false(anyNA(e$coherent), info = label)
    expect_true(all(e$coherent <= e$cif + 1e-12), info = label)
    expect_true(all(rowsum(e$coherent, paste(e$subject, e$time)) <= 1 + 1e-12), info = label)
  }
  # pairs: cause 1 from class a, cause 2 from class b (all 49)
  for (a in classes) for (b in classes) check(list(prov[[1L]][[a]], prov[[2L]][[b]]), paste("pair", a, b))
  # triples: cause k from class (i + s k) mod 7, a Latin arrangement in which every class meets every other
  for (s in 0:6) for (i in seq_along(classes) - 1L) {
    pick <- classes[(i + s * 0:2) %% length(classes) + 1L]
    check(lapply(1:3, function(k) prov[[k]][[pick[k]]]), paste("triple", paste(pick, collapse = " / ")))
  }
})

test_that("cif_coherent refuses the models that give no curve, and intervals unless every model is an fg() fit", {
  d <- coh3_data(150); nd <- data.frame(x = 0, z = 0)
  f1 <- fg(Event(time, status) ~ x, d, cause = 1)
  expect_error(cif_coherent(f1, "2" = cifreg_binom(Event(time, status) ~ x, d, time = 4, cause = 2), newdata = nd, times = 4), "model the risk at chosen times only")
  expect_error(cif_coherent(f1, "2" = pseudo_glm(Event(time, status) ~ x, d, times = 4, cause = 2), newdata = nd, times = 4), "model the risk at chosen times only")
  d$ev <- as.integer(d$status > 0)
  expect_error(cif_coherent(f1, "2" = cox(Event(time, ev) ~ x + frailty(id), d), newdata = nd, times = 4), "model of the survival function")
  expect_error(cif_coherent(f1, "2" = parsurv(Event(time, ev) ~ x, d, baseline = "weibull"), newdata = nd, times = 4), "takes models of cumulative incidences")
  expect_error(cif_coherent(f1, "2" = directcif(Event(time, status) ~ x, d, cause = 2), newdata = nd, times = 4, interval = TRUE), "only when every model is an fg")
})

test_that("gamma is checked also when no intervals are computed", {
  d <- sim_cr(100, seed = 3)
  m <- csc(Event(time, status) ~ x, d)
  expect_error(cif_coherent(m, newdata = d[1:2, ], times = 1, gamma = 2.5), "gamma must be a number between 0 and 1")
})
