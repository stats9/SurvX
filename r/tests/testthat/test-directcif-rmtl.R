skip_on_cran()   # time on CRAN; the continuous integration runs every test file
# predict(<DirectCIFFit>, type = "rmtl"): the model-based restricted mean time lost RMTL_k(tau | z) = int_0^tau F_k(t | z) dt
# (Conner & Trinquart 2021, sec. 2) with delta-method standard errors (Jeong & Fine 2007, eq. (5.1)); checked against
# stats::integrate() of the predicted CIF and a numerical delta method (validation/directcif_rmtl/independent_check.R has the
# full set of fits).

# three causes: cause 1 with a plateau (Gompertz PH), competing causes 2 and 3 with Weibull times (as in
# test-directcif-constrained-mods.R)
dcc_data_rmtl <- function(n = 400, seed = 11) {
  set.seed(seed)
  d <- data.frame(x = rbinom(n, 1, 0.5), z = runif(n, -1, 1))
  E <- exp(0.5 * d$x + 0.3 * d$z); F1 <- 1 - exp(-E * 0.3 / 0.5)
  c1 <- runif(n) < F1
  t1 <- log1p(-0.5 * (-log1p(-runif(n) * F1) / E) / 0.3) / -0.5
  k <- ifelse(runif(n) < 0.4, 3L, 2L)
  t2 <- exp(log(-log(runif(n))) / 1.5 + log(3) + 0.3 * d$x * (k == 2))
  tt <- ifelse(c1, t1, t2); cause <- ifelse(c1, 1L, k)
  cs <- runif(n, 0, 6)
  d$time <- pmin(tt, cs); d$status <- ifelse(tt <= cs, cause, 0L)
  d
}

rmtl_area <- function(f, row, k, tau) {
  if (tau == 0) return(0)
  kn <- if (f@estimation == "constrained" || !length(f@knots)) numeric(0) else as.numeric(unlist(f@knots[[if (f@estimation == "joint") k else 1L]]))
  br <- sort(unique(c(0, exp(kn[is.finite(kn)]), tau))); br <- br[br <= tau]
  g <- function(t) drop(predict(f, row, times = t, cause = k))
  sum(vapply(seq_len(length(br) - 1L), function(j) integrate(g, br[j], br[j + 1L], rel.tol = 1e-12, abs.tol = 0)$value, 0))
}

test_that("RMTL equals the integral of the predicted CIF for joint, weighted and constrained fits", {
  d <- sim_cr(400)
  taus <- c(0.5, 2, 3.5)
  fits <- list(directcif(Event(time, status) ~ x + z, d),
               directcif(Event(time, status) ~ x + z, d, baseline = "spline", tvc = ~ x),
               directcif(Event(time, status) ~ x + z, d, estimation = "weighted", link = "PO"),
               directcif(Event(time, status) ~ x + z, d, estimation = "constrained", cond = "weibull"))
  for (f in fits) {
    ks <- if (f@estimation == "weighted") 1L else 1:2
    for (k in ks) {
      r <- predict(f, d[c(1, 5), ], times = taus, cause = k, type = "rmtl")
      expect_identical(dim(r), c(2L, 3L))
      expect_identical(colnames(r), paste0("tau=", taus))
      ref <- outer(1:2, seq_along(taus), Vectorize(function(i, j) rmtl_area(f, d[c(1, 5)[i], ], k, taus[j])))
      expect_close(r, ref, 1e-10)
    }
  }
})

test_that("the delta-method SE equals a numerical delta method", {
  d <- sim_cr(400)
  f <- directcif(Event(time, status) ~ x + z, d, baseline = "spline")
  row <- d[3, ]; tau <- 2.5
  pr <- predict(f, row, times = tau, cause = 2, type = "rmtl", se = TRUE)
  th <- coef(f); gr <- numeric(length(th))
  for (a in seq_along(th)) {
    h <- 1e-5 * max(1, abs(th[a])); fp <- f; fm <- f
    cp <- th; cp[a] <- th[a] + h; cm <- th; cm[a] <- th[a] - h
    fp@coefficients <- cp; fm@coefficients <- cm
    gr[a] <- (rmtl_area(fp, row, 2, tau) - rmtl_area(fm, row, 2, tau)) / (2 * h)
  }
  expect_close(pr$se, sqrt(drop(t(gr) %*% vcov(f) %*% gr)), 1e-6)
  expect_named(pr, c("rmtl", "se"))
})

test_that("identities: tau = 0, order of the horizons, monotone in tau, sum over causes at most tau", {
  d <- sim_cr(400)
  f <- directcif(Event(time, status) ~ x + z, d)
  a <- predict(f, d[1:3, ], times = c(0, 1, 2, 4), type = "rmtl")
  b <- predict(f, d[1:3, ], times = c(4, 0, 2, 1), type = "rmtl")
  expect_identical(unname(a[, 1]), rep(0, 3))
  expect_equal(unname(a), unname(b[, c(2, 4, 3, 1)]), tolerance = 1e-14)
  expect_true(all(t(apply(a, 1, diff)) > 0))
  s <- predict(f, d[1:3, ], times = 4, cause = 1, type = "rmtl") + predict(f, d[1:3, ], times = 4, cause = 2, type = "rmtl")
  expect_true(all(s < 4))
})

test_that("strata, offsets, entry and weights: the design of new rows is used", {
  d <- sim_cr(400); set.seed(4)
  d$g <- factor(sample(c("a", "b"), nrow(d), TRUE)); d$o <- 0.2 * d$z; d$w <- sample(1:3, nrow(d), TRUE)
  d$e <- pmin(runif(nrow(d), 0, 0.3), d$time / 2)
  f <- directcif(Event(time, status, entry = e) ~ x + strata(g) + offset(o), d, weights = d$w)
  r <- predict(f, d[1:4, ], times = c(1, 3), type = "rmtl", se = TRUE)
  ref <- outer(1:4, 1:2, Vectorize(function(i, j) rmtl_area(f, d[i, ], 1, c(1, 3)[j])))
  expect_close(r$rmtl, ref, 1e-10)
  expect_true(all(is.finite(r$se) & r$se > 0))
})

test_that("constrained model with three causes and covariates of G_k", {
  d <- dcc_data_rmtl()
  f <- directcif(Event(time, status) ~ x + z, d, estimation = "constrained", cond = "weibull", timing = list("2" = ~ x))
  for (k in 1:3) {
    r <- predict(f, d[1:2, ], times = c(1, 4), cause = k, type = "rmtl", se = TRUE)
    ref <- outer(1:2, 1:2, Vectorize(function(i, j) rmtl_area(f, d[i, ], k, c(1, 4)[j])))
    expect_close(r$rmtl, ref, 1e-10)
    expect_true(all(is.finite(r$se)))
  }
})

test_that("invalid horizons and causes are refused with clear messages", {
  d <- sim_cr(300)
  f <- directcif(Event(time, status) ~ x, d)
  expect_error(predict(f, d[1, ], type = "rmtl"), "times \\(the horizons tau\\) must be given")
  expect_error(predict(f, d[1, ], times = -1, type = "rmtl"), "non-negative")
  expect_error(predict(f, d[1, ], times = Inf, type = "rmtl"), "finite and non-negative")
  expect_error(predict(f, d[1, ], times = 1, cause = 3, type = "rmtl"), "cause must be between 1 and 2")
  fw <- directcif(Event(time, status) ~ x, d, estimation = "weighted")
  expect_error(predict(fw, d[1, ], times = 1, cause = 2, type = "rmtl"), "fitted for cause 1 only")
  expect_error(predict(f, d[1, ], times = 1, type = "rmst"), "must be one of")
})

test_that("type = \"cif\" is unchanged by the new argument", {
  d <- sim_cr(300)
  f <- directcif(Event(time, status) ~ x + z, d)
  expect_identical(predict(f, d[1:3, ], times = c(1, 2)), predict(f, d[1:3, ], times = c(1, 2), type = "cif"))
})

test_that("type = \"rmtl\" is refused, not ignored, by predict() of fg, csc and time_effects fits", {
  d <- sim_cr(300)
  ffg <- fg(Event(time, status) ~ x + z, d)
  fcs <- csc(Event(time, status) ~ x + z, d)
  expect_error(predict(ffg, d[1:2, ], times = 1, type = "rmtl"), "not available for fg() fits", fixed = TRUE)
  expect_error(predict(fcs, d[1:2, ], times = 1, type = "rmtl"), "not available for csc() fits", fixed = TRUE)
  te <- time_effects(ffg)
  expect_error(predict(te, d[1:2, ], times = 1, type = "rmtl"), "not available for time_effects() fits", fixed = TRUE)
  expect_identical(predict(ffg, d[1:2, ], times = 1), predict(ffg, d[1:2, ], times = 1, type = "cif"))
})
