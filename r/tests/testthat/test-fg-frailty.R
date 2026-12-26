# fg() with frailty(): Fine-Gray model with a shared gamma frailty (Katsahian et al. 2006)

# clustered competing risks with exactly proportional subdistribution hazards (Fine and Gray 1999, Beyersmann et al. 2009):
# given the frailty z of the cluster, F1(t | x) = 1 - [1 - p (1 - exp(-t))]^(z exp(x beta)); cause 2 has an exponential time
fgf_data <- function(C = 40, m = 6, theta = 0.5, beta = c(0.6, -0.5), p = 0.6, seed = 1, cens = 8) {
  set.seed(seed)
  id <- rep(seq_len(C), each = m); N <- C * m
  z <- if (theta > 0) rgamma(C, shape = 1 / theta, rate = 1 / theta)[id] else rep(1, N)
  x <- rnorm(N); g <- rbinom(N, 1, 0.5)
  eta <- z * exp(beta[1] * x + beta[2] * g)
  pc1 <- 1 - (1 - p)^eta                                   # P(cause 1)
  cause1 <- runif(N) < pc1
  u <- runif(N)
  t1 <- -log(1 - (1 - (1 - u * pc1)^(1 / eta)) / p)         # inverts F1(t) / P(cause 1) = u
  t1 <- ifelse(cause1, t1, 0)
  t2 <- rexp(N, 0.5 * exp(0.2 * x))
  ct <- runif(N, 0, cens)
  tt <- ifelse(cause1, t1, t2)
  tm <- pmin(tt, ct)
  data.frame(time = tm, status = ifelse(ct < tt, 0L, ifelse(cause1, 1L, 2L)), x = x, g = g, id = id)
}

# the marginal pseudo-likelihood of the weighted Fine-Gray rows with a gamma frailty, written out in plain R: the baseline is
# profiled by the EM fixed point, the parameters (beta, log theta) by optim
fgf_reference <- function(rows, X, cl, start_par) {
  ord <- order(rows$stop); rows <- rows[ord, ]; X <- X[ord, , drop = FALSE]; cl <- cl[ord]
  tk <- sort(unique(rows$stop[rows$status == 1L])); K <- length(tk)
  dk <- as.numeric(table(factor(rows$stop[rows$status == 1L], levels = tk)))
  Cn <- max(cl)
  Dc <- tabulate(cl[rows$status == 1L], Cn)
  atrisk <- vapply(seq_len(K), function(k) rows$start < tk[k] & rows$stop >= tk[k], logical(nrow(rows)))
  Hrow <- function(h) { cum <- c(0, cumsum(h)); cum[findInterval(rows$stop, tk) + 1L] - cum[findInterval(rows$start, tk) + 1L] }
  prof <- function(par) {
    beta <- par[-length(par)]; th <- exp(par[length(par)])
    e <- exp(drop(X %*% beta)); h <- dk / colSums(atrisk * (rows$w * e)); a <- rep(1, Cn)
    for (it in 1:5000) {
      Lam <- as.numeric(tapply(rows$w * e * Hrow(h), cl, sum))
      a <- (1 + th * Dc) / (1 + th * Lam)
      hn <- dk / colSums(atrisk * (rows$w * e * a[cl]))
      if (max(abs(hn - h) / hn) < 1e-13) { h <- hn; break }
      h <- hn
    }
    Lam <- as.numeric(tapply(rows$w * e * Hrow(h), cl, sum))
    ll <- sum(dk * log(h)) + sum(log(e[rows$status == 1L])) +
      sum(vapply(seq_len(Cn), function(c) sum(log(1 + (seq_len(Dc[c]) - 1) * th)) - (1 / th + Dc[c]) * log(1 + th * Lam[c]), numeric(1)))
    ll
  }
  o <- stats::optim(start_par, function(v) -prof(v), method = "BFGS", control = list(reltol = 1e-14, maxit = 500), hessian = FALSE)
  H <- stats::optimHess(o$par, function(v) -prof(v))
  list(par = o$par, ll = -o$value, var = solve(H))
}

test_that("the frailty Fine-Gray fit maximises the weighted marginal likelihood (plain-R reference with entry and weights)", {
  withr::local_options(survx.frailty_entry = TRUE)   # delayed entry with a frailty is refused by default
  d <- fgf_data(C = 30, m = 5, seed = 4)
  f <- fg(Event(time, status) ~ x + g + frailty(id), data = d, cause = 1)
  expect_s7_class(f, FrailtyFit)
  expect_equal(f@fg_cause, 1L)
  ex <- SurvX:::.fg_expand(d$time, d$status, NULL, 1L)
  X <- as.matrix(d[ex$id, c("x", "g")])
  ref <- fgf_reference(ex, X, d$id[ex$id], c(unname(coef(f)), log(f@theta)))
  expect_close(c(unname(coef(f)), log(f@theta)), ref$par, 1e-5)
  expect_close(unname(f@loglik), ref$ll, 1e-8)
  expect_close(sqrt(diag(f@vcov_full)), sqrt(diag(ref$var)), 5e-3)      # numerical Hessian of the reference
})

test_that("the log-likelihood without frailty does not depend on the way the model is fitted", {
  d <- fgf_data(C = 40, m = 6, theta = 1, seed = 4); d$one <- 1; d$zero <- 0
  f <- fg(Event(time, status) ~ x + g + frailty(id), data = d)
  for (h in list(fg(Event(time, status) ~ x + g + frailty(id), data = d, weights = d$one), fg(Event(time, status) ~ x + g + offset(zero) + frailty(id), data = d))) {
    expect_equal(h@loglik0, f@loglik0, tolerance = 1e-9)
    expect_equal(h@lrt$statistic, f@lrt$statistic, tolerance = 1e-6)
  }
  z <- fg(Event(time, status) ~ x + strata(g) + frailty(id), data = d)      # one baseline per stratum: also finite, below the fit with frailty
  expect_true(is.finite(z@loglik0) && z@loglik0 < z@loglik)
})

test_that("without heterogeneity the fit is the Fine-Gray model; the frailty is detected when present", {
  d0 <- fgf_data(C = 40, m = 6, theta = 0, seed = 2)
  f0 <- fg(Event(time, status) ~ x + g + frailty(id), data = d0, cause = 1)
  plain <- fg(Event(time, status) ~ x + g, data = d0, cause = 1)
  if (f0@boundary) expect_close(coef(f0), coef(plain), 1e-6) else expect_lt(f0@theta, 0.3)
  d1 <- fgf_data(C = 60, m = 8, theta = 1, seed = 3)
  f1 <- fg(Event(time, status) ~ x + g + frailty(id), data = d1, cause = 1)
  expect_false(f1@boundary); expect_lt(f1@lrt$p.value, 0.01)
  expect_true(abs(f1@theta - 1) < 0.7)
  expect_true(all(abs(coef(f1) - c(0.6, -0.5)) < 0.3))
  # the conditional effect is larger in absolute value than the marginal (Fine-Gray) one
  p1 <- fg(Event(time, status) ~ x + g, data = d1, cause = 1)
  expect_gt(abs(coef(f1)[["x"]]), abs(coef(p1)[["x"]]) - 0.02)
})

test_that("predictions, the generics, adjusted risks and assessment work for the frailty Fine-Gray fit", {
  d <- fgf_data(C = 40, m = 6, theta = 0.6, seed = 7)
  f <- fg(Event(time, status) ~ x + g + frailty(id), data = d, cause = 1)
  nd <- data.frame(x = c(0, 1), g = c(0, 1), id = c(1, 2))
  cif <- predict(f, nd, times = c(1, 3, 6))
  expect_true(all(cif >= 0 & cif <= 1)); expect_true(all(diff(t(cif)) >= -1e-12))
  # marginal CIF = 1 - (1 + theta H)^(-1/theta), conditional = 1 - exp(-H), cluster uses the posterior of the cluster
  H <- predict(f, nd, times = c(1, 3, 6), type = "cumhaz", frailty = "conditional")
  expect_close(cif, 1 - (1 + f@theta * H)^(-1 / f@theta), 1e-9)
  expect_close(predict(f, nd, times = c(1, 3, 6), frailty = "conditional"), 1 - exp(-H), 1e-9)
  expect_true(all(predict(f, nd, times = 3, frailty = "cluster") > 0))
  expect_error(predict(cox(Event(time, as.integer(status == 1)) ~ x + frailty(id), data = d), nd, times = 2, type = "cif"), "fg\\(\\)")
  for (g in list(print, summary, coef, vcov, confint, logLik, nobs, formula, as.data.frame, model.matrix)) expect_no_error(suppressWarnings(capture.output(g(f))))
  with_null_device({ plot(f); plot(f, which = "survival") })
  expect_equal(nrow(as.data.frame(f, what = "frailty")), 40L)
  expect_equal(sum(as.data.frame(f, what = "frailty")$events), sum(d$status == 1L))
  ar <- adjusted_risk(f, d, "g", times = 3, B = 0)
  expect_true(all(ar@risk$risk > 0 & ar@risk$risk < 1))
  a <- assess(f, data = d, times = 3, measures = c("brier", "auc"))
  expect_true(is.finite(a@table$brier))
  expect_true(length(sx_references(f)) > 0)
})

test_that("fg() with frailty refuses what it does not support", {
  d <- fgf_data(C = 20, m = 5, seed = 9); d$e <- 0
  expect_error(fg(Event(time, status) ~ x + frailty(id), data = d, variance = "robust"), "variance")
  expect_error(fg(Event(time, status) ~ x + frailty(id) + cluster(g), data = d), "cluster")
  expect_error(fg(Event(time, status, entry = e) ~ x + frailty(id), data = d), "delayed entry is not available")
})

test_that("the core refuses invalid inputs of sc_cox_frailty_ext", {
  call <- function(start = c(0, 0, 0.5, 0), time = c(1, 2, 3, 2), status = c(1L, 1L, 0L, 1L), w = c(1, 1, 0.5, 1)) .C(SurvX:::SX_cox_frailty_ext, 4L, 1L, 1L, as.double(start), as.double(time), as.integer(status), 1L, as.double(w), c(0.1, -0.2, 0.3, 0), 0L, double(1),
    c(0L, 0L, 1L, 1L), 2L, c(0, log(0.5)), 100L, 1e-8, est = double(2), var = double(4), info_d = double(3), info_i = integer(4), K = integer(1), tk = double(4), hk = double(4),
    shape = double(2), rate = double(2), rc = integer(1), NAOK = TRUE, PACKAGE = "SurvX")$rc
  expect_equal(call(), 0L)
  expect_equal(call(start = c(0, 0, 3, 0)), -6L)                    # start not before time
  expect_equal(call(w = c(1, 0.5, 0.5, 1)), 0L)                     # an event row with weight 0.5 is allowed (weighted events)
  expect_equal(call(w = c(1, -0.5, 0.5, 1)), -2L)                   # a negative weight
  expect_equal(call(w = c(1, 1, -1, 1)), -2L)
})

test_that("fg() with frailty: offset() shifts the coefficient by the offset slope, censoring groups reduce to the pooled model", {
  withr::local_options(survx.frailty_entry = TRUE)   # delayed entry with a frailty is refused by default
  d <- fgf_data(C = 40, m = 6, seed = 4); d$o <- 0.3 * d$x; d$one <- 1L
  f0 <- fg(Event(time, status) ~ x + g + frailty(id), data = d, cause = 1)
  fo <- fg(Event(time, status) ~ x + g + offset(o) + frailty(id), data = d, cause = 1)
  expect_equal(unname(coef(fo)), unname(coef(f0)) - c(0.3, 0), tolerance = 1e-6)
  expect_equal(fo@theta, f0@theta, tolerance = 1e-6)
  fc <- fg(Event(time, status) ~ x + g + frailty(id), data = d, cause = 1, censoring_strata = ~ one)
  expect_equal(unname(coef(fc)), unname(coef(f0)), tolerance = 1e-7)
  expect_equal(fc@theta, f0@theta, tolerance = 1e-7)
  d$grp <- rep(0:1, length.out = nrow(d))
  fs <- fg(Event(time, status) ~ x + g + frailty(id), data = d, cause = 1, censoring_strata = ~ grp)
  expect_true(fs@converged && all(is.finite(coef(fs))) && is.finite(fs@theta))
  fz <- fg(Event(time, status) ~ x + g + frailty(id), data = d, cause = 1, censoring = ~ x)
  expect_true(fz@converged && all(is.finite(coef(fz))) && is.finite(fz@theta))
})

test_that("fg() with frailty and its extras works with predict() and assess()", {
  withr::local_options(survx.frailty_entry = TRUE)   # delayed entry with a frailty is refused by default
  d <- fgf_data(C = 40, m = 6, seed = 6); d$o <- 0.2 * d$x
  set.seed(7); d$e <- ifelse(runif(nrow(d)) < 0.4, runif(nrow(d), 0, 0.3) * d$time, 0)
  f <- fg(Event(time, status, entry = e) ~ x + g + offset(o) + frailty(id), data = d, cause = 1)
  pr <- predict(f, newdata = d[1:5, ], times = c(1, 2), frailty = "marginal")
  expect_true(all(is.finite(as.matrix(pr))) || is.list(pr))
  # delayed entry: measures from time 0 are refused, and with competing events the risk after a later time needs every cause
  expect_error(assess(f, data = d, times = 1, measures = "brier"), "landmark = s")
  expect_error(assess(f, data = d, times = 1, landmark = 0.5, measures = "brier"), "incidences of every cause")
})

test_that("fg() with frailty: variance = bootstrap resamples the clusters, with the extras too", {
  withr::local_options(survx.frailty_entry = TRUE)   # delayed entry with a frailty is refused by default
  d <- fgf_data(C = 30, m = 5, seed = 8); set.seed(2); d$e <- ifelse(runif(nrow(d)) < 0.4, runif(nrow(d), 0, 0.3) * d$time, 0)
  a <- fg(Event(time, status) ~ x + g + frailty(id), data = d, variance = "bootstrap", B = 20, seed = 3)
  b <- fg(Event(time, status) ~ x + g + frailty(id), data = d, variance = "bootstrap", B = 20, seed = 3)
  expect_equal(vcov(a), vcov(b))
  expect_equal(unname(coef(a)), unname(coef(fg(Event(time, status) ~ x + g + frailty(id), data = d))))
  expect_true(all(is.finite(sqrt(diag(vcov(a))))) && !is.null(a@vcov_boot))
  expect_true(any(grepl("bootstrap of the clusters", capture.output(print(a)))))
  e <- fg(Event(time, status, entry = e) ~ x + g + frailty(id), data = d, variance = "bootstrap", B = 20, seed = 3)
  expect_true(all(is.finite(sqrt(diag(vcov(e))))))
  expect_error(fg(Event(time, status) ~ x + g + frailty(id), data = d, variance = "robust"), "variance")
})

test_that("fg() with frailty and case weights: whole-number weights equal repeated rows in the same cluster, zero weights remove rows", {
  d <- fgf_data(C = 30, m = 6, seed = 11); set.seed(3); d$w <- sample(0:3, nrow(d), TRUE)
  fw <- fg(Event(time, status) ~ x + g + frailty(id), data = d, weights = d$w)
  e <- d[rep(seq_len(nrow(d)), d$w), ]
  fr <- fg(Event(time, status) ~ x + g + frailty(id), data = e)
  expect_equal(unname(coef(fw)), unname(coef(fr)), tolerance = 1e-6)
  expect_equal(fw@theta, fr@theta, tolerance = 1e-5)
  expect_equal(fw@loglik, fr@loglik, tolerance = 1e-8)
  fz <- fg(Event(time, status) ~ x + g + frailty(id), data = d, weights = ifelse(d$w == 0, 0, 1))
  fk <- fg(Event(time, status) ~ x + g + frailty(id), data = d[d$w > 0, ])
  expect_equal(unname(coef(fz)), unname(coef(fk)), tolerance = 1e-6)
  fn <- fg(Event(time, status) ~ x + g + frailty(id), data = d, weights = d$w + 0.5)         # non-integer weights: the gamma-function form
  fi <- fg(Event(time, status) ~ x + g + frailty(id), data = d, weights = d$w + 1)
  expect_true(fn@converged && is.finite(fn@theta) && all(abs(coef(fn) - coef(fi)) < 0.3))
})
