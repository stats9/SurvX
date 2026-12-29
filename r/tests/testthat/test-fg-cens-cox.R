# Fine-Gray model with a Cox model for the censoring time (ADR-013, plan R8 step 1; core: fg_cens_cox.hpp).
# Oracles, none of them SurvX code:
#   (1) the point estimate: coxph(Surv(start, stop, event) ~ ..., weights, ties = "breslow") on counting-process rows built here
#       by hand from the Breslow censoring fit of coxph() (basehaz(centered = FALSE)): competing subjects stay in the risk set
#       after X_i with weight G_i(t_j-) / G_i(X_i-), G_i(t) = exp(-exp(z_i gamma) Lambda(t)), 0 after the last observation of the
#       censoring group;
#   (2) the variance: the numerical infinitesimal jackknife (central differences of the coefficients when the case weight of one
#       subject is multiplied by 1 +- eps, with the censoring model re-fitted every time).
library(survival)

cc_data <- function(n = 120, seed = 5, ties = FALSE) {
  set.seed(seed)
  d <- data.frame(x = rnorm(n), z = rbinom(n, 1, 0.5), z1 = rnorm(n), z2 = rbinom(n, 1, 0.4), g = sample(0:1, n, TRUE),
                  h = sample(0:1, n, TRUE), o = rnorm(n, 0, 0.3), cl = sample(seq_len(n %/% 3), n, TRUE))
  t1 <- rexp(n, 0.3 * exp(0.5 * d$x + d$o)); t2 <- rexp(n, 0.3 * exp(-0.4 * d$z + 0.5 * d$x))
  cs <- rexp(n, 0.18 * exp(0.7 * d$z1 - 0.5 * d$z2)) + 0.05
  if (ties) { t1 <- ceiling(t1 * 4) / 4; t2 <- ceiling(t2 * 4) / 4; cs <- ceiling(cs * 4) / 4 }
  d$time <- pmin(t1, t2, cs)
  d$status <- ifelse(d$time == cs, 0L, ifelse(t1 <= t2, 1L, 2L))
  d$wt <- runif(n, 0.5, 2)
  d
}
cc_fit <- function(d, use, w = NULL, analytic = FALSE) {
  SurvX:::.fg_fit_core(d$time, d$status, as.matrix(d[c("x", "z")]), weights = w, offset = if (use$off) d$o, strata = if (use$str) d$g,
                       group = if (use$grp) d$h, cluster = if (use$cl) d$cl, max_iter = 100L, tol = 1e-14, analytic = analytic,
                       infl = analytic, cens_z = as.matrix(d[c("z1", "z2")]))
}

# oracle (1)
cc_oracle <- function(d, use, w = NULL) suppressWarnings(cc_oracle_(d, use, w))
cc_oracle_ <- function(d, use, w = NULL) {
  n <- nrow(d); if (is.null(w)) w <- rep(1, n)
  d$w <- w
  cf <- if (use$grp) coxph(Surv(time, status == 0) ~ z1 + z2 + strata(h), d, weights = w, ties = "breslow", robust = FALSE, control = coxph.control(eps = 1e-14, iter.max = 100))
        else coxph(Surv(time, status == 0) ~ z1 + z2, d, weights = w, ties = "breslow", robust = FALSE, control = coxph.control(eps = 1e-14, iter.max = 100))
  theta <- as.vector(as.matrix(d[c("z1", "z2")]) %*% coef(cf))
  bh <- basehaz(cf, centered = FALSE)
  bhg <- function(g) { b <- if (use$grp) bh[bh$strata == paste0("h=", g), ] else bh; b[order(b$time), ] }
  Lm <- function(g, t) { b <- bhg(g); k <- sum(b$time < t); if (k == 0) 0 else b$hazard[k] }
  rows <- list()
  for (i in seq_len(n)) {
    s <- if (use$str) d$g[i] else 0L
    ts <- sort(unique(d$time[d$status == 1L & w > 0 & (if (use$str) d$g == s else TRUE)]))
    rows[[length(rows) + 1L]] <- data.frame(id = i, start = 0, stop = d$time[i], ev = as.integer(d$status[i] == 1L), ww = w[i])
    if (d$status[i] == 2L) {
      tj <- ts[ts > d$time[i]]
      if (length(tj)) {
        g <- d$h[i]; L0 <- Lm(g, d$time[i])
        r <- vapply(tj, function(t) exp(-exp(theta[i]) * (Lm(g, t) - L0)), 0)
        if (use$grp) r[tj > max(d$time[d$h == g & w > 0])] <- 0      # Lambda_g is unknown after the last observation of the group
        rows[[length(rows) + 1L]] <- data.frame(id = i, start = c(d$time[i], head(tj, -1)), stop = tj, ev = 0L, ww = w[i] * r)
      }
    }
  }
  e <- do.call(rbind, rows); e <- e[e$ww > 0, ]
  e <- cbind(e, d[e$id, c("x", "z", "o", "g")])
  fm <- stats::as.formula(paste("Surv(start, stop, ev) ~ x + z", if (use$str) "+ strata(g)", if (use$off) "+ offset(o)"))
  f <- coxph(fm, e, weights = e$ww, ties = "breslow", robust = FALSE, control = coxph.control(eps = 1e-14, iter.max = 100))
  list(beta = coef(f)[1:2], vcov = vcov(f)[1:2, 1:2], gamma = coef(cf), vgamma = vcov(cf))
}

cc_cases <- list(list(w = FALSE, off = FALSE, str = FALSE, grp = FALSE, cl = FALSE, ties = FALSE),
                 list(w = FALSE, off = FALSE, str = FALSE, grp = FALSE, cl = FALSE, ties = TRUE),
                 list(w = TRUE, off = TRUE, str = FALSE, grp = FALSE, cl = FALSE, ties = FALSE),
                 list(w = TRUE, off = TRUE, str = TRUE, grp = TRUE, cl = FALSE, ties = FALSE),
                 list(w = TRUE, off = TRUE, str = TRUE, grp = TRUE, cl = FALSE, ties = TRUE))

test_that("point estimate, model variance and censoring model = coxph on hand-built weighted rows", {
  for (use in cc_cases) {
    d <- cc_data(ties = use$ties)
    w <- if (use$w) d$wt
    a <- cc_fit(d, use, w); o <- cc_oracle(d, use, w)
    eb <- max(abs(a$coefficients - o$beta)); ev <- max(abs(a$vcov_model - o$vcov)) / max(abs(o$vcov))
    eg <- max(abs(a$cens_coefficients - o$gamma)); evg <- max(abs(a$cens_vcov - o$vgamma)) / max(abs(o$vgamma))
    cat(sprintf("\n  w %s off %s strata %s groups %s ties %s: beta %.1e, var %.1e (rel), gamma %.1e, var(gamma) %.1e (rel)", use$w, use$off,
                use$str, use$grp, use$ties, eb, ev, eg, evg))
    expect_lt(eb, 1e-7); expect_lt(ev, 1e-6); expect_lt(eg, 1e-7); expect_lt(evg, 1e-6)
  }
})

test_that("analytic = robust = numerical infinitesimal jackknife with the censoring model re-fitted", {
  for (use in cc_cases[c(1, 4, 5)]) {
    d <- cc_data(n = 90, ties = use$ties); n <- nrow(d)
    w0 <- if (use$w) d$wt else rep(1, n)
    use$cl <- FALSE
    a <- cc_fit(d, use, w0, analytic = TRUE)
    eps <- 1e-5
    D <- t(vapply(seq_len(n), function(i) {
      wp <- w0; wm <- w0; wp[i] <- wp[i] * (1 + eps); wm[i] <- wm[i] * (1 - eps)
      (cc_fit(d, use, wp)$coefficients - cc_fit(d, use, wm)$coefficients) / (2 * eps)
    }, numeric(2)))
    V <- crossprod(D)
    e <- max(abs(a$vcov_analytic - V)) / max(abs(V)); ei <- max(abs(a$infl - D)) / max(abs(D))
    cat(sprintf("\n  w %s strata %s groups %s ties %s: |analytic - IJ| %.1e, |infl - IJ rows| %.1e", use$w, use$str, use$grp, use$ties, e, ei))
    expect_lt(e, 1e-5); expect_lt(ei, 1e-5)
    expect_equal(a$vcov_robust, a$vcov_analytic, tolerance = 1e-10)
    # the censoring correction is not negligible here: the weights-known variance differs
    expect_gt(max(abs(a$vcov_model - a$vcov_analytic)) / max(abs(a$vcov_analytic)), 1e-3)
  }
})

test_that("clusters: sums of the influence rows; baseline hazard; refusals", {
  d <- cc_data(); use <- cc_cases[[3]]; use$cl <- TRUE
  a <- cc_fit(d, use, d$wt, analytic = TRUE)
  expect_equal(a$vcov_analytic, crossprod(a$infl), tolerance = 1e-9, ignore_attr = TRUE)
  use$cl <- FALSE
  b <- cc_fit(d, use, d$wt, analytic = TRUE)
  expect_equal(unname(a$vcov_analytic), unname(crossprod(rowsum(b$infl, d$cl))), tolerance = 1e-9)
  bh <- SurvX:::.fg_fit_baseline(d$time, d$status, as.matrix(d[c("x", "z")]), b$coefficients, weights = d$wt, offset = d$o,
                                 cens_z = as.matrix(d[c("z1", "z2")]))
  expect_true(all(diff(bh$cumhaz) >= 0) && all(is.finite(bh$cumhaz)))
  # delayed entry (plan R8 step 2): with every entry time 0 the entry law is a point mass and the fit is the one without entry
  f0 <- SurvX:::.fg_fit_core(d$time, d$status, as.matrix(d[c("x", "z")]), cens_z = as.matrix(d[c("z1", "z2")]), tol = 1e-13, max_iter = 100, analytic = TRUE)
  fe <- SurvX:::.fg_fit_core(d$time, d$status, as.matrix(d[c("x", "z")]), entry = rep(0, nrow(d)), cens_z = as.matrix(d[c("z1", "z2")]),
                             tol = 1e-13, max_iter = 100, analytic = TRUE)
  expect_equal(fe$coefficients, f0$coefficients, tolerance = 1e-8)
  expect_equal(fe$vcov_analytic, f0$vcov_analytic, tolerance = 1e-6)
  expect_equal(fe$cens_coefficients, f0$cens_coefficients, tolerance = 1e-8)
  # a censoring model that does not depend on the covariates (z1 constant) cannot be fitted
  expect_error(SurvX:::.fg_fit_core(d$time, d$status, as.matrix(d[c("x", "z")]), cens_z = cbind(z0 = rep(1, nrow(d)))))
})

test_that("fg(censoring = ~ z1 + z2) = the core fit; print, predict, residuals, bootstrap, refusals", {
  d <- cc_data(n = 100)
  f <- fg(Event(time, status) ~ x + z, d, censoring = ~ z1 + z2, variance = "analytic")
  a <- cc_fit(d, list(off = FALSE, str = FALSE, grp = FALSE, cl = FALSE), NULL, analytic = TRUE)
  expect_equal(unname(coef(f)), unname(a$coefficients), tolerance = 1e-7)
  expect_equal(unname(vcov(f)), unname(a$vcov_analytic), tolerance = 1e-7)
  expect_equal(unname(f@cens_coefficients), unname(a$cens_coefficients), tolerance = 1e-9)
  expect_true(any(grepl("Censoring model: Cox", capture.output(print(f)))))
  nd <- data.frame(x = c(0, 1), z = c(0, 1))
  p <- predict(f, nd, times = c(1, 3))
  expect_true(all(is.finite(p)) && all(p >= 0 & p <= 1))
  r <- residuals(f, "dfbeta")
  expect_equal(unname(crossprod(r)), unname(vcov(f)), tolerance = 1e-7)
  # a covariate-free censoring model equals the pooled model in structure: groups via censoring_strata still work together
  g <- fg(Event(time, status) ~ x + z, d, censoring = ~ z1, censoring_strata = ~ h)
  expect_true(is.finite(sum(coef(g))))
  # bootstrap with the censoring model re-fitted in every sample
  b <- fg(Event(time, status) ~ x + z, d, censoring = ~ z1 + z2, variance = "bootstrap", B = 30, seed = 3, rng = "core")
  expect_true(all(is.finite(diag(vcov(b)))) && all(diag(vcov(b)) > 0))
  expect_error(fg(Event(time, status) ~ x + z, d, censoring = ~ 1), "no covariate")
  expect_error(fg(Event(time, status) ~ x + z, d, censoring = ~ strata(h) + z1), "not allowed")
  expect_error(fg(Event(time, status) ~ x + z, d, censoring = ~ z1 + I(2 * z1)), "collinear|linear")
  d$entry <- 0
  expect_error(fg(Event(time, status, entry = entry) ~ x + z + strata(h), d, censoring = ~ z1), "model strata")
})
