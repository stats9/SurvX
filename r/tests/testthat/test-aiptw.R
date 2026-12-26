# adjusted_risk(method = "aiptw"): augmented inverse probability of treatment weighting of the cumulative incidence
skip_on_cran()   # long-running file: run with NOT_CRAN=true (tools/run_tests.R does)

aiptw_data <- function(seed = 21, n = 500) {
  set.seed(seed)
  x1 <- rnorm(n); x2 <- rbinom(n, 1, 0.5)
  trt <- rbinom(n, 1, plogis(0.7 * x1 - 0.3 * x2))
  t1 <- rexp(n, 0.15 * exp(-0.5 * trt + 0.5 * x1)); t2 <- rexp(n, 0.08 * exp(0.3 * trt - 0.3 * x2))
  cens <- runif(n, 0, 12) * (1 + 0.3 * x2)
  tm <- pmin(t1, t2, cens)
  data.frame(time = tm, status = ifelse(cens <= pmin(t1, t2), 0L, ifelse(t1 <= t2, 1L, 2L)),
             dead = as.integer(pmin(t1, cens) == t1), time1 = pmin(t1, cens),
             trt = factor(trt, 0:1, c("control", "treated")), x1 = x1, x2 = x2)
}

# the estimator written out in plain R from the same nuisance functions (the censoring model from survival::coxph,
# the treatment model from stats::glm), with the formulas of Tsiatis (2006) / Ozenne et al. (2020)
aiptw_reference <- function(d, Fobs_fun, tau, augment = TRUE, cause = 1L, tm = "time", st = "status", cens_rhs = "trt + x1 + x2", sleft = TRUE) {
  n <- nrow(d)
  cen <- survival::coxph(stats::as.formula(paste0("survival::Surv(", tm, ", ", st, " == 0) ~ ", cens_rhs)), data = d)
  bh <- survival::basehaz(cen, centered = FALSE)
  lp <- as.numeric(stats::predict(cen, d, type = "lp", reference = "zero"))
  ps <- stats::glm(trt ~ x1 + x2, data = d, family = stats::binomial)
  e1 <- stats::fitted(ps)
  a <- as.integer(d$trt) - 1L
  e <- ifelse(a == 1L, e1, 1 - e1)
  grid <- sort(unique(c(0, tau, d[[tm]][d[[tm]] <= max(tau)])))
  Lam <- function(t) { j <- findInterval(t, bh$time); ifelse(j == 0L, 0, bh$hazard[pmax(j, 1L)]) }
  dLam0 <- diff(c(0, Lam(grid)))
  res <- matrix(NA_real_, 2L, length(tau)); se <- res
  P <- lapply(levels(d$trt), function(l) { nd <- d; nd$trt <- factor(l, levels = levels(d$trt)); Fobs_fun(nd, grid) })
  for (j in seq_along(tau)) {
    gj <- match(tau[j], grid)
    IFm <- matrix(0, n, 2L)
    for (i in seq_len(n)) {
      Fi <- P[[a[i] + 1L]]$F[i, ]; Si <- P[[a[i] + 1L]]$S[i, ]
      Gi <- exp(-cumsum(dLam0 * exp(lp[i])))
      Gl <- c(1, Gi[-length(Gi)])
      gi <- match(d[[tm]][i], grid); if (is.na(gi)) gi <- Inf
      phi <- 0; aug <- 0
      if (gi <= gj && d[[st]][i] == cause) phi <- 1 / Gl[gi]
      if (augment) {
        m <- min(gi, gj)
        Sl <- if (sleft) c(1, Si[-length(Si)]) else Si     # S(t-): a step model has its jumps on the grid; a continuous model has S(t-) = S(t)
        h <- (Fi[gj] - Fi[seq_len(m)]) / Sl[seq_len(m)] / Gl[seq_len(m)]
        aug <- -sum(h * dLam0[seq_len(m)] * exp(lp[i]))
        if (gi <= gj && d[[st]][i] == 0L) aug <- aug + h[gi]
      }
      for (k in 1:2) {
        mk <- P[[k]]$F[i, gj]
        IFm[i, k] <- mk + (a[i] == k - 1L) * (phi + aug - mk) / e[i]
      }
    }
    res[, j] <- colMeans(IFm)
    se[, j] <- sqrt(colSums((IFm - rep(res[, j], each = n))^2)) / n
  }
  list(risk = res, se = se)
}

test_that("AIPTW equals the estimator written out in plain R (competing risks and one event type)", {
  skip_if_not_installed("survival")
  d <- aiptw_data()
  tau <- c(2, 5)
  # competing risks: cause-specific Cox models
  fit <- csc(Event(time, status) ~ trt + x1 + x2, data = d)
  fobs <- function(nd, grid) { F1 <- as.matrix(predict(fit, nd, times = grid, cause = 1))
    list(F = F1, S = 1 - F1 - as.matrix(predict(fit, nd, times = grid, cause = 2))) }
  for (aug in c(TRUE, FALSE)) {
    ar <- adjusted_risk(fit, d, "trt", times = tau, method = "aiptw", B = 0, augment = aug)
    ref <- aiptw_reference(d, fobs, tau, augment = aug)
    r <- ar@risk[order(ar@risk$level, ar@risk$time), ]
    expect_close(r$risk, as.vector(t(ref$risk)), 1e-9)
    expect_close(r$se, as.vector(t(ref$se)), 1e-9)
  }
  # one event type
  f1 <- cox(Event(time1, dead) ~ trt + x1 + x2, data = d)
  fobs1 <- function(nd, grid) { S <- as.matrix(predict(f1, nd, times = grid, type = "survival")); list(F = 1 - S, S = S) }
  ar <- adjusted_risk(f1, d, "trt", times = tau, method = "aiptw", B = 0)
  ref <- aiptw_reference(d, fobs1, tau, tm = "time1", st = "dead")
  r <- ar@risk[order(ar@risk$level, ar@risk$time), ]
  expect_close(r$risk, as.vector(t(ref$risk)), 1e-9)
  expect_close(r$se, as.vector(t(ref$se)), 1e-9)
})

test_that("AIPTW agrees with the g-formula and with IPW when the models are right, and the contrasts are consistent", {
  d <- aiptw_data(5, 1500)
  fit <- csc(Event(time, status) ~ trt + x1 + x2, data = d)
  ar <- adjusted_risk(fit, d, "trt", times = c(2, 5), method = "all", B = 0)
  m <- function(k) ar@risk[ar@risk$method == k, ]
  expect_lt(max(abs(m("aiptw")$risk - m("gformula")$risk)), 0.03)
  expect_lt(max(abs(m("aiptw")$risk - m("ipw")$risk)), 0.04)
  cc <- ar@contrast[ar@contrast$method == "aiptw", ]
  r <- m("aiptw")
  expect_close(cc$difference, r$risk[r$level == "treated"] - r$risk[r$level == "control"], 1e-12)
  expect_close(cc$ratio, r$risk[r$level == "treated"] / r$risk[r$level == "control"], 1e-12)
  expect_true(all(is.finite(cc$lower)) && all(cc$lower < cc$difference) && all(cc$upper > cc$difference))
  expect_true(all(cc$ratio_lower < cc$ratio & cc$ratio < cc$ratio_upper))
  expect_true(all(cc$difference < 0))                                  # the simulated treatment lowers the risk of cause 1
  # intervals without bootstrap only for AIPTW
  expect_false(any(is.finite(ar@risk$lower[ar@risk$method == "gformula"])))
  out <- capture.output(print(ar)); expect_true(any(grepl("AIPTW", out)))
  expect_true("aiptw" %in% as.data.frame(ar, "curve")$method)
})

test_that("AIPTW is robust to a wrong outcome model that IPW and the g-formula are not both right about", {
  d <- aiptw_data(7, 3000)
  # outcome model without the confounder x1 (wrong); the treatment model has it (right): AIPTW inherits the right answer of IPW
  bad <- csc(Event(time, status) ~ trt + x2, data = d)
  ar <- adjusted_risk(bad, d, "trt", times = 4, method = "all", ps_formula = trt ~ x1 + x2, B = 0)
  g <- ar@risk$risk[ar@risk$method == "gformula" & ar@risk$level == "treated"] - ar@risk$risk[ar@risk$method == "gformula" & ar@risk$level == "control"]
  w <- ar@risk$risk[ar@risk$method == "ipw" & ar@risk$level == "treated"] - ar@risk$risk[ar@risk$method == "ipw" & ar@risk$level == "control"]
  a <- ar@risk$risk[ar@risk$method == "aiptw" & ar@risk$level == "treated"] - ar@risk$risk[ar@risk$method == "aiptw" & ar@risk$level == "control"]
  expect_lt(abs(a - w), abs(g - w))                       # AIPTW is closer to the (consistent) IPW than the wrong g-formula
})

test_that("AIPTW with three treatment values, a given censoring model and the bootstrap", {
  set.seed(9); n <- 600
  x1 <- rnorm(n); g <- sample(c("a", "b", "c"), n, TRUE)
  t1 <- rexp(n, 0.2 * exp(0.4 * (g == "b") - 0.4 * (g == "c") + 0.3 * x1)); cens <- runif(n, 0, 9)
  d <- data.frame(time = pmin(t1, cens), dead = as.integer(t1 <= cens), grp = factor(g), x1 = x1)
  fit <- cox(Event(time, dead) ~ grp + x1, data = d)
  ar <- adjusted_risk(fit, d, "grp", times = c(2, 4), method = "aiptw", B = 0, censoring = ~ x1)
  expect_equal(nrow(ar@risk), 6L); expect_equal(nrow(ar@contrast), 4L)
  expect_true(all(is.finite(ar@risk$se)))
  ab <- adjusted_risk(fit, d, "grp", times = c(2, 4), method = "aiptw", B = 20, seed = 1, rng = "core", censoring = ~ x1)
  expect_true(all(is.finite(ab@risk$lower)))
  # a marginal censoring model
  a0 <- adjusted_risk(fit, d, "grp", times = c(2, 4), method = "aiptw", B = 0, censoring = ~ 1)
  expect_lt(max(abs(a0@risk$risk - ar@risk$risk)), 0.05)
})

test_that("AIPTW refuses what it cannot do, with a message", {
  d <- aiptw_data(3, 300)
  f <- fg(Event(time, status) ~ trt + x1, data = d, cause = 1)
  expect_error(adjusted_risk(f, d, "trt", times = 2, method = "aiptw", B = 0), "all-cause survival")
  fit <- csc(Event(time, status) ~ trt + x1, data = d)
  expect_error(adjusted_risk(fit, d, "trt", times = 2, method = "gformula", censoring = ~ x1, B = 0), "censoring is the censoring model")
  expect_error(adjusted_risk(fit, d, "trt", times = 2, method = "aiptw", B = 0, censoring = trt ~ x1), "one-sided")
  expect_error(adjusted_risk(fit, d, "trt", times = 2, method = "aiptw", B = 0, augment = NA), "augment")
})

test_that("the core refuses invalid inputs of sc_aiptw_cif", {
  n <- 6L; grid <- c(0, 1, 2, 3)
  call <- function(e = rep(0.5, n), G = rep(1, n * 4), tau = 2) .C(SurvX:::SX_aiptw_cif, n, 2L, 1L, 4L, grid, as.double(tau), c(1, 2, 3, 1, 2, 3), c(1L, 0L, 1L, 1L, 0L, 1L), 1L,
    c(0L, 1L, 0L, 1L, 0L, 1L), as.double(e), rep(0.1, n * 4), rep(0.9, n * 4), as.double(G), rep(0.2, n * 2 * 1), 0L, double(1), 1L, 1L, 0L, double(1),
    0L, double(1), double(1), 0L, 0L, double(1), 0L, integer(1), psi = double(2), se = double(2), diff = double(1), diff_se = double(1), ratio = double(1), lratio_se = double(1), rc = integer(1),
    NAOK = TRUE, PACKAGE = "SurvX")$rc
  expect_equal(call(), 0L)
  expect_equal(call(e = c(0, rep(0.5, 5))), -2L)          # a zero propensity
  expect_equal(call(G = c(rep(1, 23), 0)), -2L)           # a censoring survival of zero
  expect_equal(call(tau = 1.5), -2L)                      # tau is not a grid time
})

# ---------------------------------------------------------------------------------------------------------------------------------
# exact reduction of the time grid, case weights, outcome models without the all-cause survival, memory limit (2026-12-02)
# ---------------------------------------------------------------------------------------------------------------------------------
aiptw_full <- function(...) { op <- options(survx.aiptw_full_grid = TRUE); on.exit(options(op)); adjusted_risk(...) }

test_that("the reduced time grid gives the numbers of the grid of all observed times (ties, step and continuous models, every censoring model)", {
  skip_if_not_installed("survival")
  d <- aiptw_data(11, 400); d$time <- round(d$time, 1) + 0.1; d$time1 <- round(d$time1, 1) + 0.1   # many ties, censoring and events at one time
  fits <- list(csc = csc(Event(time, status) ~ trt + x1 + x2, data = d), cox = cox(Event(time1, dead) ~ trt + x1 + x2, data = d),
               par = parsurv(Event(time1, dead) ~ trt + x1 + x2, data = d), cure = cure(Event(time1, dead) ~ trt + x1 + x2, data = d))
  for (nm in names(fits)) for (cs in list(NULL, ~ 1, ~ x1)) for (aug in c(TRUE, FALSE)) {
    a <- adjusted_risk(fits[[nm]], d, "trt", times = c(2, 5), method = "aiptw", B = 0, censoring = cs, augment = aug)
    b <- aiptw_full(fits[[nm]], d, "trt", times = c(2, 5), method = "aiptw", B = 0, censoring = cs, augment = aug)
    expect_close(a@risk$risk, b@risk$risk, 1e-12); expect_close(a@risk$se, b@risk$se, 1e-12)
    expect_close(a@contrast$difference, b@contrast$difference, 1e-12)
  }
})

test_that("AIPTW with a continuous model (parametric, cure) equals the estimator written out in plain R", {
  skip_if_not_installed("survival")
  d <- aiptw_data(4, 400)
  for (f in list(parsurv(Event(time1, dead) ~ trt + x1 + x2, data = d), cure(Event(time1, dead) ~ trt + x1 + x2, data = d))) {
    fo <- function(nd, grid) { S <- as.matrix(predict(f, nd, times = grid, type = "survival")); list(F = 1 - S, S = S) }
    for (aug in c(TRUE, FALSE)) {
      ar <- adjusted_risk(f, d, "trt", times = c(2, 5), method = "aiptw", B = 0, augment = aug)
      ref <- aiptw_reference(d, fo, c(2, 5), augment = aug, tm = "time1", st = "dead", sleft = FALSE)
      r <- ar@risk[order(ar@risk$level, ar@risk$time), ]
      expect_close(r$risk, as.vector(t(ref$risk)), 1e-9); expect_close(r$se, as.vector(t(ref$se)), 1e-9)
    }
  }
})

test_that("fg() and directcif() are outcome models of the AIPTW estimator without the augmentation, and refused with it", {
  skip_if_not_installed("survival")
  d <- aiptw_data(6, 400)
  fg1 <- fg(Event(time, status) ~ trt + x1 + x2, data = d, cause = 1)
  dc <- directcif(Event(time, status) ~ trt + x1 + x2, data = d, cause = 1)
  for (f in list(fg1, dc)) {
    fo <- function(nd, grid) list(F = as.matrix(if (S7::S7_inherits(f, FineGrayFit)) predict(f, nd, times = grid) else predict(f, nd, times = grid, cause = 1)),
                                  S = NULL)
    ar <- adjusted_risk(f, d, "trt", times = c(2, 5), method = "aiptw", B = 0, augment = FALSE)
    ref <- aiptw_reference(d, fo, c(2, 5), augment = FALSE)
    r <- ar@risk[order(ar@risk$level, ar@risk$time), ]
    expect_close(r$risk, as.vector(t(ref$risk)), 1e-9); expect_close(r$se, as.vector(t(ref$se)), 1e-9)
    expect_error(adjusted_risk(f, d, "trt", times = 2, method = "aiptw", B = 0), "csc\\(\\).*augment = FALSE")
  }
})

test_that("case weights: the estimates equal those of the data in which every subject is repeated (g-formula, IPW, AIPTW, balance)", {
  skip_if_not_installed("survival")
  d <- aiptw_data(8, 300); set.seed(3); w <- sample(1:3, nrow(d), TRUE)
  dr <- d[rep(seq_len(nrow(d)), w), ]
  fw <- cox(Event(time1, dead) ~ trt + x1 + x2, data = d, ties = "breslow", weights = w)
  fr <- cox(Event(time1, dead) ~ trt + x1 + x2, data = dr, ties = "breslow")
  aw <- adjusted_risk(fw, d, "trt", times = c(2, 5), method = "all", B = 0, censoring = ~ 1)
  ar <- adjusted_risk(fr, dr, "trt", times = c(2, 5), method = "all", B = 0, censoring = ~ 1)
  for (m in c("gformula", "ipw", "aiptw")) expect_close(aw@risk$risk[aw@risk$method == m], ar@risk$risk[ar@risk$method == m], 1e-9)
  expect_close(aw@risk$se[aw@risk$method == "aiptw"], ar@risk$se[ar@risk$method == "aiptw"], 1e-9)
  expect_close(aw@contrast$difference, ar@contrast$difference, 1e-9)
  expect_close(aw@ps$weights$ess, ar@ps$weights$ess, 1e-9); expect_equal(aw@ps$weights$n, ar@ps$weights$n)
  expect_close(aw@ps$smd$after, ar@ps$smd$after, 1e-9); expect_close(aw@ps$smd$before, ar@ps$smd$before, 1e-9)
  # unit weights change nothing
  f1 <- cox(Event(time1, dead) ~ trt + x1 + x2, data = d, weights = rep(1, nrow(d))); f0 <- cox(Event(time1, dead) ~ trt + x1 + x2, data = d)
  expect_close(adjusted_risk(f1, d, "trt", times = 2, method = "aiptw", B = 0, censoring = ~ 1)@risk$risk,
               adjusted_risk(f0, d, "trt", times = 2, method = "aiptw", B = 0, censoring = ~ 1)@risk$risk, 1e-12)
  # a Cox censoring model carries the weights too (with the covariates of the outcome model by default)
  expect_no_error(adjusted_risk(fw, d, "trt", times = c(2, 5), method = "aiptw", B = 0))
  # fg() with weights: the g-formula equals that of the repeated rows
  fgw <- fg(Event(time, status) ~ trt + x1, data = d, cause = 1, weights = w)
  fgr <- fg(Event(time, status) ~ trt + x1, data = dr, cause = 1)
  expect_close(adjusted_risk(fgw, d, "trt", times = c(2, 5), method = "gformula", B = 0)@risk$risk,
               adjusted_risk(fgr, dr, "trt", times = c(2, 5), method = "gformula", B = 0)@risk$risk, 1e-6)
})

test_that("a refusal with delayed entry names the estimators that work; a large problem is refused with the memory needed", {
  skip_if_not_installed("survival")
  d <- aiptw_data(2, 200); d$entry <- 0.2 * d$time1
  fe <- cox(Event(time1, dead, entry = entry) ~ trt + x1, data = d)
  expect_error(adjusted_risk(fe, d, "trt", times = 2, method = "aiptw", B = 0), "gformula.*ipw")
  expect_no_error(adjusted_risk(fe, d, "trt", times = 2, method = "ipw", B = 0))
  f <- cox(Event(time1, dead) ~ trt + x1, data = d)
  op <- options(survx.aiptw_max_cells = 1000); on.exit(options(op))
  expect_error(adjusted_risk(f, d, "trt", times = 2, method = "aiptw", B = 0), "MB.*augment = FALSE")
  options(survx.aiptw_max_cells = 1e9)
  expect_no_error(adjusted_risk(f, d, "trt", times = 2, method = "aiptw", B = 0))
})

test_that("sc_aiptw_cif takes event times between grid times and case weights, and refuses a censoring time off the grid or bad weights", {
  n <- 6L
  call <- function(time = c(1, 2, 3, 1, 2, 3), st = c(1L, 0L, 1L, 1L, 0L, 1L), cw = NULL, aug = 1L)
    .C(SurvX:::SX_aiptw_cif, n, 2L, 1L, 4L, c(0, 1, 2, 3), 2, as.double(time), as.integer(st), 1L, c(0L, 1L, 0L, 1L, 0L, 1L), rep(0.5, n), rep(0.1, n * 4),
       rep(0.9, n * 4), rep(0.95, n * 4), rep(0.2, n * 2), 0L, double(1), aug, 1L, as.integer(!is.null(cw)), if (is.null(cw)) double(1) else as.double(cw),
       0L, double(1), double(1), 0L, 0L, double(1), 0L, integer(1), psi = double(2), se = double(2), diff = double(1), diff_se = double(1), ratio = double(1), lratio_se = double(1), rc = integer(1),
       NAOK = TRUE, PACKAGE = "SurvX")
  expect_equal(call()$rc, 0L)
  expect_equal(call(time = c(1, 2, 2.5, 1, 2, 3))$rc, 0L)                    # an event between grid times
  expect_equal(call(time = c(1, 1.5, 3, 1, 2, 3))$rc, -2L)                   # a censoring time off the grid
  expect_equal(call(cw = rep(1, n))$psi, call()$psi)                         # unit weights change nothing
  expect_equal(call(cw = rep(2, n))$psi, call()$psi, tolerance = 1e-14)      # constant weights change nothing
  expect_equal(call(cw = c(1, 2, 1, 3, 1, 2))$rc, 0L)
  expect_equal(call(cw = c(1, -2, 1, 3, 1, 2))$rc, -2L); expect_equal(call(cw = rep(0, n))$rc, -2L)
})

test_that("AIPTW uses the time-varying effects of a time_effects() result", {
  set.seed(2); n <- 500
  d <- data.frame(age = rnorm(n)); d$trt <- factor(rbinom(n, 1, plogis(0.8 * d$age)))
  t1 <- rweibull(n, ifelse(d$trt == 1, 0.7, 1.6), 4 * exp(-0.3 * d$age)); t2 <- rexp(n, 0.1); cs <- runif(n, 1, 9)
  d$time <- pmin(t1, t2, cs); d$status <- ifelse(cs < pmin(t1, t2), 0L, ifelse(t1 < t2, 1L, 2L)); d$time1 <- pmin(t1, cs); d$dead <- as.integer(t1 <= cs)
  for (f in list(cox(Event(time1, dead) ~ trt + age, d), csc(Event(time, status) ~ trt + age, d))) {
    te <- time_effects(f, fix = list(trt = "log"))
    info <- SurvX:::.ar_info(te, 1L); at <- c(0, 0.5, 1, 3)
    p <- SurvX:::.ar_aiptw_pred(te, info, d, at, TRUE)
    expect_equal(unname(p$F), unname(info$risk(te, d, at)), tolerance = 1e-12)
    if (info$kind == "competing")
      expect_equal(unname(p$S), unname(1 - predict(te, d, times = at, cause = 1) - predict(te, d, times = at, cause = 2)), tolerance = 1e-12)
    a <- adjusted_risk(te, d, "trt", times = c(1, 3), method = "aiptw", B = 0)@risk$risk
    expect_gt(max(abs(a - adjusted_risk(f, d, "trt", times = c(1, 3), method = "aiptw", B = 0)@risk$risk)), 1e-4)
  }
})

test_that("strata() of the outcome model is a covariate of the treatment model without 'survival' attached", {
  d <- aiptw_data(5, 300); d$s <- sample(c("a", "b", "c"), 300, TRUE)
  f <- cox(Event(time1, dead) ~ trt + x1 + strata(s), d)
  a <- adjusted_risk(f, d, "trt", times = c(1, 3), method = "ipw", B = 0)
  b <- adjusted_risk(f, d, "trt", times = c(1, 3), method = "ipw", ps_formula = trt ~ x1 + factor(s), B = 0)
  expect_equal(a@risk$risk, b@risk$risk, tolerance = 1e-10)
})

test_that("the models of the treatment and of the censoring name what is wrong with their variables", {
  d <- aiptw_data(6, 200); f <- cox(Event(time1, dead) ~ trt + x1, d); d$q <- d$x2; d$q[3] <- NA
  expect_error(adjusted_risk(f, d, "trt", times = 2, method = "ipw", ps_formula = trt ~ q, B = 0), "ps_formula: missing values in q")
  expect_error(adjusted_risk(f, d, "trt", times = 2, method = "aiptw", censoring = ~ q, B = 0), "censoring: missing values in q")
  expect_error(adjusted_risk(f, d, "trt", times = 2, method = "ipw", ps_formula = trt ~ trt + x1, B = 0), "covariate of its own model")
})
