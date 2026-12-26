# strata() with frailty(): a separate Breslow baseline hazard for each stratum and one gamma frailty distribution (cox() and fg())

fs_data <- function(C = 40, m = 6, theta = 0.6, seed = 5, competing = FALSE) {
  set.seed(seed); id <- rep(seq_len(C), each = m); n <- C * m
  z <- rgamma(C, shape = 1 / theta, rate = 1 / theta)[id]; x <- rnorm(n); g <- rbinom(n, 1, 0.5)
  s <- sample(c("a", "b", "c"), n, TRUE); b0 <- c(a = 0.1, b = 0.25, c = 0.5)[s]
  t1 <- rexp(n, b0 * z * exp(0.6 * x - 0.5 * g)); t2 <- if (competing) rexp(n, 0.05) else Inf; ct <- runif(n, 0, 8)
  tm <- pmin(t1, t2, ct)
  data.frame(time = tm, status = ifelse(tm == ct, 0L, ifelse(tm == t1, 1L, 2L)), x = x, g = factor(g), s = s, id = id)
}

test_that("predict() of a stratified frailty model uses the baseline of the stratum of every row", {
  d <- fs_data(seed = 7, competing = TRUE)
  d$dead <- as.integer(d$status == 1L)
  fc <- cox(Event(time, dead) ~ x + g + strata(s) + frailty(id), data = d)
  nd <- data.frame(x = c(0, 0.5, -1), g = factor(c(0, 1, 0), levels = 0:1), s = c("a", "b", "c"), id = 1)
  tt <- c(1, 3)
  S <- predict(fc, nd, times = tt, frailty = "marginal"); Sc <- predict(fc, nd, times = tt, frailty = "conditional")
  bh <- fc@basehaz; th <- fc@theta
  for (i in 1:3) {
    b <- bh[bh$stratum == match(nd$s[i], fc@strata_levels) - 1L, ]
    H0 <- vapply(tt, function(t) sum(b$hazard[b$time <= t]), 0)
    lp <- sum(unname(coef(fc)) * c(nd$x[i], as.integer(as.character(nd$g[i]))))
    expect_equal(unname(Sc[i, ]), exp(-H0 * exp(lp)), tolerance = 1e-12)
    expect_equal(unname(S[i, ]), (1 + th * H0 * exp(lp))^(-1 / th), tolerance = 1e-12)
  }
  expect_error(predict(fc, transform(nd, s = "zz"), times = 2), "strata that are not in the data")
  expect_error(predict(fc, nd[, c("x", "g", "id")], times = 2), "strata variable")
  # the competing-risks version predicts the cumulative incidence of the stratum
  ff <- fg(Event(time, status) ~ x + g + strata(s) + frailty(id), data = d)
  cif <- predict(ff, nd, times = tt)
  expect_true(all(cif > 0 & cif < 1)); expect_true(all(cif[, 2] > cif[, 1]))
  expect_equal(unname(cif), unname(1 - predict(ff, nd, times = tt, type = "survival")), tolerance = 1e-12)
})

test_that("the frailty fits with strata work with the other functions, or stop with a clear message (rule 13)", {
  d <- fs_data(seed = 8, competing = TRUE); d$dead <- as.integer(d$status == 1L)
  d$trt <- factor(rbinom(nrow(d), 1, 0.5))
  fc <- cox(Event(time, dead) ~ x + trt + strata(s) + frailty(id), data = d)
  ff <- fg(Event(time, status) ~ x + trt + strata(s) + frailty(id), data = d)
  for (f in list(fc, ff)) {
    expect_no_error(capture.output(print(f))); expect_no_error(capture.output(summary(f)))
    expect_true(any(grepl("Strata", capture.output(print(f)))))
    expect_no_error({ coef(f); vcov(f); confint(f); logLik(f); AIC(f); BIC(f); nobs(f); formula(f); as.data.frame(f); as.data.frame(f, what = "frailty") })
    expect_no_error(predict(f, times = c(2, 5)))
    expect_error(residuals(f), "frailty")
    expect_error(time_effects(f), "frailty"); expect_error(cif_data(f, times = 2), "frailty")
    expect_no_error({ grDevices::pdf(NULL); plot(f); plot(f, which = "survival"); grDevices::dev.off() })
    expect_true(length(sx_references(f)) > 0)
    ar <- adjusted_risk(f, d, "trt", times = c(2, 5), method = "gformula", B = 0)
    nd0 <- d; nd0$trt <- factor(0, levels = levels(d$trt))
    pr <- predict(f, nd0, times = 2)[, 1]
    expect_close(ar@risk$risk[ar@risk$level == "0" & ar@risk$time == 2], if (is.null(f@fg_cause)) 1 - mean(pr) else mean(pr), 1e-9)
    expect_error(adjusted_risk(f, d, "trt", times = 2, method = "aiptw", B = 0), "frailty")
    expect_no_error(adjusted_risk(f, d, "trt", times = 2, method = "ipw", B = 0))
  }
  expect_error(cox(Event(time, dead) ~ x + frailty(id) + cluster(id), data = d), "cluster")
  pf <- parsurv(Event(time, dead) ~ x + strata(s) + frailty(id), data = d)   # strata with a parametric frailty (2026-12-05)
  expect_true(S7::S7_inherits(pf, FrailtyFit)); expect_false(is.null(pf@strata))
  expect_error(fg(Event(time, status) ~ x + frailty(id) + cluster(id), data = d), "cluster")
})

test_that("the core takes strata for the frailty fit and refuses invalid input", {
  call <- function(strata = c(0L, 0L, 1L, 1L, 0L, 1L), time = c(1, 2, 3, 2, 4, 1), status = c(1L, 1L, 0L, 1L, 1L, 1L), ns = 2L)
    .C(SurvX:::SX_cox_frailty_strata, 6L, 1L, 0L, double(1), as.double(time), as.integer(status), 0L, double(1), c(0.5, -0.2, 0.1, 0.9, -0.4, 0.3), 0L, double(1),
       c(0L, 0L, 1L, 1L, 2L, 2L), 3L, as.integer(strata), as.integer(ns), c(0, log(0.5)), 100L, 1e-8, est = double(2), var = double(4), info_d = double(3),
       info_i = integer(4), K = integer(1), tk = double(6), hk = double(6), sk = integer(6), shape = double(3), rate = double(3), rc = integer(1),
       NAOK = TRUE, PACKAGE = "SurvX")
  r <- call(); expect_equal(r$rc, 0L)
  expect_true(all(r$tk[seq_len(r$K)] %in% c(1, 2, 4)))                                                                                     # original time scale
  expect_equal(r$sk[seq_len(r$K)], sort(r$sk[seq_len(r$K)]))                                                                              # stratum-major
  expect_equal(call(strata = c(0L, 0L, 1L, 1L, 0L, 2L))$rc, -2L)                                                                            # a stratum beyond n_strata
  expect_equal(call(strata = c(0L, 0L, 1L, 1L, 0L, -1L))$rc, -2L)
  expect_equal(call(ns = 0L)$rc, -1L)
})
