# risk_input() and assess(): evaluation of predicted risks from any source
skip_on_cran()   # long-running file: run with NOT_CRAN=true (tools/run_tests.R does)

ra_data <- function(n = 400, seed = 8) {
  set.seed(seed)
  d <- data.frame(x = rnorm(n), z = rnorm(n))
  t1 <- rexp(n, 0.3 * exp(0.8 * d$x)); t2 <- rexp(n, 0.2); cens <- runif(n, 0, 5)
  d$time <- pmin(t1, t2, cens)
  d$status <- ifelse(d$time == cens, 0L, ifelse(t1 < t2, 1L, 2L))
  d$time1 <- pmin(t1, cens); d$dead <- as.integer(t1 <= cens)
  d
}

test_that("risk_input validates and labels predictions", {
  p <- runif(50, 0, 0.5)
  r <- risk_input(p, times = 2, label = "ml")
  expect_s7_class(r, SurvXRisk)
  expect_equal(dim(r@risk), c(50L, 1L)); expect_equal(r@label, "ml"); expect_equal(r@cause, 1L)
  r2 <- risk_input(cbind(p, p / 2), times = c(1, 3))
  expect_equal(r2@times, c(1, 3))
  expect_s3_class(as.data.frame(r2), "data.frame")
  expect_error(risk_input(p), "times")
  expect_error(risk_input(p, times = c(1, 2)), "columns")
  expect_error(risk_input(c(p[-1], NA), times = 1), "missing")
  expect_error(risk_input(p * 3, times = 1), "probabilities")
  expect_error(risk_input(p, times = -1), "negative")
  expect_error(risk_input(cbind(p, p), times = c(2, 1)), "increasing")
  expect_error(risk_input("a", times = 1), "numeric")
  expect_error(risk_input(p, times = 1, cause = 0), "cause")
  expect_output(print(r), "Predicted risks of cause 1")
  with_null_device(plot(r2))
})

test_that("assess gives the numbers of the measure functions and is the same for a model and its risks", {
  d <- ra_data()
  fit <- fg(Event(time, status) ~ x, d, cause = 1)
  a <- assess(fit, data = d, times = c(1, 2))
  expect_s7_class(a, RiskAssessment)
  expect_true(all(c("brier", "auc", "calibration") %in% a@measures))
  for (j in 1:2) {
    t <- c(1, 2)[j]; p <- predict(fit, d, times = t)[, 1]
    b <- brier_score(d$time, d$status, p, t = t)
    expect_close(a@table$brier[j], unname(b[["brier"]]), 1e-12)
    expect_close(a@table$auc[j], auc_t(d$time, d$status, p, t = t), 1e-12)
    cal <- calibration(d$time, d$status, p, t = t)
    expect_close(a@table$ici[j], attr(cal, "ici"), 1e-12)
    expect_close(a@calibration[[1L]][[j]]$observed, cal$observed, 1e-12)
  }
  # the same predictions given as a risk_input
  R <- risk_input(predict(fit, d, times = c(1, 2)), times = c(1, 2), label = "fg")
  b <- assess(R, time = d$time, status = d$status)
  expect_close(b@table$brier, a@table$brier, 1e-12); expect_close(b@table$oe, a@table$oe, 1e-12)
  expect_equal(b@times, c(1, 2))
  # columns of the data given by name
  b2 <- assess(R, time = "time", status = "status", data = d)
  expect_close(b2@table$auc, a@table$auc, 1e-12)
})

test_that("assess chooses measures and says what it skipped and why", {
  d <- ra_data()
  fit <- fg(Event(time, status) ~ x, d, cause = 1)
  a <- assess(fit, data = d, times = c(1, 2))
  expect_true("decision" %in% a@skipped$measure)                  # two horizons
  expect_true("cindex" %in% a@measures)                          # a Fine-Gray fit has a linear predictor
  rin <- risk_input(predict(fit, d, times = c(1, 2)), times = c(1, 2))
  ar <- assess(rin, time = d$time, status = d$status)
  expect_true("cindex" %in% ar@skipped$measure)                  # risks at a time carry no time-free score
  expect_true(all(nzchar(a@skipped$reason)))
  a1 <- assess(fit, data = d, times = 2)                       # one horizon: decision curve chosen
  expect_true("decision" %in% a1@measures)
  expect_s3_class(as.data.frame(a1, what = "decision"), "data.frame")
  # Cox model: concordance index in auto
  cx <- cox(Event(time1, dead) ~ x, data = d)
  ac <- assess(cx, data = d, times = 2)
  expect_true("cindex" %in% ac@measures)
  expect_close(ac@concordance$concordance, cindex(cx, newdata = d)$concordance, 1e-12)
  # explicit request
  ae <- assess(fit, data = d, times = 2, measures = c("brier", "cindex"))
  expect_equal(ae@measures, c("brier", "cindex")); expect_true(any(grepl("linear predictor", ae@notes)))
  ae2 <- assess(risk_input(predict(fit, d, times = 2), times = 2), time = d$time, status = d$status, measures = "cindex")
  expect_true(any(grepl("risk at time", ae2@notes)))
  expect_null(ae@calibration)
  # print and summary mention the skipped measures, and the plots run
  out <- capture.output(print(a)); expect_true(any(grepl("Measures not computed", out)))
  expect_true(any(grepl("predicted and observed risk by group", capture.output(summary(a)))))
  with_null_device({ plot(a1); plot(a1, "decision"); plot(a, time = 1) })
  expect_error(plot(a, "decision"), "decision curve")
})

test_that("assess compares several sources and tests the differences", {
  d <- ra_data(500, 3)
  f1 <- fg(Event(time, status) ~ x, d, cause = 1); f0 <- fg(Event(time, status) ~ z, d, cause = 1)
  a <- assess(list(good = f1, noise = f0, ext = risk_input(predict(f1, d, times = 2)[, 1], times = 2)), data = d, times = 2)
  expect_equal(nrow(a@table), 3L); expect_equal(a@labels, c("good", "noise", "ext"))
  expect_true(all(c("brier_diff", "brier_diff_p", "reference") %in% names(a@table)))
  expect_equal(a@table$reference[1L], "good")
  expect_lt(a@table$brier[a@table$source == "good"], a@table$brier[a@table$source == "noise"])
  expect_close(a@table$brier[a@table$source == "ext"], a@table$brier[a@table$source == "good"], 1e-12)
  expect_true(a@table$brier_diff_p[a@table$source == "noise"] < 0.05)
  expect_equal(nrow(as.data.frame(a, what = "calibration")), 30L)
})

test_that("assess refuses what it cannot evaluate, with a message", {
  d <- ra_data()
  fit <- fg(Event(time, status) ~ x, d, cause = 1)
  expect_error(assess(runif(400), time = d$time, status = d$status), "risk_input")
  expect_error(assess(risk_input(runif(10), times = 1), time = d$time, status = d$status), "predicted risks but")
  expect_error(assess(risk_input(runif(400), times = 1)), "time and status")
  expect_error(assess(fit, data = d, times = 2, measures = "nonsense"), "measures")
  expect_error(assess(risk_input(runif(400), times = 1), time = d$time, status = d$status, times = 3), "no predicted risk")
  expect_error(assess(list(a = fit, a = fit), data = d, times = 2), "different names")
  expect_error(assess(fit, time = d$time, data = d, times = 2), "both time and status")
})

test_that("assess meets every model and result class of the package (project rule 13)", {
  d <- ra_data(300, 5); d$id <- seq_len(nrow(d)); d$g <- rep(0:1, length.out = nrow(d))
  d$time <- pmax(d$time, 0.001)
  # estimators and descriptions: refused, with the reason
  expect_error(assess(km(Event(time1, dead) ~ g, d), data = d, times = 1), "estimator of curves by group")
  expect_error(assess(aj(Event(time, status) ~ g, d), data = d, times = 1), "estimator of curves by group")
  expect_error(assess(rmtl(Event(time, status) ~ g, d, tau = 2), data = d, times = 1), "estimator of curves by group")
  expect_error(assess(landmark(Event(time, status) ~ g, d, landmarks = 0.5, horizon = 2), data = d, times = 1), "estimator of curves by group")
  cx <- cox(Event(time1, dead) ~ x + z, d)
  expect_error(assess(time_effects(cx), data = d, times = 1), "the model it was made from")
  # landmark supermodels: refused, with the way to evaluate at one landmark
  for (mod in c("fg", "csc", "binom")) {
    lf <- suppressWarnings(landmark(Event(time, status) ~ x + z, d, landmarks = c(0.5, 1), horizon = 2, model = mod))
    expect_error(assess(lf, data = d, times = 1), "landmark supermodel")
  }
  # a direct binomial model is evaluated at its own time
  b <- cifreg_binom(Event(time, status) ~ x + z, d, time = 2)
  a <- assess(b, data = d)
  expect_equal(a@times, 2)
  expect_equal(a@table$brier, assess(risk_input(as.double(predict(b, d)), times = 2), time = d$time, status = d$status)@table$brier, tolerance = 1e-12)
  expect_error(assess(b, data = d, times = 1), "models the risk at one time")
  expect_error(assess(b, data = d, times = 2, cause = 2), "is for cause 1")
  # pseudo-observation models: a probability link only, at the times of the fit
  ps <- pseudo_glm(Event(time, status) ~ x, d, times = 2, link = "cloglog")
  a2 <- assess(ps, data = d)
  expect_equal(a2@times, 2)
  expect_error(assess(ps, data = d, times = 1), "only at the times of its fit")
  expect_error(assess(pseudo_glm(Event(time, status) ~ x, d, times = 2, type = "rmst"), data = d), "restricted mean time")
  expect_error(assess(pseudo_glm(Event(time, status) ~ x, d, times = 2, link = "identity"), data = d), "are not probabilities and are not clipped")
})

test_that("assess(landmark = s) equals Score on the hand-built landmark data, for the three landmark supermodels", {
  skip_if_not_installed("riskRegression"); skip_if_not_installed("prodlim")
  Hist <- prodlim::Hist
  set.seed(20261201); n <- 700
  u <- rnorm(n); x <- rbinom(n, 1, 0.5)
  t1 <- rexp(n, 0.15 * exp(0.5 * u + 0.3 * x)); t2 <- rexp(n, 0.08); cs <- runif(n, 1, 8); tm <- pmin(t1, t2, cs)
  d <- data.frame(time = pmax(round(tm, 3), 0.001), status = ifelse(tm == cs, 0L, ifelse(tm == t1, 1L, 2L)), u = u, x = x)
  s <- 1; w <- 2
  kp <- d$time > s; dk <- d[kp, ]; dk$time <- dk$time - s
  worst <- 0
  for (mod in c("fg", "csc", "binom")) {
    f <- suppressWarnings(landmark(Event(time, status) ~ u + x, d, landmarks = c(0.5, 1, 1.5), horizon = w, model = mod))
    tms <- if (mod == "binom") w else c(0.5, 2)
    a <- assess(f, time = d$time, status = d$status, data = d, times = tms, landmark = s, measures = c("brier", "auc"), check_censoring = FALSE)
    expect_equal(a@landmark, s); expect_equal(a@n, sum(kp))
    P <- if (mod == "binom") matrix(predict(f, d[kp, ], landmark = s), ncol = 1) else as.matrix(predict(f, d[kp, ], landmark = s, times = tms))
    sc <- riskRegression::Score(list(m = P), formula = Hist(time, status) ~ 1, data = dk, times = tms, cause = 1,
                                metrics = c("Brier", "AUC"), null.model = FALSE, conf.int = FALSE, cens.model = "km")
    b <- sc$Brier$score; au <- sc$AUC$score
    worst <- max(worst, abs(a@table$brier - b$Brier[match(a@table$time, b$times)]), abs(a@table$auc - au$AUC[match(a@table$time, au$times)]))
    # the same risks handed over as risk_input(), for every subject or for those at risk
    full <- matrix(0.5, n, length(tms)); full[kp, ] <- P
    a2 <- assess(risk_input(full, times = tms), time = d$time, status = d$status, times = tms, landmark = s, measures = c("brier", "auc"), check_censoring = FALSE)
    expect_equal(a2@table$brier, a@table$brier, tolerance = 1e-14)
    a3 <- assess(risk_input(P, times = tms), time = dk$time, status = dk$status, times = tms, measures = c("brier", "auc"), check_censoring = FALSE)
    expect_equal(a3@table$auc, a@table$auc, tolerance = 1e-14)
  }
  expect_lt(worst, 1e-12)
  expect_output(print(a), "at risk at the landmark 1")
  # default times: the window of the fit
  f <- suppressWarnings(landmark(Event(time, status) ~ u + x, d, landmarks = c(0.5, 1), horizon = w, model = "fg"))
  expect_equal(assess(f, time = d$time, status = d$status, data = d, landmark = s, check_censoring = FALSE)@times, w)
  # refusals with a message
  expect_error(assess(f, data = d, landmark = s), "give time and status")
  expect_error(assess(f, time = d$time, status = d$status, data = d, landmark = -1), "non-negative")
  expect_error(assess(f, time = d$time, status = d$status, data = d, landmark = 100), "still at risk at that time")
  expect_error(assess(f, time = d$time, status = d$status, data = d, times = 1, cause = 2, landmark = s), "is for cause 1")
  cx <- cox(Event(time, ifelse(status == 1, 1L, 0L)) ~ u, d)
  expect_error(assess(cx, time = d$time, status = d$status, data = d, times = 1, landmark = s), "needs the incidences of every cause")
  expect_error(assess(risk_input(runif(50), times = 1), time = d$time, status = d$status, landmark = s), "give the risks of either set")
  fb <- suppressWarnings(landmark(Event(time, status) ~ u + x, d, landmarks = c(0.5, 1), horizon = w, model = "binom"))
  expect_error(assess(fb, time = d$time, status = d$status, data = d, times = 1, landmark = s), "one window")
})

test_that("rule 13: adjusted_risk[(][)] and risk_input[(][)] results, and other objects, give a clear message with the regression generics, cindex[(][)], cif_data[(][)] and report[(][)]", {
  set.seed(5)
  n <- 150
  d <- data.frame(time = rexp(n, 0.2), x = rnorm(n)); d$status <- as.integer(runif(n) < 0.6)
  d$trt <- factor(rbinom(n, 1, 0.5), 0:1, c("a", "b"))
  ar <- adjusted_risk(cox(Event(time, status) ~ trt + x, data = d), d, "trt", times = 2, B = 0)
  ri <- risk_input(matrix(runif(n * 2, 0, 0.5), n, 2), times = c(1, 2))
  for (o in list(ar, ri)) {
    for (f in list(coef, vcov, confint, logLik, AIC, BIC, nobs, residuals, formula, model.matrix, function(z) predict(z, d)))
      expect_error(f(o), "is not defined for the result of", info = class(o)[1L])
    expect_error(cindex(o), "cindex[(][)] takes a fitted model")
    expect_error(cif_data(o), "cif_data[(][)] takes models")
  }
  expect_error(report(ri), "report[(][)] takes the result of")
  expect_error(report(1), "report[(][)] takes the result of")
})

test_that("stability: times beyond follow-up are computed with an explicit warning that names the reason and the times; others are unaffected", {
  set.seed(1); n <- 200; t <- rexp(n, 0.3); cc <- runif(n, 0, 6)
  d <- data.frame(time = pmin(t, cc), status = as.integer(t <= cc))
  rk <- risk_input(matrix(runif(n * 3, 0, 0.5), n, 3), times = c(2, 4, 50))
  expect_warning(a <- assess(rk, time = d$time, status = d$status, data = d, measures = c("brier", "ibs")), "UNRELIABLE VALUES at time 50")
  expect_true(any(grepl("last observed time", a@notes)) && any(grepl("integrated Brier score averages over all the times", a@notes)))
  # the values at the times inside the follow-up equal those of an assessment without the bad time
  r_in <- risk_input(rk@risk[, 1:2], times = c(2, 4))
  b <- assess(r_in, time = d$time, status = d$status, data = d, measures = "brier")
  expect_equal(a@table$brier[1:2], b@table$brier, tolerance = 1e-14)
  expect_equal(a@table$brier_se[1:2], b@table$brier_se, tolerance = 1e-14)
  # beyond = "drop": only the times inside the follow-up, no warning, a note lists the dropped time, the IBS is not flagged
  expect_no_warning(dd <- assess(rk, time = d$time, status = d$status, data = d, measures = c("brier", "ibs"), beyond = "drop"))
  expect_equal(dd@times, c(2, 4)); expect_equal(dd@table$brier, b@table$brier, tolerance = 1e-14)
  expect_true(any(grepl("were left out", dd@notes)) && !any(grepl("UNRELIABLE|contaminated", dd@notes)))
  expect_true(!is.null(dd@integrated) && all(is.finite(dd@integrated$ibs)))
  expect_error(assess(risk_input(matrix(0.2, n, 1), times = 50), time = d$time, status = d$status, data = d, beyond = "drop"), "every time is beyond")
  expect_error(assess(rk, time = d$time, status = d$status, data = d, beyond = "x"), "should be one of")
  # a constant risk is reported
  r <- assess(risk_input(matrix(0.2, n, 2), times = c(1, 2)), time = d$time, status = d$status, data = d)
  expect_true(any(grepl("same predicted risk", r@notes)))
  expect_true(all(is.finite(r@table$brier)))
})

test_that("integrated Brier score: trapezoid average of the Brier scores, Uno C with tau, clear refusals", {
  set.seed(2); n <- 400; x <- rnorm(n); t <- rexp(n, 0.2 * exp(0.5 * x)); cc <- runif(n, 0, 8)
  d <- data.frame(time = pmin(t, cc), status = as.integer(t <= cc), x = x)
  tm <- seq(1, 5, by = 0.5)
  f <- cox(Event(time, status) ~ x, data = d)
  a <- assess(f, data = d, times = tm, measures = c("brier", "ibs"))
  ib <- as.data.frame(a, what = "integrated")
  b <- a@table$brier; h <- diff(tm)
  expect_equal(ib$ibs, sum(h * (head(b, -1) + tail(b, -1)) / 2) / (max(tm) - min(tm)), tolerance = 1e-12)
  expect_true(ib$se > 0 && ib$lower < ib$ibs && ib$ibs < ib$upper)
  expect_true(any(grepl("conservative", a@notes)))
  expect_true("ibs" %in% a@measures)
  expect_true(any(a@skipped$measure == "ibs") == FALSE)
  # one time: skipped by "auto", refused when asked for
  a1 <- assess(f, data = d, times = 2)
  expect_true("ibs" %in% a1@skipped$measure)
  expect_error(assess(f, data = d, times = 2, measures = "ibs"), "two or more times")
  # Uno's C with tau equals survival::concordance
  cu <- assess(f, data = d, times = 2, measures = "cindex", cindex_method = "uno", tau = 5)
  lp <- predict(survival::coxph(survival::Surv(time, status) ~ x, data = d), type = "lp")
  ref <- survival::concordance(survival::Surv(time, status) ~ I(-lp), data = d, timewt = "n/G2", ymax = 5)
  expect_equal(cu@concordance$concordance, unname(ref$concordance), tolerance = 1e-10)
  expect_error(assess(f, data = d, times = 2, tau = -1), "tau must be")
})

test_that("measure mask, ROC curve and calibration slope: equal to the full computation, to timeROC's definition and to coxph", {
  set.seed(4); n <- 500; x <- rnorm(n); t1 <- rexp(n, 0.15 * exp(0.5 * x)); t2 <- rexp(n, 0.08); cc <- runif(n, 0, 9)
  d <- data.frame(time = pmin(t1, t2, cc), status = ifelse(cc <= pmin(t1, t2), 0L, ifelse(t1 <= t2, 1L, 2L)))
  tm <- c(2, 3, 4); r <- 1 - exp(-outer(0.15 * exp(0.5 * x), tm))
  rk <- risk_input(r, times = tm)
  full <- assess(rk, time = d$time, status = d$status, data = d, measures = c("brier", "auc", "calibration"))
  for (m in c("brier", "auc", "calibration")) {
    one <- assess(rk, time = d$time, status = d$status, data = d, measures = m)
    cols <- switch(m, brier = c("brier", "brier_se", "ipa"), auc = c("auc", "auc_se"), calibration = c("oe", "ici", "e90"))
    expect_equal(one@table[, cols], full@table[, cols], tolerance = 1e-14, info = m)
  }
  # ROC: the area under the curve is the AUC; one point per distinct risk of the subjects with a positive weight; the curve ends at (1, 1)
  a <- assess(risk_input(r[, 2, drop = FALSE], times = 3), time = d$time, status = d$status, data = d, measures = c("auc", "roc"))
  rc <- as.data.frame(a, what = "roc")
  fx <- 1 - rc$specificity
  expect_equal(sum(diff(fx) * (head(rc$sensitivity, -1) + tail(rc$sensitivity, -1)) / 2), a@table$auc, tolerance = 1e-12)
  expect_true(all(diff(fx) >= 0) && all(diff(rc$sensitivity) >= 0))
  expect_equal(c(rc$sensitivity[1], fx[1]), c(0, 0)); expect_equal(c(tail(rc$sensitivity, 1), tail(fx, 1)), c(1, 1))
  expect_error(assess(rk, time = d$time, status = d$status, data = d, measures = "roc") |> as.data.frame(what = "roc") |> nrow(), NA)
  expect_true(any(grepl("ROC curve at the last time", assess(rk, time = d$time, status = d$status, data = d, measures = "roc")@notes)))
  # slope: equals coxph on the complementary log-log of the risk (one event type); the interval is robust, as the Fine-Gray model
  d1 <- transform(d, status = as.integer(status == 1L)); lp <- log(-log(1 - r[, 2]))
  s1 <- assess(risk_input(r[, 2, drop = FALSE], times = 3), time = d1$time, status = d1$status, data = d1, measures = "slope")
  cx <- survival::coxph(survival::Surv(time, status) ~ lp, data = d1, robust = TRUE)
  expect_equal(s1@slope$slope, unname(coef(cx)), tolerance = 1e-6); expect_equal(s1@slope$se, as.numeric(sqrt(vcov(cx))), tolerance = 1e-5)
  expect_true(any(grepl("Austin et al. 2020", s1@notes)) && !any(grepl("no accepted published definition", s1@notes)))
  # competing events: the slope carries the note that no accepted literature exists
  s2 <- assess(rk, time = d$time, status = d$status, data = d, measures = "slope")
  expect_true(any(grepl("no accepted published definition", s2@notes)))
  # constant risk: the slope is missing and the note says so
  s3 <- assess(risk_input(matrix(0.2, n, 1), times = 3), time = d$time, status = d$status, data = d, measures = "slope")
  expect_true(is.na(s3@slope$slope) && any(grepl("slope: missing", s3@notes)))
  # plots draw without error
  grDevices::pdf(NULL); on.exit(grDevices::dev.off(), add = TRUE)
  b <- assess(rk, time = d$time, status = d$status, data = d, measures = c("brier", "auc", "calibration"))
  for (w in c("calibration", "brier", "auc", "risk")) expect_error(plot(b, what = w), NA, info = w)
  expect_error(plot(a, what = "roc"), NA)
  expect_error(plot(b, what = "roc"), "was not computed")
})

test_that("validation by refitting: cross-validation equals the manual pooled out-of-fold risks, the bootstrap runs, misuse is refused", {
  set.seed(5); n <- 240; x1 <- rnorm(n); x2 <- rnorm(n); t <- rexp(n, 0.2 * exp(0.5 * x1)); cc <- runif(n, 0, 8)
  d <- data.frame(time = pmin(t, cc), status = as.integer(t <= cc), x1 = x1, x2 = x2, g = rep(seq_len(40), each = 6))
  f <- cox(Event(time, status) ~ x1 + x2, data = d)
  fitfun <- function(dd) cox(Event(time, status) ~ x1 + x2, data = dd)
  tm <- c(2, 4)
  a <- assess(f, data = d, times = tm, measures = c("brier", "auc"), fit = fitfun, validation = "cv", folds = 5, seed = 1)
  v <- as.data.frame(a, what = "validation")
  fold <- SurvX:::.sx_folds(d$status, 5L, SurvX:::.resolve_seed(1, "R"))   # stratified by status
  pooled <- matrix(NA_real_, n, 2)
  for (k in 1:5) { m <- fitfun(d[fold != k, ]); pooled[fold == k, ] <- 1 - as.matrix(predict(m, d[fold == k, ], times = tm, type = "survival")) }
  man <- assess(risk_input(pooled, times = tm), time = d$time, status = d$status, data = d, measures = c("brier", "auc"))
  expect_equal(v$brier_validated, man@table$brier, tolerance = 1e-14); expect_equal(v$auc_validated, man@table$auc, tolerance = 1e-14)
  expect_equal(v$brier, a@table$brier, tolerance = 1e-14)                          # the apparent column is the apparent table
  expect_true(all(v$brier_validated > v$brier - 0.02))
  # clusters stay together in the folds
  ac <- assess(f, data = d, times = tm, measures = "brier", fit = fitfun, validation = "cv", folds = 4, seed = 2, cluster = "g")
  expect_true(any(grepl("whole clusters", ac@notes)))
  # the bootstrap: reproducible with a seed, optimism columns present, a note that no published validation exists
  b1 <- assess(f, data = d, times = tm, measures = c("brier", "auc"), fit = fitfun, validation = "bootstrap", B = 30, seed = 3)
  b2 <- assess(f, data = d, times = tm, measures = c("brier", "auc"), fit = fitfun, validation = "bootstrap", B = 30, seed = 3)
  expect_identical(as.data.frame(b1, what = "validation"), as.data.frame(b2, what = "validation"))
  expect_true(all(c("optimism_brier", "optimism_auc") %in% names(as.data.frame(b1, what = "validation"))))
  expect_true(any(grepl("no published study validates", b1@notes)))
  expect_output(print(b1), "Validation by refitting")
  # misuse
  # without fit the model is refitted from its stored call; risks given as numbers have none
  expect_identical(as.data.frame(assess(f, data = d, times = tm, measures = c("brier", "auc"), validation = "cv", folds = 5, seed = 1), what = "validation"), v)
  expect_error(assess(risk_input(pooled, times = tm), time = d$time, status = d$status, data = d, validation = "cv"), "needs fit = function")
  expect_error(assess(f, data = d, times = tm, fit = fitfun), "used only with validation")
  expect_error(assess(f, data = d, times = tm, fit = 1, validation = "cv"), "fit must be a function")
  expect_error(assess(f, data = d, times = tm, fit = fitfun, validation = "cv", folds = 1), "folds must be")
  expect_error(assess(f, data = d, times = tm, fit = fitfun, validation = "bootstrap", B = 3), "B must be")
  expect_error(as.data.frame(assess(f, data = d, times = tm), what = "validation"), "no validation was made")
  # a fit function that fails in a fold: the validated values are missing and the note says why
  bad <- function(dd) if (nrow(dd) < 200) stop("training set too small") else fitfun(dd)
  ab <- assess(f, data = d, times = tm, measures = "brier", fit = bad, validation = "cv", folds = 5, seed = 1)
  expect_true(all(is.na(as.data.frame(ab, what = "validation")$brier_validated)) && any(grepl("training set too small", ab@notes)))
})
