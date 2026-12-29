# assess() with predictions from models of other packages, against riskRegression::Score (Brier score, AUC, standard errors)
# and survival/prodlim (observed risk in calibration groups); the full study is validation/assess/oracle_assess.R
skip_on_cran()   # long-running file: run with NOT_CRAN=true (tools/run_tests.R does)

test_that("assess equals riskRegression::Score for predictions from riskRegression, cmprsk and survival models", {
  skip_if_not_installed("riskRegression"); skip_if_not_installed("cmprsk"); skip_if_not_installed("prodlim"); skip_if_not_installed("survival")
  set.seed(5); n <- 400
  d <- data.frame(x1 = rnorm(n), x2 = rbinom(n, 1, 0.5))
  t1 <- rexp(n, 0.2 * exp(0.7 * d$x1 - 0.5 * d$x2)); t2 <- rexp(n, 0.1); ct <- runif(n, 0, 9)
  d$time <- pmin(t1, t2, ct); d$status <- ifelse(ct <= pmin(t1, t2), 0L, ifelse(t1 <= t2, 1L, 2L))
  tms <- c(1.5, 3)
  Hist <- prodlim::Hist                       # Score() reads the response by these names
  rr <- riskRegression::CSC(prodlim::Hist(time, status) ~ x1 + x2, data = d)
  Rc <- riskRegression::predictRisk(rr, d, times = tms, cause = 1)
  cf <- cmprsk::crr(d$time, d$status, as.matrix(d[, c("x1", "x2")]), failcode = 1, cencode = 0)
  Rf <- t(sapply(seq_len(n), function(i) { p <- predict(cf, as.matrix(d[i, c("x1", "x2")])); stats::approx(p[, 1], p[, 2], xout = tms, method = "constant", f = 0, rule = 2)$y }))
  src <- list(csc = Rc, crr = Rf)
  sc <- riskRegression::Score(src, formula = Hist(time, status) ~ 1, data = d, times = tms, cause = 1, metrics = c("Brier", "AUC"),
                              null.model = TRUE, conservative = FALSE)
  a <- assess(list(csc = risk_input(Rc, times = tms), crr = risk_input(Rf, times = tms)), time = d$time, status = d$status,
              measures = c("brier", "auc", "calibration"))
  for (m in c("csc", "crr")) {
    s <- a@table[a@table$source == m, ]
    b <- sc$Brier$score[sc$Brier$score$model == m, ]; u <- sc$AUC$score[sc$AUC$score$model == m, ]
    expect_close(s$brier, b$Brier, 1e-10); expect_close(s$brier_se, b$se, 1e-10)
    expect_close(s$auc, u$AUC, 1e-10); expect_close(s$auc_se, u$se, 1e-10)
    # observed risk of the calibration groups: Aalen-Johansen by group
    for (j in seq_along(tms)) {
      cc <- a@calibration[[m]][[j]]; r <- src[[m]][, j]
      rk <- rank(r, ties.method = "first"); g <- cut(rk, stats::quantile(rk, seq(0, 1, length.out = 11)), include.lowest = TRUE, labels = FALSE)
      obs <- vapply(1:10, function(k) as.numeric(predict(prodlim::prodlim(prodlim::Hist(time, status) ~ 1, data = d[g == k, ]), times = tms[j], cause = 1)), 0)
      expect_close(cc$observed, obs, 1e-10)
    }
  }
})

test_that("assess takes models of other packages directly, or through predict =, and agrees with the risk_input route", {
  skip_if_not_installed("riskRegression"); skip_if_not_installed("survival"); skip_if_not_installed("prodlim")
  Hist <- prodlim::Hist
  set.seed(8); n <- 300
  d <- data.frame(x1 = rnorm(n), x2 = rbinom(n, 1, 0.5)); t1 <- rexp(n, 0.2 * exp(0.6 * d$x1)); t2 <- rexp(n, 0.1); ct <- runif(n, 0, 9)
  d$time <- pmin(t1, t2, ct); d$status <- ifelse(ct <= pmin(t1, t2), 0L, ifelse(t1 <= t2, 1L, 2L)); d$ev <- as.integer(d$status == 1L)
  tms <- c(2, 4)
  csc_rr <- riskRegression::CSC(Hist(time, status) ~ x1 + x2, data = d)
  cx <- survival::coxph(survival::Surv(time, ev) ~ x1 + x2, data = d, x = TRUE)
  via_input <- assess(risk_input(riskRegression::predictRisk(csc_rr, d, times = tms, cause = 1), times = tms), time = d$time, status = d$status, measures = c("brier", "auc"))
  direct <- assess(csc_rr, time = d$time, status = d$status, data = d, times = tms, measures = c("brier", "auc"))
  expect_close(direct@table$brier, via_input@table$brier, 1e-12)
  # the same through a user function
  pf <- function(object, newdata, times, cause) riskRegression::predictRisk(object, newdata, times = times, cause = cause)
  viaf <- assess(csc_rr, time = d$time, status = d$status, data = d, times = tms, measures = "brier", predict = pf)
  expect_close(viaf@table$brier, via_input@table$brier, 1e-12)
  # a Cox model of another package has a linear predictor: the concordance index is chosen and equals cindex() of it
  ac <- assess(cx, time = d$time, status = d$ev, data = d, times = tms)
  expect_true("cindex" %in% ac@measures)
  expect_close(ac@concordance$concordance, cindex(as.double(stats::predict(cx, d, type = "lp")), d$time, d$ev)$concordance, 1e-12)
  # without a score the concordance index is skipped with the way to supply one, and score = supplies it
  rin <- risk_input(riskRegression::predictRisk(cx, d, times = tms), times = tms, label = "cox risks")
  a0 <- assess(rin, time = d$time, status = d$ev)
  expect_true(grepl("score =", a0@skipped$reason[a0@skipped$measure == "cindex"], fixed = TRUE))
  a1 <- assess(rin, time = d$time, status = d$ev, score = as.double(stats::predict(cx, d, type = "lp")))
  expect_true("cindex" %in% a1@measures)
  expect_close(a1@concordance$concordance, ac@concordance$concordance, 1e-12)
  expect_error(assess(rin, time = d$time, status = d$ev, score = 1:5, measures = "cindex"), "one value for each of the")
})

test_that("assess says what is wrong when the predictions or the model cannot be used", {
  set.seed(9); n <- 120
  d <- data.frame(x = rnorm(n)); t1 <- rexp(n, 0.3 * exp(0.5 * d$x)); ct <- runif(n, 0, 6); d$time <- pmin(t1, ct); d$ev <- as.integer(t1 <= ct)
  p <- stats::runif(n, 0, 0.6)
  ok <- function(...) assess(..., time = d$time, status = d$ev, measures = "brier")
  weird <- structure(list(a = 1), class = "mystery_model")
  expect_error(assess(weird, time = d$time, status = d$ev, data = d, times = 2, measures = "brier"), "mystery_model.*risk_input|risk_input.*predict =")
  expect_error(assess(weird, time = d$time, status = d$ev, data = d, times = 2, measures = "brier", predict = function(object, newdata, times) matrix(0.1, 5, 1)),
               "5 x 1 matrix but 120 subjects")
  expect_error(assess(weird, time = d$time, status = d$ev, data = d, times = 2, measures = "brier", predict = function(object, newdata, times) rep(NA_real_, nrow(newdata))), "missing")
  expect_error(assess(weird, time = d$time, status = d$ev, data = d, times = 2, measures = "brier", predict = function(object, newdata, times) stop("boom")), "predict = failed: boom")
  expect_error(assess(weird, time = d$time, status = d$ev, data = d, times = 2, measures = "brier", predict = function(object, newdata, times) matrix(2, nrow(newdata), 1)), "not probabilities")
  # survival probabilities given as risks: a warning
  S <- cbind(0.9 - 0.2 * p, 0.8 - 0.2 * p, 0.7 - 0.2 * p)
  expect_warning(assess(weird, time = d$time, status = d$ev, data = d, times = c(1, 2, 3), measures = "brier", predict = function(object, newdata, times) S), "survival")
  expect_error(assess(risk_input(p, times = 2), time = d$time, status = rep("a", n)), "character")
  expect_message(a <- assess(risk_input(p, times = 2), time = d$time, status = factor(ifelse(d$ev == 1, "event", "cens"), levels = c("cens", "event")), measures = "brier"), "first level")
  expect_equal(a@events, sum(d$ev[d$time <= 2]))
  expect_error(assess(risk_input(p, times = 2), time = d$time[-1], status = d$ev), "values but status has")
  expect_error(assess(list(a = weird, b = weird), time = d$time, status = d$ev, data = d, times = 2, predict = list(c = identity)), "not sources")
})

test_that("covariate-dependent censoring weights equal riskRegression::Score(cens.model = 'cox' / stratified 'km')", {
  skip_if_not_installed("riskRegression"); skip_if_not_installed("prodlim"); skip_if_not_installed("survival")
  Hist <- prodlim::Hist
  set.seed(3); n <- 600
  d <- data.frame(x1 = rnorm(n), x2 = rbinom(n, 1, 0.5)); d$g <- factor(sample(c("a", "b", "c"), n, TRUE))
  t1 <- rexp(n, 0.2 * exp(0.7 * d$x1)); t2 <- rexp(n, 0.1); ct <- rexp(n, 0.12 * exp(0.8 * d$x1 + 0.6 * d$x2 + 0.3 * (d$g == "b")))
  d$time <- pmin(t1, t2, ct); d$status <- ifelse(ct <= pmin(t1, t2), 0L, ifelse(t1 <= t2, 1L, 2L))
  tms <- c(1, 2, 3)
  rr <- riskRegression::CSC(Hist(time, status) ~ x1 + x2, data = d)
  R <- riskRegression::predictRisk(rr, d, times = tms, cause = 1)
  # Cox model for the censoring time
  b <- assess(risk_input(R, times = tms), time = d$time, status = d$status, data = d, censoring = ~ x1 + x2, measures = c("brier", "auc"))
  sc <- riskRegression::Score(list(m = R), formula = Hist(time, status) ~ x1 + x2, data = d, times = tms, cause = 1, metrics = c("Brier", "AUC"),
                              cens.model = "cox", null.model = FALSE, conservative = FALSE)
  expect_close(b@table$brier, sc$Brier$score$Brier, 1e-9); expect_close(b@table$auc, sc$AUC$score$AUC, 1e-9)
  expect_close(b@table$brier_se, sc$Brier$score$se, 1e-9); expect_close(b@table$auc_se, sc$AUC$score$se, 1e-9)
  # the weights taken as known (se = "conservative") equal Score(conservative = TRUE)
  bk <- assess(risk_input(R, times = tms), time = d$time, status = d$status, data = d, censoring = ~ x1 + x2, measures = c("brier", "auc"), se = "conservative")
  sk <- riskRegression::Score(list(m = R), formula = Hist(time, status) ~ x1 + x2, data = d, times = tms, cause = 1, metrics = c("Brier", "AUC"),
                              cens.model = "cox", null.model = FALSE, conservative = TRUE)
  expect_close(bk@table$brier_se, sk$Brier$score$se, 1e-9); expect_close(bk@table$auc_se, sk$AUC$score$se, 1e-9)
  # the estimation of a stratified Cox censoring model and of stratified Kaplan-Meier weights: integer weights = repeated rows with cluster
  d$w <- sample(1:3, n, TRUE); e <- d[rep(seq_len(n), d$w), ]; e$id <- rep(seq_len(n), d$w)
  for (f in list(~ strata(g), ~ x1 + strata(g), ~ x1 + x2)) {
    aw <- assess(risk_input(R, times = tms), time = d$time, status = d$status, data = d, weights = d$w, censoring = f, measures = c("brier", "auc", "ibs"))
    ae <- assess(risk_input(R[rep(seq_len(n), d$w), ], times = tms), time = e$time, status = e$status, data = e, cluster = e$id, censoring = f, measures = c("brier", "auc", "ibs"))
    expect_close(aw@table$brier_se, ae@table$brier_se, 1e-9); expect_close(aw@table$auc_se, ae@table$auc_se, 1e-9)
    expect_lt(max(abs(as.data.frame(aw, what = "integrated")$se - as.data.frame(ae, what = "integrated")$se)), 1e-9)
    cons <- assess(risk_input(R, times = tms), time = d$time, status = d$status, data = d, censoring = f, measures = "brier", se = "conservative")
    est <- assess(risk_input(R, times = tms), time = d$time, status = d$status, data = d, censoring = f, measures = "brier")
    expect_true(all(est@table$brier_se <= cons@table$brier_se + 1e-12) && any(est@table$brier_se < cons@table$brier_se - 1e-6))
  }
  # stratified Kaplan-Meier: written out with survival::survfit by stratum (riskRegression::Score(cens.model = "km", formula = ~ g) gives
  # slightly different numbers)
  s <- assess(risk_input(R, times = tms), time = d$time, status = d$status, data = d, censoring = ~ strata(g), measures = "brier")
  hand <- vapply(seq_along(tms), function(j) {
    t <- tms[j]; w <- numeric(n)
    for (l in levels(d$g)) {
      i <- d$g == l; sf <- survival::survfit(survival::Surv(time, status == 0) ~ 1, data = d[i, ])
      Gm <- stats::stepfun(sf$time, c(1, sf$surv), right = FALSE)            # G(t-)
      Gr <- stats::stepfun(sf$time, c(1, sf$surv))                            # G(t)
      w[i] <- ifelse(d$time[i] <= t & d$status[i] != 0, 1 / Gm(d$time[i]), ifelse(d$time[i] > t, 1 / Gr(t), 0))
    }
    mean(w * (as.numeric(d$time <= t & d$status == 1) - R[, j])^2)
  }, 0)
  expect_close(s@table$brier, hand, 1e-10)
  # the weights given by the user (here the same ones) are used as given
  W <- sapply(seq_along(tms), function(j) { r <- SurvX:::.assess_weights(~ x1 + x2, d$time, d$status, d, tms, 1L, n, FALSE); r$W[, j] })
  u <- assess(risk_input(R, times = tms), time = d$time, status = d$status, censoring = W, measures = c("brier", "auc"))
  expect_close(u@table$brier, b@table$brier, 1e-12)
  uf <- assess(risk_input(R, times = tms), time = d$time, status = d$status, data = d, measures = c("brier", "auc"),
               censoring = function(data, times, time, status) W)
  expect_close(uf@table$auc, b@table$auc, 1e-12)
  # the Kaplan-Meier weights are biased here, and assess() says so when it has the data
  km <- assess(risk_input(R, times = tms), time = d$time, status = d$status, data = d, measures = "brier")
  expect_true(any(grepl("censoring depends on the covariates", km@notes)))
  expect_gt(abs(km@table$brier[2] - b@table$brier[2]), 0.003)
  expect_false(any(grepl("censoring depends", assess(risk_input(R, times = tms), time = d$time, status = d$status, data = d, measures = "brier", check_censoring = FALSE)@notes)))
  # refusals with a message
  expect_error(assess(risk_input(R, times = tms), time = d$time, status = d$status, censoring = ~ x1), "needs data")
  expect_error(assess(risk_input(R, times = tms), time = d$time, status = d$status, censoring = W[-1, ]), "subjects")
  expect_error(assess(risk_input(R, times = tms), time = d$time, status = d$status, censoring = -W), "not negative")
  expect_error(assess(risk_input(R, times = tms), time = d$time, status = d$status, data = d, censoring = ~ x1 + I(2 * x1)), "linear combination")
  expect_error(assess(risk_input(R, times = tms), time = d$time, status = d$status, censoring = 3), "censoring must be")
})
