# Further performance measures: concordance, standard errors and paired differences, O/E, smooth
# calibration, decision curves, likelihood-ratio tests.

# C index over all pairs, written directly from the definition (reference for the O(n log n) core)
ref_cindex <- function(score, time, status, cause = 1L, tau = Inf, uno = FALSE, exclude = FALSE) {
  n <- length(time)
  o <- order(time)
  G <- Gv <- rep(1, n); g <- 1; atr <- n; i <- 1L
  while (i <= n) {                                  # Kaplan-Meier of censoring, G(t-), events first at ties
    j <- i; while (j < n && time[o[j + 1L]] == time[o[i]]) j <- j + 1L
    blk <- o[i:j]; G[blk] <- g
    ce <- sum(status[blk] == 0L); ev <- sum(status[blk] != 0L)
    if (ce > 0L) g <- g * (1 - ce / (atr - ev))
    Gv[blk] <- g                                    # G(t): after the censorings at t
    atr <- atr - length(blk); i <- j + 1L
  }
  num <- den <- 0; Nu <- Du <- numeric(n)
  for (a in seq_len(n)) {
    if (status[a] != cause || time[a] > tau) next
    for (b in seq_len(n)) {
      if (b == a) next
      A <- time[b] > time[a] || (!exclude && time[b] == time[a] && status[b] == 0L)   # still event-free after the case
      B <- !A && status[b] != 0L && status[b] != cause                          # competing failure at or before it
      if (!A && !B) next
      w <- if (!uno) 1 else if (A) 1 / (G[a] * (if (exclude) Gv[a] else G[a])) else 1 / (G[a] * G[b])   # Uno (2011), Wolbers et al. (2014) eq. 3.4
      s <- if (score[a] > score[b]) 1 else if (score[a] == score[b]) 0.5 else 0
      num <- num + w * s; den <- den + w
      Nu[a] <- Nu[a] + w * s; Du[a] <- Du[a] + w; Nu[b] <- Nu[b] + w * s; Du[b] <- Du[b] + w
    }
  }
  C <- num / den
  c(C = C, se = sqrt(sum(((Nu - C * Du) / den)^2)))
}

test_that("cindex() equals the C index over all pairs (Harrell, Uno, Wolbers 2009 and 2014, ties, tau)", {
  set.seed(11)
  for (r in 1:6) {
    n <- 60
    time <- sample(1:15, n, TRUE); status <- sample(0:2, n, TRUE); score <- round(rnorm(n), 1)
    for (uno in c(FALSE, TRUE)) for (tau in c(Inf, 8)) for (ex in c(FALSE, TRUE)) {
      ours <- cindex(score, time, status, method = if (uno) "uno" else "harrell", tau = tau,
                     tied_censoring = if (ex) "exclude" else "control")
      ref <- ref_cindex(score, time, status, tau = tau, uno = uno, exclude = ex)
      expect_close(c(ours$concordance, ours$se), ref, 1e-12)
    }
  }
})

test_that("cindex() agrees with survival::concordance for one event type", {
  skip_if_not_installed("survival")
  d <- sim_cr(300)
  d$ev <- as.integer(d$status == 1L)
  sc <- d$x + d$z
  ours <- cindex(sc, d$time, d$ev)
  ref <- survival::concordance(survival::Surv(time, ev) ~ sc, data = d, reverse = TRUE)
  expect_close(ours$concordance, unname(ref$concordance), 1e-10)
  expect_close(ours$se, sqrt(unname(ref$var)), 1e-8)
  f <- cox(Event(time, ev) ~ x + z, d)
  expect_close(cindex(f)$concordance, cindex(drop(predict(f, type = "lp")), d$time, d$ev)$concordance, 1e-12)
  expect_output(print(ours), "concordance")
  expect_close(c(ours$lower, ours$upper), ours$concordance + c(-1, 1) * stats::qnorm(0.975) * ours$se, 1e-12)
})

test_that("standard errors, paired differences and O/E of compare_models() and compare_models()", {
  skip_on_cran()
  d <- sim_cr(400); fm <- Event(time, status) ~ x + z
  cm <- compare_models(fm, d, times = c(1, 2), folds = 3)
  tb <- cm@table
  for (nm in c("brier_se", "auc_se", "oe", "ici", "brier_diff_p", "auc_diff_se", "reference_cv")) {
    expect_true(nm %in% names(tb)); expect_true(paste0(sub("_cv$", "", nm), "_cv") %in% names(tb))
  }
  # the reference model at each time has the lowest Brier score and a zero difference
  for (t in c(1, 2)) {
    s <- tb[tb$time == t, ]
    expect_identical(s$reference[1L], s$model[which.min(s$brier)])
    expect_equal(s$brier_diff[s$model == s$reference[1L]], 0)
    expect_true(all(s$brier_diff >= 0, na.rm = TRUE))
  }
  expect_true(all(tb$brier_se > 0 & tb$auc_se > 0, na.rm = TRUE))
  expect_true(all(tb$oe_lower < tb$oe & tb$oe < tb$oe_upper, na.rm = TRUE))
  # the same measures from the risks directly (cv_compare predicts with the R fits)
  cc <- compare_models(fm, d, times = 2, folds = 3, se = "conservative", models = list(
    "Fine-Gray" = function(f, d) fg(f, d), "cause-specific Cox" = function(f, d) csc(f, d)))
  expect_true(all(is.finite(cc@table$brier_se_cv)))
  r <- drop(predict(fg(fm, d), times = 2))
  b <- brier_score(d$time, d$status, r, 2, se = TRUE, se_type = "conservative")   # se = "conservative" takes the weights as known
  s <- cc@table[cc@table$model == "Fine-Gray", ]
  expect_close(c(b[["brier"]], b[["se"]]), c(s$brier, s$brier_se), 1e-9)
  a <- auc_t(d$time, d$status, r, 2, se = TRUE, se_type = "conservative")
  expect_close(a[c("auc", "se")], c(s$auc, s$auc_se), 1e-9)
  z <- stats::qnorm(0.975)
  expect_close(a[c("lower", "upper")], c(max(0, a[["auc"]] - z * a[["se"]]), min(1, a[["auc"]] + z * a[["se"]])), 1e-12)
  expect_close(c(s$brier_lower, s$brier_upper), c(max(0, s$brier - z * s$brier_se), s$brier + z * s$brier_se), 1e-12)
  cal <- calibration(d$time, d$status, r, 2)
  expect_close(c(attr(cal, "oe")[1L], attr(cal, "ici")), c(s$oe, s$ici), 1e-9)
  expect_output(print(cm), "difference from best")
  with_null_device({ plot(cm, measure = "oe"); plot(cm, measure = "ici"); plot(cm, measure = "auc") })
})

test_that("calibration(): ICI, E50, E90 from the spline Cox calibration model of Austin et al. (2020)", {
  skip_if_not_installed("survival"); skip_if_not_installed("splines")
  d <- sim_cr(500)
  d$ev <- as.integer(d$status == 1L)
  f <- cox(Event(time, ev) ~ x + z, d)
  r <- 1 - drop(predict(f, d, times = 1, type = "survival"))
  cal <- calibration(d$time, d$ev, r, 1)
  cl <- log(-log(1 - r)); kn <- stats::quantile(cl, c(0.1, 0.5, 0.9))
  B <- splines::ns(cl, knots = kn[2L], Boundary.knots = kn[c(1L, 3L)])
  cf <- survival::coxph(survival::Surv(time, ev) ~ B, data = d, ties = "efron")
  bh <- survival::basehaz(cf, centered = FALSE)
  H1 <- max(c(0, bh$hazard[bh$time <= 1]))
  obs <- 1 - exp(-H1 * exp(drop(B %*% stats::coef(cf))))
  dd <- abs(obs - r)
  expect_close(c(attr(cal, "ici"), attr(cal, "e50"), attr(cal, "e90")),
               c(mean(dd), stats::median(dd), unname(stats::quantile(dd, 0.9))), 1e-5)
  expect_true(is.data.frame(attr(cal, "smooth")))
})

test_that("calibration(smoother = \"pseudo\"): pseudo-values and nearest neighbourhoods of Gerds et al. (2014)", {
  set.seed(21)
  n <- 60
  d <- data.frame(time = round(rexp(n), 1) + 0.1, ev = sample(0:2, n, TRUE))
  r <- round(rbeta(n, 1, 2), 2)
  t0 <- 1
  # leave-one-out of the Aalen-Johansen estimate, written from the definition
  aj <- function(time, ev) { S <- 1; Fk <- 0
    for (u in sort(unique(time[time <= t0 & ev > 0]))) { Y <- sum(time >= u); Fk <- Fk + S * sum(time == u & ev == 1) / Y; S <- S * (1 - sum(time == u & ev > 0) / Y) }
    Fk }
  ps <- n * aj(d$time, d$ev) - (n - 1) * vapply(seq_len(n), function(i) aj(d$time[-i], d$ev[-i]), 0)
  H <- vapply(r, function(v) sum(r <= v), 0)
  a <- 0.2
  curve <- vapply(H, function(h) mean(ps[abs(H - h) <= floor(a * n)]), 0)
  cal <- calibration(d$time, d$ev, r, t0, smoother = "pseudo", bandwidth = a)
  sm <- attr(cal, "smooth"); o <- order(r)
  expect_equal(sm$pseudo, ps[o], tolerance = 1e-12)
  expect_equal(sm$observed, curve[o], tolerance = 1e-12)
  err <- abs(curve - r)
  expect_equal(c(attr(cal, "ici"), attr(cal, "e50"), attr(cal, "e90")), c(mean(err), median(err), unname(quantile(err, 0.9))), tolerance = 1e-12)
  expect_identical(attr(cal, "bandwidth"), a)
  # a bandwidth of 1 is calibration in the large
  one <- attr(calibration(d$time, d$ev, r, t0, smoother = "pseudo", bandwidth = 1), "smooth")
  expect_equal(one$observed, rep(mean(ps), n), tolerance = 1e-12)
  # automatic bandwidth: direct plug-in of the empirical distribution of the predictions (value of KernSmooth::dpik; the longer range
  # makes it count the largest value, see the last test of this file)
  auto <- calibration(d$time, d$ev, r, t0, smoother = "pseudo")
  if (requireNamespace("KernSmooth", quietly = TRUE)) expect_equal(attr(auto, "bandwidth"), KernSmooth::dpik(H / n, kernel = "box", range.x = c(min(H / n), 1 + 1e-13)), tolerance = 1e-10)
  # the groups, O/E and the default smoother are not affected
  def <- calibration(d$time, d$ev, r, t0)
  expect_equal(as.data.frame(def), as.data.frame(auto), ignore_attr = TRUE)
  expect_identical(attr(def, "oe"), attr(auto, "oe"))
  expect_null(attr(def, "bandwidth"))
  expect_identical(names(attr(def, "smooth")), c("predicted", "observed"))
  # band, clusters and refusals
  b <- attr(calibration(d$time, d$ev, r, t0, smoother = "pseudo", band = 30, seed = 2, rng = "core", cluster = rep(1:30, 2)), "band")
  expect_true(!is.null(b) && all(b$lower <= b$upper))
  expect_error(calibration(d$time, d$ev, r, t0, smoother = "pseudo", weights = rep(1, n)), "not defined for case weights")
  expect_error(calibration(d$time, d$ev, r, t0, bandwidth = 0.1), "belongs to smoother")
  expect_error(calibration(d$time, d$ev, r, t0, smoother = "pseudo", bandwidth = 2), "(0, 1]", fixed = TRUE)
  expect_equal(unname(attr(calibration(d$time, d$ev, rep(0.3, n), t0, smoother = "pseudo"), "smooth")$observed), rep(mean(ps), n), tolerance = 1e-12)
})

test_that("decision_curve(): net benefit from the Kaplan-Meier risk above the threshold", {
  skip_if_not_installed("survival")
  d <- sim_cr(400); d$ev <- as.integer(d$status == 1L)
  f <- cox(Event(time, ev) ~ x + z, d)
  r <- 1 - drop(predict(f, d, times = 1, type = "survival"))
  th <- c(0.1, 0.2, 0.3)
  dc <- decision_curve(list(cox = r), d$time, d$ev, t = 1, thresholds = th)
  km_risk <- function(i) { s <- summary(survival::survfit(survival::Surv(d$time[i], d$ev[i]) ~ 1), times = 1, extend = TRUE); 1 - s$surv }
  ref <- vapply(th, function(p) { i <- r >= p; pi <- mean(i); if (!any(i)) return(0); F <- km_risk(i); pi * F - pi * (1 - F) * p / (1 - p) }, 0)
  tb <- dc$table
  expect_close(tb$net_benefit[tb$model == "cox"], ref, 1e-10)
  Fa <- km_risk(rep(TRUE, nrow(d)))
  expect_close(tb$net_benefit[tb$model == "treat all"], Fa - (1 - Fa) * th / (1 - th), 1e-10)
  expect_output(print(dc), "net benefit")
  with_null_device(plot(dc))
  dc2 <- decision_curve(list(cox = f), data = d, t = 1, thresholds = th)
  expect_close(dc2$table$net_benefit, tb$net_benefit, 1e-12)
})

test_that("anova(): likelihood-ratio tests of nested models agree with survival::anova.coxph", {
  skip_if_not_installed("survival")
  d <- sim_cr(300); d$ev <- as.integer(d$status == 1L)
  a <- anova(cox(Event(time, ev) ~ x, d), cox(Event(time, ev) ~ x + z, d))
  ref <- anova(survival::coxph(survival::Surv(time, ev) ~ x, d), survival::coxph(survival::Surv(time, ev) ~ x + z, d))
  expect_close(a$Chisq[2L], ref$Chisq[2L], 1e-8)
  expect_close(a[["Pr(>|Chi|)"]][2L], ref[["Pr(>|Chi|)"]][2L], 1e-6)
  expect_error(anova(fg(Event(time, status) ~ x, d), fg(Event(time, status) ~ x + z, d)), "pseudo-likelihood")
  expect_error(anova(cox(Event(time, ev) ~ x + z, d), cox(Event(time, ev) ~ x, d)), "nested")
})

test_that("model_scan() reports the time-averaged AUC and ICI", {
  skip_on_cran()
  d <- sim_cr(300); d$ev <- as.integer(d$status == 1L)
  ms <- model_scan(Event(time, ev) ~ x + z, d, depth = "quick", folds = 3)
  expect_true(all(c("iauc_cv", "ici_cv") %in% names(ms@table)))
  ok <- ms@table$fitted & is.finite(ms@table$ibs_cv)
  expect_true(all(ms@table$iauc_cv[ok] > 0.4 & ms@table$iauc_cv[ok] < 1, na.rm = TRUE))
  expect_true(all(c("brier_se_cv", "auc_diff_p_cv") %in% names(ms@per_time)))
  # the time average of the AUC: trapezoids over the grid points where it is defined
  g <- c(0.5, 1, 2, 3); y <- c(NA, 0.6, 0.8, 0.7)
  expect_close(SurvX:::.scan_mean_curve(g, y), ((2 - 1) * (0.6 + 0.8) / 2 + (3 - 2) * (0.8 + 0.7) / 2) / (3 - 1), 1e-14)
  expect_true(is.na(SurvX:::.scan_mean_curve(g, c(NA, NA, 0.5, NA))))
})

test_that("tied_censoring: the two conventions differ only when a censoring ties with an event, and assess() passes it on", {
  set.seed(5); n <- 80
  time <- sample(1:12, n, TRUE); status <- sample(0:2, n, TRUE); score <- rnorm(n)
  a <- cindex(score, time, status, method = "uno")
  b <- cindex(score, time, status, method = "uno", tied_censoring = "exclude")
  expect_false(isTRUE(all.equal(a$concordance, b$concordance)))
  expect_identical(b$tied_censoring, "exclude")
  expect_output(print(b), "left out")
  t2 <- time + ifelse(status == 0L, 0.5, 0)                       # no censoring tied with an event
  expect_equal(cindex(score, t2, status, method = "uno")$concordance,
               cindex(score, t2, status, method = "uno", tied_censoring = "exclude")$concordance, tolerance = 1e-14)
  expect_error(cindex(score, time, status, tied_censoring = "drop"), "must be one of")
  d <- data.frame(time = time, status = as.integer(status == 1L), x = score)
  f <- cox(Event(time, status) ~ x, data = d)
  as <- assess(f, times = 6, measures = "cindex", cindex_method = "uno", cindex_tied_censoring = "exclude")
  ex <- cindex(f, method = "uno", tied_censoring = "exclude")
  expect_equal(as@concordance$concordance[1L], ex$concordance, tolerance = 1e-12)
  expect_false(isTRUE(all.equal(ex$concordance, cindex(f, method = "uno")$concordance)))
  expect_identical(as@cindex_info$tied_censoring, "exclude")
  expect_true(any(grepl("left out", capture.output(print(as)))))
})

test_that("measures = 'd': Royston-Sauerbrei D and R2_D of the prognostic index", {
  set.seed(1); n <- 300
  d <- data.frame(x1 = rnorm(n), x2 = rnorm(n))
  t0 <- rexp(n, 0.2 * exp(0.8 * d$x1 + 0.4 * d$x2)); cens <- runif(n, 0, 8)
  d$time <- pmin(t0, cens); d$status <- as.integer(t0 <= cens)
  f <- cox(Event(time, status) ~ x1 + x2, d)
  a <- assess(f, times = 2, measures = "d")
  lp <- as.numeric(as.matrix(d[, c("x1", "x2")]) %*% coef(f))
  z <- qnorm((rank(lp) - 3 / 8) / (n + 1 / 4))
  b <- survival::coxph(survival::Surv(time, status) ~ z, d, ties = "efron")
  r <- as.data.frame(a, what = "d")
  expect_equal(r$D, sqrt(8 / pi) * unname(coef(b)), tolerance = 1e-8)
  expect_equal(r$se, sqrt(8 / pi) * sqrt(as.numeric(vcov(b))), tolerance = 1e-8)
  expect_equal(r$r2, unname(coef(b))^2 / (unname(coef(b))^2 + pi^2 / 6), tolerance = 1e-8)
  expect_equal(c(r$D, r$r2), unname(survival::royston(survival::coxph(survival::Surv(time, status) ~ x1 + x2, d))[c("D", "R.D")]), tolerance = 1e-7)
  expect_output(print(a), "R2_D")
  expect_error(assess(f, times = 2, measures = "d", weights = rep(1, n)), "weights")
  expect_error(as.data.frame(assess(f, times = 2, measures = "brier"), what = "d"), "not computed")
})

test_that("measures = 'threshold': Se, Sp, PPV, NPV at risk cutoffs", {
  set.seed(2); n <- 300
  d <- data.frame(x = rnorm(n))
  t0 <- rexp(n, 0.2 * exp(0.9 * d$x)); cens <- runif(n, 0, 8)
  d$time <- pmin(t0, cens); d$status <- as.integer(t0 <= cens)
  f <- cox(Event(time, status) ~ x, d)
  a <- assess(f, times = 3, measures = "threshold", cutoffs = c(0.2, 0.4), B = 30, seed = 1)
  r <- as.data.frame(a, what = "threshold")
  expect_equal(nrow(r), 2L)
  expect_true(all(r$sensitivity >= r$sensitivity_lower - 1e-12 | is.na(r$sensitivity_lower)))
  expect_true(r$sensitivity[1L] >= r$sensitivity[2L] && r$specificity[1L] <= r$specificity[2L])
  # sensitivity and specificity are those of the cumulative/dynamic ROC curve of roc_curve() at the smallest risk not below the cutoff;
  # the predictive values follow from them and the prevalence 1 - Kaplan-Meier(t) by Bayes' rule
  pr <- as.numeric(a@risks[[1L]][, 1L])
  rc <- as.data.frame(roc_curve(pr, d$time, d$status, times = 3), what = "curves")
  k <- which.min(ifelse(rc$threshold >= 0.2, rc$threshold, Inf))
  expect_equal(r$sensitivity[1L], rc$sensitivity[k], tolerance = 1e-10)
  expect_equal(r$specificity[1L], rc$specificity[k], tolerance = 1e-10)
  p <- 1 - summary(survival::survfit(survival::Surv(time, status) ~ 1, d), times = 3)$surv
  se <- r$sensitivity; sp <- r$specificity
  expect_equal(r$ppv, se * p / (se * p + (1 - sp) * (1 - p)), tolerance = 1e-6)
  expect_equal(r$npv, sp * (1 - p) / ((1 - se) * p + sp * (1 - p)), tolerance = 1e-6)
  expect_true(all(r$ppv >= 0 & r$ppv <= 1 & r$npv >= 0 & r$npv <= 1))
  expect_output(print(a), "predictive values")
  expect_error(assess(f, times = 3, measures = "threshold"), "cutoffs")
  expect_error(assess(f, times = 3, measures = "brier", cutoffs = 0.2), "only with")
  expect_identical(as.data.frame(assess(f, times = 3, measures = "threshold", cutoffs = c(0.2, 0.4), B = 30, seed = 1), what = "threshold"), r)
})

test_that("validation covers the slope, D, the concordance index and the values at cutoffs", {
  set.seed(3); n <- 200
  d <- data.frame(x1 = rnorm(n), x2 = rnorm(n))
  t0 <- rexp(n, 0.2 * exp(0.8 * d$x1)); cens <- runif(n, 0, 8)
  d$time <- pmin(t0, cens); d$status <- as.integer(t0 <= cens)
  f <- cox(Event(time, status) ~ x1 + x2, d)
  fitf <- function(data) cox(Event(time, status) ~ x1 + x2, data)
  ms <- c("calibration", "slope", "d", "cindex", "threshold")
  for (v in c("cv", "bootstrap")) {
    a <- assess(f, data = d, times = 3, measures = ms, cutoffs = c(0.2, 0.4), fit = fitf, validation = v, folds = 3, B = 20, seed = 1)
    vt <- as.data.frame(a, what = "validation")
    expect_true(all(c("oe_validated", "slope_validated", "d_validated", "r2_d_validated", "cindex_validated") %in% names(vt)))
    expect_equal(vt$d, as.data.frame(a, what = "d")$D, tolerance = 1e-12)
    expect_equal(vt$cindex, a@concordance$concordance, tolerance = 1e-12)
    expect_true(vt$d_validated < vt$d + 1e-9 || v == "cv")
    th <- as.data.frame(a, what = "validation_threshold")
    expect_equal(nrow(th), 2L)
    expect_equal(th$sensitivity, as.data.frame(a, what = "threshold")$sensitivity, tolerance = 1e-12)
    expect_true(all(is.finite(th$ppv_validated)))
  }
  expect_error(as.data.frame(assess(f, data = d, times = 3, measures = "brier"), what = "validation_threshold"), "no validated values|no validation")
})

test_that("calibration(smoother = \"pseudo\"): tied largest predictions and bandwidths that are whole shares", {
  # the largest value lies on the last grid point of the binned plug-in estimate; a range that is longer by a rounding error makes
  # KernSmooth::dpik count it in every case
  skip_if_not_installed("KernSmooth")
  for (s in 1:40) {
    set.seed(s)
    n <- 300
    r <- round(runif(n), 1)
    H <- vapply(r, function(v) mean(r <= v), 0)
    got <- attr(calibration(rexp(n), rbinom(n, 1, 0.6), r, 0.5, smoother = "pseudo"), "bandwidth")
    expect_equal(got, KernSmooth::dpik(H, kernel = "box", range.x = c(min(H), max(H) + 1e-13)), tolerance = 1e-9)
  }
  # |H_n(p) - H_n(r)| <= 0.29 with n = 100 holds 29 ranks on either side, although 0.29 * 100 < 29 in binary arithmetic
  set.seed(1)
  n <- 100
  time <- rexp(n); status <- rep(1, n); r <- sort(runif(n))
  sm <- attr(calibration(time, status, r, 0.7, smoother = "pseudo", bandwidth = 0.29), "smooth")
  expect_equal(sm$observed[50], mean((time <= 0.7)[21:79]), tolerance = 1e-12)
})

test_that("the same prediction for everybody has an AUC of 0.5 and no warning of a wrong direction", {
  set.seed(4); d <- data.frame(t = rexp(200), e = rbinom(200, 1, 0.7), y = rbinom(200, 1, 0.4))
  expect_null(SurvX:::.sx_reversed_text("m", 1:2, c(0.5, 0.5), c(0.5, 0.5 - 1e-15)))
  expect_match(SurvX:::.sx_reversed_text("m", 1:2, c(0.4, 0.5), c(0.45, 0.5 - 1e-15)), "at time 1 is 0.400, with")
  expect_null(SurvX:::.binary_reversed("m", 0.5, 0.5 - 1e-15, "1"))
})
