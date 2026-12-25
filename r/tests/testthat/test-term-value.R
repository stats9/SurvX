# term_value(): the value of the terms of a model (R9 step S4). The likelihood-ratio tests are checked against survival::coxph() and
# anova(); the half chi-square test of frailty() against the frailty fit itself; the prediction block against compare_models().
skip_on_cran()   # long-running file: run with NOT_CRAN=true (tools/run_tests.R does)
library(survival)

.tv_data <- function(n = 250, seed = 3) {
  set.seed(seed)
  d <- data.frame(x = rnorm(n), z = rnorm(n), u = rnorm(n), g = factor(sample(letters[1:3], n, TRUE)), id = sample(1:25, n, TRUE),
                  t0 = runif(n, 0, 0.2), w = runif(n, 0.5, 2))
  d$time <- 0.2 + rexp(n, exp(0.7 * d$x + 0.4 * d$z + 0.3 * d$x * d$z))
  d$status <- rbinom(n, 1, 0.8)
  d
}

test_that("the likelihood-ratio test of a dropped covariate equals the one of survival::coxph and of anova()", {
  d <- .tv_data()
  fit <- cox(Event(time, status) ~ x + z + u, data = d)
  tv <- term_value(fit, folds = 0)
  f <- as.data.frame(tv, what = "fit")
  for (v in c("x", "z", "u")) {
    big <- coxph(Surv(time, status) ~ x + z + u, data = d, ties = "efron")
    small <- coxph(stats::reformulate(setdiff(c("x", "z", "u"), v), "Surv(time, status)"), data = d, ties = "efron")
    a <- anova(small, big)
    row <- f[f$change == paste0("drop ", v), ]
    expect_equal(row$chisq, a$Chisq[2L], tolerance = 1e-8)
    expect_equal(row$p, a$`Pr(>|Chi|)`[2L], tolerance = 1e-8)
    expect_equal(row$df, 1)
    expect_equal(row$aic_diff, AIC(big) - AIC(small), tolerance = 1e-8)      # base - new
  }
  # BIC counts events (project decision 2026-12-15)
  small <- coxph(Surv(time, status) ~ x + z, data = d)
  big <- coxph(Surv(time, status) ~ x + z + u, data = d)
  expect_equal(f$bic_diff[f$change == "drop u"], (-2 * as.numeric(logLik(big)) + 3 * log(sum(d$status))) - (-2 * as.numeric(logLik(small)) + 2 * log(sum(d$status))), tolerance = 1e-8)
})

test_that("a main effect inside an interaction is removed with every term that contains it, never alone", {
  d <- .tv_data()
  fit <- cox(Event(time, status) ~ x + z + x:z, data = d)
  expect_error(term_value(fit, drop = "x"), "cannot be removed alone.*x:z.*drop = 'x\\*'")
  tv <- term_value(fit, folds = 0)
  expect_setequal(as.data.frame(tv, what = "fit")$change, c("drop x (all terms containing it)", "drop z (all terms containing it)", "drop x:z"))
  j <- as.data.frame(tv, what = "fit"); j <- j[j$change == "drop x (all terms containing it)", ]
  big <- coxph(Surv(time, status) ~ x * z, data = d); small <- coxph(Surv(time, status) ~ z, data = d)
  expect_equal(j$chisq, anova(small, big)$Chisq[2L], tolerance = 1e-8); expect_equal(j$df, 2)
  expect_error(term_value(cox(Event(time, status) ~ x + z, data = d), drop = "x*"), "no other term contains")
  expect_error(term_value(fit, drop = "nope"), "is not a term of the model")
})

test_that("add = tries a term, each row against the model as fitted", {
  d <- .tv_data()
  fit <- cox(Event(time, status) ~ x + z, data = d)
  tv <- term_value(fit, add = c("u", "x:z"), folds = 0)
  f <- as.data.frame(tv, what = "fit")
  expect_equal(f$change, c("add u", "add x:z"))
  big <- coxph(Surv(time, status) ~ x + z + x:z, data = d); small <- coxph(Surv(time, status) ~ x + z, data = d)
  expect_equal(f$chisq[2L], anova(small, big)$Chisq[2L], tolerance = 1e-8)
  expect_error(term_value(fit, add = "x"), "in the model already")
  expect_error(term_value(fit, add = list(entry = "nope")), "not a column")
  expect_error(term_value(fit, add = list(tt = "x")), "only entry = and weights =")
  both <- term_value(fit, drop = "z", add = "u", folds = 0)
  expect_equal(as.data.frame(both, what = "fit")$change, c("drop z", "add u"))
})

test_that("strata(): no likelihood-ratio test, no AIC, a message; the prediction block is filled", {
  d <- .tv_data()
  fit <- cox(Event(time, status) ~ x + z + strata(g), data = d)
  tv <- term_value(fit, drop = "strata(g)", folds = 3, seed = 1)
  f <- as.data.frame(tv, what = "fit")
  expect_true(is.na(f$p) && is.na(f$aic_diff))
  expect_match(f$test, "partial likelihoods")
  expect_true(any(as.data.frame(tv, what = "prediction")$measure == "brier"))
  # one change: the three tables at once; several changes: a summary and the way to the tables
  out <- utils::capture.output(print(tv))
  expect_true(any(grepl("base - new", out, fixed = TRUE)))
  for (h in c("Table 1.", "Table 2.", "Table 3.")) expect_true(any(grepl(h, out, fixed = TRUE)))
  expect_true(any(grepl("No test: the partial likelihoods", out)))
  tv3 <- term_value(fit, folds = 0)
  o3 <- utils::capture.output(print(tv3))
  expect_false(any(grepl("Table 1.", o3, fixed = TRUE))); expect_true(any(grepl("print(x, change = ", o3, fixed = TRUE)))
  o4 <- utils::capture.output(print(tv3, change = "drop x"))
  expect_true(any(grepl("Table 3.", o4, fixed = TRUE)))
  expect_error(print(tv3, change = "nope"), "change: one of")
})

test_that("frailty(): the test is the half chi-square test of the fit, in both directions", {
  d <- .tv_data()
  ff <- cox(Event(time, status) ~ x + z + frailty(id), data = d)
  f1 <- as.data.frame(term_value(ff, drop = "frailty(id)", folds = 0), what = "fit")
  expect_equal(f1$chisq, ff@lrt$statistic, tolerance = 1e-8)
  expect_equal(f1$p, ff@lrt$p.value, tolerance = 1e-8)
  expect_match(f1$test, "half chi-square")
  f0 <- cox(Event(time, status) ~ x + z, data = d)
  f2 <- as.data.frame(term_value(f0, add = "frailty(id)", folds = 0), what = "fit")
  expect_equal(f2$chisq, ff@lrt$statistic, tolerance = 1e-6)
  expect_equal(f2$aic_diff, -f1$aic_diff, tolerance = 1e-6)
})

test_that("design features are shown by the change of the estimates, never ranked", {
  d <- .tv_data()
  fw <- cox(Event(time, status, entry = t0) ~ x + z, data = d, weights = d$w)
  tv <- term_value(fw, folds = 0)
  ch <- as.data.frame(tv, what = "changes")
  expect_equal(ch$change, c("drop x", "drop z", "drop weights", "drop entry"))
  expect_equal(ch$group, c("model", "model", "design", "design"))
  f <- as.data.frame(tv, what = "fit")
  expect_true(all(is.na(f$p[f$group == "design"]) & is.na(f$aic_diff[f$group == "design"])))
  expect_match(f$test[f$group == "design"], "not a selection criterion")
  i <- as.data.frame(tv, what = "inference")
  # without delayed entry the estimates equal those of a fit without it
  fe <- cox(Event(time, status) ~ x + z, data = d, weights = d$w)
  ie <- i[i$change == "drop entry" & i$coefficient == "x", ]
  expect_equal(ie$estimate_new, unname(coef(fe)["x"]), tolerance = 1e-8)
  expect_output(print(tv), "no criterion for keeping the feature")
  # entry and weights can be added by the name of a column
  tv2 <- term_value(cox(Event(time, status) ~ x + z, data = d), add = list(entry = "t0", weights = "w"), folds = 0)
  expect_equal(as.data.frame(tv2, what = "changes")$change, c("add entry (t0)", "add weights (w)"))
  cl <- term_value(cox(Event(time, status) ~ x + z, data = d), add = "cluster(id)", folds = 0)
  expect_equal(as.data.frame(cl, what = "changes")$group, "design")
})

test_that("the prediction block is the paired difference of compare_models(): change minus the model as fitted", {
  d <- .tv_data()
  fit <- cox(Event(time, status) ~ x + z, data = d)
  tv <- term_value(fit, folds = 3, seed = 4, times = 1.2, measures = "brier")
  p <- as.data.frame(tv, what = "prediction")
  p <- p[p$data == "cv" & p$measure == "brier", ]
  cmp <- compare_models(Event(time, status) ~ x + z, d, times = 1.2, folds = 3, seed = 4, measures = "brier",
                        models = list(full = sx_model("cox"), no_x = function(formula, data) cox(Event(time, status) ~ z, data = data)))
  dd <- as.data.frame(cmp, what = "differences")
  dd <- dd[dd$data == "cv" & dd$measure == "brier", ]
  chg <- ifelse(dd$model == "full", dd$difference, -dd$difference)               # full minus no_x = base - new
  expect_equal(p$difference[p$change == "drop x"], chg, tolerance = 1e-10)
  expect_lt(p$difference[p$change == "drop x"], 0)               # a strong covariate removed: the Brier score of the new model is higher, so base - new < 0
  expect_equal(nrow(p), 2L)
  expect_true(all(p$p_holm >= p$p - 1e-12))
})

test_that("B > 0 gives a bootstrap interval of the change of the AIC, resumable by seed", {
  d <- .tv_data(150)
  fit <- cox(Event(time, status) ~ x + z + u, data = d)
  a <- term_value(fit, folds = 0, B = 20, seed = 5); b <- term_value(fit, folds = 0, B = 20, seed = 5)
  bt <- as.data.frame(a, what = "bootstrap")
  expect_equal(bt, as.data.frame(b, what = "bootstrap"))
  expect_equal(nrow(bt), 3L); expect_true(all(bt$aic_diff_lower <= bt$aic_diff_upper))
  expect_error(as.data.frame(term_value(fit, folds = 0), what = "bootstrap"), "use B")
})

test_that("a list of models gives one block of results for each", {
  d <- .tv_data()
  tv <- term_value(list(cox = cox(Event(time, status) ~ x + z, data = d), wb = parsurv(Event(time, status) ~ x + z, data = d, baseline = "weibull")), folds = 0)
  expect_equal(tv@bases, c("cox", "wb"))
  expect_equal(table(as.data.frame(tv, what = "fit")$base)[["wb"]], 2L)
  expect_error(term_value(list(cox(Event(time, status) ~ x, data = d))), "needs a name")
})

test_that("Fine-Gray and cause-specific models are refitted too, with the tests that exist for them", {
  d <- sim_cr(250, seed = 2)
  fg1 <- term_value(fg(Event(time, status) ~ x + z, data = d), folds = 0)
  f <- as.data.frame(fg1, what = "fit")
  expect_true(all(is.na(f$p))); expect_match(f$test[1L], "pseudo-likelihood")
  cs <- term_value(csc(Event(time, status) ~ x + z, data = d), folds = 0)
  expect_equal(as.data.frame(cs, what = "fit")$df, c(2, 2))
  expect_true(any(grepl("cause", as.data.frame(cs, what = "inference")$coefficient)))
})

test_that("models that cannot be used are refused with the reason", {
  d <- .tv_data()
  expect_error(term_value(1), "give a model fitted by")
  expect_error(term_value(km(Event(time, status) ~ 1, d)), "give a model fitted by|cannot be used")
  expect_error(term_value(cox(Event(time, status) ~ x, data = d), folds = 1), "folds must be")
  expect_error(term_value(cox(Event(time, status) ~ x, data = d), B = -1), "B must be")
  expect_error(term_value(cox(Event(time, status) ~ x, data = d), measures = "threshold"), "cutoffs")
  expect_error(term_value(cox(Event(time, status) ~ x, data = d), measures = "slope"), "not a measure")
  expect_error(term_value(cox(Event(time, status) ~ 1, data = d)), "at least one covariate")
  expect_error(term_value(fg_path(Event(time, status) ~ x + z, d)), "a penalised model has no terms to remove")
  fit <- cox(Event(time, status) ~ x + z, data = d)
  for (a in list(c("u - x", "removes 'x'"), c("time", "part of the outcome"), c("nope", "not a column"), c("u + strata(g)", "element of its own"), c(".", "already"))) expect_error(term_value(fit, add = a[1L]), a[2L])
  expect_error(term_value(fit, B = 5), "at least 20"); for (k in c(0, 1.5, -1, 3)) expect_error(print(term_value(fit, folds = 0), change = k), "change: one of")
})

test_that("the data of the model: found where the formula was written, changed data are refused, a dot is written out", {
  d <- .tv_data(); g <- function() { dd <- d; cox(Event(time, status) ~ x + z, data = dd) }
  want <- as.data.frame(term_value(cox(Event(time, status) ~ x + z, data = d), folds = 0), what = "fit")
  expect_equal(as.data.frame(term_value(g(), folds = 0), what = "fit"), want)
  s <- d[c("time", "status", "x", "z")]; dot <- cox(Event(time, status) ~ ., data = s)
  expect_equal(as.data.frame(term_value(dot, folds = 0), what = "fit"), want)
  expect_equal(coef(update(dot, . ~ . - z)), coef(cox(Event(time, status) ~ x, data = d)))
  fit <- cox(Event(time, status) ~ x + z, data = s); s$x <- rev(s$x); expect_error(term_value(fit, folds = 0), "has changed since the fit")
  # weights of the call for all rows, one of which has a missing value
  m <- d; m$x[4] <- NA; a <- cox(Event(time, status) ~ x + z, data = m, weights = m$w)
  expect_equal(term_value(a, folds = 0)@n, nrow(d) - 1L)
})

test_that("the last covariate: likelihood at beta = 0, risk of the Kaplan-Meier estimate", {
  d <- .tv_data(); fit <- cox(Event(time, status) ~ x + strata(g), data = d)
  f <- as.data.frame(term_value(fit, drop = "x", folds = 0), what = "fit"); s <- coxph(Surv(time, status) ~ x + strata(g), data = d)
  expect_equal(f$chisq, 2 * diff(s$loglik), tolerance = 1e-8); expect_equal(f$npar_new, 0)
  tv <- term_value(cox(Event(time, status) ~ x, data = d), folds = 3, seed = 1, rng = "core", times = 1); b <- tv@comparison[[1L]]@table
  km1 <- summary(survfit(Surv(time, status) ~ 1, d), times = 1)$surv
  expect_equal(b$brier[b$model == "drop x"], brier_score(d$time, d$status, rep(1 - km1, nrow(d)), 1)[["brier"]], tolerance = 1e-8)
  r <- sim_cr(250, seed = 2); g <- as.data.frame(term_value(csc(Event(time, status) ~ x, data = r), folds = 3, seed = 1), what = "fit")
  k <- lapply(1:2, function(j) coxph(Surv(time, status == j) ~ x, r)); expect_equal(g$chisq, sum(vapply(k, function(m) 2 * diff(m$loglik), 1)), tolerance = 1e-7)
})

test_that("robust variance, clusters given as an expression, and rng = core", {
  d <- .tv_data(150); fit <- cox(Event(time, status) ~ x + z + cluster(id), data = d)
  expect_match(as.data.frame(term_value(fit, drop = "x", folds = 0), what = "fit")$test, "robust")
  b <- function(f) as.data.frame(term_value(cox(f, data = d), drop = "x", prediction = FALSE, B = 20, seed = 4), what = "bootstrap")
  expect_equal(b(Event(time, status) ~ x + z + cluster(factor(id))), b(Event(time, status) ~ x + z + cluster(id)))
  f <- cox(Event(time, status) ~ x + z, data = d); p <- function() as.data.frame(term_value(f, folds = 3, seed = 4, rng = "core"), what = "prediction")$difference
  set.seed(1); a <- p(); u <- runif(1); set.seed(1); expect_equal(runif(1), u); expect_equal(p(), a)
})

test_that("plot() and autoplot() draw each measure, every layer can be switched off and the texts edited", {
  d <- .tv_data(150)
  tv <- term_value(term_fit <- cox(Event(time, status) ~ x + z + u, data = d), folds = 3, seed = 1, B = 20)
  for (m in c("brier", "auc", "aic", "bic")) expect_no_error(with_null_device(plot(tv, measure = m)))
  expect_no_error(with_null_device(plot(tv, interval = FALSE, reference = FALSE, title = NULL, subtitle = NULL, caption = NULL, xlab = "x", col = "red")))
  expect_error(plot(term_value(term_fit, folds = 3, seed = 1, measures = "brier"), measure = "auc"), "was not computed")
  expect_error(plot(tv, time = 99), "is not one of the times")
  skip_if_not_installed("ggplot2")
  g <- ggplot2::autoplot(tv, measure = "aic", title = "T", caption = NULL, interval = FALSE)
  expect_s3_class(g, "ggplot"); expect_equal(g$labels$title, "T")
  expect_no_error(ggplot2::ggplot_build(ggplot2::autoplot(tv)))
})

test_that("Table 3 has the Wald p-value of every coefficient of both models and the difference base - new", {
  d <- .tv_data()
  fit <- cox(Event(time, status) ~ x + z + u, data = d)
  tv <- term_value(fit, drop = "z", folds = 0)
  i <- as.data.frame(tv, what = "inference")
  big <- coxph(Surv(time, status) ~ x + z + u, data = d); small <- coxph(Surv(time, status) ~ x + u, data = d)
  s1 <- summary(big)$coefficients; s0 <- summary(small)$coefficients
  expect_setequal(i$coefficient, c("x", "z", "u"))
  expect_equal(i$p_base[i$coefficient == "x"], s1["x", "Pr(>|z|)"], tolerance = 1e-5)
  expect_equal(i$p_new[i$coefficient == "x"], s0["x", "Pr(>|z|)"], tolerance = 1e-5)
  expect_equal(i$estimate_diff[i$coefficient == "x"], unname(coef(big)["x"] - coef(small)["x"]), tolerance = 1e-6)
  expect_true(is.na(i$estimate_new[i$coefficient == "z"]) && is.na(i$estimate_diff[i$coefficient == "z"]))   # the removed term: listed, no difference
  expect_equal(i$diff_over_se[i$coefficient == "x"], i$estimate_diff[i$coefficient == "x"] / i$se_base[i$coefficient == "x"], tolerance = 1e-10)
  expect_true(all(is.na(i$boot_p)))
  b <- as.data.frame(term_value(fit, drop = "z", folds = 0, B = 20, seed = 3), what = "inference")
  expect_true(all(is.finite(b$boot_p[b$coefficient != "z"])) && all(b$boot_lower[b$coefficient != "z"] <= b$boot_upper[b$coefficient != "z"]))
  expect_true(all(b$boot_p[b$coefficient != "z"] > 0 & b$boot_p[b$coefficient != "z"] <= 1))
})

test_that("offset(), frailty() and the design features give the tables that were agreed", {
  d <- .tv_data(); d$o <- rnorm(nrow(d), 0, 0.4)
  d$time <- 0.2 + rexp(nrow(d), exp(0.7 * d$x + 0.4 * d$z + d$o))
  fo <- term_value(cox(Event(time, status) ~ x + z + offset(o), data = d), folds = 0)
  f <- as.data.frame(fo, what = "fit"); r <- f[f$change == "drop offset(o)", ]
  expect_false(isTRUE(all.equal(r$loglik_base, r$loglik_new)))                  # the offset is really removed
  expect_true(is.na(r$p) && !is.na(r$aic_diff)); expect_match(r$test, "not nested")
  expect_equal(r$npar_base, r$npar_new)
  ff <- cox(Event(time, status) ~ x + z + frailty(id), data = d)
  i <- as.data.frame(term_value(ff, drop = "frailty(id)", folds = 0), what = "inference")
  th <- i[i$coefficient == "theta (frailty variance)", ]
  expect_equal(th$estimate_base, ff@theta); expect_true(is.na(th$estimate_new) && is.na(th$p_base))
  cx <- as.data.frame(term_value(ff, drop = "frailty(id)", folds = 0), what = "complexity")
  expect_equal(cx$ncoef_base, 2)                                                   # theta is a parameter, not a coefficient
  cl <- term_value(cox(Event(time, status) ~ x + z + cluster(id), data = d), folds = 0)
  ic <- as.data.frame(cl, what = "inference"); ic <- ic[ic$change == "drop cluster(id)", ]
  expect_equal(ic$estimate_diff, c(0, 0)); expect_true(all(ic$se_base != ic$se_new))     # same estimates, other standard errors
  fe <- as.data.frame(term_value(cox(Event(time, status, entry = t0) ~ x + z, data = d), drop = "entry", folds = 0), what = "fit")
  expect_true(is.na(fe$aic_diff) && !is.na(fe$aic_base) && !is.na(fe$aic_new))        # values shown, no difference of the likelihoods
  out <- utils::capture.output(print(term_value(cox(Event(time, status, entry = t0) ~ x + z, data = d), drop = "entry", folds = 0)))
  expect_true(any(grepl("not judged by prediction", out)))
})

test_that("every landmark model is refused with a message that names the class and the alternative", {
  set.seed(20261201); n <- 300
  u <- rnorm(n); x <- rbinom(n, 1, 0.5)
  t1 <- rexp(n, 0.15 * exp(0.5 * u + 0.3 * x)); t2 <- rexp(n, 0.08); cs <- runif(n, 1, 6); tm <- pmin(t1, t2, cs)
  d <- data.frame(id = 1:n, time = round(tm, 2), status = ifelse(tm == cs, 0L, ifelse(tm == t1, 1L, 2L)), u = u, x = x)
  lms <- c(0.5, 1, 1.5)
  fits <- list(
    LandmarkFit = landmark(Event(time, status) ~ 1, d, landmarks = c(0, 0.5)),
    LandmarkSuperFit = landmark(Event(time, status) ~ u + x, d, landmarks = lms, horizon = 2, model = "fg"),
    LandmarkSuperCSCFit = landmark(Event(time, status) ~ u + x, d, landmarks = lms, horizon = 2, model = "csc"),
    LandmarkSuperBinFit = landmark(Event(time, status) ~ u + x, d, landmarks = lms, horizon = 2, model = "binom"))
  for (k in names(fits)) {
    expect_s3_class(fits[[k]], paste0("SurvX::", k))
    expect_error(term_value(fits[[k]]), paste0("'", k, "' cannot be used: a landmark model.*compare_models"))
  }
  expect_error(term_value(list(a = csc(Event(time, status) ~ u, data = d), b = fits$LandmarkSuperFit)), "model 'b': 'LandmarkSuperFit' cannot be used")
})
