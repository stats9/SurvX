# compare_models() with sx_model() and the refit loop shared with model_scan() and assess()
skip_on_cran()   # long-running file: run with NOT_CRAN=true (tools/run_tests.R does)
library(survival)
set.seed(3); n <- 300L
d <- data.frame(x = rbinom(n, 1, .5), z = rnorm(n), id = sample(1:60, n, TRUE), grp = factor(sample(1:3, n, TRUE)))
t1 <- rexp(n, .4 * exp(.6 * d$x + .3 * d$z)); t2 <- rexp(n, .3); cc <- runif(n, 0, 4)
d$time <- pmin(t1, t2, cc); d$status <- ifelse(d$time == cc, 0, ifelse(t1 < t2, 1, 2))
fm <- Event(time, status) ~ x + z

test_that("sx_model() entries and functions give the same values, with folds stratified by status", {
  cm <- compare_models(fm, d, times = c(1, 2), folds = 3, seed = 1, rng = "core",
                       models = list(sx_model("fg"), hand = function(f, d) fg(f, d)))
  t1 <- cm@table[cm@table$model == "Fine-Gray", ]; t2 <- cm@table[cm@table$model == "hand", ]
  expect_equal(t1$brier_cv, t2$brier_cv); expect_equal(t1$auc_cv, t2$auc_cv)
  # the pooled out-of-fold risks computed by hand
  fold <- SurvX:::.sx_folds(d$status, 3L, SurvX:::.resolve_seed(1, "core"))
  expect_true(all(table(fold, d$status) > 0))
  pooled <- matrix(NA_real_, n, 2)
  for (k in 1:3) pooled[fold == k, ] <- predict(fg(fm, d[fold != k, ]), d[fold == k, ], times = c(1, 2))
  expect_equal(t1$brier_cv[1], brier_score(d$time, d$status, pooled[, 1], 1)[["brier"]], tolerance = 1e-10)
  expect_equal(t1$brier_cv[2], brier_score(d$time, d$status, pooled[, 2], 2)[["brier"]], tolerance = 1e-10)
})

test_that("every sx_model() type can be compared", {
  m <- list(sx_model("fg"), sx_model("csc"), sx_model("csc", baseline = "weibull"), sx_model("directcif", estimation = "weighted"),
            sx_model("fg_path", select = "bic"), sx_model("rforest", ntree = 30, seed = 1, rng = "core"))
  cm <- compare_models(fm, d, times = 1, folds = 2, seed = 1, rng = "core", models = m)
  expect_equal(nrow(cm@fit), length(m)); expect_true(all(cm@fit$folds_failed == 0L)); expect_true(all(is.finite(cm@table$brier_cv)))
  ev <- d; ev$status <- as.integer(d$status == 1)
  cs <- compare_models(fm, ev, times = 1, folds = 2, seed = 1, rng = "core",
                       models = list(sx_model("cox"), sx_model("parsurv"), sx_model("cure")))
  expect_true(all(is.finite(cs@table$brier_cv))); expect_equal(cs@fit$model, c("Cox", "parametric Weibull", "cure mixture Weibull"))
  expect_true(is.na(cs@fit$aic[1]) && all(is.finite(cs@fit$aic[2:3])))
})

test_that("cluster() keeps clusters whole and gives clustered standard errors", {
  f2 <- Event(time, status) ~ x + z + cluster(id)
  cm <- compare_models(f2, d, times = 1, folds = 3, seed = 1, rng = "core", models = list(sx_model("fg")), se = "conservative")
  fold <- SurvX:::.sx_cv_folds(d$status, d$id, 3L, SurvX:::.resolve_seed(1, "core"))
  expect_true(all(tapply(fold, d$id, function(v) length(unique(v))) == 1L))
  r <- predict(fg(f2, d), d, times = 1)[, 1]
  expect_equal(cm@table$brier_se[1], unname(brier_score(d$time, d$status, r, 1, se = TRUE, cluster = d$id, se_type = "conservative")["se"]), tolerance = 1e-10)
})

test_that("model_scan() takes sx_model() and passes the cause", {
  s <- model_scan(fm, d, cause = 2, depth = "quick", folds = 2, seed = 1, rng = "core", models = list(mine = sx_model("fg")))
  tb <- s@table
  expect_equal(tb$ibs_cv[tb$model == "mine"], tb$ibs_cv[tb$model == "Fine-Gray"])
})

test_that("wrong input stops with a message", {
  expect_error(sx_model("lm"), "model must be one of")
  expect_error(sx_model("fg", weights = 1), "cannot follow the folds")
  expect_error(sx_model("fg", lnk = 1), "has no argument lnk")
  expect_error(compare_models(fm, d, times = 1, models = list(function(f, d) fg(f, d))), "give a name")
  expect_error(compare_models(fm, d, times = 1, models = list(sx_model("fg"), sx_model("fg"))), "two models are named")
  expect_error(compare_models(fm, d, c(1, 2)), "times")
  expect_warning(compare_models(fm, d, times = 1, folds = 0, models = list(sx_model("fg"), sx_model("cox"))), "'Cox' is left out")
  expect_output(print(sx_model("directcif", link = "PO")), "direct gompertz PO")
})

test_that("a model is never scored for another cause, another time or as a different quantity", {
  one <- function(m, times = 1, cause = 1) compare_models(fm, d, times = times, cause = cause, folds = 2, seed = 1, rng = "core",
                                                          models = list(sx_model("fg"), other = m))
  expect_warning(one(function(f, dd) fg(f, dd, cause = 2)), "fitted for cause 2 and cannot predict cause 1")
  bin <- function(f, dd) cifreg_binom(f, dd, time = 1)
  expect_true(all(is.finite(one(bin)@table$brier_cv)))
  expect_warning(cm <- one(bin, times = 2), "at time 1 only")
  expect_true(is.na(cm@table$brier[cm@table$model == "other"]))
  expect_warning(one(bin, times = c(1, 2)), "at time 1 only")
  expect_warning(one(function(f, dd) pseudo_glm(f, dd, times = 1, type = "survival")), "does not give the risk of one cause")
  expect_warning(one(function(f, dd) landmark(f, dd, landmarks = c(.5, 1), horizon = 2, model = "fg")), "assess")
  expect_warning(one(function(f, dd) aj(f, dd)), "curves of groups|no predicted risk")
  b <- bin(fm, d)
  expect_error(predict(b, d[1:3, ], times = 2), "at time 1 only")
  expect_error(predict(b, d[1:3, ], cause = 2), "cause 1")
  expect_length(predict(b, d[1:3, ], times = 1), 3L)
  expect_error(predict(fg(fm, d), d[1:3, ], times = 1, cause = 2), "cause 1")
})

test_that("a parametric model of two baselines has a name", {
  expect_equal(attr(sx_model("csc", baseline = c("weibull", "rp")), "sx_name"),
               "parametric Weibull/Royston-Parmar spline (df 3) cause-specific")
})

test_that("every choice of measures works alone and together, in assess() and compare_models()", {
  d <- sim_cr(250, seed = 21)
  f <- fg(Event(time, status) ~ x + z, data = d)
  g <- fg(Event(time, status) ~ x, data = d)
  pdf(NULL); on.exit(dev.off())
  for (m in list("brier", "ibs", "auc", "calibration", "slope", "decision", "roc", "cindex", c("auc", "cindex", "slope"), "auto")) {
    a <- assess(list(full = f, x = g), data = d, times = c(0.5, 1), measures = m)
    expect_output(print(a))
    expect_gt(nrow(as.data.frame(a)), 0)
    expect_gt(ncol(as.data.frame(a)), 2)
    expect_error(plot(a), NA)
    uses <- any(c("brier", "ibs", "auc", "roc") %in% a@measures)
    expect_identical(any(grepl("Censoring weights", capture.output(print(a)))), uses)
  }
  # the AUC alone still names a reference and tests the difference
  u <- as.data.frame(assess(list(full = f, x = g), data = d, times = 1, measures = "auc"))
  expect_false(anyNA(u$reference))
  expect_true(all(is.finite(u$auc_diff_p[u$source != u$reference])))
  expect_error(assess(f, data = d, times = 1, measures = "ipa"), "measures = \"brier\"")
  expect_error(assess(f, data = d, times = 1, measures = "AUC"), "lower case")
  expect_error(assess(f, data = d, times = 1, measures = c("auto", "slope")), "used alone")
  # validation follows the measures
  fit <- function(dd) fg(Event(time, status) ~ x + z, data = dd)
  v <- function(m, how = "cv") as.data.frame(assess(f, data = d, times = 1, measures = m, fit = fit, validation = how, B = 20, seed = 1), what = "validation")
  expect_true(all(c("auc_validated") %in% names(v("auc"))) && !"brier_validated" %in% names(v("auc")))
  expect_true(all(c("oe_validated", "ici_validated") %in% names(v("calibration"))))
  expect_false("auc_validated" %in% names(v("brier", "bootstrap")))
  expect_true("cindex_validated" %in% names(v("cindex")))
  expect_true("oe_validated" %in% names(v("calibration", "bootstrap")))
  expect_error(v("decision"), "asks none of them")

  both <- list(fg = sx_model("fg"), csc = sx_model("csc"))
  cm <- function(m, ...) compare_models(Event(time, status) ~ x + z, d, models = both, times = c(0.5, 1), folds = 3, seed = 1, measures = m, ...)
  all <- cm("auto")
  for (m in list("brier", "ibs", "auc", "calibration", c("auc", "calibration"), "auto")) {
    a <- cm(m)
    expect_output(print(a), "Measures:")
    expect_error(plot(a), NA)
    tab <- as.data.frame(a)
    same <- if (length(a@by)) cm("auto", by = a@by) else all            # the reference of the differences follows by =
    for (nm in intersect(names(tab), names(same@table))) expect_equal(tab[[nm]], same@table[[nm]], tolerance = 1e-14)
    expect_identical("brier" %in% names(tab), any(c("brier", "auto") %in% m))
    expect_identical("auc" %in% names(tab), any(c("auc", "auto") %in% m))
    expect_identical("oe" %in% names(tab), any(c("calibration", "auto") %in% m))
    expect_identical(!is.null(a@integrated), any(c("ibs", "auto") %in% m))
  }
  expect_error(plot(cm("auc"), "brier"), "not asked for")
  expect_error(cm("cindex"), "not a proper measure")
  expect_error(cm("decision"), "use assess")
  expect_error(compare_models(Event(time, status) ~ x, d, times = 1, measures = "ibs"), "two or more times")
  # the standard errors are those of assess(); the integrated score is that of assess()
  risk <- predict(fg(Event(time, status) ~ x + z, data = d), d, times = c(0.5, 1))
  for (se in c("estimated", "conservative")) {
    a <- assess(risk_input(risk, times = c(0.5, 1)), time = d$time, status = d$status, data = d, measures = c("brier", "auc", "ibs"), se = se)
    b <- cm("auto", se = se)
    one <- b@table[b@table$model == "fg", ]
    expect_equal(one$brier_se, a@table$brier_se, tolerance = 1e-12)
    expect_equal(one$auc_se, a@table$auc_se, tolerance = 1e-12)
    expect_equal(b@integrated$ibs[1L], a@integrated$ibs, tolerance = 1e-12)
    expect_equal(b@integrated$se[1L], a@integrated$se, tolerance = 1e-12)
  }
})

test_that("fg() with frailty() keeps its cause, and a forest keeps its formula when it was given as a variable", {
  d <- sim_cr(250, seed = 22); d$site <- rep(1:25, length.out = nrow(d))
  f <- fg(Event(time, status) ~ x + z + frailty(site), data = d, cause = 1)
  expect_error(predict(f, d, times = 1, cause = 2), "fitted for cause 1")
  expect_error(assess(f, data = d, times = 1, cause = 2), "fitted for cause 1")
  fm <- Event(time, status) ~ x + z
  r <- rforest(fm, d, ntree = 20, seed = 1, rng = "core")
  expect_identical(deparse(formula(r)), deparse(fm))
  rm(fm)
  expect_output(print(assess(r, data = d, times = 1)), "Brier score")
})

test_that("every pair of models is tested, nested models have a likelihood-ratio test, and anova() refuses the others", {
  d <- sim_cr(300, seed = 23); d$ev <- as.integer(d$status == 1L)
  f <- Event(time, status) ~ x + z
  m <- list(full = sx_model("csc"), small = function(f, dd) csc(Event(time, status) ~ x, dd), fg = sx_model("fg"))
  cm <- compare_models(f, d, models = m, times = c(0.5, 1), folds = 3, seed = 1)
  p <- as.data.frame(cm, what = "differences")
  expect_identical(nrow(p), 2L * 3L * (2L * 2L + 1L))              # apparent and cv, three pairs, two measures at two times and the integrated score
  expect_true(all(p$p_holm >= p$p - 1e-15, na.rm = TRUE))
  # a pair equals the comparison of the two models alone
  two <- compare_models(f, d, models = m[c("full", "small")], times = c(0.5, 1), folds = 3, seed = 1)
  row <- p[p$data == "cv" & p$measure == "brier" & p$time == 1 & p$model %in% c("full", "small") & p$reference %in% c("full", "small"), ]
  tb <- two@table[two@table$time == 1 & two@table$model == row$model, ]
  expect_equal(row$difference, tb$brier_diff_cv, tolerance = 1e-12); expect_equal(row$p, tb$brier_diff_p_cv, tolerance = 1e-12)
  lr <- as.data.frame(cm, what = "lr")
  expect_identical(c(lr$smaller, lr$larger), c("small", "full"))
  ref <- anova(csc(Event(time, status) ~ x, d), csc(f, d))
  expect_equal(lr$chisq, ref$Chisq[2L], tolerance = 1e-10)
  expect_output(print(cm), "Nested models")
  a <- assess(list(a = fg(f, d), b = fg(Event(time, status) ~ x, d)), data = d, times = 1)
  q <- as.data.frame(a, what = "differences")
  expect_identical(sort(q$measure), c("auc", "brier"))
  expect_output(print(a), "AUC diff")
  expect_error(as.data.frame(assess(fg(f, d), data = d, times = 1), what = "differences"), "two or more")
  g <- Event(time, ev) ~ x
  expect_error(anova(parsurv(g, d, baseline = "exponential"), parsurv(g, d, baseline = "lognormal")), "not nested")
  expect_error(anova(cox(Event(time, ev) ~ x, d), cox(Event(time, ev) ~ x + z + strata(z > 0), d)), "differ in strata")
  expect_s3_class(anova(parsurv(g, d, baseline = "exponential"), parsurv(g, d, baseline = "weibull")), "anova")
})

test_that("by = chooses the best model; the differences are taken from it", {
  d <- sim_cr(300, seed = 24)
  m <- list(full = sx_model("fg"), x = function(f, dd) fg(Event(time, status) ~ x, dd), z = function(f, dd) fg(Event(time, status) ~ z, dd))
  run <- function(...) compare_models(Event(time, status) ~ x + z, d, models = m, times = c(0.5, 1), folds = 3, seed = 1, ...)
  base <- run()
  for (by in c("brier", "auc", "ibs")) {
    cm <- run(by = by)
    expect_identical(cm@by, by)
    expect_output(print(cm), switch(by, brier = "lowest Brier", auc = "highest AUC", ibs = "lowest integrated"))
    tb <- cm@table
    for (suffix in c("", "_cv")) for (t in c(0.5, 1)) {
      s <- tb[tb$time == t, ]
      v <- s[[paste0(if (by == "ibs") "brier" else by, suffix)]]
      best <- if (by == "ibs") cm@integrated$model[which.min(cm@integrated[[paste0("ibs", suffix)]])] else s$model[if (by == "auc") which.max(v) else which.min(v)]
      expect_identical(unique(s[[paste0("reference", suffix)]]), best)
      k <- which(s$model == best)
      for (mm in c("brier", "auc")) {
        value <- s[[paste0(mm, suffix)]]
        expect_equal(s[[paste0(mm, "_diff", suffix)]], value - value[k], tolerance = 1e-12)
      }
      expect_true(all(is.finite(s[[paste0("brier_diff_p", suffix)]][-k])) && is.na(s[[paste0("brier_diff_p", suffix)]][k]))
    }
    for (nm in c("brier", "auc", "brier_se", "oe")) expect_identical(tb[[nm]], base@table[[nm]])
  }
  expect_identical(base@table, run(by = "brier")@table)
  expect_identical(run(measures = "auc")@by, "auc")
  expect_error(run(by = "oe"), "by must be one of")
  expect_error(run(measures = "auc", by = "brier"), "not computed")
  src <- list(a = fg(Event(time, status) ~ x + z, d), b = fg(Event(time, status) ~ x, d), c = fg(Event(time, status) ~ z, d))
  a <- assess(src, data = d, times = 1, by = "auc")
  tb <- a@table
  expect_equal(tb$auc_diff, tb$auc - max(tb$auc), tolerance = 1e-12)
  expect_identical(unique(tb$reference), tb$source[which.max(tb$auc)])
  expect_output(print(a), "highest AUC")
  expect_error(assess(src, data = d, times = 1, by = "ibs"), "two or more times")
})

test_that("BIC of a partial likelihood penalises with the events; the empty fit block is not printed", {
  d <- sim_cr(300, seed = 25)
  d$dead <- as.integer(d$status > 0); d$g <- rep(1:20, length.out = nrow(d))
  events <- function(f) attr(logLik(f), "nobs")
  cx <- cox(Event(time, dead) ~ x + z, d)
  expect_equal(BIC(cx), BIC(survival::coxph(survival::Surv(time, dead) ~ x + z, d)), tolerance = 1e-8)
  expect_equal(events(cx), sum(d$dead))
  expect_equal(events(fg(Event(time, status) ~ x + z, d)), sum(d$status == 1))
  expect_equal(events(csc(Event(time, status) ~ x + z, d)), sum(d$dead))
  expect_equal(events(cox(Event(time, dead) ~ x + frailty(g), d)), sum(d$dead))
  par <- csc(Event(time, status) ~ x + z, d, baseline = "weibull")
  expect_equal(events(par), nrow(d))
  expect_equal(events(directcif(Event(time, status) ~ x + z, d)), nrow(d))
  for (f in list(cx, fg(Event(time, status) ~ x + z, d))) expect_equal(nobs(f), nrow(d))
  cox_only <- compare_models(Event(time, status) ~ x + z, d, models = list(a = sx_model("fg"), b = sx_model("csc")), times = 1, folds = 0)
  expect_false(any(grepl("Fit to the full data|AIC is shown", capture.output(print(cox_only)))))
  full <- compare_models(Event(time, status) ~ x + z, d, models = list(a = sx_model("fg"), b = sx_model("directcif")), times = 1, folds = 0)
  expect_output(print(full), "Fit to the full data")
  expect_output(print(full), "AIC is shown")
})


test_that("compare_models(measures = 'd'): D and R2_D of the risk at each time, apparent and cross-validated", {
  set.seed(4); n <- 300
  d <- data.frame(x1 = rnorm(n), x2 = rnorm(n))
  t0 <- rexp(n, 0.2 * exp(0.8 * d$x1)); cens <- runif(n, 0, 8)
  d$time <- pmin(t0, cens); d$status <- as.integer(t0 <= cens)
  cm <- compare_models(Event(time, status) ~ x1 + x2, d, models = list(cox = sx_model("cox"), small = function(formula, data) cox(Event(time, status) ~ x1, data)),
                       times = c(2, 4), folds = 3, seed = 1, rng = "core", measures = c("brier", "d"))
  tb <- as.data.frame(cm)
  expect_true(all(c("d", "d_lower", "d_upper", "r2_d", "d_cv", "r2_d_cv") %in% names(tb)))
  expect_equal(nrow(tb), 4L)
  # the apparent D of a Cox model equals that of assess() for its risk at the time (the rank of the risk is that of the linear predictor)
  f <- cox(Event(time, status) ~ x1 + x2, d)
  a <- as.data.frame(assess(f, times = 2, measures = "d"), what = "d")
  expect_equal(tb$d[tb$model == "cox" & tb$time == 2], a$D, tolerance = 1e-6)
  expect_true(all(tb$r2_d >= 0 & tb$r2_d < 1, na.rm = TRUE))
  expect_output(print(cm), "R2_D")
  expect_false("d" %in% names(as.data.frame(compare_models(Event(time, status) ~ x1, d, times = 2, folds = 0))))
  dd <- d; dd$status <- ifelse(dd$status == 1L, sample(1:2, n, TRUE), 0L)
  expect_error(compare_models(Event(time, status) ~ x1, dd, times = 2, folds = 0, measures = "d"), "one type of event")
})
