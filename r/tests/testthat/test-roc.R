# roc_curve(): estimators, control definitions, binary outcomes, cut-offs, combinations with the model classes.
skip_on_cran()   # long-running file: run with NOT_CRAN=true (tools/run_tests.R does)
skip_if_not_installed("survival")

roc_data <- function(n = 200, seed = 3) {
  set.seed(seed)
  x <- rnorm(n); z <- rnorm(n)
  t1 <- rexp(n, exp(x)); t2 <- rexp(n, 0.5); cc <- rexp(n, 0.4)
  time <- pmin(t1, t2, cc)
  data.frame(x = x, z = z, time = time, status = ifelse(time == cc, 0L, ifelse(time == t1, 1L, 2L)), ev = as.integer(time == t1))
}

test_that("without censoring the weighting estimator is the empirical curve of the binary outcome", {
  set.seed(1)
  x <- round(rnorm(80), 1); time <- rexp(80, exp(x)); status <- rep(1L, 80)
  r <- roc_curve(x, time = time, status = status, times = 0.6, check_censoring = FALSE)
  b <- roc_curve(x, outcome = as.integer(time <= 0.6))
  for (v in c("threshold", "sensitivity", "specificity", "ppv", "npv")) expect_equal(r@curves[[v]], b@curves[[v]], tolerance = 1e-12)
  expect_equal(r@auc$auc, b@auc$auc, tolerance = 1e-12)
  y <- time <= 0.6
  expect_equal(b@auc$auc, mean(outer(x[y], x[!y], ">") + 0.5 * outer(x[y], x[!y], "==")), tolerance = 1e-12)
  k <- which.min(abs(b@curves$threshold - 0))
  pos <- x >= b@curves$threshold[k]
  expect_equal(c(b@curves$sensitivity[k], b@curves$specificity[k], b@curves$ppv[k], b@curves$npv[k]),
               c(mean(pos[y]), mean(!pos[!y]), mean(y[pos]), mean(!y[!pos])), tolerance = 1e-12)
})

test_that("Kaplan-Meier and nearest neighbour estimators follow Heagerty et al. (2000)", {
  d <- roc_data(90, 8)
  km_at <- function(time, ev, t) { S <- 1; for (s in sort(unique(time[ev == 1 & time <= t]))) S <- S * (1 - sum(time == s & ev == 1) / sum(time >= s)); S }
  x <- round(d$x, 1); t <- 0.5
  r <- roc_curve(x, time = d$time, status = d$ev, times = t, estimator = "km")
  S <- km_at(d$time, d$ev, t)
  cuts <- sort(unique(x), decreasing = TRUE)
  Sp <- vapply(cuts, function(c) km_at(d$time[x >= c], d$ev[x >= c], t), 0)
  p <- vapply(cuts, function(c) mean(x >= c), 0)
  expect_equal(r@curves$sensitivity[-1], (1 - Sp) * p / (1 - S), tolerance = 1e-12)
  expect_equal(r@curves$ppv[-1], 1 - Sp, tolerance = 1e-12)
  expect_true(all(is.na(r@auc$se)))
  Fx <- ecdf(x)(x)
  Sx <- vapply(seq_along(x), function(i) { nb <- abs(Fx - Fx[i]) < 0.1 - 1e-12; km_at(d$time[nb], d$ev[nb], t) }, 0)
  n <- roc_curve(x, time = d$time, status = d$ev, times = t, estimator = "nne", span = 0.1)
  St <- mean(Sx)
  Sc <- vapply(cuts, function(c) sum(Sx[x >= c]) / length(x), 0)
  expect_equal(n@curves$sensitivity[-1], (p - Sc) / (1 - St), tolerance = 1e-12)
  expect_equal(n@curves$specificity[-1], 1 - Sc / St, tolerance = 1e-12)
  expect_false(is.unsorted(n@curves$sensitivity))
})

test_that("weights equal repeated rows; assess() and roc_curve() give the same curve and standard error", {
  d <- roc_data()
  w <- rep(c(1, 2, 3), length.out = nrow(d)); dd <- d[rep(seq_len(nrow(d)), w), ]
  for (ctl in c("all", "event_free")) {
    a <- roc_curve("x", time = "time", status = "status", data = d, times = c(0.3, 0.8), controls = ctl, weights = w, check_censoring = FALSE)
    b <- roc_curve("x", time = "time", status = "status", data = dd, times = c(0.3, 0.8), controls = ctl, check_censoring = FALSE)
    expect_equal(a@auc$auc, b@auc$auc, tolerance = 1e-12)
    expect_equal(a@curves$sensitivity, b@curves$sensitivity, tolerance = 1e-12)
  }
  fit <- fg(Event(time, status) ~ x + z, data = d, cause = 1)
  a <- assess(fit, data = d, times = 0.8, measures = c("auc", "roc"))
  r <- roc_curve(fit, data = d, times = 0.8)
  expect_equal(a@roc[[1]]$sensitivity, r@curves$sensitivity)
  expect_equal(a@table$auc, r@auc$auc, tolerance = 1e-12)
  expect_equal(a@table$auc_se, r@auc$se, tolerance = 1e-12)
})

test_that("comparisons, cut-offs, intervals and the table forms", {
  d <- roc_data()
  r <- roc_curve(list(x = d$x, z = d$z), time = d$time, status = d$status, times = 0.5, cutoff = c("youden", "sens", "spec", "accuracy"), target = 0.8)
  expect_equal(r@compare$diff, r@auc$auc[1] - r@auc$auc[2], tolerance = 1e-12)
  k <- r@cutoffs[r@cutoffs$source == "x", ]
  cv <- r@curves[r@curves$source == "x", ]
  expect_equal(k$sensitivity[k$criterion == "youden"] + k$specificity[k$criterion == "youden"], max(cv$sensitivity + cv$specificity))
  expect_gte(k$sensitivity[k$criterion == "sens"], 0.8)
  expect_gte(k$specificity[k$criterion == "spec"], 0.8)
  expect_equal(dim(confint(r)), c(2L, 2L))
  expect_error(confint(r, level = 0.9), "computed at level")
  for (w in c("auc", "curves", "compare", "cutoffs")) expect_s3_class(as.data.frame(r, what = w), "data.frame")
  expect_output(print(r), "Paired differences")
  with_null_device({ plot(r); plot(r, what = "auc", title = "a", subtitle = NULL, xlab = "b", ylab = "c") })
  if (requireNamespace("ggplot2", quietly = TRUE))
    for (w in c("curve", "auc")) expect_no_error(ggplot2::ggplot_build(ggplot2::autoplot(r, what = w)))
  b <- roc_curve(d$x, outcome = factor(d$ev, labels = c("no", "yes")), weights = rep(2, nrow(d)), cluster = rep(1:40, length.out = nrow(d)))
  with_null_device(plot(b))
  expect_error(plot(b, what = "auc"), "no time")
  expect_output(print(b), "binary outcome")
  expect_no_error(utils::capture.output(sx_references(r), sx_references(b)))
})

test_that("models of every class are accepted or refused with a message (rule 13)", {
  d <- roc_data(250, 11)
  d$g <- factor(rep(c("a", "b"), length.out = nrow(d)))
  fits <- list(cox = cox(Event(time, ev) ~ x + z, data = d), csc = csc(Event(time, status) ~ x + z, data = d),
               fg = fg(Event(time, status) ~ x + z, data = d, cause = 1), directcif = directcif(Event(time, status) ~ x + z, data = d, cause = 1),
               parsurv = parsurv(Event(time, ev) ~ x + z, data = d, baseline = "weibull"), cure = cure(Event(time, ev) ~ x, data = d),
               frailty = cox(Event(time, ev) ~ x + frailty(g), data = d))
  for (nm in names(fits)) {
    r <- suppressWarnings(roc_curve(fits[[nm]], data = d, times = 0.5))
    expect_true(is.finite(r@auc$auc), info = nm)
  }
  expect_error(roc_curve(km(Event(time, ev) ~ 1, data = d), data = d, times = 0.5), "predicts no risk")
  r <- roc_curve(d$x, time = d$time, status = d$status, times = 0.5)
  expect_error(roc_curve(r, data = d, times = 0.5), "already made")
  expect_error(assess(r, time = d$time, status = d$status, times = 0.5), "already made")
  for (g in list(stats::coef, stats::vcov, stats::logLik, stats::nobs, stats::formula, stats::predict, stats::residuals))
    expect_error(g(r), "result of roc_curve")
  expect_error(report(r), "report")
})

test_that("arguments that have no meaning stop with the reason", {
  d <- roc_data()
  expect_error(roc_curve(d$x, outcome = d$ev, times = 1), "no follow-up time")
  expect_error(roc_curve(d$x, time = d$time, status = d$status, estimator = "km"), "competing")
  expect_error(roc_curve(d$x, time = d$time, status = d$ev, estimator = "nne"), "span")
  expect_error(roc_curve(d$x, time = d$time, status = d$ev, span = 0.1), "span is used only")
  expect_error(roc_curve(d$x, time = d$time, status = d$ev, estimator = "km", censoring = ~ x), "censoring")
  expect_error(roc_curve(d$x, time = d$time, status = d$ev, cutoff = "sens"), "target")
  expect_error(roc_curve(d$x, time = d$time, status = d$ev, cutoff = "nearest"), "cutoff")
  expect_error(roc_curve(d$x, outcome = d$time), "binary")
  expect_error(roc_curve(c(d$x[-1], NA), time = d$time, status = d$ev, times = 1), "missing")
  expect_warning(roc_curve(d$x, time = d$time, status = d$ev, times = c(0.5, max(d$time) * 2)), "UNRELIABLE")
  expect_error(suppressWarnings(roc_curve(d$x, time = d$time, status = d$ev, times = max(d$time) * 2)), "no curve can be computed")
})

# incident cases, dynamic controls (Heagerty and Zheng 2005; Saha and Heagerty 2010), written out for one time
id_curve <- function(x, entry, time, status, g, t, w = rep(1, length(x))) {
  R <- entry < t & time >= t & w > 0
  ctrl <- R & !(time == t & status > 0)
  cuts <- sort(unique(x[R]), decreasing = TRUE)
  e <- w * exp(g * x)
  list(tp = vapply(cuts, function(c) sum(e[R & x >= c]) / sum(e[R]), 0), fp = vapply(cuts, function(c) sum(w[ctrl & x >= c]) / sum(w[ctrl]), 0))
}
area <- function(tp, fp) sum(diff(c(0, fp)) * (c(0, tp[-length(tp)]) + tp) / 2)

test_that("incident cases with the Cox coefficient: risk-set formulas, weights, delayed entry, competing risks", {
  d <- roc_data(160, 5)
  d$entry <- ifelse(seq_len(160) %% 3 == 0, d$time * 0.3, 0)
  w <- rep(c(1, 2), 80)
  for (status in list(d$ev, d$status)) {
    r <- roc_curve(d$x, time = d$time, status = status, definition = "incident", entry = d$entry, weights = w, times = c(0.3, 0.9))
    g <- unname(survival::coxph(survival::Surv(d$entry, d$time, status == 1) ~ d$x, weights = w)$coefficients)
    for (j in 1:2) {
      o <- id_curve(d$x, d$entry, d$time, status, g, c(0.3, 0.9)[j], w)
      cv <- r@curves[r@curves$time == c(0.3, 0.9)[j], ]
      expect_equal(cv$sensitivity[-1], o$tp, tolerance = 1e-8)
      expect_equal(1 - cv$specificity[-1], o$fp, tolerance = 1e-12)
      expect_equal(r@auc$auc[j], area(o$tp, o$fp), tolerance = 1e-8)
    }
    expect_true(all(is.na(r@auc$se)))
    expect_equal(is.null(r@concordance), any(status == 2))
  }
  # a case weight of 2 is the subject repeated (the Cox fit included)
  dd <- d[rep(seq_len(160), w), ]
  a <- roc_curve(d$x, time = d$time, status = d$ev, definition = "incident", weights = w, times = 0.5)
  b <- roc_curve(dd$x, time = dd$time, status = dd$ev, definition = "incident", times = 0.5)
  expect_equal(a@curves$sensitivity, b@curves$sensitivity, tolerance = 1e-3)   # Efron ties among the copies
  expect_equal(a@curves$specificity, b@curves$specificity, tolerance = 1e-12)
})

test_that("smoothed coefficients: a full window of the residual smoother and the constant marker", {
  d <- roc_data(150, 21)
  for (est in c("schoenfeld", "local")) {
    r <- roc_curve(d$x, time = d$time, status = d$ev, definition = "incident", estimator = est, span = 0.8)
    expect_true(all(is.finite(r@auc$auc) & r@auc$auc > 0.5), info = est)
    expect_gt(stats::sd(r@auct$coef), 0)
    expect_true(is.finite(r@concordance$concordance))
  }
  k <- roc_curve(rep(1, 150), time = d$time, status = d$ev, definition = "incident")
  expect_equal(k@auc$auc, rep(0.5, 3))
})

test_that("incident definition: models, combinations and messages (rule 13)", {
  d <- roc_data(250, 11)
  fit <- cox(Event(time, ev) ~ x + z, data = d)
  lp <- predict(fit, newdata = d, type = "lp")
  a <- roc_curve(fit, data = d, definition = "incident", times = 0.5)
  b <- roc_curve(unname(lp), time = d$time, status = d$ev, definition = "incident", times = 0.5)
  expect_equal(a@auc$auc, b@auc$auc, tolerance = 1e-12)
  for (f in list(fg(Event(time, status) ~ x + z, data = d, cause = 1), csc(Event(time, status) ~ x + z, data = d)))
    expect_true(is.finite(roc_curve(f, data = d, definition = "incident", times = 0.5)@auc$auc))
  # delayed entry of the model is used
  d$entry <- d$time * 0.2
  fe <- cox(Event(time, ev, entry = entry) ~ x + z, data = d)
  expect_match(paste(roc_curve(fe, data = d, definition = "incident", times = 0.5)@notes, collapse = " "), "delayed entry")
  expect_error(roc_curve(parsurv(Event(time, ev) ~ x, data = d, baseline = "weibull"), data = d, definition = "incident"), "linear predictor")
  expect_error(roc_curve(risk_input(matrix(runif(250), 250), times = 1), time = d$time, status = d$ev, definition = "incident"), "one value of the marker")
  bad <- function(...) roc_curve(d$x, time = d$time, status = d$ev, definition = "incident", ...)
  expect_error(bad(censoring = ~ x), "censoring")
  expect_error(bad(cluster = rep(1:5, 50)), "cluster")
  expect_error(bad(cutoff = "accuracy"), "proportion of cases")
  expect_error(bad(span = 0.3), "span is used only")
  expect_error(bad(estimator = "local"), "needs span")
  expect_error(bad(estimator = "ipcw"), "estimator must be one of")
  expect_error(bad(entry = d$time), "entry")
  expect_error(roc_curve(d$x, time = d$time, status = d$ev, entry = d$entry), "incident")
  expect_error(roc_curve(d$x, outcome = d$ev, definition = "incident"), "definition")
  r <- roc_curve(list(x = d$x, z = d$z), time = d$time, status = d$ev, definition = "incident", cutoff = c("youden", "sens"), target = 0.8)
  expect_equal(r@compare$diff, r@auc$auc[r@auc$source == "x"] - r@auc$auc[r@auc$source == "z"], tolerance = 1e-12)
  expect_true(all(is.na(r@compare$se)))
  for (w in c("auc", "curves", "compare", "cutoffs", "auct", "concordance")) expect_s3_class(as.data.frame(r, what = w), "data.frame")
  expect_output(print(r), "Concordance index")
  with_null_device({ plot(r); plot(r, what = "auc") })
  if (requireNamespace("ggplot2", quietly = TRUE))
    for (w in c("curve", "auc")) expect_no_error(ggplot2::ggplot_build(ggplot2::autoplot(r, what = w)))
  expect_no_error(utils::capture.output(sx_references(r)))
  expect_error(as.data.frame(roc_curve(d$x, outcome = d$ev), what = "auct"), "incident")
})

# incident cases and static controls (Cai et al. 2003): with rho = 0 the estimator of the sensitivity is a binary
# regression with one intercept per threshold on the cases, weighted by the share of the subjects at the threshold,
# which stats::glm fits on the stacked data; the false positive rates are the proportions among the controls
static_data <- function(n = 120, seed = 3) {
  set.seed(seed)
  x <- round(rnorm(n), 2); t0 <- exp(-0.8 * x + 0.6 * rnorm(n)); cc <- runif(n, 0, 6)
  data.frame(x = x, time = pmin(t0, cc), status = as.integer(t0 <= cc), w = sample(1:3, n, TRUE))
}

static_glm <- function(d, link, w, tau) {
  case <- d$status == 1 & d$time <= tau
  thr <- sort(unique(d$x), decreasing = TRUE)
  v <- vapply(thr, function(y) sum(w[d$x == y]) / sum(w), 0)
  k <- which(vapply(thr, function(y) any(d$x[case] >= y) && any(d$x[case] < y), TRUE))
  s <- do.call(rbind, lapply(k, function(j) data.frame(y = as.integer(d$x[case] >= thr[j]), j = j, z = log(d$time[case]), w = v[j] * w[case])))
  fit <- suppressWarnings(stats::glm(y ~ 0 + factor(j) + z, data = s, weights = w, family = stats::binomial(link), control = list(epsilon = 1e-14, maxit = 100)))
  list(alpha = unname(coef(fit)["z"]), h = unname(coef(fit)[paste0("factor(j)", k)]), at = k, thr = thr,
       fpr = vapply(thr, function(y) sum(w[d$time > tau & d$x >= y]) / sum(w[d$time > tau]), 0))
}

test_that("definition = \"static\" with rho = 0 is the binary regression of the cases and the proportions of the controls", {
  d <- static_data()
  for (link in c("probit", "logit")) for (weighted in c(FALSE, TRUE)) {
    w <- if (weighted) d$w else rep(1, nrow(d))
    r <- roc_curve(d$x, time = d$time, status = d$status, definition = "static", tau = 2, times = c(0.5, 1.5),
                   link = link, rho = 0, trim = 0, weights = if (weighted) w)
    g <- static_glm(d, link, w, 2)
    expect_equal(as.data.frame(r, what = "coefficients")$estimate, g$alpha, tolerance = 1e-6)
    expect_equal(as.data.frame(r, what = "baseline")$h[g$at], g$h, tolerance = 1e-6)
    inv <- stats::binomial(link)$linkinv
    for (t in c(0.5, 1.5)) {
      cv <- as.data.frame(r, what = "curves")
      cv <- cv[cv$time == t, ]
      expect_equal(cv$threshold, c(Inf, g$thr))
      expect_equal(cv$sensitivity[g$at + 1L], inv(g$h + g$alpha * log(t)), tolerance = 1e-6)
      expect_equal(1 - cv$specificity, c(0, g$fpr), tolerance = 1e-10)
      fp <- 1 - cv$specificity; tp <- cv$sensitivity
      expect_equal(r@auc$auc[r@auc$time == t], sum(diff(fp) * (head(tp, -1L) + tail(tp, -1L)) / 2), tolerance = 1e-10)
    }
  }
})

test_that("definition = \"static\" with rho > 0 solves the estimating equations with the censored subjects", {
  d <- static_data(100, 5)
  tau <- 2; rho <- 1; n <- nrow(d)
  cens <- d$status == 0 & d$time <= tau; case <- d$status == 1 & d$time <= tau; ctrl <- d$time > tau
  km <- survival::survfit(survival::Surv(time, status) ~ 1, data = d, timefix = FALSE)
  ev <- sort(unique(d$time[case]))
  S <- c(1, vapply(ev, function(u) min(km$surv[km$time <= u]), 0)); dF <- -diff(S); Stau <- S[length(S)]
  r0 <- roc_curve(d$x, time = d$time, status = d$status, definition = "static", tau = tau, times = 1, rho = 0, trim = 0)
  r1 <- roc_curve(d$x, time = d$time, status = d$status, definition = "static", tau = tau, times = 1, rho = rho, trim = 0)
  a0 <- as.data.frame(r0, what = "coefficients")$estimate; a1 <- as.data.frame(r1, what = "coefficients")$estimate
  h0 <- as.data.frame(r0, what = "baseline")$h; h1 <- as.data.frame(r1, what = "baseline")$h
  thr <- sort(unique(d$x), decreasing = TRUE)
  f0 <- 1 - as.data.frame(r0, what = "curves")$specificity[-1L]; f1 <- 1 - as.data.frame(r1, what = "curves")$specificity[-1L]
  l <- log(ev)
  p_cens <- function(a, h, f) vapply(which(cens), function(i) {
    after <- ev > d$time[i]
    (sum(pnorm(h + a * l[after]) * dF[after]) + Stau * f) / S[1L + sum(!after)]
  }, 0)
  total <- 0
  for (j in seq_along(thr)) {
    y <- as.integer(d$x >= thr[j])
    free <- any(y[case] == 1) && any(y[case] == 0)
    if (!free) next
    # weights at the solution with rho = 0
    g0 <- pnorm(h0[j] + a0 * log(d$time[case])); a_case <- dnorm(h0[j] + a0 * log(d$time[case])) / (g0 * (1 - g0))
    pw <- p_cens(a0, h0[j], f0[j])
    dh <- vapply(which(cens), function(i) { after <- ev > d$time[i]; sum(dnorm(h0[j] + a0 * l[after]) * dF[after]) / S[1L + sum(!after)] }, 0)
    da <- vapply(which(cens), function(i) { after <- ev > d$time[i]; sum(dnorm(h0[j] + a0 * l[after]) * l[after] * dF[after]) / S[1L + sum(!after)] }, 0)
    df <- vapply(which(cens), function(i) Stau / S[1L + sum(ev <= d$time[i])], 0)
    res_case <- y[case] - pnorm(h1[j] + a1 * log(d$time[case]))
    res_cens <- y[cens] - p_cens(a1, h1[j], f1[j])
    var <- pw * (1 - pw)
    keep <- var > 0
    a_c <- function(v) ifelse(keep, v / ifelse(keep, var, 1), 0)
    expect_lt(abs(sum(a_case * res_case) + sum(rho * a_c(dh) * res_cens)), 1e-6)
    if (f0[j] > 0 && f0[j] < 1)
      expect_lt(abs(sum((y[ctrl] - f1[j]) / (f0[j] * (1 - f0[j]))) + sum(rho * a_c(df) * res_cens)), 1e-6)
    total <- total + mean(d$x == thr[j]) * (sum(a_case * log(d$time[case]) * res_case) + sum(rho * a_c(da) * res_cens))
  }
  expect_lt(abs(total), 1e-6)
  expect_gt(max(abs(a1 - a0), abs(f1 - f0)), 1e-4)
})

test_that("definition = \"static\" combines with models and stops with a message for what it cannot do", {
  d <- static_data()
  fit <- cox(Event(time, status) ~ x, data = d)
  r <- roc_curve(list(model = fit, marker = -d$x), data = d, definition = "static", tau = 2, times = 1)
  a <- roc_curve(d$x * unname(coef(fit)), time = d$time, status = d$status, definition = "static", tau = 2, times = 1)
  expect_equal(r@auc$auc[r@auc$source == "model"], a@auc$auc, tolerance = 1e-8)
  expect_true(all(is.na(r@compare$p)))
  expect_output(print(r), "static controls")
  expect_error(confint(r, level = 0.9), "level")
  expect_error(coef(r), "not defined")
  expect_error(as.data.frame(r, what = "concordance"), "incident")
  expect_error(as.data.frame(a <- roc_curve(d$x, time = d$time, status = d$status, times = 1), what = "coefficients"), "static")
  one <- roc_curve(rep(1, nrow(d)), time = d$time, status = d$status, definition = "static", tau = 2, times = 1)
  expect_equal(one@auc$auc, 0.5)
  run <- function(...) roc_curve(d$x, time = d$time, status = d$status, definition = "static", ...)
  expect_error(run(), "needs tau")
  expect_error(run(tau = 100), "no control")
  expect_error(run(tau = 1e-6), "no case")
  expect_error(run(tau = 2, times = 3), "not larger than tau")
  expect_error(run(tau = 2, se = "conservative"), "cannot be given")
  expect_error(run(tau = 2, cluster = seq_len(nrow(d))), "cannot be given")
  expect_error(run(tau = 2, entry = rep(0, nrow(d))), "entry is used only")
  expect_error(run(tau = 2, degree = 4), "degree")
  expect_error(run(tau = 2, rho = -1), "rho")
  expect_error(run(tau = 2, trim = 0.5), "trim")
  expect_error(run(tau = 2, cutoff = "accuracy"), "accuracy")
  expect_error(run(tau = 2, estimator = "ipcw"), "estimator must be")
  expect_error(run(tau = 2, cause = 2), "one event type")
  expect_error(roc_curve(d$x, time = d$time, status = 2 * d$status, definition = "static", tau = 2), "competing")
  expect_error(roc_curve(d$x, time = d$time, status = d$status, times = 1, link = "logit"), "only with definition")
  expect_error(roc_curve(d$x, outcome = d$status, definition = "static"), "no meaning")
})


test_that("criteria topleft and cost are those of their formulas", {
  d <- roc_data()
  r <- roc_curve(d$x, time = d$time, status = d$ev, times = 0.5, cutoff = c("topleft", "cost", "accuracy"), cost = 3)
  k <- r@curves
  i <- which.min((1 - k$sensitivity)^2 + (1 - k$specificity)^2)
  p <- k$ppv[nrow(k)]
  j <- which.min(3 * p * (1 - k$sensitivity) + (1 - p) * (1 - k$specificity))
  expect_equal(r@cutoffs$threshold[1:2], k$threshold[c(i, j)])
  one <- roc_curve(d$x, time = d$time, status = d$ev, times = 0.5, cutoff = c("cost", "accuracy"))
  expect_equal(one@cutoffs$threshold[1], one@cutoffs$threshold[2])
  expect_error(roc_curve(d$x, time = d$time, status = d$ev, cost = 2), "cost is used only")
  expect_error(roc_curve(d$x, time = d$time, status = d$ev, cutoff = "cost", cost = 0), "positive")
  expect_error(roc_curve(d$x, time = d$time, status = d$ev, definition = "incident", cutoff = "cost"), "proportion of cases")
})

test_that("bootstrap intervals, cut-off intervals and pointwise band equal a resampling written out", {
  d <- roc_data(120, 11)
  B <- 100
  r <- roc_curve(list(x = d$x, z = d$z), time = d$time, status = d$status, times = 0.6, interval = "bootstrap", band = "pointwise", B = B, seed = 4)
  set.seed(4)
  draws <- lapply(seq_len(B), function(b) sample.int(120, 120, replace = TRUE))
  one <- lapply(draws, function(i) roc_curve(list(x = d$x[i], z = d$z[i]), time = d$time[i], status = d$status[i], times = 0.6, check_censoring = FALSE))
  auc <- vapply(one, function(o) o@auc$auc, numeric(2))
  lim <- function(v) unname(quantile(v, c(0.025, 0.975)))
  expect_equal(r@auc$se, apply(auc, 1, sd), tolerance = 1e-12)
  expect_equal(cbind(r@auc$lower, r@auc$upper), t(apply(auc, 1, lim)), tolerance = 1e-12)
  diff <- auc[1, ] - auc[2, ]
  expect_equal(c(r@compare$lower, r@compare$upper), lim(diff), tolerance = 1e-12)
  expect_equal(r@compare$p, 2 * pnorm(-abs(r@compare$diff / sd(diff))), tolerance = 1e-12)
  thr <- vapply(one, function(o) o@cutoffs$threshold[1], 0)
  expect_equal(c(r@cutoffs$threshold_lower[1], r@cutoffs$threshold_upper[1]), lim(thr), tolerance = 1e-12)
  at <- vapply(one, function(o) { k <- o@curves[o@curves$source == "x", ]; max(k$sensitivity[k$specificity >= 1 - 0.3]) }, 0)
  band <- r@band[r@band$source == "x", ]
  expect_equal(c(band$lower[31], band$upper[31]), lim(at), tolerance = 1e-12)
  none <- roc_curve(d$x, time = d$time, status = d$status, times = 0.6, interval = "none")
  expect_true(is.na(none@auc$se))
  expect_error(roc_curve(d$x, time = d$time, status = d$ev, B = 200), "B, seed and rng")
  expect_error(roc_curve(d$x, time = d$time, status = d$ev, interval = "bootstrap", B = 10), "B must be")
  expect_error(roc_curve(d$x, time = d$time, status = d$ev, estimator = "km", interval = "if"), "bootstrap")
})

test_that("bootstrap works with every definition, clusters, weights and censoring models", {
  d <- roc_data(120, 12)
  d$w <- rep(c(1, 2), 60); d$id <- rep(1:40, 3)
  run <- function(...) suppressWarnings(roc_curve("x", time = "time", status = "ev", data = d, times = 0.6, interval = "bootstrap", B = 100, seed = 2, ...))
  for (r in list(run(definition = "incident"), run(definition = "incident", estimator = "schoenfeld", span = 0.6),
                 run(definition = "static", tau = 1.2), run(estimator = "km"), run(estimator = "nne", span = 0.1),
                 run(censoring = ~ z), run(weights = "w", cluster = "id"), run(landmark = 0.1))) {
    expect_true(is.finite(r@auc$se) && r@auc$se > 0)
    expect_true(r@auc$lower <= r@auc$upper)
    expect_true(all(c("threshold_lower", "specificity_upper") %in% names(r@cutoffs)))
    expect_output(print(r), "bootstrap")
  }
  y <- as.integer(d$time < 0.6)
  b <- roc_curve(d$x, outcome = y, interval = "bootstrap", B = 100, seed = 2, rng = "core", cluster = d$id)
  expect_identical(b@auc$se, roc_curve(d$x, outcome = y, interval = "bootstrap", B = 100, seed = 2, rng = "core", cluster = d$id)@auc$se)
  expect_true(b@auc$se > 0)
})

test_that("simultaneous band: wider than pointwise, the normal quantile when the times coincide", {
  d <- roc_data(150, 13)
  r <- roc_curve(list(x = d$x, z = d$z), time = d$time, status = d$status, times = c(0.3, 0.6, 0.9), band = "simultaneous", seed = 5)
  expect_true(all(r@auc$band_lower <= r@auc$lower & r@auc$band_upper >= r@auc$upper))
  expect_true(all(r@compare$band_lower <= r@compare$lower & r@compare$band_upper >= r@compare$upper))
  two <- roc_curve(d$x, time = d$time, status = d$status, times = c(0.6, 0.6000001), band = "simultaneous", B = 20000, seed = 5)
  crit <- (two@auc$band_upper - two@auc$auc) / two@auc$se * sqrt(1)
  expect_equal(crit, rep(qnorm(0.975), 2), tolerance = 0.02)
  expect_output(print(r), "simultaneous band")
  expect_error(roc_curve(d$x, time = d$time, status = d$status, times = 0.6, band = "simultaneous"), "two times")
  expect_error(roc_curve(d$x, time = d$time, status = d$ev, times = c(0.3, 0.6), estimator = "km", band = "simultaneous"), "influence functions")
  grDevices::pdf(NULL); on.exit(grDevices::dev.off())
  expect_silent(plot(r, what = "auc"))
  if (requireNamespace("ggplot2", quietly = TRUE)) expect_s3_class(ggplot2::autoplot(r, what = "auc"), "ggplot")
})

test_that("landmark = keeps the subjects at risk; validated AUC is that of assess()", {
  d <- roc_data(200, 14)
  a <- roc_curve(d$x, time = d$time, status = d$status, times = 0.5, landmark = 0.2)
  k <- d$time > 0.2
  b <- roc_curve(d$x[k], time = d$time[k] - 0.2, status = d$status[k], times = 0.5)
  expect_equal(a@auc, b@auc)
  f <- function(data) cox(Event(time, ev) ~ x + z, data = data)
  fit <- f(d)
  for (m in c("cv", "bootstrap")) for (times in list(0.5, c(0.3, 0.7))) {
    r <- roc_curve(fit, data = d, times = times, fit = f, validation = m, seed = 6, folds = 5L, B = 100)
    v <- assess(fit, data = d, times = c(0.3, 0.5, 0.7), measures = "auc", fit = f, validation = m, seed = 6, B = 100)
    expect_equal(r@validation$time, times)
    expect_equal(r@validation$auc_validated, v@validation$table$auc_validated[match(times, v@validation$table$time)], tolerance = 1e-12)
  }
  expect_error(roc_curve(d$x, d$time, d$status, data = d, validation = "cv", seed = 1), "fit = function")
  expect_error(roc_curve(fit, data = d, fit = f), "validation")
  expect_error(roc_curve(fit, data = d, fit = f, validation = "cv", controls = "event_free"), "default")
  expect_error(roc_curve(d$x, time = d$time, status = d$status, definition = "incident", landmark = 1), "cumulative")
})

test_that("partial area: the formulas of McClish (1989), the trapezoidal rule and the whole range", {
  # two curves with area 0.18 between false positive rates 0.7-0.9 and 0.3-0.5 (the example of McClish 1989, p. 192)
  part <- function(f, lo, hi) SurvX:::.roc_partial(c(0, 0.9, 0.9, 1), c(1, 1 - f[1], 1 - f[2], 0), list(lo = lo, hi = hi, focus = "specificity"))
  expect_equal(part(c(0.7, 0.9), 0.1, 0.3), c(0.18, 0.75))
  expect_equal(part(c(0.3, 0.5), 0.5, 0.7), c(0.18, 0.5 * (1 + (0.18 - 0.08) / (0.2 - 0.08))))
  set.seed(4)
  y <- rbinom(120, 1, 0.4); x <- round(rnorm(120, y), 1)
  r <- roc_curve(x, outcome = y, partial = c(0.63, 0.92), cutoff = NULL)
  fpr <- 1 - r@curves$specificity
  grid <- seq(0.08, 0.37, length.out = 20001)
  h <- approx(fpr + seq_along(fpr) * 1e-12, r@curves$sensitivity, grid)$y   # vertical steps kept as steps
  expect_equal(r@auc$pauc, sum(diff(grid) * (h[-1] + h[-length(h)]) / 2), tolerance = 1e-4)
  expect_equal(r@auc$pauc_std, 0.5 * (1 + (r@auc$pauc - 0.29 * 0.45 / 2) / (0.29 - 0.29 * 0.45 / 2)))
  for (f in c("specificity", "sensitivity")) {
    a <- roc_curve(x, outcome = y, partial = c(0, 1), focus = f, cutoff = NULL)
    expect_equal(c(a@auc$pauc, a@auc$pauc_std), rep(a@auc$auc, 2))
  }
  # sensitivity: the specificity range of the marker with the sign and the classes exchanged
  s <- roc_curve(x, outcome = y, partial = c(0.8, 1), focus = "sensitivity", cutoff = NULL)
  m <- roc_curve(-x, outcome = 1 - y, partial = c(0.8, 1), cutoff = NULL)
  expect_equal(s@auc$pauc, m@auc$pauc)
  expect_output(print(sx_references(r)), "McClish")
})

test_that("partial area: bootstrap intervals and differences; messages and plots", {
  d <- roc_data(150, 15)
  y <- as.integer(d$x + rnorm(150) > 0)
  r <- roc_curve(list(x = d$x, z = d$z), outcome = y, partial = c(0.8, 1), interval = "bootstrap", B = 100, seed = 3, rng = "core", cutoff = NULL)
  draws <- SurvX:::.sx_resample(150L, 100L, SurvX:::.resolve_seed(3, "core", need = TRUE))
  P <- apply(draws, 1, function(i) c(roc_curve(d$x[i], outcome = y[i], partial = c(0.8, 1), cutoff = NULL)@auc$pauc,
                                    roc_curve(d$z[i], outcome = y[i], partial = c(0.8, 1), cutoff = NULL)@auc$pauc))
  expect_equal(r@auc$pauc_se, apply(P, 1, sd))
  expect_equal(r@compare$pauc_se, sd(P[1, ] - P[2, ]))
  expect_true(all(r@auc$pauc_lower < r@auc$pauc & r@auc$pauc < r@auc$pauc_upper))
  expect_true(all(r@auc$pauc_std_lower < r@auc$pauc_std & r@auc$pauc_std < r@auc$pauc_std_upper))
  expect_equal(r@compare$pauc_p, 2 * pnorm(-abs(r@compare$pauc_diff / r@compare$pauc_se)))
  expect_output(print(r), "Partial area for specificity between 0.8 and 1")
  grDevices::pdf(NULL); on.exit(grDevices::dev.off())
  expect_silent(plot(r))
  if (requireNamespace("ggplot2", quietly = TRUE)) expect_s3_class(ggplot2::autoplot(r), "ggplot")
  expect_output(print(roc_curve(d$x, outcome = y, partial = c(0.8, 1))), "interval = \"bootstrap\" gives them")
  expect_output(print(roc_curve(-d$x, outcome = y, partial = c(0.5, 1))), "below that of the chance line")
  expect_error(roc_curve(d$x, outcome = y, partial = c(0.8, 0.8)), "two different numbers")
  expect_error(roc_curve(d$x, outcome = y, partial = c(80, 100)), "two different numbers")
  expect_error(roc_curve(d$x, outcome = y, focus = "sensitivity"), "only with partial")
})

test_that("partial area of time-dependent curves: every definition, the whole range is the AUC, bootstrap", {
  d <- roc_data(150, 16)
  args <- list(ipcw = list(), km = list(estimator = "km"), nne = list(estimator = "nne", span = 0.1),
               incident = list(definition = "incident"), static = list(definition = "static", tau = 1))   # later limits leave too few controls in these data
  for (a in args) {
    for (f in c("specificity", "sensitivity")) {
      r <- do.call(roc_curve, c(list(d$x, time = d$time, status = d$ev, times = c(0.3, 0.8), partial = c(0, 1), focus = f, cutoff = NULL), a))
      expect_equal(r@auc$pauc, r@auc$auc)
      expect_equal(r@auc$pauc_std, r@auc$auc)
    }
    r <- do.call(roc_curve, c(list(d$x, time = d$time, status = d$ev, times = c(0.3, 0.8), partial = c(0.7, 1), cutoff = NULL), a))
    # two pieces of the range add up to the whole of it
    one <- do.call(roc_curve, c(list(d$x, time = d$time, status = d$ev, times = c(0.3, 0.8), partial = c(0.7, 0.85), cutoff = NULL), a))
    two <- do.call(roc_curve, c(list(d$x, time = d$time, status = d$ev, times = c(0.3, 0.8), partial = c(0.85, 1), cutoff = NULL), a))
    expect_equal(r@auc$pauc, one@auc$pauc + two@auc$pauc)
    expect_output(print(r), "an extension")
  }
  q <- roc_curve(list(x = d$x, z = d$z), time = d$time, status = d$status, times = c(0.3, 0.8), partial = c(0.8, 1),
                 interval = "bootstrap", B = 100, seed = 8, rng = "core", cutoff = NULL)
  draws <- SurvX:::.sx_resample(150L, 100L, SurvX:::.resolve_seed(8, "core", need = TRUE))
  P <- apply(draws, 1, function(i) roc_curve(list(x = d$x[i], z = d$z[i]), time = d$time[i], status = d$status[i], times = c(0.3, 0.8),
                                             partial = c(0.8, 1), cutoff = NULL, check_censoring = FALSE)@auc$pauc)
  expect_equal(q@auc$pauc_se, apply(P, 1, sd))
  expect_equal(q@compare$pauc_se, c(sd(P[1, ] - P[3, ]), sd(P[2, ] - P[4, ])))
  expect_equal(q@compare$pauc_diff, q@auc$pauc[1:2] - q@auc$pauc[3:4])
  v <- roc_curve(cox(Event(time, ev) ~ x + z, data = d), data = d, times = 0.5, partial = c(0.8, 1), validation = "cv",
                 fit = function(data) cox(Event(time, ev) ~ x + z, data = data), seed = 1)
  expect_output(print(v), "not to the partial area")
  grDevices::pdf(NULL); on.exit(grDevices::dev.off())
  expect_silent(plot(q, time = 0.8))
  expect_silent(plot(q, what = "auc"))
})

test_that("the binormal curve is the maximum likelihood fit to the truth-state runs (Metz et al. 1998)", {
  set.seed(11)
  y <- rbinom(120, 1, 0.45); x <- round(rnorm(120, 1.1 * y, 1 + 0.3 * y), 1)
  r <- roc_curve(x, outcome = y, smooth = "binormal", cutoff = c("youden", "sens"), target = 0.8)
  s <- as.data.frame(r, what = "smooth")
  expect_equal(as.data.frame(r)$auc, pnorm(s$a / sqrt(1 + s$b^2)), tolerance = 1e-12)
  expect_equal(as.data.frame(r, what = "curves")$sensitivity[500], pnorm(s$a + s$b * qnorm(1 - as.data.frame(r, what = "curves")$specificity[500])), tolerance = 1e-10)
  # the categories: runs of one truth state in the ordered values, tied values with both states apart
  tab <- rowsum(cbind(1 - y, y), x)
  state <- ifelse(tab[, 1] > 0 & tab[, 2] > 0, 2, ifelse(tab[, 2] > 0, 1, 0))
  g <- cumsum(c(TRUE, !(state[-1] == state[-length(state)] & state[-1] != 2)))
  cat_ <- rowsum(tab, g); I <- nrow(cat_)
  nll <- function(p) {
    t <- cumsum(c(p[3], exp(p[-(1:3)]))); b <- exp(p[2])
    -sum(cat_[, 1] * log(pmax(diff(pnorm(c(-Inf, t, Inf))), 1e-300)) + cat_[, 2] * log(pmax(diff(pnorm(c(-Inf, b * t - p[1], Inf))), 1e-300)))
  }
  t0 <- qnorm(cumsum(rowSums(cat_))[-I] / length(y))
  o <- nlminb(c(1, 0, t0[1], log(diff(t0))), nll, control = list(iter.max = 5000, eval.max = 10000, rel.tol = 1e-14))
  expect_equal(c(s$a, s$b), unname(c(o$par[1], exp(o$par[2]))), tolerance = 1e-4)
  # invariant to an increasing transformation; no thresholds
  expect_equal(as.data.frame(roc_curve(exp(x), outcome = y, smooth = "binormal"))$auc, as.data.frame(r)$auc, tolerance = 1e-10)
  expect_true(all(is.na(as.data.frame(r, what = "cutoffs")$threshold)))
  expect_output(print(r), "Binormal curve")
  expect_false(any(grepl("threshold  ", capture.output(print(r)))))
})

test_that("the kernel curve is that of Zou, Hall and Shapiro (1997)", {
  set.seed(12)
  y <- rbinom(90, 1, 0.5); x <- rlnorm(90, 0.7 * y)
  r <- roc_curve(x, outcome = y, smooth = "kernel")
  s <- as.data.frame(r, what = "smooth")
  x0 <- x[y == 0]; x1 <- x[y == 1]
  expect_equal(c(s$bandwidth_controls, s$bandwidth_cases), c(bw.nrd0(x0), bw.nrd0(x1)), tolerance = 1e-12)
  K <- function(u) ifelse(u <= -1, 0, ifelse(u >= 1, 1, 0.5 + 15 / 16 * (u - 2 * u^3 / 3 + u^5 / 5)))
  cv <- as.data.frame(r, what = "curves"); cv <- cv[is.finite(cv$threshold), ]
  i <- seq(1, nrow(cv), by = 97)
  expect_equal(cv$sensitivity[i], sapply(cv$threshold[i], function(t) 1 - mean(K((t - x1) / s$bandwidth_cases))), tolerance = 1e-12)
  expect_equal(cv$specificity[i], sapply(cv$threshold[i], function(t) mean(K((t - x0) / s$bandwidth_controls))), tolerance = 1e-12)
  # interval on the scale -log(1 - AUC) with the standard error of the empirical area
  a <- as.data.frame(r); e <- as.data.frame(roc_curve(x, outcome = y))
  expect_equal(a$se, e$se, tolerance = 1e-12)
  expect_equal(c(a$lower, a$upper), 1 - (1 - a$auc) * exp(c(1, -1) * qnorm(0.975) * a$se / (1 - a$auc)), tolerance = 1e-10)
  # a narrow bandwidth gives the empirical area
  expect_equal(as.data.frame(roc_curve(x, outcome = y, smooth = "kernel", adjust = 1e-4))$auc, e$auc, tolerance = 1e-3)
})

test_that("the negative predictive value keeps its digits at the end of a binormal curve", {
  set.seed(4); y <- rep(0:1, each = 80); x <- rnorm(160) + 0.8 * y
  r <- roc_curve(x, outcome = y, smooth = "binormal")
  a <- r@smooth$table$a[1]; b <- r@smooth$table$b[1]
  u <- -8.5 + 17 * (0:1000) / 1000; s <- (a - u) / b
  t <- sort(c(u, s[s > -8.5 & s < 8.5]), decreasing = TRUE)
  npv <- r@curves$npv[-c(1, nrow(r@curves))]
  expect_length(npv, length(t))
  expect_equal(npv, pnorm(t) / (pnorm(t) + pnorm(b * t - a)), tolerance = 1e-11)
})

test_that("smoothed curves: bootstrap, partial area, plots and messages", {
  set.seed(13)
  y <- rbinom(100, 1, 0.5); x <- rnorm(100, y); z <- x + rnorm(100)
  for (s in c("binormal", "kernel")) {
    r <- roc_curve(list(x = x, z = z), outcome = y, smooth = s, interval = "bootstrap", band = "pointwise", B = 100, seed = 4,
                   partial = c(0.8, 1), cutoff = "youden")
    a <- as.data.frame(r)
    expect_true(all(a$lower <= a$upper & a$pauc_lower <= a$pauc_upper))
    m <- as.data.frame(r, what = "compare")
    expect_true(is.finite(m$p))
    b <- as.data.frame(roc_curve(list(x = x, z = z), outcome = y, smooth = s, interval = "bootstrap", B = 100, seed = 4, cutoff = NULL))
    expect_equal(b$lower, a$lower)
    expect_equal(nrow(as.data.frame(r, what = "empirical")) > 0, TRUE)
    pdf(NULL); on.exit(dev.off()); plot(r)
    if (requireNamespace("ggplot2", quietly = TRUE)) expect_s3_class(ggplot2::autoplot(r), "ggplot")
    dev.off(); on.exit()
  }
  expect_error(roc_curve(x, time = rexp(100), status = rep(1, 100), smooth = "kernel"), "binary outcome")
  expect_error(roc_curve(x, outcome = y, smooth = "kernel", weights = rep(1, 100)), "weighted")
  expect_error(roc_curve(x, outcome = y, smooth = "binormal", adjust = 2), "adjust is used only")
  expect_error(roc_curve(x, outcome = y, adjust = 2), "adjust is used only")
  expect_error(roc_curve(x, outcome = y, smooth = "kernel", cluster = rep(1:50, 2), interval = "if"), "cluster-robust")
  expect_true(all(is.na(as.data.frame(roc_curve(x, outcome = y, smooth = "kernel", cluster = rep(1:50, 2)))$se)))
  expect_error(roc_curve(y + 0.001 * seq_along(y) / 100, outcome = y, smooth = "binormal"), "separation")
  expect_error(roc_curve(c(rep(1, 100)), outcome = y, smooth = "kernel"), "two different values")
  expect_error(as.data.frame(roc_curve(x, outcome = y), what = "smooth"), "not smoothed")
})

test_that("analytic intervals of the kernel curve: the formulas of Zou, Hall and Shapiro (1997), eq. 4-8", {
  set.seed(14)
  y <- rep(0:1, c(50, 60)); x <- c(rnorm(50), rnorm(60, 1.1, 1.3))
  r <- roc_curve(x, outcome = y, smooth = "kernel", band = "pointwise", thresholds = c(0, 1), partial = c(0.6, 1))
  x0 <- x[y == 0]; x1 <- x[y == 1]; h0 <- bw.nrd0(x0); h1 <- bw.nrd0(x1); z <- qnorm(0.975)
  K <- function(u) ifelse(u <= -1, 0, ifelse(u >= 1, 1, 0.5 + 15 / 16 * (u - 2 * u^3 / 3 + u^5 / 5)))
  kern <- function(u) ifelse(abs(u) < 1, 15 / 16 * (1 - u^2)^2, 0)
  Fb <- function(t) mean(1 - K((t - x0) / h0)); G <- function(t) mean(1 - K((t - x1) / h1))
  inv <- function(p) uniroot(function(t) Fb(t) - p, c(min(x0) - h0, max(x0) + h0), tol = 1e-13)$root
  # eq. (4)-(6) at a false positive rate of 0.2
  p <- 0.2; t <- inv(p); q <- G(t)
  beta <- (mean(kern((t - x1) / h1)) / h1) / (mean(kern((t - x0) / h0)) / h0)
  s <- sqrt((beta^2 * p * (1 - p) / 50 + q * (1 - q) / 60) / (q * (1 - q))^2)
  bd <- as.data.frame(r, what = "band")
  expect_equal(c(bd$lower[21], bd$upper[21]), plogis(qlogis(q) + c(-1, 1) * z * s), tolerance = 1e-10)
  expect_true(is.na(bd$lower[1]) && is.na(bd$upper[101]))
  # rectangles at the given thresholds and at the chosen cut-off
  ct <- as.data.frame(r, what = "cutoffs")
  expect_identical(ct$criterion, c("youden", "threshold", "threshold"))
  for (i in 1:3) {
    a <- Fb(ct$threshold[i]); b <- G(ct$threshold[i])
    expect_equal(c(ct$sensitivity[i], ct$specificity[i]), c(b, 1 - a), tolerance = 1e-10)
    expect_equal(c(ct$sensitivity_lower[i], ct$sensitivity_upper[i]), plogis(qlogis(b) + c(-1, 1) * z / sqrt(60 * b * (1 - b))), tolerance = 1e-10)
    expect_equal(c(ct$specificity_lower[i], ct$specificity_upper[i]), 1 - plogis(qlogis(a) + c(1, -1) * z / sqrt(50 * a * (1 - a))), tolerance = 1e-10)
  }
  # eq. (8) with the double sum, and the interval on the scale -log(width - area)
  N <- 2000; d <- 0.4 / N; pw <- d * (seq_len(N) - 0.5); tw <- vapply(pw, inv, 0); g <- vapply(tw, G, 0)
  bt <- vapply(tw, function(t) (mean(kern((t - x1) / h1)) / h1) / (mean(kern((t - x0) / h0)) / h0), 0)
  C <- outer(seq_len(N), seq_len(N), function(i, j) { u <- pmin(i, j); v <- pmax(i, j); bt[u] * bt[v] * pw[u] * (1 - pw[v]) / 50 + g[u] * (1 - g[v]) / 60 })
  a <- as.data.frame(r)
  expect_equal(a$pauc_se, sqrt(sum(C)) * d, tolerance = 1e-9)
  expect_equal(c(a$pauc_lower, a$pauc_upper), 0.4 - (0.4 - a$pauc) * exp(c(1, -1) * z * a$pauc_se / (0.4 - a$pauc)), tolerance = 1e-10)
  # the area over a range of sensitivity is that of the mirrored data
  s1 <- as.data.frame(roc_curve(x, outcome = y, smooth = "kernel", partial = c(0.6, 1), focus = "sensitivity"))
  s2 <- as.data.frame(roc_curve(-x, outcome = 1 - y, smooth = "kernel", partial = c(0.6, 1)))
  expect_equal(s1[, c("pauc_se", "pauc_std")], s2[, c("pauc_se", "pauc_std")], tolerance = 1e-5)
  expect_output(print(r), "confidence rectangles")
  pdf(NULL); on.exit(dev.off()); plot(r)
  if (requireNamespace("ggplot2", quietly = TRUE)) expect_silent(ggplot2::ggplot_build(ggplot2::autoplot(r)))
})

test_that("thresholds and the analytic intervals: bootstrap, clusters and messages", {
  set.seed(15)
  y <- rbinom(100, 1, 0.5); x <- rnorm(100, y)
  b <- roc_curve(x, outcome = y, smooth = "kernel", interval = "bootstrap", B = 100, seed = 2, thresholds = 0.5)
  ct <- as.data.frame(b, what = "cutoffs")
  own <- as.data.frame(roc_curve(x, outcome = y, smooth = "kernel", thresholds = 0.5, cutoff = NULL), what = "cutoffs")
  expect_equal(ct$sensitivity_lower[ct$criterion == "threshold"], own$sensitivity_lower)
  expect_true(is.finite(ct$threshold_lower[ct$criterion == "youden"]))
  expect_output(print(b), "bootstrap for the chosen cut-offs")
  k <- roc_curve(x, outcome = y, smooth = "kernel", cluster = rep(1:50, 2), thresholds = 0.5)
  expect_null(as.data.frame(k, what = "cutoffs")$sensitivity_lower)
  expect_error(roc_curve(x, outcome = y, thresholds = 1), "only with smooth")
  expect_error(roc_curve(x, outcome = y, smooth = "binormal", thresholds = 1), "only with smooth")
  expect_error(roc_curve(x, outcome = y, smooth = "kernel", thresholds = NA_real_), "finite numbers")
  expect_error(roc_curve(x, outcome = y, smooth = "kernel", band = "pointwise", B = 200), "used only with")
})

test_that("the layers of the plots can be left out", {
  set.seed(16)
  y <- rbinom(120, 1, 0.5); x <- rnorm(120, y)
  r <- roc_curve(x, outcome = y, smooth = "kernel", band = "pointwise", thresholds = 0.5, partial = c(0.8, 1))
  cap <- function(...) SurvX:::.roc_plot_data(r, "curve", NULL, SurvX:::.roc_show(...))
  all_ <- cap(TRUE, TRUE, TRUE, TRUE)
  none <- cap(FALSE, FALSE, FALSE, FALSE)
  expect_false(is.null(all_$band) || is.null(all_$rect) || is.null(all_$emp) || is.null(all_$part))
  expect_true(is.null(none$band) && is.null(none$rect) && is.null(none$emp) && is.null(none$part))
  expect_false(grepl("Shaded|Boxes|Thin step|Grey strip", none$caption))
  pdf(NULL); on.exit(dev.off())
  expect_silent(plot(r, band = FALSE, intervals = FALSE, empirical = FALSE, partial = FALSE))
  d <- roc_curve(x, time = rexp(120), status = rbinom(120, 1, 0.7), times = c(0.5, 1), band = "simultaneous", seed = 1)
  expect_silent(plot(d, what = "auc", band = FALSE, intervals = FALSE))
  if (requireNamespace("ggplot2", quietly = TRUE)) {
    expect_length(ggplot2::autoplot(r, band = FALSE, intervals = FALSE, empirical = FALSE, partial = FALSE)$layers, 2L)
    expect_silent(ggplot2::ggplot_build(ggplot2::autoplot(d, what = "auc", band = FALSE, intervals = FALSE)))
  }
  expect_error(plot(r, band = "no"), "TRUE or FALSE")
})

test_that("the texts, legend, reference line and lines of the plots are the user's", {
  set.seed(17)
  y <- rbinom(80, 1, 0.5); x <- rnorm(80, y)
  r <- roc_curve(list(a = x, b = x + rnorm(80)), outcome = y)
  pdf(NULL); on.exit(dev.off())
  expect_silent(plot(r, title = NULL, subtitle = "s", xlab = NULL, ylab = "y", caption = NULL, legend = FALSE, reference = FALSE, col = c("black", "red"), lty = 1, lwd = 1))
  expect_silent(plot(r, caption = "my note"))
  d <- roc_curve(x, time = rexp(80), status = rbinom(80, 1, 0.7), times = c(0.5, 1))
  expect_silent(plot(d, what = "auc", caption = NULL, legend = FALSE, reference = FALSE, col = "black"))
  if (requireNamespace("ggplot2", quietly = TRUE)) {
    g <- ggplot2::autoplot(r, caption = "my note", legend = FALSE, reference = FALSE, col = c("black", "red"), lty = c(1, 2), lwd = 3)
    expect_identical(g$labels$caption, "my note")
    expect_identical(g$theme$legend.position, "none")
    expect_false(any(vapply(g$layers, function(l) inherits(l$geom, "GeomAbline"), logical(1))))
    expect_identical(unique(ggplot2::ggplot_build(g)$data[[length(g$layers)]]$colour), c("black", "red"))
    expect_null(ggplot2::autoplot(r, caption = NULL)$labels$caption)
    expect_silent(ggplot2::ggplot_build(ggplot2::autoplot(d, what = "auc", reference = FALSE, col = "black")))
  }
  expect_error(plot(r, legend = 1), "TRUE or FALSE")
  expect_error(plot(r, lwd = -1), "positive")
})

test_that("predictive values of the weighting estimator lie in [0, 1] and follow Bayes' rule", {
  set.seed(5); n <- 300
  x <- rnorm(n); t0 <- rexp(n, 0.2 * exp(0.9 * x)); cens <- runif(n, 0, 8)
  time <- pmin(t0, cens); status <- as.integer(t0 <= cens)
  cv <- as.data.frame(roc_curve(x, time, status, times = 3), what = "curves")
  expect_true(all(cv$ppv >= 0 & cv$ppv <= 1, na.rm = TRUE))
  expect_true(all(cv$npv >= 0 & cv$npv <= 1, na.rm = TRUE))
  p <- 1 - summary(survival::survfit(survival::Surv(time, status) ~ 1), times = 3)$surv
  ok <- !is.na(cv$ppv) & !is.na(cv$npv)
  expect_equal(cv$ppv[ok], (cv$sensitivity * p / (cv$sensitivity * p + (1 - cv$specificity) * (1 - p)))[ok], tolerance = 1e-6)
  expect_equal(cv$npv[ok], (cv$specificity * (1 - p) / ((1 - cv$sensitivity) * p + cv$specificity * (1 - p)))[ok], tolerance = 1e-6)
})

test_that("landmark with models of the whole follow-up, delayed entry and missing covariates agree with assess()", {
  set.seed(11); n <- 300
  d <- data.frame(x = rnorm(n), z = rnorm(n))
  a <- rexp(n, 0.2 * exp(0.7 * d$x)); b <- rexp(n, 0.15 * exp(0.6 * d$z)); e <- runif(n, 0, 9)
  d$time <- pmin(a, b, e); d$status <- ifelse(e <= pmin(a, b), 0L, ifelse(a < b, 1L, 2L))
  fits <- list(csc = csc(Event(time, status) ~ x + z, d), fg = fg(Event(time, status) ~ x + z, d))
  r <- roc_curve(fits, data = d, landmark = 1, times = c(1, 2))
  s <- assess(fits, data = d, landmark = 1, times = c(1, 2), measures = "auc")
  expect_equal(r@auc$auc, s@table$auc, tolerance = 1e-12)
  expect_equal(r@auc$se, s@table$auc_se, tolerance = 1e-10)
  expect_match(r@notes, "made coherent", all = FALSE)
  expect_equal(roc_curve(fits, "time", "status", d, landmark = 1, times = c(1, 2))@auc, r@auc)
  expect_error(roc_curve(fits, "time", data = d, landmark = 1), "give time and status")
  expect_warning(q <- roc_curve(fits["csc"], data = d, landmark = 1, times = c(1, 50)), "UNRELIABLE")
  expect_match(q@notes, "landmark 1:", all = FALSE)
  d$start <- d$time * 0.3
  late <- cox(Event(time, status > 0, start) ~ x, d)
  expect_error(roc_curve(late, data = d), "delayed entry")
  expect_equal(roc_curve(late, data = d, landmark = 1, times = 1)@n, sum(d$time > 1 & d$start <= 1))
  d$z[1:4] <- NA
  expect_match(roc_curve(cox(Event(time, status > 0) ~ x + z, d), data = d, times = 2)@notes, "4 subjects with a missing value", all = FALSE)
  expect_error(confint(r, "nobody"), "there is no row 'nobody'")
  expect_warning(roc_compare(roc_curve("x", "time", "status", d, times = 2), roc_curve(d$x^2, d$time, d$status, times = 2)), "same number of subjects")
  expect_match(roc_curve("x", "time", as.integer(d$status > 0), d, definition = "incident", tau = 1e-9)@notes, "no concordance index", all = FALSE)
})

test_that("validation without fit refits the models from their calls, as assess()", {
  set.seed(5); n <- 200
  d <- data.frame(x = rnorm(n), z = rnorm(n)); d$time <- rexp(n, exp(0.6 * d$x)); d$status <- rbinom(n, 1, 0.8)
  f <- cox(Event(time, status) ~ x + z, data = d)
  a <- suppressWarnings(assess(list(cox = f), data = d, times = c(0.5, 1), validation = "cv", folds = 5, seed = 3, rng = "core"))
  r <- suppressWarnings(roc_curve(list(cox = f), data = d, times = c(0.5, 1), validation = "cv", folds = 5, seed = 3, rng = "core"))
  expect_equal(as.data.frame(r, what = "validation")$auc_validated, as.data.frame(a, what = "validation")$auc_validated, tolerance = 1e-12)
  expect_error(roc_curve("x", time = "time", status = "status", data = d, times = 1, validation = "cv", seed = 1), "needs fit = function")
})
