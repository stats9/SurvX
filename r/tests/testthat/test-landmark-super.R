skip_on_cran()   # time on CRAN; the continuous integration runs every test file
# landmark(model = "fg"): supermodel on stacked landmark data (ADR-016); oracle: survival::finegray per landmark + one coxph(cluster(id)),
# the route of Liu et al. (2019, arXiv:1904.09002, sec. 2.4)
library(survival)
.lm_data <- function(n = 300, rnd = 2) {
  set.seed(20261201)
  u <- rnorm(n); x <- rbinom(n, 1, 0.5)
  t1 <- rexp(n, 0.15 * exp(0.5 * u + 0.3 * x)); t2 <- rexp(n, 0.08); cs <- runif(n, 1, 6)
  tm <- pmin(t1, t2, cs)
  data.frame(id = 1:n, time = round(tm, rnd), status = ifelse(tm == cs, 0L, ifelse(tm == t1, 1L, 2L)), u = u, x = x)
}
.lm_oracle <- function(d, lms, w, rhs_cols) {
  st <- do.call(rbind, lapply(lms, function(s) {
    r <- d[d$time > s, ]; r$s <- s; r$s0 <- s; over <- r$time > s + w; r$status[over] <- 0L; r$time[over] <- s + w; r
  }))
  ex <- do.call(rbind, lapply(lms, function(s) {
    r <- st[st$s == s, ]; r$ev <- factor(r$status, 0:2, c("c", "e1", "e2")); r$rid <- r$id; r$s0 <- s
    finegray(Surv(s0, time, ev) ~ u + x + s + id, data = r, etype = "e1", id = rid)
  }))
  ex$us <- ex$u * ex$s; ex$xs <- ex$x * ex$s
  coxph(Surv(fgstart, fgstop, fgstatus) ~ u + x + s + us + xs + cluster(id), data = ex, weights = fgwt, ties = "breslow",
        control = coxph.control(eps = 1e-13, toler.chol = 1e-14))
}

test_that("landmark supermodel equals finegray + coxph(cluster) on stacked data, ties included", {
  for (rnd in c(2, 1)) {
    d <- .lm_data(rnd = rnd); lms <- c(0.5, 1, 1.5, 2)
    fit <- suppressWarnings(landmark(Event(time, status) ~ u + x, d, landmarks = lms, horizon = 2, model = "fg", landmark_effect = ~ s))
    co <- .lm_oracle(d, lms, 2)
    expect_s3_class(fit, "SurvX::LandmarkSuperFit")
    cf <- coef(fit); expect_equal(unname(cf[c("u", "x", "s", "u:s", "x:s")]), unname(coef(co)[c("u", "x", "s", "us", "xs")]), tolerance = 1e-8)
    se <- sqrt(diag(vcov(fit))); expect_equal(unname(se[c("u", "x", "s", "u:s", "x:s")]), unname(sqrt(diag(vcov(co)))[c("u", "x", "s", "us", "xs")]), tolerance = 1e-8)
    expect_equal(fit@n_stacked, sum(vapply(lms, function(s) sum(d$time > s), 1)))
    expect_equal(fit@n_subjects, sum(d$time > min(lms)))
  }
})

test_that("landmark supermodel: no landmark effect, prediction, and argument errors", {
  d <- .lm_data(rnd = 3); lms <- c(0.5, 1, 1.5)
  fit <- landmark(Event(time, status) ~ u + x, d, landmarks = lms, horizon = 2, model = "fg")
  expect_equal(names(coef(fit)), c("u", "x"))
  nd <- data.frame(u = c(0, 1), x = c(0, 1))
  p <- predict(fit, nd, landmark = 1, times = c(0.5, 1, 2))
  expect_equal(dim(p), c(2L, 3L)); expect_true(all(p >= 0 & p <= 1)); expect_true(all(diff(t(p)) >= 0))
  # identity: the landmark risk equals 1 - (1 - F(s + u)) / (1 - F(s-)) of the fitted baseline (here: no effect, one baseline)
  F <- predict(SurvX:::.landmark_as_fg(fit), nd, times = c(1, 2))
  expect_equal(unname(p[, 2]), unname(1 - (1 - F[, 2]) / (1 - F[, 1])), tolerance = 1e-10)
  expect_error(landmark(Event(time, status) ~ u, d, landmarks = 1, model = "fg", weights = rep(1, nrow(d))), "cannot be set")
  expect_error(landmark(Event(time, status) ~ u, d, landmarks = 1, model = "aj", cause = 2), "belong to model")
  expect_error(landmark(Event(time, status) ~ u, d, landmarks = 1, model = "fg", variance = "greenwood"), "belong to model")
  expect_error(landmark(Event(time, status) ~ u + cluster(id), d, landmarks = 1, model = "fg"), "cluster")
  expect_error(predict(fit, nd, landmark = 1, times = -1), "non-negative")
  expect_warning(predict(fit, nd, landmark = 5, times = 1), "extrapolates")
})

test_that("landmark supermodel answers the usual generics and has references", {
  d <- .lm_data(rnd = 3)
  fit <- landmark(Event(time, status) ~ u + x, d, landmarks = c(0.5, 1), horizon = 2, model = "fg")
  out <- utils::capture.output(print(fit)); expect_true(any(grepl("Landmark supermodel", out)))
  for (g in list(function(o) summary(o), coef, vcov, confint, nobs, formula, stats::logLik, stats::model.matrix, function(o) residuals(o)))
    expect_no_error(suppressWarnings(g(fit)))
  expect_error(plot(fit), "predict")
  expect_true("liu2019" %in% SurvX:::.method_keys(fit))
})

test_that("landmark supermodel with covariates measured over time (long data, last value carried forward)", {
  set.seed(77); n <- 250; mt <- seq(0, 3, by = 0.5)
  u <- rnorm(n); b <- rnorm(n, 0, 0.4)
  t1 <- rexp(n, 0.15 * exp(0.4 * u)); t2 <- rexp(n, 0.08); cs <- runif(n, 0.8, 6)
  tm <- round(pmin(t1, t2, cs), 3); st <- ifelse(tm == round(cs, 3), 0L, ifelse(tm == round(t1, 3), 1L, 2L))
  long <- do.call(rbind, lapply(seq_len(n), function(i) {
    tt <- mt[mt < tm[i]]; if (!length(tt)) tt <- 0
    data.frame(id = 100 + i, rt = tt, time = tm[i], status = st[i], m = u[i] + b[i] * tt, x = (i %% 2))
  }))
  lms <- c(0.75, 1.5, 2.25); w <- 2
  fit <- landmark(Event(time, status) ~ m + x, long, landmarks = lms, horizon = w, model = "fg", id = "id", rtime = "rt")
  # hand-built stack: value of the last record with rt <= s
  one <- long[!duplicated(long$id), ]
  rows <- do.call(rbind, lapply(lms, function(s) {
    at <- one[one$time > s, ]
    do.call(rbind, lapply(seq_len(nrow(at)), function(j) {
      rec <- long[long$id == at$id[j] & long$rt <= s, ]
      if (!nrow(rec)) return(NULL)
      rec <- rec[which.max(rec$rt), ]
      data.frame(id = rec$id, time = min(rec$time, s + w), status = if (rec$time > s + w) 0L else rec$status, s = s, m = rec$m, x = rec$x)
    }))
  }))
  ref <- fg(Event(time, status, entry = s) ~ m + x + cluster(id), rows, censoring_strata = ~s, variance = "robust")
  expect_equal(fit@n_stacked, nrow(rows))
  expect_equal(unname(coef(fit)), unname(coef(ref)), tolerance = 1e-10)
  expect_equal(unname(sqrt(diag(vcov(fit)))), unname(sqrt(diag(vcov(ref)))), tolerance = 1e-10)
  # prediction uses the covariate values supplied at the landmark
  p <- predict(fit, data.frame(m = c(-1, 1), x = 0), landmark = 1.5, times = c(1, 2))
  expect_true(all(p >= 0 & p <= 1) && all(p[, 2] >= p[, 1]))
  expect_error(landmark(Event(time, status) ~ m, long, landmarks = 1, model = "fg", id = "id"), "needs rtime")
  expect_error(landmark(Event(time, status) ~ m, long, landmarks = 1, model = "fg", rtime = "rt"), "needs id")
  bad <- long; bad$time[2] <- bad$time[2] + 0.001
  expect_error(landmark(Event(time, status) ~ m, bad, landmarks = 1, model = "fg", id = "id", rtime = "rt"), "same in every record")
})

test_that("landmark supermodel with cause-specific Cox models (csc)", {
  d <- .lm_data(rnd = 3); lms <- c(0.5, 1, 1.5); w <- 2
  fit <- landmark(Event(time, status) ~ u + x, d, landmarks = lms, horizon = w, model = "csc", landmark_effect = ~ s)
  expect_s3_class(fit, "SurvX::LandmarkSuperCSCFit")
  # oracle: one coxph per cause on the stacked data with delayed entry and cluster(id), Efron ties
  st <- do.call(rbind, lapply(lms, function(s) {
    r <- d[d$time > s, ]; r$s <- s; r$s0 <- s; over <- r$time > s + w; r$status[over] <- 0L; r$time[over] <- s + w; r
  }))
  for (k in 1:2) {
    co <- coxph(Surv(s0, time, status == k) ~ (u + x) * s + cluster(id), data = st, ties = "efron", control = coxph.control(eps = 1e-12, toler.chol = 1e-13))
    m <- fit@models[[k]]
    expect_equal(unname(m$coefficients), unname(coef(co)[c("u", "x", "s", "u:s", "x:s")]), tolerance = 1e-8)
    expect_equal(unname(sqrt(diag(m$vcov))), unname(sqrt(diag(vcov(co)))[c("u", "x", "s", "u:s", "x:s")]), tolerance = 1e-7)
  }
  # prediction: the landmark risk from the baseline hazards of coxph (survfit with newdata at the landmark covariates)
  nd <- data.frame(u = c(-0.5, 0.7), x = c(0, 1))
  p1 <- predict(fit, nd, landmark = 1, times = c(0.5, 1, 2), cause = 1)
  expect_equal(dim(p1), c(2L, 3L)); expect_true(all(p1 >= 0 & p1 <= 1) && all(diff(t(p1)) >= 0))
  p12 <- predict(fit, nd, landmark = 1, times = 2, cause = 1) + predict(fit, nd, landmark = 1, times = 2, cause = 2)
  expect_true(all(p12 <= 1))
  expect_equal(unname(predict(fit, nd, landmark = 1, times = c(0.5, 1, 2))), unname(p1))   # default cause = the fitted cause
  # independent reference: coxph baselines (no ties here) and the product-limit formula for the landmark risk
  dd <- .lm_data(rnd = 8); fit8 <- landmark(Event(time, status) ~ u + x, dd, landmarks = lms, horizon = w, model = "csc", landmark_effect = ~ s)
  st8 <- do.call(rbind, lapply(lms, function(s) {
    r <- dd[dd$time > s, ]; r$s <- s; r$s0 <- s; over <- r$time > s + w; r$status[over] <- 0L; r$time[over] <- s + w; r
  }))
  nd1 <- data.frame(u = 0.4, x = 1, s = 1); X1 <- c(u = 0.4, x = 1, s = 1, "u:s" = 0.4, "x:s" = 1)
  dL <- lapply(1:2, function(k) {
    co <- coxph(Surv(s0, time, status == k) ~ (u + x) * s + cluster(id), data = st8, ties = "breslow", control = coxph.control(eps = 1e-12, toler.chol = 1e-13))
    bh <- suppressWarnings(basehaz(co, centered = FALSE)); data.frame(time = bh$time, dH = diff(c(0, bh$hazard)) * exp(sum(coef(co)[names(X1)] * X1)))
  })
  fit8b <- landmark(Event(time, status) ~ u + x, dd, landmarks = lms, horizon = w, model = "csc", landmark_effect = ~ s, ties = "breslow")
  tt <- sort(unique(c(dL[[1]]$time, dL[[2]]$time))); tt <- tt[tt > 1]
  d1 <- dL[[1]]$dH[match(tt, dL[[1]]$time)]; d2 <- dL[[2]]$dH[match(tt, dL[[2]]$time)]; d1[is.na(d1)] <- 0; d2[is.na(d2)] <- 0
  Sm <- c(1, cumprod(1 - d1 - d2))[seq_along(tt)]
  Fref <- function(u) sum((Sm * d1)[tt <= 1 + u])
  got <- predict(fit8b, nd1[c("u", "x")], landmark = 1, times = c(0.5, 1, 2), cause = 1)
  expect_equal(unname(as.numeric(got)), c(Fref(0.5), Fref(1), Fref(2)), tolerance = 1e-7)
  expect_error(landmark(Event(time, status) ~ u, d, landmarks = 1, model = "csc", baseline = "weibull"), "cannot be set")
  expect_no_error(utils::capture.output(print(fit)))
  expect_error(plot(fit), "predict")
  for (g in list(function(o) summary(o), coef, vcov, formula, function(o) residuals(o))) expect_no_error(suppressWarnings(g(fit)))
})

test_that("landmark supermodel with direct binomial regression (binom)", {
  d <- .lm_data(rnd = 8); lms <- c(0.5, 1, 1.5); w <- 2
  fit <- landmark(Event(time, status) ~ u + x, d, landmarks = lms, horizon = w, model = "binom", landmark_effect = ~ s)
  expect_s3_class(fit, "SurvX::LandmarkSuperBinFit")
  # hand-built stack: time since the landmark, follow-up beyond the window censored at the window, one censoring baseline per landmark, cluster = subject
  st <- do.call(rbind, lapply(lms, function(s) {
    r <- d[d$time > s, ]; r$s <- s; r$tt <- r$time - s; over <- r$tt >= w; r$status[over] <- 0L; r$tt[over] <- w; r
  }))
  ref <- cifreg_binom(Event(tt, status) ~ (u + x) * s + cluster(id), st, time = w, censoring_strata = ~ s)
  expect_equal(unname(coef(fit)), unname(coef(ref)), tolerance = 1e-10)
  expect_equal(unname(vcov(fit)), unname(vcov(ref)), tolerance = 1e-9)
  expect_equal(fit@n_stacked, nrow(st)); expect_equal(fit@horizon, w)
  # prediction: the inverse link at the landmark covariates, with s entering the landmark terms
  nd <- data.frame(u = c(-0.5, 0.7), x = c(0, 1))
  p <- predict(fit, nd, landmark = 1)
  expect_equal(unname(p), unname(predict(ref, cbind(nd, s = 1))), tolerance = 1e-12)
  expect_true(all(p > 0 & p < 1))
  # cloglog link and no landmark effect
  fc <- landmark(Event(time, status) ~ u + x, d, landmarks = lms, horizon = w, model = "binom", link = "cloglog", variance = "robust")
  expect_equal(names(coef(fc)), c("(Intercept)", "u", "x")); expect_equal(fc@link, "cloglog"); expect_equal(fc@variance, "robust")
  # errors
  expect_error(landmark(Event(time, status) ~ u, d, landmarks = 1, model = "binom"), "needs `horizon`")
  expect_error(landmark(Event(time, status) ~ u, d, landmarks = 1, horizon = 2, model = "binom", weights = rep(1, nrow(d))), "cannot be set")
  expect_error(landmark(Event(time, status) ~ u, d, landmarks = 1, horizon = 2, model = "binom", variance = "greenwood"), "belong to model")
  expect_error(predict(fit, nd, landmark = 1, times = 1), "cannot be given")
  expect_warning(predict(fit, nd, landmark = 9), "extrapolates")
  # generics, printing, references
  out <- utils::capture.output(print(fit)); expect_true(any(grepl("Landmark supermodel [(]direct binomial", out)))
  for (g in list(function(o) summary(o), coef, vcov, confint, nobs, formula, function(o) estimates(o))) expect_no_error(suppressWarnings(g(fit)))
  expect_error(plot(fit), "predict")
  expect_true("scheike_zhang_gerds2008" %in% SurvX:::.method_keys(fit))
})
test_that("'.' stands for the columns of the user's data, and the names of the stacked data are refused", {
  d <- .lm_data(); d$id <- NULL
  for (m in c("fg", "csc", "binom")) {
    a <- landmark(Event(time, status) ~ ., d, landmarks = 0:2, horizon = 2, model = m)
    b <- landmark(Event(time, status) ~ u + x, d, landmarks = 0:2, horizon = 2, model = m)
    expect_equal(coef(a), coef(b), tolerance = 1e-12)
    bad <- d; bad$.lm_s <- 1
    expect_error(landmark(Event(time, status) ~ u, bad, landmarks = 1, horizon = 2, model = m), "`.lm_s` of data is used")
    expect_error(landmark(Event(time, status) ~ u + cluster(x), d, landmarks = 1, horizon = 2, model = m), m, fixed = TRUE)
  }
})
test_that("landmark_effect without covariates, with strata() and with offset()", {
  d <- .lm_data()
  b <- landmark(Event(time, status) ~ 1, d, landmarks = 0:2, horizon = 2, model = "binom", landmark_effect = ~ s)
  expect_equal(names(coef(b)), c("(Intercept)", "s"))
  st <- do.call(rbind, lapply(0:2, function(s) { r <- d[d$time > s, ]; r$s <- s; r$tt <- r$time - s; o <- r$tt >= 2; r$status[o] <- 0L; r$tt[o] <- 2; r }))
  ref <- cifreg_binom(Event(tt, status) ~ s + cluster(id), st, time = 2, censoring_strata = ~ s)
  expect_equal(unname(coef(b)), unname(coef(ref)), tolerance = 1e-9)
  f <- landmark(Event(time, status) ~ u + strata(x), d, landmarks = 0:2, horizon = 2, model = "fg", landmark_effect = ~ s)
  expect_equal(names(coef(f)), c("u", "s", "u:s")); expect_length(unique(f@strata), 2L)
  o <- landmark(Event(time, status) ~ u + offset(x / 10), d, landmarks = 0:2, horizon = 2, model = "fg", landmark_effect = ~ s)
  expect_equal(names(coef(o)), c("u", "s", "u:s")); expect_length(o@offset, o@n_stacked)
})
test_that("predictions of the cause-specific supermodel are named by the time since the landmark", {
  f <- landmark(Event(time, status) ~ u, .lm_data(), landmarks = 0:2, horizon = 2, model = "csc")
  expect_equal(colnames(predict(f, data.frame(u = 0), landmark = 1, times = c(1, 2))), c("t=1", "t=2"))
})
test_that("update(), summary() and methods_used() of a supermodel speak of the landmark analysis, not of the stacked data", {
  d <- .lm_data()
  for (m in c("fg", "csc", "binom")) {
    f <- landmark(Event(time, status) ~ u + x, d, landmarks = 0:2, horizon = 2, model = m, landmark_effect = ~ s)
    b <- landmark(Event(time, status) ~ u, d, landmarks = 0:2, horizon = 2, model = m, landmark_effect = ~ s)
    expect_equal(coef(update(f, . ~ . - x)), coef(b), tolerance = 1e-12)
    expect_equal(update(f, landmarks = c(0, 1))@landmarks, c(0, 1))
    for (out in list(utils::capture.output(print(f, level = 0.9)), summary(f, level = 0.9)@text)) {
      expect_match(out[1L], "Landmark supermodel"); expect_match(out[2L], "Landmarks: 0, 1, 2")
      expect_true(any(grepl("Stacked rows: ", out)) && any(grepl("90% CI", out)))
      expect_false(any(grepl("\\.lm_|cif_plot|ph_test|^  Subjects:", out)))
    }
    used <- as.data.frame(methods_used(f)); used <- stats::setNames(used[[2L]], used[[1L]])
    expect_equal(used[["formula"]], "Event(time, status) ~ u + x"); expect_equal(used[["landmark_effect"]], "~s")
    expect_false(any(grepl(".lm_", used, fixed = TRUE)))
  }
})
