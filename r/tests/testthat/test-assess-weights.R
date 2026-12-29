skip_on_cran()   # time on CRAN; the continuous integration runs every test file
# Case weights and clusters in assess() and the evaluators (docs/ASSESS_WEIGHTS_CLUSTER.md).
.aw_data <- function(n = 240, seed = 3) {
  set.seed(seed)
  x <- rnorm(n); t1 <- rexp(n, 0.2 * exp(0.5 * x)); t2 <- rexp(n, 0.08); cc <- runif(n, 0, 8)
  d <- data.frame(id = seq_len(n), x = x, time = pmin(t1, t2, cc), w = sample(1:3, n, TRUE))
  d$status <- ifelse(d$time == cc, 0L, ifelse(d$time == t1, 1L, 2L))
  d
}
.aw_risk <- function(dd) risk_input(1 - exp(-outer(0.2 * exp(0.5 * dd$x), c(1.5, 3, 5))), times = c(1.5, 3, 5))
.aw_cols <- function(a, b, skip = "calib_error") {
  ta <- as.data.frame(a); tb <- as.data.frame(b)
  num <- setdiff(names(ta)[vapply(ta, is.numeric, NA)], skip)
  max(vapply(num, function(v) max(abs(ta[[v]] - tb[[v]]), na.rm = TRUE), 0))
}

test_that("integer case weights equal repeated rows (estimates and cluster-robust standard errors)", {
  d <- .aw_data(); e <- d[rep(seq_len(nrow(d)), d$w), ]; rownames(e) <- NULL
  m <- c("brier", "auc", "calibration", "ibs", "slope")
  aw <- assess(.aw_risk(d), time = "time", status = "status", data = d, weights = "w", measures = m)
  ae <- assess(.aw_risk(e), time = "time", status = "status", data = e, cluster = "id", measures = m)
  expect_lt(.aw_cols(aw, ae), 1e-10)
  expect_lt(max(abs(unlist(as.data.frame(aw, what = "integrated")[-1L]) - unlist(as.data.frame(ae, what = "integrated")[-1L])), na.rm = TRUE), 1e-10)
  expect_lt(max(abs(unlist(aw@slope[c("slope", "se")]) - unlist(ae@slope[c("slope", "se")]))), 1e-8)
})

test_that("unit weights and singleton clusters reproduce the unweighted results", {
  d <- .aw_data(); n <- nrow(d)
  m <- c("brier", "auc", "calibration", "ibs")
  a0 <- assess(.aw_risk(d), time = "time", status = "status", data = d, measures = m)
  a1 <- assess(.aw_risk(d), time = "time", status = "status", data = d, weights = rep(1, n), cluster = seq_len(n), measures = m)
  expect_lt(.aw_cols(a0, a1), 1e-12)
})

test_that("weights and clusters work with the concordance index, the ROC curve and the decision curve", {
  d <- .aw_data(); e <- d[rep(seq_len(nrow(d)), d$w), ]; rownames(e) <- NULL
  for (meth in c("harrell", "uno")) for (tc in c("control", "exclude")) {
    cw <- cindex(d$x, d$time, d$status, method = meth, weights = d$w, tied_censoring = tc)
    ce <- cindex(e$x, e$time, e$status, method = meth, cluster = e$id, tied_censoring = tc)
    expect_equal(cw$concordance, ce$concordance, tolerance = 1e-12)
    expect_equal(cw$se, ce$se, tolerance = 1e-9)
  }
  aw <- assess(.aw_risk(d), time = "time", status = "status", data = d, weights = "w", measures = c("roc", "decision"))
  ae <- assess(.aw_risk(e), time = "time", status = "status", data = e, measures = c("roc", "decision"))
  expect_equal(aw@roc[[1L]]$sensitivity, ae@roc[[1L]]$sensitivity, tolerance = 1e-12)
  expect_equal(aw@decision$table$net_benefit, ae@decision$table$net_benefit, tolerance = 1e-12)
})

test_that("clusters change only the standard errors, and unequal clusters change them", {
  d <- .aw_data(); n <- nrow(d)
  a0 <- assess(.aw_risk(d), time = "time", status = "status", data = d, measures = c("brier", "auc"))
  ac <- assess(.aw_risk(d), time = "time", status = "status", data = d, cluster = rep(seq_len(n / 2), each = 2), measures = c("brier", "auc"))
  expect_equal(as.data.frame(a0)$brier, as.data.frame(ac)$brier)
  expect_equal(as.data.frame(a0)$auc, as.data.frame(ac)$auc)
  expect_false(isTRUE(all.equal(as.data.frame(a0)$brier_se, as.data.frame(ac)$brier_se)))
  few <- assess(.aw_risk(d), time = "time", status = "status", data = d, cluster = rep(1:12, each = n / 12), measures = "brier")
  expect_true(any(grepl("12 clusters", few@notes)) && any(grepl("anti-conservative", few@notes)))
  expect_false(any(grepl("anti-conservative", ac@notes)))
})

test_that("weighted weights and clusters are checked with clear messages", {
  d <- .aw_data(); n <- nrow(d)
  go <- function(...) assess(.aw_risk(d), time = "time", status = "status", data = d, ...)
  expect_error(go(weights = c(-1, rep(1, n - 1))), "non-negative")
  expect_error(go(weights = rep(0, n)), "every weight is zero")
  expect_error(go(weights = 1:3), "one value per subject")
  expect_error(go(weights = "nope"), "not a column of data")
  expect_error(go(cluster = rep(1, n)), "at least two clusters")
  expect_error(go(cluster = c(NA, rep(1:2, length.out = n - 1))), "missing values")
})

test_that("weights and clusters follow the landmark subset", {
  d <- .aw_data(400); d$time[d$time < 0.05] <- 0.05
  r <- risk_input(1 - exp(-0.2 * exp(0.5 * d$x)), times = 2)
  a <- assess(r, time = "time", status = "status", data = d, landmark = 0.5, weights = "w", cluster = "id", measures = c("brier", "auc"))
  keep <- d$time > 0.5
  b <- assess(risk_input((1 - exp(-0.2 * exp(0.5 * d$x)))[keep], times = 2), time = d$time[keep] - 0.5, status = d$status[keep], weights = d$w[keep],
              cluster = d$id[keep], measures = c("brier", "auc"))
  expect_equal(as.data.frame(a)$brier, as.data.frame(b)$brier, tolerance = 1e-12)
  expect_equal(as.data.frame(a)$brier_se, as.data.frame(b)$brier_se, tolerance = 1e-12)
})

test_that("the weighted smooth calibration equals survival::coxph with weights and Efron ties", {
  skip_if_not_installed("survival"); skip_if_not_installed("splines")
  d <- .aw_data(); d$status <- as.integer(d$status == 1L)
  r3 <- 1 - exp(-3 * 0.2 * exp(0.5 * d$x))
  lp <- log(-log1p(-pmin(pmax(r3, 1e-10), 1 - 1e-10)))
  cal <- calibration(d$time, d$status, r3, 3, weights = d$w)
  rl <- rep(lp, d$w)
  ns <- unclass(splines::ns(lp, knots = quantile(rl, 0.5, type = 7), Boundary.knots = quantile(rl, c(0.1, 0.9), type = 7)))
  bd <- data.frame(time = d$time, status = d$status, b1 = ns[, 1], b2 = ns[, 2])
  m <- survival::coxph(survival::Surv(time, status) ~ b1 + b2, data = bd, weights = d$w, ties = "efron")
  bh <- survival::basehaz(m, centered = FALSE)
  H0 <- approx(bh$time, bh$hazard, xout = 3, method = "constant", f = 0, rule = 2)$y
  obs <- 1 - exp(-H0 * exp(as.vector(ns %*% coef(m))))
  expect_equal(attr(cal, "ici"), sum(d$w * abs(obs - r3)) / sum(d$w), tolerance = 1e-9)
})

test_that("the weighted smooth calibration uses Efron ties also when times are tied, and unit weights equal the unweighted fit", {
  skip_if_not_installed("survival"); skip_if_not_installed("splines")
  d <- .aw_data(300); d$status <- as.integer(d$status == 1L); d$time <- round(d$time, 1) + 0.1
  r3 <- 1 - exp(-3 * 0.2 * exp(0.5 * d$x))
  lp <- log(-log1p(-pmin(pmax(r3, 1e-10), 1 - 1e-10)))
  expect_gt(sum(duplicated(d$time[d$status == 1L])), 5L)
  c1 <- calibration(d$time, d$status, r3, 3, weights = rep(1, nrow(d)))
  c0 <- calibration(d$time, d$status, r3, 3)
  expect_equal(attr(c1, "ici"), attr(c0, "ici"), tolerance = 1e-10)
  cw <- calibration(d$time, d$status, r3, 3, weights = d$w)
  rl <- rep(lp, d$w)
  ns <- unclass(splines::ns(lp, knots = quantile(rl, 0.5, type = 7), Boundary.knots = quantile(rl, c(0.1, 0.9), type = 7)))
  bd <- data.frame(time = d$time, status = d$status, b1 = ns[, 1], b2 = ns[, 2])
  m <- survival::coxph(survival::Surv(time, status) ~ b1 + b2, data = bd, weights = d$w, ties = "efron")
  bh <- survival::basehaz(m, centered = FALSE)
  H0 <- approx(bh$time, bh$hazard, xout = 3, method = "constant", f = 0, rule = 2)$y
  obs <- 1 - exp(-H0 * exp(as.vector(ns %*% coef(m))))
  expect_equal(attr(cw, "ici"), sum(d$w * abs(obs - r3)) / sum(d$w), tolerance = 1e-8)
})

test_that("se = estimated includes the estimation of the Kaplan-Meier censoring weights: Score, repeated rows, conservative form", {
  d <- .aw_data(500, 9); e <- d[rep(seq_len(nrow(d)), d$w), ]; rownames(e) <- NULL
  m <- c("brier", "auc", "ibs")
  ae <- assess(.aw_risk(d), time = "time", status = "status", data = d, measures = m)                      # default: estimated
  ac <- assess(.aw_risk(d), time = "time", status = "status", data = d, measures = m, se = "conservative")
  expect_true(all(as.data.frame(ae)$brier_se <= as.data.frame(ac)$brier_se + 1e-12) && any(as.data.frame(ae)$brier_se < as.data.frame(ac)$brier_se - 1e-6))
  expect_equal(as.data.frame(ae)$brier, as.data.frame(ac)$brier)                                           # the estimates do not change
  expect_true(any(grepl("include the estimation of the censoring distribution [(]marginal Kaplan-Meier", ae@notes)))
  expect_true(any(grepl("take the censoring weights as known", ac@notes)))
  for (s in c("estimated", "conservative")) {                                                              # weights = repeated rows with cluster
    aw <- assess(.aw_risk(d), time = "time", status = "status", data = d, weights = "w", measures = m, se = s)
    ar <- assess(.aw_risk(e), time = "time", status = "status", data = e, cluster = "id", measures = m, se = s)
    expect_lt(.aw_cols(aw, ar), 1e-10)
    expect_lt(max(abs(unlist(as.data.frame(aw, what = "integrated")[-1L]) - unlist(as.data.frame(ar, what = "integrated")[-1L])), na.rm = TRUE), 1e-10)
  }
  skip_if_not_installed("riskRegression")
  tms <- c(1.5, 3, 5); R <- 1 - exp(-outer(0.2 * exp(0.5 * d$x), tms))
  for (cons in c(FALSE, TRUE)) {
    sc <- suppressWarnings(riskRegression::Score(list(m = R), formula = Hist(time, status) ~ 1, data = d, times = tms, cause = 1, metrics = c("Brier", "AUC"),
                                                  null.model = FALSE, conservative = cons, cens.model = "km"))
    a <- as.data.frame(if (cons) ac else ae)
    expect_lt(max(abs(a$brier_se - sc$Brier$score$se)), 1e-9)
    expect_lt(max(abs(a$auc_se - sc$AUC$score$se)), 1e-9)
  }
})

test_that("brier_score() and auc_t() take case weights and clusters and the se_type of assess()", {
  d <- .aw_data(400, 4); e <- d[rep(seq_len(nrow(d)), d$w), ]; rownames(e) <- NULL
  r <- 1 - exp(-3 * 0.2 * exp(0.5 * d$x)); re <- r[rep(seq_len(nrow(d)), d$w)]
  d$status <- ifelse(d$status == 2L, 1L, d$status); e$status <- ifelse(e$status == 2L, 1L, e$status)
  bw <- brier_score(d$time, d$status, r, 3, se = TRUE, weights = d$w); be <- brier_score(e$time, e$status, re, 3, se = TRUE, cluster = e$id)
  expect_equal(bw, be, tolerance = 1e-9)
  aw <- auc_t(d$time, d$status, r, 3, se = TRUE, weights = d$w); ae <- auc_t(e$time, e$status, re, 3, se = TRUE, cluster = e$id)
  expect_equal(aw, ae, tolerance = 1e-9)
  a <- as.data.frame(assess(risk_input(r, times = 3), time = "time", status = "status", data = d, weights = "w", measures = c("brier", "auc")))
  expect_equal(unname(bw[c("brier", "se")]), c(a$brier, a$brier_se), tolerance = 1e-12)
  bc <- brier_score(d$time, d$status, r, 3, se = TRUE, se_type = "conservative")
  expect_gt(bc[["se"]], brier_score(d$time, d$status, r, 3, se = TRUE)[["se"]] - 1e-12)
  expect_equal(brier_score(d$time, d$status, r, 3)[["brier"]], brier_score(d$time, d$status, r, 3, weights = rep(1, nrow(d)))[["brier"]], tolerance = 1e-12)
})
