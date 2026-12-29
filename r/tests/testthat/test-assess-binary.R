skip_on_cran()   # time on CRAN; the continuous integration runs every test file
# assess(outcome = ): probabilities of a binary outcome, against formulas written here and stats::glm.
gap <- function(a, b) max(abs(as.numeric(a) - as.numeric(b)))
exact <- glm.control(1e-14, 100)
make_binary <- function(n = 300, seed = 1) {
  set.seed(seed); d <- data.frame(x = rnorm(n), z = rnorm(n)); d$y <- rbinom(n, 1, plogis(-0.7 + d$x)); d$w <- sample(0:3, n, TRUE); d$cl <- sample(30, n, TRUE)
  d$A <- plogis(-0.5 + 1.4 * d$x); d$B <- plogis(-0.7 + 0.5 * d$z); d
}
test_that("the measures equal their formulas and logistic models of glm()", {
  d <- make_binary(); y <- d$y; a <- assess(d[c("A", "B")], outcome = "y", data = d); tb <- a@table; m1 <- sum(y); m0 <- sum(1 - y)
  loss <- (y - as.matrix(d[c("A", "B")]))^2
  expect_lt(gap(tb$brier, colMeans(loss)), 1e-14); expect_lt(gap(tb$ipa, 1 - colMeans(loss) / (mean(y) * (1 - mean(y)))), 1e-13)
  # DeLong, DeLong & Clarke-Pearson (1988): placements of the cases and of the controls
  place <- lapply(d[c("A", "B")], function(p) { K <- outer(p[y == 1], p[y == 0], function(u, v) (u > v) + 0.5 * (u == v)); list(auc = mean(K), case = rowMeans(K), control = colMeans(K)) })
  V <- cov(sapply(place, `[[`, "case")) / m1 + cov(sapply(place, `[[`, "control")) / m0
  expect_lt(gap(tb$auc, sapply(place, `[[`, "auc")), 1e-14); expect_lt(gap(tb$auc_se, sqrt(diag(V))), 1e-14)
  z <- (place$B$auc - place$A$auc) / sqrt(V[1, 1] + V[2, 2] - 2 * V[1, 2]); expect_lt(gap(tb$auc_diff_p[2], 2 * pnorm(-abs(z))), 1e-14)
  for (k in 1:2) {
    p <- d[[c("A", "B")[k]]]; lp <- qlogis(p); s <- summary(glm(y ~ lp, binomial, control = exact))$coefficients; s0 <- summary(glm(y ~ offset(lp), family = binomial, control = exact))$coefficients
    expect_lt(gap(c(a@slope$slope[k], a@slope$se[k], a@slope$in_the_large[k], a@slope$in_the_large_se[k]), c(s[2, 1:2], s0[1:2])), 1e-7)
    q <- quantile(lp, c(.1, .5, .9)); cube <- function(u) pmax(u, 0)^3
    sp <- (cube(lp - q[1]) - cube(lp - q[2]) * (q[3] - q[1]) / (q[3] - q[2]) + cube(lp - q[3]) * (q[2] - q[1]) / (q[3] - q[2])) / (q[3] - q[1])^2
    e <- abs(fitted(glm(y ~ lp + sp, binomial, control = exact)) - p); expect_lt(gap(tb[k, c("ici", "e50", "e90")], c(mean(e), quantile(e, c(.5, .9)))), 1e-8)
  }
  g <- as.data.frame(a@decision); t <- 0.3; pos <- d$A >= t
  expect_equal(g$net_benefit[g$model == "A" & abs(g$threshold - t) < 1e-9], mean(pos & y == 1) - mean(pos & y == 0) * t / (1 - t), tolerance = 1e-13)
})
test_that("weights are repeated rows and the kinds of outcome agree", {
  d <- make_binary(); i <- rep(seq_len(nrow(d)), d$w); m <- c("brier", "auc", "calibration", "slope"); est <- c("brier", "ipa", "auc", "oe", "ici", "e50", "e90", "slope")
  expect_lt(gap(unlist(assess(d$A, outcome = "y", data = d, weights = "w", measures = m)@table[est]), unlist(assess(d$A[i], outcome = d$y[i], measures = m)@table[est])), 1e-12)
  one <- assess(d$A, outcome = d$y, measures = m)
  for (o in list(d$y == 1, factor(d$y, labels = c("no", "yes")))) expect_identical(assess(d$A, outcome = o, measures = m)@table, one@table)
  expect_identical(assess(d$A, outcome = factor(d$y, labels = c("no", "yes")))@outcome$case, "yes")
  expect_identical(assess(risk_input(d$A, times = 3), outcome = d$y, measures = m)@table, one@table)
})
test_that("models, validation, blocks, prints and figures work without a time", {
  d <- make_binary(); fit <- function(d) glm(y ~ x, binomial, d)
  for (v in c("cv", "bootstrap")) {
    a <- assess(fit(d), outcome = "y", data = d, validation = v, fit = fit, B = 20, seed = 1, measures = c("brier", "auc", "calibration", "slope", "threshold"), cutoffs = 0.3)
    expect_false("time" %in% names(a@validation$table)); expect_true(all(is.finite(a@validation$table$auc_validated)))
  }
  expect_equal(assess(fit(d), outcome = "y", data = d)@table$brier, mean((d$y - fitted(fit(d)))^2), tolerance = 1e-12)
  a <- assess(d[c("A", "B")], outcome = "y", data = d, calibration_band = 20, seed = 2)
  for (w in c("table", "calibration", "decision", "roc", "slope", "differences")) expect_false("time" %in% names(as.data.frame(a, what = w)), info = w)
  text <- capture.output(print(a)); expect_false(any(grepl("time ?[=0-9]|censor|NA", text))); expect_true(any(grepl("Calibration in the large", text)))
  f <- tempfile(fileext = ".pdf"); grDevices::pdf(f); on.exit({ grDevices::dev.off(); unlink(f) })
  for (w in c("calibration", "brier", "auc", "roc", "risk", "decision")) {
    expect_no_error(plot(a, what = w)); expect_no_error(plot(a, what = w, title = NULL, caption = NULL, legend = FALSE, reference = FALSE))
    if (requireNamespace("ggplot2", quietly = TRUE)) expect_no_error(print(ggplot2::autoplot(a, what = w)))
  }
})
test_that("a constant or separating prediction gives missing values with a note", {
  y <- rep(0:1, c(30, 20)); a <- assess(rep(0.4, 50), outcome = y); expect_true(is.na(a@table$slope) && is.na(a@table$ici)); expect_equal(a@table$auc, 0.5); expect_match(paste(a@notes, collapse = " "), "same predicted probability")
  s <- assess(ifelse(y == 1, 0.9, 0.1) + (1:50) / 1000, outcome = y); expect_true(is.na(s@table$slope)); expect_equal(s@table$auc, 1)
  expect_warning(assess(1 - plogis(2 * y + (1:50) / 50), outcome = y, measures = "auc"), "LOWER predicted")
})
test_that("what has no meaning for a binary outcome is refused", {
  d <- make_binary(); d$time <- rexp(300); p <- d$A
  for (a in list(list(times = 1), list(time = d$time), list(cause = 1), list(tau = 2), list(landmark = 1), list(censoring = "km"), list(check_censoring = FALSE), list(se = "conservative"), list(beyond = "drop"), list(cindex_method = "uno")))
    expect_error(do.call(assess, c(list(p, outcome = d$y), a)), paste0("no time and no censoring, so ", names(a)), info = names(a))
  for (m in c("ibs", "cindex", "d")) expect_error(assess(p, outcome = d$y, measures = m), "no meaning for a binary outcome")
  expect_error(assess(cox(Event(time, y) ~ x, d), outcome = "y", data = d), "a binary outcome has no time"); expect_error(assess(p, outcome = d$x), "binary"); expect_error(assess(p, outcome = d$y[-1]), "300 predicted probabilities but 299")
  expect_error(assess(2 * p, outcome = d$y), "not probabilities"); expect_error(assess(p, outcome = rep(1, 300)), "one case and one control"); expect_error(assess(p), "outcome = for a binary outcome")
  for (v in list(2, -1, NA_real_, "a")) expect_error(assess(p, outcome = d$y, measures = "brier", thresholds = v), "thresholds must be")
  expect_error(assess(p, outcome = replace(d$y, 3, NA)), "missing"); expect_error(assess(list(p, "A"), outcome = d$y), "element 2 of x"); expect_error(assess(risk_input(cbind(p / 2, p), times = 1:2), outcome = d$y), "2 times")
})
test_that("a risk equal to a threshold up to rounding is at the threshold", {
  p <- c(0.35, 0.35, 0.4, 0.5, 0.01); tm <- c(1, 2, 1, 2, 2); s <- rep(1L, 5); expect_false(35 * 0.01 == 0.35)
  expect_equal(decision_curve(p, tm, s, t = 1.5, thresholds = 35 * 0.01)$table$net_benefit[1], 2 / 5 - 2 / 5 * 0.35 / 0.65, tolerance = 1e-13)
  at <- function(q) as.data.frame(assess(p, outcome = 2 - tm, measures = "threshold", cutoffs = q, B = 20, seed = 1), what = "threshold")$sens; expect_identical(at(35 * 0.01), at(0.35))
})
test_that("the test of the censoring uses the independent columns when some are collinear", {
  set.seed(8); n <- 400; x <- rnorm(n); a <- rexp(n, 0.3); e <- rexp(n, 0.3 * exp(1.2 * x)); d <- data.frame(time = pmin(a, e), status = as.integer(a <= e), x = x, g = factor(rep(c("a", "b"), n / 2)))
  note <- function(d) grep("censoring depends", assess(risk_input(plogis(x), times = 1), time = "time", status = "status", data = d, measures = "brier")@notes, value = TRUE)
  expect_length(note(d), 1L); expect_identical(note(cbind(d, back = 1 - 2 * x)), note(d))
})
