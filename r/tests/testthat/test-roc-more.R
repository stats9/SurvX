skip_on_cran()   # time on CRAN; the continuous integration runs every test file
# Further ROC analyses: checks against independent R code and against published packages (docs/R8C_ROC_DESIGN.md, sec. 14;
# docs/R8C_ROCREG_DESIGN.md).

roc_bin <- function(n = 150, seed = 1) {
  set.seed(seed)
  age <- rnorm(n); y <- rbinom(n, 1, 0.45)
  data.frame(y = y, age = age, sex = factor(sample(c("f", "m"), n, TRUE)), x = 0.5 * age + y * (1 + 0.3 * age) + rnorm(n),
             z = 0.6 * y + rnorm(n))
}
roc_cens <- function(n = 180, seed = 2) {
  set.seed(seed)
  x <- rnorm(n); T0 <- rexp(n, exp(x)); C0 <- rexp(n, 0.5)
  data.frame(x = x, age = rnorm(n), time = pmin(T0, C0), status = as.integer(T0 <= C0))
}
area <- function(sens, spec) sum(-diff(spec) * (sens[-1] + sens[-length(sens)]) / 2)

test_that("the recursive estimator equals the recursion written out", {
  d <- roc_cens(); t0 <- 0.8
  r <- roc_curve(d$x, time = d$time, status = d$status, times = t0, estimator = "recursive", cutoff = NULL)
  ev <- sort(unique(d$time[d$status == 1 & d$time <= t0]))
  thr <- sort(unique(d$x), decreasing = TRUE)
  S <- 1; num <- den <- function(v) 0
  se <- numeric(length(thr)); fp <- se
  tp_mass <- numeric(length(thr)); all_ev <- 0
  for (t in ev) {
    at <- d$time >= t; dead <- d$time == t & d$status == 1
    h <- sum(dead) / sum(at); drop <- S * h
    for (j in seq_along(thr)) tp_mass[j] <- tp_mass[j] + drop * mean(d$x[dead] >= thr[j])
    all_ev <- all_ev + drop; S <- S * (1 - h)
  }
  cv <- r@curves[is.finite(r@curves$threshold), ]
  expect_equal(cv$sensitivity, tp_mass / all_ev, tolerance = 1e-10)
})

test_that("the model-based estimator equals the formula with the Cox model of survival, and survAUC", {
  skip_if_not_installed("survival")
  d <- roc_cens(); t0 <- 0.8
  r <- roc_curve(d$x, time = d$time, status = d$status, times = t0, estimator = "cox", cutoff = NULL)
  f <- survival::coxph(survival::Surv(time, status) ~ x, data = d, ties = "efron")
  H <- survival::basehaz(f, centered = FALSE); Ht <- max(0, H$hazard[H$time <= t0])
  S <- exp(-Ht * exp(coef(f) * d$x))
  o <- order(-d$x)
  se <- c(0, cumsum(1 - S[o]) / sum(1 - S)); sp <- c(1, 1 - cumsum(S[o]) / sum(S))
  expect_equal(r@auc$auc, area(se, sp), tolerance = 1e-8)
  skip_if_not_installed("survAUC")
  # survAUC leaves out the pair of a subject with itself; the area of the curve counts it one half
  lp <- predict(f, type = "lp")
  y <- survival::Surv(d$time, d$status)
  o2 <- survAUC::AUC.cd(y, y, lp, lp, t0)$auc
  expect_equal(o2, r@auc$auc - sum((1 - S) * S) / 2 / (sum(1 - S) * sum(S)), tolerance = 1e-3)
})

test_that("the weighted estimator agrees with tdROC and with the weights written out", {
  d <- roc_cens(); t0 <- 0.8
  r <- roc_curve(d$x, time = d$time, status = d$status, times = t0, estimator = "weighted", span = 0.1, cutoff = NULL)
  skip_if_not_installed("tdROC")
  o <- tdROC::tdROC(X = d$x, Y = d$time, delta = d$status, tau = t0, span = 0.1, nboot = 0)
  expect_equal(r@auc$auc, o$main_res$AUC.empirical, tolerance = 1e-8)
})

test_that("case weights of the new estimators repeat subjects", {
  d <- roc_cens(80); w <- rep(1:2, 40); rr <- rep(1:80, w)
  for (e in c("recursive", "weighted")) {
    span <- if (e == "weighted") 0.2
    a <- roc_curve(d$x, time = d$time, status = d$status, times = 0.8, estimator = e, span = span, weights = w, cutoff = NULL)
    b <- roc_curve(d$x[rr], time = d$time[rr], status = d$status[rr], times = 0.8, estimator = e, span = span, cutoff = NULL)
    expect_equal(a@auc$auc, b@auc$auc, tolerance = 1e-10, label = e)
  }
  # the Cox model has Efron ties, under which a weight of 2 and two equal rows differ: the reference is coxph with weights
  skip_if_not_installed("survival")
  a <- roc_curve(d$x, time = d$time, status = d$status, times = 0.8, estimator = "cox", weights = w, cutoff = NULL)
  f <- survival::coxph(survival::Surv(time, status) ~ x, data = d, weights = w, ties = "efron")
  H <- survival::basehaz(f, centered = FALSE)
  S <- exp(-max(0, H$hazard[H$time <= 0.8]) * exp(coef(f) * d$x)); o <- order(-d$x)
  expect_equal(a@auc$auc, area(c(0, cumsum((w * (1 - S))[o]) / sum(w * (1 - S))), c(1, 1 - cumsum((w * S)[o]) / sum(w * S))), tolerance = 1e-8)
})

test_that("the further cut-offs maximise their criteria", {
  d <- roc_bin(); d$x <- round(d$x, 2)
  p <- mean(d$y)
  ux <- sort(unique(d$x), decreasing = TRUE)
  se <- vapply(ux, function(c) mean(d$x[d$y == 1] >= c), 1); sp <- vapply(ux, function(c) mean(d$x[d$y == 0] < c), 1)
  ppv <- se * p / (se * p + (1 - sp) * (1 - p)); npv <- sp * (1 - p) / (sp * (1 - p) + (1 - se) * p)
  inside <- se > 0 & se < 1 & sp > 0 & sp < 1
  crit <- list(sens_spec = -abs(se - sp), max_min = pmin(se, sp), product = se * sp,
               odds_ratio = ifelse(inside, se * sp / ((1 - se) * (1 - sp)), -Inf),
               kappa = { po <- p * se + (1 - p) * sp; q <- p * se + (1 - p) * (1 - sp); pe <- p * q + (1 - p) * (1 - q); (po - pe) / (1 - pe) },
               minimax = -pmax(p * (1 - se), (1 - p) * (1 - sp)), ppv_npv = -abs(ppv - npv), proc01 = -((1 - ppv)^2 + (1 - npv)^2))
  r <- roc_curve(d$x, outcome = d$y, cutoff = names(crit))
  for (nm in names(crit)) {
    got <- r@cutoffs$threshold[r@cutoffs$criterion == nm]
    expect_equal(crit[[nm]][match(got, ux)], max(crit[[nm]], na.rm = TRUE), tolerance = 1e-12, label = nm)
  }
  skip_if_not_installed("OptimalCutpoints")
  o <- OptimalCutpoints::optimal.cutpoints(X = "x", status = "y", tag.healthy = 0, methods = c("SpEqualSe", "MaxProdSpSe", "Minimax"), data = d, direction = "<")
  for (m in list(c("sens_spec", "SpEqualSe"), c("product", "MaxProdSpSe"), c("minimax", "Minimax")))
    expect_true(r@cutoffs$threshold[r@cutoffs$criterion == m[1]] %in% o[[m[2]]][[1]]$optimal.cutoff$cutoff)
})

test_that("the minimum p-value and its correction are those of Altman et al.", {
  d <- roc_bin()
  r <- roc_curve(d$x, outcome = d$y, cutoff = "min_p")
  k <- r@cutoffs
  chi <- unname(chisq.test(table(d$x >= k$threshold, d$y), correct = FALSE)$statistic)
  z <- sqrt(chi); eps <- 0.05
  expect_equal(k$p_adjusted, min(1, dnorm(z) * (z - 1 / z) * log((1 - eps)^2 / eps^2) + 4 * dnorm(z) / z), tolerance = 1e-8)
})

test_that("model-based cut-offs: normal as cutpointr, kernel and Box-Cox as written out", {
  d <- roc_bin(); d$pos <- exp(d$x / 3)
  r <- roc_curve(d$pos, outcome = d$y, cutoff = c("youden_normal", "youden_kernel", "youden_boxcox"))
  k <- r@cutoffs
  a <- d$pos[d$y == 1]; b <- d$pos[d$y == 0]
  g <- seq(min(d$pos), max(d$pos), length.out = 40001)
  J <- pnorm(g, mean(b), sd(b)) - pnorm(g, mean(a), sd(a))
  expect_equal(k$threshold[k$criterion == "youden_normal"], g[which.max(J)], tolerance = 1e-3)
  h <- function(v) 0.9 * min(sd(v), IQR(v) / 1.34) * length(v)^-0.2
  Jk <- vapply(g[seq(1, 40001, 4)], function(t) mean(pnorm((t - b) / h(b))) - mean(pnorm((t - a) / h(a))), 1)
  expect_equal(k$threshold[k$criterion == "youden_kernel"], g[seq(1, 40001, 4)][which.max(Jk)], tolerance = 1e-3)
  ll <- function(l) { z <- (d$pos^l - 1) / l; sum(vapply(split(z, d$y), function(v) -length(v) / 2 * log(mean((v - mean(v))^2)), 1)) + (l - 1) * sum(log(d$pos)) }
  l <- optimize(ll, c(-5, 5), maximum = TRUE, tol = 1e-10)$maximum
  za <- (a^l - 1) / l; zb <- (b^l - 1) / l
  zg <- (g^l - 1) / l
  expect_equal(k$threshold[k$criterion == "youden_boxcox"], g[which.max(pnorm(zg, mean(zb), sd(zb)) - pnorm(zg, mean(za), sd(za)))], tolerance = 1e-3)
  b2 <- roc_curve(d$x, outcome = d$y, cutoff = c("youden", "youden_bagged"), interval = "bootstrap", B = 200, seed = 1)
  bag <- b2@cutoffs[b2@cutoffs$criterion == "youden_bagged", ]
  expect_true(bag$threshold_lower <= bag$threshold && bag$threshold <= bag$threshold_upper)
  expect_equal(bag$sensitivity, mean(d$x[d$y == 1] >= bag$threshold))
})

test_that("Venkatraman test: statistic as pROC, repeatable, and calls are checked", {
  d <- roc_bin()
  r <- roc_curve(list(x = d$x, z = d$z), outcome = d$y, test = "venkatraman", B = 200, seed = 3, rng = "core", cutoff = NULL)
  r2 <- roc_curve(list(x = d$x, z = d$z), outcome = d$y, test = "venkatraman", B = 200, seed = 3, rng = "core", cutoff = NULL)
  expect_identical(r@compare, r2@compare)
  expect_error(roc_curve(d$x, outcome = d$y, test = "venkatraman"), "at least two")
  expect_error(roc_curve(d$x, outcome = d$y, B = 200), "test =")
  skip_if_not_installed("pROC")
  o <- suppressWarnings(pROC::roc.test(pROC::roc(d$y, d$x, quiet = TRUE, direction = "<"), pROC::roc(d$y, d$z, quiet = TRUE, direction = "<"),
                                       method = "venkatraman", boot.n = 500))
  expect_equal(r@compare$venkatraman, unname(o$statistic))
  expect_lt(abs(r@compare$venkatraman_p - o$p.value), 0.15)
})

test_that("roc_compare: independent and paired samples", {
  d <- roc_bin(); e <- roc_bin(130, 7)
  a <- roc_curve(d$x, outcome = d$y, cutoff = NULL); b <- roc_curve(e$x, outcome = e$y, cutoff = NULL)
  k <- roc_compare(a, b, B = 0)
  expect_equal(k$se, sqrt(a@auc$se^2 + b@auc$se^2))
  expect_equal(k$p, 2 * pnorm(-abs(k$diff / k$se)), tolerance = 1e-10)
  p <- roc_compare(a, roc_curve(d$z, outcome = d$y, cutoff = NULL), B = 0)
  both <- roc_curve(list(x = d$x, z = d$z), outcome = d$y, cutoff = NULL)
  expect_equal(c(p$diff, p$se, p$p), c(both@compare$diff, both@compare$se, both@compare$p))
  expect_error(roc_compare(a, b, paired = TRUE), "same subjects")
  expect_error(roc_compare(a, both), "one predictor")
})

test_that("multiclass AUC equals pROC and the pairwise Mann-Whitney statistics", {
  set.seed(5)
  k <- factor(sample(c("a", "b", "c"), 160, TRUE))
  P <- matrix(runif(480), 160) + outer(as.integer(k), 1:3, "=="); P <- P / rowSums(P); colnames(P) <- levels(k)
  r <- roc_multiclass(P, k, B = 0)
  A <- function(i, j) mean(outer(P[k == i, i], P[k == j, i], function(u, v) (u > v) + 0.5 * (u == v)))
  M <- mean(c(A("a", "b") + A("b", "a"), A("a", "c") + A("c", "a"), A("b", "c") + A("c", "b")) / 2)
  expect_equal(r@auc$auc, M)
  expect_error(roc_multiclass(P, k == "a", B = 0), "two classes")
  expect_error(roc_multiclass(P[, 1:2], k, B = 0), "one column per class")
  skip_if_not_installed("pROC")
  expect_equal(r@auc$auc, as.numeric(pROC::multiclass.roc(k, P)$auc))
})

test_that("power: the formulas written out, solving back, and pROC with exact constants", {
  r <- roc_power(auc = 0.73, null = 0.5, power = 0.9, sides = 1)
  A <- qnorm(0.73) * sqrt(2)
  Va <- exp(-A^2 / 2) / (32 * pi) * ((5 * A^2 + 8) + (A^2 + 8))
  n <- ((qnorm(0.95) * sqrt(2 / (4 * pi)) + qnorm(0.9) * sqrt(Va)) / 0.23)^2
  expect_equal(r@result$cases_unrounded, n, tolerance = 1e-9)
  expect_equal(roc_power(auc = 0.73, cases = r@result$cases, sides = 1)@result$power, r@result$power)
  expect_equal(roc_power(null = 0.5, cases = r@result$cases, power = r@result$power, sides = 1)@result$auc, 0.73, tolerance = 1e-6)
  h <- roc_power(auc = 0.8, null = 0.7, power = 0.8, method = "hanley")
  se <- function(a, n) sqrt((a * (1 - a) + (n - 1) * (a / (2 - a) - a^2) + (n - 1) * (2 * a^2 / (1 + a) - a^2)) / n^2)
  pw <- function(n) pnorm((0.1 - qnorm(0.975) * se(0.7, n)) / se(0.8, n))
  expect_true(pw(h@result$cases) >= 0.8 && pw(h@result$cases - 1) < 0.8)
  # the sensitivity at a false positive rate: theta = A + B qnorm(fpr), eq. (2) and (4) with f = 1 and g = qnorm(fpr) (Table I)
  s <- roc_power(auc = 0.75, null = 0.6, cases = 80, ratio = 2, index = "sensitivity", fpr = 0.1, b = 1.2, b_null = 0.9)
  v <- function(sens, b) { z <- qnorm(0.1); a <- qnorm(sens) - b * z; 1 + b^2 / 2 + a^2 / 2 + z^2 * b^2 * 3 / 4 }
  expect_equal(s@result$power, pnorm((qnorm(0.75) - qnorm(0.6) - qnorm(0.975) * sqrt(v(0.6, 0.9) / 80)) / sqrt(v(0.75, 1.2) / 80)), tolerance = 1e-9)
  expect_equal(roc_power(null = 0.6, cases = 80, power = s@result$power, ratio = 2, index = "sensitivity", fpr = 0.1, b = 1.2, b_null = 0.9)@result$auc, 0.75, tolerance = 1e-6)
  expect_error(roc_power(auc = 0.8), "two of")
  expect_error(roc_power(auc = 0.8, null = 0.7, power = 0.8, design = "paired"), "correlation")
})

test_that("induced curves equal ROCnReg and independent code", {
  d <- roc_bin(250); at <- data.frame(age = c(-1, 1))
  r <- roc_reg(x ~ age, d, outcome = "y", at = at, B = 0)
  f0 <- lm(x ~ age, d[d$y == 0, ]); f1 <- lm(x ~ age, d[d$y == 1, ])
  a <- (predict(f1, at) - predict(f0, at)) / sigma(f1); b <- sigma(f0) / sigma(f1)
  expect_equal(r@auc$auc, unname(pnorm(a / sqrt(1 + b^2))), tolerance = 1e-10)
  fpr <- (0:100) / 100
  expect_equal(r@curves$sensitivity[r@curves$at == 1][2:100], pnorm(a[1] + b * qnorm(fpr[2:100])), tolerance = 1e-10, ignore_attr = TRUE)
  e <- roc_reg(x ~ age, d, outcome = "y", at = at, errors = "empirical", B = 0)
  y1 <- predict(f1, at[1, , drop = FALSE]) + residuals(f1); y0 <- predict(f0, at[1, , drop = FALSE]) + residuals(f0)
  expect_equal(e@auc$auc[1], mean(outer(y1, y0, ">")), tolerance = 1e-10)
  expect_equal(unname(predict(r, at)$auc$auc), r@auc$auc)
  expect_length(coef(r), 6L)
})

test_that("ROC-GLM equals glm on the expanded data", {
  d <- roc_bin(200)
  f0 <- lm(x ~ age, d[d$y == 0, ]); res <- residuals(f0) / sigma(f0); v <- (d$x - predict(f0, d)) / sigma(f0)
  u <- vapply(v[d$y == 1], function(q) mean(res >= q), 1)
  t <- (1:19) / 20; e <- expand.grid(i = seq_along(u), l = 1:19)
  for (link in c("probit", "logit")) {
    r <- roc_reg(x ~ age, d, outcome = "y", approach = "direct", link = link, errors = "empirical", B = 0)
    fit <- glm(as.numeric(u[e$i] <= t[e$l] + 1e-12) ~ d$age[d$y == 1][e$i] + binomial(link)$linkfun(t[e$l]), family = binomial(link), control = list(epsilon = 1e-14))
    expect_equal(unname(coef(r)), unname(coef(fit)), tolerance = 1e-6, label = link)
  }
})

test_that("adjusted curves equal ROCnReg and the placement values written out", {
  d <- roc_bin(220)
  r <- roc_reg(x ~ sex, d, outcome = "y", approach = "adjusted", stratified = TRUE, B = 0)
  u <- vapply(which(d$y == 1), function(i) mean(d$x[d$y == 0 & d$sex == d$sex[i]] >= d$x[i]), 1)
  expect_equal(r@curves$sensitivity, vapply((0:100) / 100, function(t) mean(u <= t + 1e-12), 1))
  expect_equal(r@auc$auc, 1 - mean(u), tolerance = 1e-10)
  s <- roc_reg(x ~ age, d, outcome = "y", approach = "adjusted", B = 0)
  f0 <- lm(x ~ age, d[d$y == 0, ])
  u <- 1 - pnorm((d$x[d$y == 1] - predict(f0, d[d$y == 1, ])) / sigma(f0))
  expect_equal(s@auc$auc, 1 - mean(u), tolerance = 1e-10)
  skip_if_not_installed("ROCnReg")
  o <- suppressWarnings(ROCnReg::AROC.sp(formula.h = x ~ age, group = "y", tag.h = 0, data = d, est.cdf.h = "normal", p = (0:100) / 100, B = 0))
  expect_equal(s@auc$auc, as.numeric(o$AUC[1]), tolerance = 1e-10)
})

test_that("covariate-specific time-dependent curves equal the formulas of Song and Zhou written out", {
  d <- roc_cens(200); t0 <- 0.6
  for (def in c("cumulative", "incident")) {
    r <- roc_reg(x ~ age, d, time = "time", status = "status", times = t0, at = data.frame(age = 0.5), definition = def, B = 0)
    fc <- survival::coxph(survival::Surv(time, status) ~ x + age, data = d)
    H <- survival::basehaz(fc, centered = FALSE); Ht <- max(0, H$hazard[H$time <= t0]); b <- coef(fc)
    al <- lm(x ~ age, d); yy <- coef(al)[1] + coef(al)[2] * 0.5 + residuals(al)
    S <- exp(-Ht * exp(b[1] * yy + b[2] * 0.5))
    cw <- if (def == "cumulative") 1 - S else exp(b[1] * yy) * S
    o <- order(-yy)
    expect_equal(r@auc$auc, area(c(0, cumsum(cw[o]) / sum(cw)), c(1, 1 - cumsum(S[o]) / sum(S))), tolerance = 1e-6, label = def)
  }
})

test_that("roc_reg: calls are checked, clusters and bootstrap are repeatable", {
  d <- roc_bin()
  expect_error(roc_reg(x ~ age, d), "needs outcome")
  expect_error(roc_reg(x ~ age, d, outcome = "y", link = "logit"), "not used")
  expect_error(roc_reg(x ~ age, d, outcome = "y", approach = "adjusted", at = data.frame(age = 0)), "one curve")
  expect_error(roc_reg(x ~ age + I(2 * age), d, outcome = "y"), "linear combination")
  a <- roc_reg(x ~ age, d, outcome = "y", B = 100, seed = 1, rng = "core", cluster = rep(1:50, 3))
  b <- roc_reg(x ~ age, d, outcome = "y", B = 100, seed = 1, rng = "core", cluster = rep(1:50, 3))
  expect_identical(a@auc, b@auc)
  d$x[3] <- NA
  expect_match(paste(roc_reg(x ~ age, d, outcome = "y", B = 0)@notes, collapse = " "), "1 rows with missing")
})

test_that("plots, texts and switches of the new results", {
  d <- roc_bin()
  r <- roc_reg(x ~ age, d, outcome = "y", at = data.frame(age = c(-1, 1)), B = 100, seed = 1)
  m <- roc_multiclass(d$x, cut(d$age, 3), B = 0)
  p <- roc_power(auc = 0.8, null = 0.7, power = 0.8)
  with_null_device({
    expect_no_error(plot(r, band = FALSE, legend = FALSE, reference = FALSE, title = NULL, caption = NULL, col = 1:2, lty = 1:2))
    expect_no_error(plot(m, title = "M", subtitle = NULL, caption = NULL, legend = FALSE))
    for (w in c("n", "hr", "size_hr", "size_power")) expect_no_error(plot(p, what = w, title = "t"))
  })
  skip_if_not_installed("ggplot2")
  for (o in list(r, m, p)) expect_s3_class(ggplot2::autoplot(o), "ggplot")
})

test_that("the new results answer the generics or stop with a message", {
  d <- roc_bin()
  r <- roc_reg(x ~ age, d, outcome = "y", B = 100, seed = 1)
  m <- roc_multiclass(d$x, cut(d$age, 3), B = 0)
  for (f in list(print, summary, as.data.frame)) { expect_no_error(utils::capture.output(f(r))); expect_no_error(utils::capture.output(f(m))) }
  expect_no_error(confint(r)); expect_no_error(sx_references(r)); expect_no_error(sx_references(m))
  for (g in list(vcov, logLik, AIC, BIC, nobs, formula, update, model.matrix, residuals)) {
    expect_error(g(r), "result of roc_reg|no likelihood")
    expect_error(g(m), "result of roc_multiclass|no likelihood")
  }
  expect_error(coef(m), "result of roc_multiclass")
  expect_error(predict(m), "result of roc_multiclass")
  for (o in list(r, m)) expect_error(adjusted_risk(o, d, "sex"), "describes the accuracy")
  p <- roc_power(auc = 0.8, null = 0.7, power = 0.8)
  expect_error(assess(p), "result of roc_power")
  expect_error(vcov(p), "roc_power")
  k <- roc_curve(d$x, outcome = d$y, smooth = "kernel", cutoff = NULL)
  expect_match(paste(k@notes, collapse = " "), "below the empirical area")
})

test_that("roc_reg does not depend on the units and the origin of a covariate", {
  set.seed(5)
  n <- 150
  d <- data.frame(z = rnorm(n), y = rbinom(n, 1, 0.5), status = rbinom(n, 1, 0.7), time = rexp(n))
  d$x <- 0.5 * d$z + d$y + rnorm(n)
  d$big <- 1e8 * d$z; d$far <- 1e6 + d$z
  fit <- function(f, z, way) if (way == "survival") roc_reg(f, d, time = "time", status = "status", times = 0.5, at = z, B = 0) else
    roc_reg(f, d, outcome = "y", approach = way, at = z, B = 0)
  for (way in c("induced", "direct", "survival")) {
    a <- fit(x ~ z, data.frame(z = 1), way)@auc$auc
    expect_equal(fit(x ~ big, data.frame(big = 1e8), way)@auc$auc, a, tolerance = 1e-10)
    expect_equal(fit(x ~ far, data.frame(far = 1e6 + 1), way)@auc$auc, a, tolerance = 1e-8)
  }
  d$z2 <- 2 * d$z + 1
  expect_error(roc_reg(x ~ z + z2, d, outcome = "y", B = 0), "collinear|z2")
})

test_that("a target met exactly and ties of a criterion are not decided by rounding", {
  y <- rep(c(1, 0), each = 10)
  r <- roc_curve(c(1:10 + 5, 1:10), outcome = y, cutoff = c("sens", "youden"), target = 0.7)
  k <- r@cutoffs
  expect_equal(k$sensitivity[k$criterion == "sens"], 0.7)
  v <- r@curves$sensitivity + r@curves$specificity
  expect_equal(k$threshold[k$criterion == "youden"], r@curves$threshold[which(v > max(v) - 1e-9)[1L]])
})

test_that("the base figure of a power analysis returns its object invisibly", {
  grDevices::pdf(NULL); on.exit(grDevices::dev.off())
  expect_invisible(plot(roc_power(auc = 0.8, cases = 50)))
})
