# cifreg_binom(exposure = ): joint direct regression of all causes (Tanaka & Scheike 2026; ADR-044), and the log link of the model of one cause
joint_data <- function(n = 400, seed = 4) {
  set.seed(seed)
  e <- data.frame(x = round(rnorm(n), 3), z = round(rnorm(n), 3), g = factor(sample(letters[1:3], n, TRUE)), s = sample(0:1, n, TRUE), id = rep(seq_len(n / 2), 2))
  h1 <- 0.25 * exp(0.4 * e$x + 0.3 * (e$g == "b")); h2 <- 0.15 * exp(-0.3 * (e$g == "c")); t0 <- rexp(n, h1 + h2); cens <- rexp(n, 0.1 * exp(0.3 * e$x))
  k <- 1 + rbinom(n, 1, h2 / (h1 + h2)); e$time <- pmin(t0, cens); e$status <- ifelse(t0 <= cens, k, 0L); e$arm <- as.integer(e$g != "a"); e
}
F2 <- Event(time, status) ~ x

test_that("the risks satisfy the definition of the model and the estimates solve the equation", {
  d <- joint_data(); link <- list(RR = log, OR = qlogis, SHR = function(p) log(-log1p(-p)))
  for (ef in list(c("RR", "RR"), c("OR", "SHR"), c("SHR", "RR"))) {
    f <- cifreg_binom(F2, d, time = c(1.5, 3), exposure = "g", effect = ef, modifiers = ~ z); b <- unname(coef(f)); expect_true(f@converged)
    P <- lapply(1:2, function(j) sapply(c("a", "b", "c"), function(a) predict(f, transform(d, g = a), cause = j)[, 2L]))
    q <- 1 - P[[1]] - P[[2]]; expect_true(all(q > 0))
    for (j in 1:2) {
      i <- 4 * (j - 1); h <- link[[ef[j]]]
      expect_equal(unname(h(P[[j]][, 2]) - h(P[[j]][, 1])), b[i + 1] + b[i + 2] * d$z, tolerance = 1e-10)
      expect_equal(unname(h(P[[j]][, 3]) - h(P[[j]][, 1])), b[i + 3] + b[i + 4] * d$z, tolerance = 1e-10)
      expect_equal(unname(rowSums(log(P[[j]])) - rowSums(log(q))), b[8 + 4 + 2 * (j - 1) + 1] + b[8 + 4 + 2 * (j - 1) + 2] * d$x, tolerance = 1e-10)
    }
    ll <- function(b) { f@coefficients <- b; v <- 0
      for (m in 1:2) { p <- cbind(predict(f, cause = 1)[, m], predict(f, cause = 2)[, m]); Y <- cbind(d$status == 1, d$status == 2) * (d$time <= f@times[m]) * f@ipcw[, m]
        v <- v + sum(Y * log(p)) + sum((1 - rowSums(Y)) * log(1 - rowSums(p))) }
      v }
    g <- vapply(seq_along(b), function(k) { e <- replace(0 * b, k, 1e-4); (ll(b + e) - ll(b - e)) / 2e-4 }, 0)
    expect_lt(max(abs(g)), 1e-5)
  }
})

test_that("without covariates and one time the effects are those of the weighted proportions", {
  d <- joint_data(); lv <- d$g; Y <- function(f, j) tapply((d$status == j & d$time <= 3) * f@ipcw[, 1], lv, mean)
  h <- list(RR = log, OR = qlogis, SHR = function(p) log(-log1p(-p)))
  for (ef in names(h)) {
    f <- cifreg_binom(Event(time, status) ~ 1, d, time = 3, exposure = "g", effect = ef)
    p <- cbind(Y(f, 1), Y(f, 2)); v <- h[[ef]](p)                       # as many parameters as risks: J (L - 1) effects and J adjustment terms, for J L risks
    expect_equal(unname(coef(f)[1:4]), unname(c(v[2, 1] - v[1, 1], v[3, 1] - v[1, 1], v[2, 2] - v[1, 2], v[3, 2] - v[1, 2])), tolerance = 1e-8)
    expect_equal(unname(predict(f, data.frame(g = c("a", "b", "c")), cause = 2)[, 1]), unname(p[, 2]), tolerance = 1e-8)
  }
})

test_that("the influence functions are the infinitesimal jackknife with the censoring model refitted", {
  d <- joint_data(200); w0 <- rep(c(1, 2, 0.5), length.out = 200)
  runs <- list(function(w) cifreg_binom(F2, d, time = 3, exposure = "arm", effect = c("RR", "OR"), censoring = ~ x, weights = w * w0, tol = 1e-13),
               function(w) cifreg_binom(Event(time, status) ~ x + cluster(id), d, time = c(1.5, 2.5), exposure = "arm", effect = "SHR", constant = FALSE, censoring_strata = ~ s, weights = w, tol = 1e-13))
  for (fit in runs) {
    f <- fit(rep(1, 200)); D <- residuals(f); cl <- if (is.null(f@cluster)) 1:200 else d$id
    for (i in 1:4) expect_equal((coef(fit(1 + 1e-4 * (cl == i))) - coef(fit(1 - 1e-4 * (cl == i)))) / 2e-4, D[i, ], tolerance = 1e-6)
    expect_equal(unname(crossprod(D)), unname(vcov(f)), tolerance = 1e-8)
    expect_equal(residuals(f, "dfbetas")[3, ], D[3, ] / sqrt(diag(vcov(f))), tolerance = 1e-10)
  }
})

test_that("effects common to the times, effects by time and the Wald tests agree with their definitions", {
  d <- joint_data(); a <- function(...) cifreg_binom(F2, d, exposure = "arm", ...)
  f <- a(time = c(1.5, 3), constant = FALSE)
  expect_equal(unname(coef(f)[f@index$time == 3]), unname(coef(a(time = 3))), tolerance = 1e-7)
  one <- a(time = 3); expect_equal(unname(vcov(f)[f@index$time == 3, f@index$time == 3]), unname(vcov(one)), tolerance = 1e-7)
  k <- f@constancy; b <- coef(f); V <- vcov(f); expect_identical(k$df, c(1L, 1L, 2L))
  R <- rbind(c(-1, 0, 1, 0), c(0, -1, 0, 1)); i <- 1:4; v <- drop(R %*% b[i]); W <- R %*% V[i, i] %*% t(R)
  expect_equal(k$statistic, c(v[1]^2 / W[1, 1], v[2]^2 / W[2, 2], sum(v * solve(W, v))), tolerance = 1e-8)
  expect_equal(k$p.value, pchisq(k$statistic, k$df, lower.tail = FALSE), tolerance = 1e-8)
  g <- a(time = c(1.5, 3)); expect_null(g@constancy); expect_length(coef(g), 2 + 8)
  expect_true(all(coef(g)[1:2] > pmin(b[1:2], b[3:4]) - 0.05 & coef(g)[1:2] < pmax(b[1:2], b[3:4]) + 0.05))
  expect_identical(coef(a(time = c(1.5, 3), threads = 1)), coef(a(time = c(1.5, 3), threads = 4)))
})

test_that("the measure changes the scale only where the model is saturated, and the standard errors of the risks are those of the delta method", {
  d <- joint_data(); f <- cifreg_binom(F2, d, time = c(1.5, 3), exposure = "g", effect = c("OR", "RR"), modifiers = ~ z)
  nd <- d[1:6, ]; p <- predict(f, nd, times = 3, cause = 2, se = TRUE)
  G <- vapply(seq_along(coef(f)), function(k) { h <- replace(numeric(length(coef(f))), k, 1e-5); u <- l <- f; u@coefficients <- coef(f) + h; l@coefficients <- coef(f) - h
    ((predict(u, nd, cause = 2) - predict(l, nd, cause = 2)) / 2e-5)[, 2] }, numeric(6))
  expect_equal(p$se[, 1], sqrt(rowSums((G %*% vcov(f)) * G)), tolerance = 1e-6)
  expect_identical(colnames(p$cif), "t=3"); expect_identical(dim(predict(f, nd)), c(6L, 2L))
  nd$x[2] <- NA; nd$g[3] <- NA; expect_identical(which(is.na(predict(f, nd)[, 1])), 2:3)
})

test_that("the output names the exposure, the measures and the times", {
  d <- joint_data(); f <- cifreg_binom(F2, d, time = c(1.5, 3), exposure = "g", effect = c("OR", "SHR"), modifiers = ~ z, constant = FALSE)
  o <- capture.output(print(f)); s <- capture.output(print(summary(f)))
  for (k in c("all causes at times 1.5, 3", "reference a", "Effect modifiers: z", "odds ratio \\(OR\\)", "subdistribution hazard ratio \\(SHR\\)", "g: b vs a, times z \\(t=1.5\\)", "Wald tests", "Tanaka & Scheike"))
    expect_true(any(grepl(k, o)), info = k)
  expect_true(any(grepl("polytomous log-odds product", s))); expect_false(any(grepl("nuisance|log-odds product", o)))
  e <- estimates(f); expect_identical(sum(e$role == "effect"), 16L); expect_true(all(is.na(e$exp_estimate[e$role == "nuisance"])))
  m <- methods_used(f)@table; expect_false(any(c("link", "cause") %in% m$setting)); expect_true("exposure" %in% m$setting)
  expect_equal(coef(update(f, . ~ . + s, time = 3, constant = TRUE)), coef(cifreg_binom(Event(time, status) ~ x + s, d, time = 3, exposure = "g", effect = c("OR", "SHR"), modifiers = ~ z)))
})

test_that("calls without a meaning stop with the reason", {
  d <- joint_data(); d$na <- replace(d$g, 5, NA); d$z_na <- replace(d$z, 3, NA); d$u <- d$arm
  j <- function(..., time = 3) cifreg_binom(F2, d, time = time, exposure = "g", ...)
  expect_error(j(link = "logit"), "link belongs to the model of one cause"); expect_error(j(cause = 2), "cause cannot be given with exposure")
  expect_error(j(time = c(3, 2)), "increasing order"); expect_error(j(time = 0.0001), "no event of cause 1 up to time")
  expect_error(j(effect = "HR"), "effect must be"); expect_error(j(effect = rep("RR", 3)), "one for each of the 2 causes")
  expect_error(j(modifiers = "x"), "one-sided formula"); expect_error(j(modifiers = ~ g), "cannot modify its own effect")
  expect_error(j(modifiers = ~ strata(s)), "are not allowed"); expect_error(j(modifiers = ~ z_na), "missing or non-finite")
  a <- function(...) cifreg_binom(..., time = 3)
  expect_error(a(F2, d, effect = "OR"), "effect needs exposure"); expect_error(a(F2, d, modifiers = ~ z), "modifiers needs exposure"); expect_error(a(F2, d, constant = FALSE), "constant needs exposure")
  expect_error(cifreg_binom(F2, d, time = c(1, 2)), "single positive number")
  expect_error(a(F2, d, exposure = "nope"), "is not a column of data"); expect_error(a(F2, d, exposure = 2), "name of one column"); expect_error(a(F2, d, exposure = "x"), "also in the formula")
  expect_error(a(F2, d, exposure = "z"), "numeric with more than two values"); expect_error(a(F2, d, exposure = "na"), "missing values"); expect_error(a(F2, transform(d, g = "a"), exposure = "g"), "one value only")
  expect_error(a(Event(time, status) ~ x + offset(z), d, exposure = "g"), "offset\\(\\) is not available with exposure"); expect_error(a(Event(time, status) ~ x + strata(s), d, exposure = "g"), "strata\\(\\) is not available")
  expect_error(a(Event(time, status) ~ arm, d, exposure = "u"), "linear combination"); expect_error(a(F2, transform(d, g = replace(as.character(g), status == 2, "a")), exposure = "g"), "with g = 'b'")
  f <- j()
  expect_error(predict(f, times = 2), "at time 3 only"); expect_error(predict(f, cause = 3), "between 1 and 2"); expect_error(predict(f, type = "lp"), "no argument 'type'")
  expect_error(predict(f, transform(d, g = "q")), "not fitted to"); expect_error(predict(f, d["x"]), "'g'"); expect_error(predict(f, d["g"]), "'x'")
  for (g in list(logLik, AIC, BIC)) expect_error(g(f), "no likelihood")
  expect_error(simulate(f), "models the risks at stated times"); expect_error(landmark(F2, d, landmarks = c(0, 1), horizon = 2, model = "binom", exposure = "g"), "joint model of all causes")
})

test_that("the model works with the measures of prediction, comparisons and simulation studies", {
  d <- joint_data(); f <- cifreg_binom(F2, d, time = c(1.5, 3), exposure = "g", modifiers = ~ z)
  a <- assess(f, data = d); expect_identical(sort(unique(a@table$time)), c(1.5, 3))
  expect_equal(a@table$auc[2], auc_t(d$time, d$status, as.double(predict(f, times = 3)), 3), tolerance = 1e-10)
  h <- transform(d, g = replace(g, 3, NA), z = replace(z, 5, NA), x = replace(x, 7, NA)); expect_output(print(assess(f, data = h, times = 3)), "397 subjects")
  expect_s3_class(cindex(f, newdata = d), "SurvXConcordance")
  m <- function(formula, data) cifreg_binom(Event(time, status) ~ x, data, time = 3, exposure = "g")
  cm <- compare_models(Event(time, status) ~ x + g, d, models = list(joint = m, sx_model("fg")), times = 3, folds = 3, seed = 1, rng = "core"); expect_true(all(is.finite(cm@table$brier)))
  for (g in list(function() cif_data(f, d[1:2, ]), function() time_effects(f), function() ph_test(f))) expect_error(g(), "takes")
  expect_true(all(is.finite(adjusted_risk(f, d, "g", times = 3, B = 0)@risk$se)))
  expect_error(cif_coherent(f, newdata = d[1:2, ], times = 3), "needs predicted curves")
  sc <- expand_scenarios(n = 200, build = function(n) list(n = n, covariates = list(x = sim_normal(), trt = sim_binary(0.5)), censoring = cens_exponential(0.05),
    causes = list(list(baseline = "exponential", rate = 0.2, formula = ~ x + trt, coef = c(0.4, 0.5)), list(baseline = "exponential", rate = 0.1))))
  r <- as.data.frame(sim_study(sc, list(joint = list(fit = "cifreg_binom", formula = F2, time = 2, exposure = "trt")), nrep = 2, seed = 1, rng = "core"))
  expect_true(all(c("1:trt1", "2:trt1") %in% r$term) && all(r$converged) && all(is.finite(r$se)))
})

test_that("the figures have the effects and editable texts in both engines", {
  d <- joint_data(); f <- cifreg_binom(F2, d, time = 3, exposure = "g", effect = c("OR", "SHR"))
  with_null_device(expect_silent(plot(f, title = "T", subtitle = NULL, caption = "C", col = "red", interval = FALSE, reference = FALSE)))
  expect_error(plot(f, col = "nocolour"), "col must be colours")
  skip_if_not_installed("ggplot2")
  p <- ggplot2::autoplot(f, title = "T", caption = "C"); expect_s3_class(p, "ggplot"); expect_identical(p$labels$title, "T"); expect_identical(p$labels$x, "Ratio (measure in brackets, log scale)")
  expect_identical(ggplot2::autoplot(cifreg_binom(F2, d, time = 3, exposure = "g"))$labels$x, "Risk ratio of the cumulative incidence (log scale)")
})

test_that("the log link gives risk ratios", {
  d <- joint_data(); f <- cifreg_binom(Event(time, status) ~ x + g, d, time = 3, link = "log"); Y <- (d$status == 1 & d$time <= 3) * f@ipcw
  expect_true(f@converged); expect_output(print(cifreg_binom(Event(time, status) ~ I(3 * x), transform(d, x = x + 2 * (status == 1)), time = 3, link = "log")), "a fitted risk above 1"); X <- cbind(1, d$x, d$g == "b", d$g == "c"); mu <- predict(f)
  expect_lt(max(abs(crossprod(X, Y - mu))), 1e-7); expect_equal(mu, exp(predict(f, type = "lp")))
  D <- residuals(f); w <- function(i, h) replace(rep(1, nrow(d)), i, 1 + h); at <- function(v) coef(cifreg_binom(Event(time, status) ~ x + g, d, time = 3, link = "log", weights = v, tol = 1e-13))
  for (i in 1:3) expect_equal((at(w(i, 1e-4)) - at(w(i, -1e-4))) / 2e-4, D[i, ], tolerance = 1e-6)
  expect_output(print(f), "risk ratio \\(RR\\)"); expect_identical(estimates(f)$scale[1], "log risk ratio of the cumulative incidence")
  if (requireNamespace("ggplot2", quietly = TRUE)) expect_identical(ggplot2::autoplot(f)$labels$x, "Risk ratio of the cumulative incidence (log scale)")
  o <- cifreg_binom(Event(time, status) ~ x + offset(0.1 * z) + cluster(id), d, time = 3, link = "log", censoring = ~ x); expect_true(o@converged)
})
