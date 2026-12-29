# Models that consist of an offset alone: cox(), csc() and fg() estimate only the baseline. Oracles: survival::coxph with one coefficient fixed at
# zero (survfit() of a model without coefficients does not take newdata), finegray() + coxph for fg(); standard errors: numerical derivatives over the case weights.

offset_only_data <- function(n = 240, seed = 7) {
  set.seed(seed)
  x <- rnorm(n); t <- rexp(n, exp(0.7 * x)); cs <- rexp(n, 0.4)
  s <- ifelse(cs < t, 0L, 1L + (runif(n) < 0.4))
  d <- data.frame(time = pmin(t, cs), s = s, x = x, lp = 0.5 * x, l2 = -0.3 * x, g = seq_len(n) %% 3, w = runif(n, 0.5, 2), id = seq_len(n) %/% 3)
  d$e <- d$time * runif(n, 0, 0.5); d$y <- as.integer(d$s == 1L); d$f <- factor(d$s)
  d
}
fixed_zero <- function(f, data, ...) do.call(survival::coxph, list(f, data = data, init = 0, control = survival::coxph.control(iter.max = 0), ...))

test_that("cox() with an offset alone equals coxph() with a coefficient fixed at zero", {
  skip_if_not_installed("survival")
  Surv <- survival::Surv
  d <- offset_only_data(); nd <- d[1:12, ]; at <- c(0.2, 0.5, 1)
  for (ties in c("efron", "breslow")) {
    a <- cox(Event(time, y) ~ offset(lp), d, ties = ties); b <- fixed_zero(Surv(time, y) ~ x + offset(lp), d, ties = ties)
    expect_equal(a@loglik, b$loglik[2L], tolerance = 1e-12)
    expect_equal(unname(residuals(a, "martingale")), unname(residuals(b, "martingale")), tolerance = 1e-10)
    s <- t(summary(survival::survfit(b, newdata = nd), times = at)$surv)
    expect_equal(as.vector(predict(a, nd, times = at, type = "survival")), as.vector(s), tolerance = 1e-10)
  }
  expect_length(coef(a), 0L)
  expect_equal(dim(vcov(a)), c(0L, 0L))
  expect_equal(nrow(as.data.frame(a)), 0L)
  expect_equal(attr(logLik(a), "df"), 0L)
  expect_output(print(a), "No coefficients: the offset is the linear predictor", fixed = TRUE)
  expect_equal(anova(a, cox(Event(time, y) ~ x + offset(lp), d, ties = "breslow"))$Df[2L], 1)
  m <- cox(Event(time, y, e) ~ offset(lp) + strata(g) + cluster(id), d, weights = d$w)
  expect_match(paste(deparse(formula(m)), collapse = ""), "offset(lp)", fixed = TRUE)
  expect_error(predict(m, d[1:2, c("x", "g")], times = 1), "the model has an offset")
})

test_that("csc() with offsets alone: the incidences of the cause-specific Cox fits", {
  skip_if_not_installed("survival")
  Surv <- survival::Surv
  d <- offset_only_data(); nd <- d[1:12, ]; at <- c(0.1, 0.3, 0.5)
  a <- csc(Event(time, s) ~ 1, d, cause_offset = list("1" = ~ lp, "2" = ~ l2), ties = "breslow", product_limit = FALSE)
  b1 <- fixed_zero(Surv(time, s == 1) ~ x + offset(lp), d, ties = "breslow"); b2 <- fixed_zero(Surv(time, s == 2) ~ x + offset(l2), d, ties = "breslow")
  expect_equal(as.numeric(logLik(a)), b1$loglik[2L] + b2$loglik[2L], tolerance = 1e-12)
  h1 <- survival::survfit(b1, newdata = nd); h2 <- survival::survfit(b2, newdata = nd)
  prev <- exp(-rbind(0, (h1$cumhaz + h2$cumhaz)[-length(h1$time), ]))
  Fi <- apply(prev * apply(rbind(0, h1$cumhaz), 2L, diff), 2L, cumsum)
  ref <- t(Fi[findInterval(at, h1$time), ])
  expect_equal(unname(as.matrix(suppressWarnings(predict(a, nd, times = at, cause = 1)))), unname(ref), tolerance = 1e-10)
  expect_output(print(a), "No coefficients", fixed = TRUE)
  grDevices::pdf(NULL); on.exit(grDevices::dev.off())
  expect_no_error(suppressWarnings(plot(csc(Event(time, s) ~ offset(lp), d))))
})

test_that("fg() with an offset alone equals the weighted Cox fit, with exact standard errors", {
  skip_if_not_installed("survival")
  Surv <- survival::Surv
  d <- offset_only_data(); nd <- d[1:12, ]; at <- c(0.2, 0.5, 1)
  ex <- survival::finegray(Surv(time, f) ~ ., d, etype = "1")
  b <- fixed_zero(Surv(fgstart, fgstop, fgstatus) ~ x + offset(lp), ex, weights = ex$fgwt, ties = "breslow")
  a <- fg(Event(time, s) ~ offset(lp), d)
  expect_equal(a@loglik, b$loglik[2L], tolerance = 1e-12)
  expect_equal(as.vector(predict(a, nd, times = at)), 1 - as.vector(t(summary(survival::survfit(b, newdata = nd), times = at)$surv)), tolerance = 1e-10)
  for (v in c("model", "robust", "analytic")) expect_equal(predict(fg(Event(time, s) ~ offset(lp), d, variance = v), nd, times = at), predict(a, nd, times = at))
  # with delayed entry, strata and weights: numerical derivatives of the prediction over the case weights
  k <- 90L; d <- d[seq_len(k), ]; one <- d[2L, ]
  risk <- function(w) as.vector(predict(fg(Event(time, s, e) ~ offset(lp) + strata(g), d, weights = w), one, times = at))
  D <- vapply(seq_len(k), function(i) { up <- lo <- d$w; up[i] <- up[i] * 1.0001; lo[i] <- lo[i] * 0.9999; (risk(up) - risk(lo)) / 2e-4 }, at)
  se <- predict(fg(Event(time, s, e) ~ offset(lp) + strata(g), d, weights = d$w), one, times = at, se = TRUE)$se
  expect_equal(as.vector(se), sqrt(rowSums(D^2)), tolerance = 1e-6)
})

test_that("the fitted coefficient as an offset gives the fitted model again", {
  d <- offset_only_data(); at <- c(0.2, 0.5, 1)
  a <- fg(Event(time, s, e) ~ x + strata(g), d, weights = d$w); d$b <- coef(a)[[1L]] * d$x
  expect_equal(predict(fg(Event(time, s, e) ~ offset(b) + strata(g), d, weights = d$w), d[1:9, ], times = at), predict(a, d[1:9, ], times = at), tolerance = 1e-12)
  a <- cox(Event(time, y) ~ x, d); d$b <- coef(a)[[1L]] * d$x
  expect_equal(cox(Event(time, y) ~ offset(b), d)@loglik, a@loglik, tolerance = 1e-12)
})

test_that("a model without covariates and without an offset is refused; functions about coefficients say what they need", {
  d <- offset_only_data()
  expect_error(cox(Event(time, y) ~ 1, d), "at least one covariate or an offset() is needed", fixed = TRUE)
  expect_error(cox(Event(time, y) ~ strata(g), d), "at least one covariate or an offset() is needed", fixed = TRUE)
  expect_error(csc(Event(time, s) ~ 1, d), "at least one covariate or an offset() is needed", fixed = TRUE)
  expect_error(fg(Event(time, s) ~ 1, d), "at least one covariate or an offset() is needed", fixed = TRUE)
  for (m in list(cox(Event(time, y) ~ offset(lp), d), csc(Event(time, s) ~ offset(lp), d), fg(Event(time, s) ~ offset(lp), d))) {
    expect_error(ph_test(m), "ph_test() needs a model with covariates", fixed = TRUE)
    expect_error(time_effects(m), "time_effects() needs a model with covariates", fixed = TRUE)
  }
})

test_that("risks predicted by csc() are never above 1", {
  worst <- 0
  for (i in 1:40) {
    set.seed(i); n <- 30L
    d <- data.frame(time = rexp(n), s = sample(1:2, n, TRUE), x = rnorm(n))
    for (pl in c(TRUE, FALSE)) worst <- max(worst, suppressWarnings(predict(csc(Event(time, s) ~ x, d, product_limit = pl), d, times = c(1, 3, 10), cause = 1)))
  }
  expect_lte(worst, 1)
})

test_that("frailty models, landmark models and predictive bounds with an offset alone", {
  d <- offset_only_data(); names(d)[names(d) == "s"] <- "ev"
  for (fgm in c(FALSE, TRUE)) {
    fit <- function(rhs) if (fgm) fg(stats::as.formula(paste("Event(time, ev) ~", rhs, "+ frailty(id)")), d) else cox(stats::as.formula(paste("Event(time, y) ~", rhs, "+ frailty(id)")), d)
    a <- fit("x"); d$b <- coef(a)[[1L]] * d$x; o <- fit("offset(b)")
    expect_equal(o@loglik, a@loglik, tolerance = 1e-9)
    expect_equal(o@theta, a@theta, tolerance = 1e-6)
    expect_output(print(o), "Offset: offset(b)", fixed = TRUE)
    expect_output(print(o), "The model has no covariates.", fixed = TRUE)
  }
  at <- c(0.1, 0.2)
  a <- landmark(Event(time, ev) ~ x, d, landmarks = at, horizon = 1, model = "csc")
  o <- landmark(Event(time, ev) ~ x + offset(lp), d, landmarks = at, horizon = 1, model = "csc")          # lp = 0.5 x: the coefficients move by 0.5
  expect_equal(unname(unlist(coef(a)) - unlist(coef(o))), c(0.5, 0.5), tolerance = 1e-8)
  expect_equal(predict(o, d[1:9, ], landmark = 0.2), predict(a, d[1:9, ], landmark = 0.2), tolerance = 1e-8)
  a <- landmark(Event(time, ev) ~ x, d, landmarks = at, horizon = 1, model = "fg"); d$b <- coef(a)[["x"]] * d$x
  o <- landmark(Event(time, ev) ~ offset(b), d, landmarks = at, horizon = 1, model = "fg")
  expect_equal(predict(o, d[1:9, ], landmark = 0.2), predict(a, d[1:9, ], landmark = 0.2), tolerance = 1e-10)
  expect_s7_class(landmark(Event(time, ev) ~ offset(lp), d, landmarks = at, horizon = 1, model = "csc"), LandmarkSuperCSCFit)
  tr <- d[1:120, ]; ca <- d[121:240, ]
  a <- csc(Event(time, ev) ~ x, tr); cf <- coef(a); ca$b1 <- cf[[1L]][["x"]] * ca$x; ca$b2 <- cf[[2L]][["x"]] * ca$x; tr$b1 <- cf[[1L]][["x"]] * tr$x; tr$b2 <- cf[[2L]][["x"]] * tr$x
  o <- csc(Event(time, ev) ~ 1, tr, cause_offset = list("1" = ~ b1, "2" = ~ b2))
  expect_equal(predictive_bound(o, ca, "time", "ev", horizon = 1)@bound, predictive_bound(a, ca, "time", "ev", horizon = 1)@bound)
})

test_that("term_value(), model_guide() and model_scan() with an offset alone", {
  d <- offset_only_data()
  tv <- as.data.frame(term_value(cox(Event(time, y) ~ x + offset(lp), d), drop = "x", times = 0.5, folds = 3, seed = 1, rng = "core"))
  expect_false(any(grepl("not fitted", unlist(tv))))
  m <- as.data.frame(model_guide(Event(time, y) ~ offset(lp), d, goal = "prediction"))
  expect_false(m$role[m$model == "cox"] == "not for this data")
  expect_equal(m$role[m$model == "rforest"], "not for this data")
  expect_no_error(suppressWarnings(model_scan(Event(time, y) ~ offset(lp), d, folds = 2, seed = 1, rng = "core")))
  expect_error(model_scan(Event(time, y) ~ 1, d), "at least one covariate or an offset()", fixed = TRUE)
})
