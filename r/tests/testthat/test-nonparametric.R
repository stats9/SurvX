test_that("km() runs, prints and plots", {
  d <- sim_cr()
  k <- km(Event(time, dead) ~ x, d)
  expect_output(print(k))
  expect_output(print(summary(k)))
  s <- k@curves[[1]]$surv
  expect_true(all(diff(s) <= 1e-12) && all(s >= 0 & s <= 1))
  with_null_device(plot(k))
})

test_that("km() agrees with survival::survfit and survdiff", {
  d <- mgus_cr(); skip_if(is.null(d), "survival not installed")
  k <- km(Event(time, dead) ~ sex, d)
  ss <- summary(survival::survfit(survival::Surv(time, dead) ~ sex, d), censored = FALSE)
  ours <- do.call(rbind, k@curves); ours <- ours[ours$n.event > 0, ]
  expect_close(ours$surv, ss$surv)
  expect_close(ours$se, ss$std.err)
  expect_close(c(ours$lower, ours$upper), c(ss$lower, ss$upper))
  med <- summary(survival::survfit(survival::Surv(time, dead) ~ sex, d))$table
  expect_close(c(k@counts$median, k@counts$median.lower, k@counts$median.upper),
               c(med[, "median"], med[, "0.95LCL"], med[, "0.95UCL"]), 1e-9)
  expect_close(k@test$statistic, survival::survdiff(survival::Surv(time, dead) ~ sex, d)$chisq)
})

test_that("rmst() agrees with survival", {
  d <- mgus_cr(); skip_if(is.null(d), "survival not installed")
  tb <- summary(survival::survfit(survival::Surv(time, dead) ~ 1, d), rmean = 200)$table
  expect_close(rmst(d$time, d$dead, 200), c(tb[["rmean"]], tb[["se(rmean)"]]))
})

test_that("aj() gives CIFs that add up with the survival to one", {
  d <- sim_cr()
  a <- aj(Event(time, status) ~ 1, d)
  cv <- a@curves[[1]]
  expect_close(cv$surv + cv$cif.1 + cv$cif.2, rep(1, nrow(cv)), 1e-10)
  expect_output(print(a))
  with_null_device(plot(a))
})

test_that("aj() and the Gray test agree with cmprsk", {
  d <- mgus_cr(); skip_if(is.null(d), "survival not installed"); skip_if_not_installed("cmprsk")
  a <- aj(Event(time, status) ~ sex, d)
  ci <- cmprsk::cuminc(d$time, d$status, d$sex)
  tp <- c(50, 100, 200); tt <- cmprsk::timepoints(ci, tp)
  ours <- summary(a, times = tp)@tables
  expect_close(ours[["F"]]$cif.1, tt$est["F 1", ])
  expect_close(ours[["M"]]$cif.2, tt$est["M 2", ])
  expect_close(a@tests$statistic, ci$Tests[, "stat"])
})

test_that("logrank_test and gray_test refuse a negative or non-finite time, as km() and cox() do", {
  set.seed(3); n <- 40
  tm <- rexp(n); st <- rbinom(n, 1, 0.7); g <- rep(1:2, each = n / 2); cs <- ifelse(st == 1, sample(1:2, n, TRUE), 0L)
  for (bad in c(-1, Inf, NA_real_)) {
    tb <- replace(tm, 1L, bad)
    expect_error(logrank_test(tb, st, g), "times must be finite and non-negative")
    expect_error(gray_test(tb, cs, g), "times must be finite and non-negative")
  }
  expect_no_error(logrank_test(tm, st, g)); expect_no_error(gray_test(tm, cs, g))
})

test_that("figures and tables of curves with censored ends, groups without events and delayed entry", {
  S <- data.frame(time = c(1, 2, 2, 3, 5, 6, 6, 7), g = rep(c("x", "y"), 4), s = c(0, 0, 0, 1, 0, 1, 0, 0), entry = c(0, 0, 0, 0, 4, 4, 5, 5))
  fit <- km(Event(time, s) ~ g, S)
  a <- SurvX:::.km_drawn(fit, 1L); b <- SurvX:::.km_drawn(fit, 2L)
  expect_equal(a$time, c(0, 6)); expect_equal(a$surv, c(1, 1)); expect_equal(a$censored, c(1, 2, 5, 6))
  expect_equal(b$time, c(0, 3, 6, 7)); expect_equal(b$surv, c(1, 2 / 3, 1 / 3, 1 / 3)); expect_equal(b$censored, c(2, 7))
  expect_equal(as.data.frame(fit)$group, c("y", "y"))
  expect_equal(nrow(as.data.frame(aj(Event(time, s) ~ g, S))), 2L)
  suppressWarnings(d <- cif_data(aj(Event(time, s, entry) ~ 1, S)))
  expect_equal(attr(d, "risk_entry"), S$entry)
  grDevices::pdf(NULL); on.exit(grDevices::dev.off())
  drawn <- list()
  local_mocked_bindings(mtext = function(text, ...) drawn[[length(drawn) + 1L]] <<- text, .package = "graphics")
  graphics::plot(0:6, 0:6)
  SurvX:::.risk_table(S$time, NULL, c(0, 6), S$entry)
  at <- graphics::axTicks(1L)
  expect_equal(drawn[[2L]], vapply(at, function(t) sum(S$time >= t & (S$entry < t | S$entry == 0 & t == 0)), 1))
})

test_that("figures of aj() take the level of the fit, end with their group and name what is drawn; km() draws its simultaneous band", {
  set.seed(4); n <- 120
  d <- data.frame(time = c(runif(60, 0, 4), runif(60, 0, 8)), status = rep(0:2, 40), g = rep(c("a", "b"), each = 60))
  d$one <- as.integer(d$status == 1)
  f <- aj(Event(time, status) ~ g, d, level = 0.8, band = "ep", B = 100, seed = 1, rng = "core")
  cd <- cif_data(f)
  expect_identical(cd, { x <- cif_data(f, level = 0.8); attr(x, "settings") <- attr(cd, "settings"); attributes(x) <- attributes(cd); x })
  expect_equal(attr(cd, "level"), 0.8)
  expect_equal(attr(cif_data(aj(Event(time, status) ~ g, d)), "level"), 0.95)
  expect_equal(attr(cif_data(list(a = f, b = aj(Event(time, status) ~ g, d))), "level"), 0.95)       # two levels: the general default
  expect_equal(c(tapply(cd$time, cd$profile, max)), c(tapply(d$time, d$g, max)))
  far <- cif_data(f, times = c(1, 7))                                                                # asked for: the last value, as predict()
  expect_equal(nrow(far), 8L)
  expect_equal(far$cif[far$cause == 1], predict(f, times = c(1, 7))$cif.1)
  pdf(NULL); on.exit(dev.off())
  expect_equal(unique(cif_plot(f, times = c(1, 7))$time[cif_plot(f, times = c(1, 7))$profile == "a"]), 1)
  expect_no_warning(cif_plot(f, mark.times = c(2, 7)))
  skip_if_not_installed("ggplot2")
  sub <- function(p) gsub("\n", " ", p$labels$subtitle)
  expect_match(sub(ggplot2::autoplot(f)), "80% pointwise intervals; dotted: 80% simultaneous band (equal precision)", fixed = TRUE)
  expect_no_match(sub(ggplot2::autoplot(f, band = FALSE, conf.int = FALSE)), "band|intervals")
  k <- km(Event(time, one) ~ g, d, band = "hw", B = 100, seed = 1, rng = "core")
  p <- ggplot2::autoplot(k, risk.table = FALSE); q <- ggplot2::autoplot(k, risk.table = FALSE, band = FALSE)
  expect_equal(length(p$layers), length(q$layers) + 2L)
  expect_match(sub(p), "dotted: 95% simultaneous band (Hall-Wellner)", fixed = TRUE); expect_no_match(sub(q), "simultaneous")
  low <- p$layers[[length(p$layers) - 1L]]$data; low <- low[low$group == "b", ]; cv <- k@curves$b
  i <- match(cv$time, low$x); ok <- is.finite(cv$band.lower)
  expect_equal(low$lo[i[ok]], cv$band.lower[ok]); expect_true(max(low$x) == max(d$time[d$g == "b"]))
  expect_no_error(plot(k, band = TRUE, mark.times = c(2, 7))); expect_error(plot(k, band = "hw"), "band must be TRUE or FALSE")
  r <- rmtl(Event(time, status) ~ g, d, tau = c(1, 3), band = "simultaneous", B = 200, seed = 1, rng = "core")
  expect_match(sub(ggplot2::autoplot(r)), "simultaneous intervals")
})
