# R9 step S8 (project rule 15 (5), (6)): every figure takes the five texts and switches its layers off without computing again;
# the shared layer (aad-plot-layer.R) places the legend outside the data region.
skip_on_cran()   # long-running file: run with NOT_CRAN=true (tools/run_tests.R does)
library(survival)
set.seed(41)
pl_n <- 160
pl_d <- data.frame(time = rexp(pl_n, 0.2), x = rnorm(pl_n), z = rnorm(pl_n), g = rbinom(pl_n, 1, 0.5), cl = sample(1:16, pl_n, TRUE))
pl_d$status <- rbinom(pl_n, 1, 0.7)
pl_d$s2 <- sample(0:2, pl_n, TRUE)
pl_cox <- cox(Event(time, status) ~ x + z, pl_d)

pl_texts <- list(title = "T", subtitle = "S", xlab = "X", ylab = "Y", caption = "C")
pl_none <- list(title = NULL, subtitle = NULL, xlab = NULL, ylab = NULL, caption = NULL)
pl_run <- function(f, ...) { expect_no_error(with_null_device(do.call(f, c(list(...), pl_texts)))); expect_no_error(with_null_device(do.call(f, c(list(...), pl_none)))) }

test_that("the texts of the base figures can be given and removed", {
  km1 <- km(Event(time, status) ~ g, pl_d)
  pl_run(function(...) plot(km1, ...))
  pl_run(function(...) plot(pl_cox, ...))
  pl_run(function(...) plot(ph_test(pl_cox), ...))
  pl_run(function(...) plot(time_effects(pl_cox), ...))
  pl_run(function(...) plot(cure(Event(time, status) ~ x, pl_d), ...))
  pl_run(function(...) dist_plot(Event(time, status) ~ g, pl_d, ...))
  pl_run(function(...) dist_plot(pl_cox, ...))
  fits <- list(Weibull = parsurv(Event(time, status) ~ x, pl_d), Exp = parsurv(Event(time, status) ~ x, pl_d, baseline = "exponential"))
  pl_run(function(...) hazard_plot(fits, ...))
  pl_run(function(...) hazard_plot(fits, type = "survival", ...))
  pl_run(function(...) plot(hazard_np(Event(time, status) ~ g, pl_d), ...))
  fgf <- suppressWarnings(fg(Event(time, s2) ~ x + g, pl_d))
  pl_run(function(...) cif_plot(fgf, ...))
  pl_run(function(...) cif_plot(fgf, layout = "overlay", ...))
  pl_run(function(...) cif_plot(fgf, layout = "stacked", ...))
  pl_run(function(...) cif_plot(aj(Event(time, s2) ~ g, pl_d), ...))
  pl_run(function(...) plot(rmtl(Event(time, s2) ~ g, pl_d, tau = c(2, 4, 6), cause = 1), ...))
  dd <- data.frame(l = pl_d$time, r = ifelse(pl_d$status == 1, pl_d$time + 1, Inf), g = pl_d$g)
  pl_run(function(...) plot(turnbull(Interval(l, r) ~ g, dd), ...))
  expect_no_error(with_null_device(plot(cox(Event(time, status) ~ x + frailty(cl), pl_d), caption = "C", legend = FALSE)))
})

test_that("main is the earlier name of title and a logical caption of cif_plot switches the subtitle", {
  fgf <- suppressWarnings(fg(Event(time, s2) ~ x + g, pl_d))
  expect_no_error(with_null_device(cif_plot(fgf, main = "old name", caption = FALSE)))
  expect_no_error(with_null_device(plot(km(Event(time, status) ~ g, pl_d), main = "old name")))
  expect_no_error(with_null_device(plot(pl_cox, newdata = data.frame(x = c(-1, 1), z = 0), labels = c("low", "high"), legend = FALSE)))
})

test_that("the evaluator figures take the texts and switch their layers off", {
  a <- assess(pl_cox, data = pl_d, times = c(2, 4), measures = c("brier", "auc", "calibration", "decision"))
  for (w in c("calibration", "brier", "auc", "risk")) {
    expect_no_error(with_null_device(plot(a, what = w, title = "T", subtitle = "S", xlab = "X", ylab = "Y", caption = "C")))
    expect_no_error(with_null_device(plot(a, what = w, title = NULL, caption = NULL, legend = FALSE, reference = FALSE, interval = FALSE, band = FALSE)))
  }
  expect_no_error(with_null_device(plot(a, what = "decision", caption = NULL, reference = FALSE, legend = FALSE)))
  cm <- suppressWarnings(compare_models(Event(time, status) ~ x + z, pl_d, times = c(2, 4), measures = c("brier", "auc")))
  expect_no_error(with_null_device(plot(cm, measure = "brier", title = "T", subtitle = "S", xlab = "X", caption = "C", interval = FALSE)))
  ar <- adjusted_risk(cox(Event(time, status) ~ g + x, pl_d), treatment = "g", data = pl_d, times = c(2, 4), method = "gformula")
  expect_no_error(with_null_device(plot(ar, title = "T", caption = "C", interval = FALSE, reference = FALSE, legend = FALSE)))
})

test_that("the figures of the designs take a caption and the layer switches, base and ggplot2", {
  dsg <- gs_design(hr = 0.7, power = 0.9, alpha = 0.05, sides = 1, k = 3)
  for (w in c("z", "crossing", "expected", "spending")) {
    expect_no_error(with_null_device(plot(dsg, what = w, caption = "C")))
    expect_no_error(with_null_device(plot(dsg, what = w, legend = FALSE, reference = FALSE)))
  }
  skip_if_not_installed("ggplot2")
  g <- ggplot2::autoplot(dsg, what = "z", caption = "C", reference = FALSE, legend = FALSE)
  expect_s3_class(g, "ggplot"); expect_identical(g$labels$caption, "C")
  expect_false(any(vapply(g$layers, function(l) inherits(l$geom, "GeomHline"), logical(1))))
})

test_that("the helpers of the shared layer: legend plan and text set", {
  S <- asNamespace("SurvX")
  lb <- S$.sx_text_set(list(title = "a", sub = "b", xlab = "c", ylab = "d"), title = NULL, caption = "n", cap0 = "default")
  expect_null(lb$title); expect_identical(lb$sub, "b"); expect_identical(lb$caption, "n")
  lb2 <- S$.sx_text_set(list(title = "a", sub = "b", xlab = "c", ylab = "d"), cap0 = "default")
  expect_identical(lb2$caption, "default")
  with_null_device({
    plot(1)
    pl <- S$.sx_legend_plan(c("one", "two", "three", "four", "five", "a rather long label indeed"), 0.8)
    expect_true(pl$ncol >= 1L && pl$lines > 0)
    expect_identical(S$.sx_legend_plan(character(), 0.8)$lines, 0)
  })
})

test_that("the further ggplot2 figures build, with the texts of the call", {
  skip_if_not_installed("ggplot2")
  set.seed(3)
  n <- 200
  d <- data.frame(x = rnorm(n), g = factor(sample(c("a", "b"), n, TRUE)))
  d$time <- rexp(n, 0.3); d$status <- rbinom(n, 1, 0.7)
  fit <- cox(Event(time, status) ~ g + x, d)
  objects <- list(km(Event(time, status) ~ g, d), fit, ph_test(fit), time_effects(fit),
                  decision_curve(fit, data = d, t = 2), rmtl(Event(time, status) ~ g, d, tau = 3))
  for (o in objects) {
    p <- ggplot2::autoplot(o, title = "T")
    expect_s3_class(p, "ggplot")
    expect_silent(ggplot2::ggplot_build(p))
  }
  expect_s3_class(dist_plot(Event(time, status) ~ g, d, engine = "ggplot2"), "ggplot")
  expect_s3_class(hazard_plot(parsurv(Event(time, status) ~ x, d), engine = "ggplot2"), "ggplot")
  sep <- d
  sep$s2 <- ifelse(d$status == 0, 0, ifelse(d$x > 0, 1, 2))
  s <- separable_effects(Event(time, s2) ~ x, sep, "g", breaks = c(0, 1, 2, 3, 5, 8), B = 0)
  expect_identical(ggplot2::autoplot(s, title = "T")$labels$title, "T")
})

test_that("the performance measures refuse impossible inputs", {
  set.seed(4)
  n <- 100
  d <- data.frame(time = rexp(n), status = rbinom(n, 1, 0.7))
  p <- runif(n)
  for (f in list(brier_score, auc_t, calibration)) {
    expect_error(f(d$time, d$status, p + 1, t = 1), "probabilities in [0, 1]", fixed = TRUE)
    expect_error(f(d$time, d$status, c(NA, p[-1]), t = 1), "probabilities in [0, 1]", fixed = TRUE)
    expect_error(f(d$time, d$status, p, t = c(1, 2)), "t must be one positive finite time")
    expect_error(f(d$time, d$status, p[-1], t = 1), "one value per subject")
  }
  expect_warning(brier_score(d$time, d$status, p, t = 1000), "beyond the last observed time")
  expect_error(calibration(d$time, d$status, p, t = 1, groups = 1), "groups")
  expect_error(decision_curve(p + 1, d$time, d$status, t = 1), "probabilities in [0, 1]", fixed = TRUE)
  g <- km(Event(time, status) ~ 1, d)
  expect_error(decision_curve(g, data = d, t = 1), "predicts no risk")
  expect_error(cindex(g), "gives no risk score")
  expect_output(print(sx_references(decision_curve(p, d$time, d$status, t = 1))), "Vickers")
  expect_output(print(sx_references(cindex(p, d$time, d$status))), "Harrell")
})

test_that("a smoothed hazard that is not positive has no limits and is reported", {
  set.seed(1)
  d <- data.frame(g = gl(8, 6), time = rexp(48), status = rbinom(48, 1, 0.7))
  expect_warning(h <- hazard_np(Event(time, status) ~ g, d), "zero or negative")
  z <- do.call(rbind, h@hazard)
  expect_true(all(is.na(z$upper[z$hazard <= 0])))
  expect_silent(hazard_np(Event(time, status) ~ 1, data.frame(time = rexp(300), status = rbinom(300, 1, 0.7))))
})

test_that("the data of a ggplot2 figure are in the object, as the help states", {
  skip_if_not_installed("ggplot2")
  set.seed(6)
  d <- data.frame(time = rexp(100), status = rbinom(100, 1, 0.7), arm = rep(c("A", "B"), 50))
  p <- ggplot2::autoplot(km(Event(time, status) ~ arm, d))
  expect_true(all(c("x", "y", "group") %in% names(p$layers[[1]]$data)))
  expect_gt(nrow(ggplot2::layer_data(p, 1)), 0)
})

test_that("every kind of base figure takes xlim and ylim", {
  set.seed(8)
  n <- 150
  d <- data.frame(time = rexp(n, 0.3), status = rbinom(n, 1, 0.7), x = rnorm(n), g = gl(2, 1, n))
  fit <- cox(Event(time, status) ~ g + x, d)
  objects <- list(km(Event(time, status) ~ g, d), fit, ph_test(fit), time_effects(fit), decision_curve(fit, data = d, t = 2),
                  rmtl(Event(time, status) ~ g, d, tau = 3), hazard_np(Event(time, status) ~ 1, d),
                  compare_models(Event(time, status) ~ x, d, models = list(a = sx_model("cox"), b = sx_model("parsurv")), times = 2, seed = 1, rng = "core"),
                  gs_design(hr = 0.7, power = 0.9, k = 3))
  draw <- function(o, ...) {
    f <- tempfile(fileext = ".png")
    grDevices::png(f, 700, 500)
    on.exit({ grDevices::dev.off(); unlink(f) })
    set.seed(1)
    plot(o, ...)
    grDevices::dev.flush()
    f
  }
  for (o in objects) for (limit in list(list(xlim = c(0.11, 0.33)), list(ylim = c(0.11, 0.33)))) {
    expect_error(do.call(draw, c(list(o), limit)), NA)
  }
})

test_that("hazard_np warns when the log limits are far above a small estimate, and not with the linear limits", {
  set.seed(5)
  d <- data.frame(time = round(rexp(25, 0.3), 1) + 0.1, event = rbinom(25, 1, 0.6), g = "a")
  d$event[1:3] <- 1L
  w <- NULL
  withCallingHandlers(h <- hazard_np(Event(time, event) ~ g, d, conf.type = "log"),
                      warning = function(c) { w <<- c(w, conditionMessage(c)); invokeRestart("muffleWarning") })
  hz <- h@hazard[[1]]; ok <- is.finite(hz$upper) & hz$hazard > 0
  expect_identical(any(grepl("100 times the estimate", w)), any(hz$upper[ok] > 100 * hz$hazard[ok]))
  w2 <- NULL
  withCallingHandlers(hazard_np(Event(time, event) ~ g, d, conf.type = "linear"),
                      warning = function(c) { w2 <<- c(w2, conditionMessage(c)); invokeRestart("muffleWarning") })
  expect_false(any(grepl("100 times the estimate", w2)))
})

test_that("the curves of a figure differ in their line types, in both engines, and lty changes them", {
  skip_if_not_installed("ggplot2")
  expect_equal(.sx_lty(4L), c(1L, 2L, 4L, 3L)); expect_equal(.sx_lty(3L, skip = 2L), c(1L, 4L, 3L)); expect_equal(.sx_lty(3L, "dashed"), rep("dashed", 3L)); expect_equal(.sx_lty_c("33", c(2L, 1L)), c("33", "dashed", "solid"))
  look <- function(n, k) length(unique(paste(rep_len(seq_len(k), n), .sx_lty(n, ncol = k))))   # colour and type together
  expect_equal(look(24L, 8L), 24L); expect_equal(look(24L, 6L), 24L); expect_equal(look(24L, 10L), 24L)
  set.seed(4); n <- 240L
  d <- data.frame(x = stats::rnorm(n), g = factor(rep(c("A", "B", "C"), 80L)), time = stats::rexp(n) + 0.01, status = rep_len(c(1L, 2L, 0L, 1L), n))
  d$dead <- as.integer(d$status > 0L)
  a <- aj(Event(time, status) ~ g, d); a1 <- aj(Event(time, status) ~ 1, d); cx <- cox(Event(time, dead) ~ x + g, d)
  w <- parsurv(Event(time, dead) ~ x, d, baseline = "weibull")
  figures <- list(cif = a, km = km(Event(time, dead) ~ g, d, band = "ep"), hazard = hazard_np(Event(time, dead) ~ g, d),
                  rmtl = rmtl(Event(time, status) ~ g, d, tau = c(0.5, 1)), adjusted = adjusted_risk(cx, d, treatment = "g", times = 1),
                  decision = decision_curve(list(m1 = cx, m2 = w, m3 = cox(Event(time, dead) ~ 1 + x, d)), data = d, t = 1),
                  assess = assess(list(m1 = cx, m2 = w, m3 = cox(Event(time, dead) ~ 1 + x, d)), data = d, times = c(0.5, 1)))
  types <- function(p) {
    b <- ggplot2::ggplot_build(p)$data
    unique(unlist(lapply(b, function(l) if (all(c("linetype", "group", "y") %in% names(l)) && length(unique(l$group)) >= 3L) as.character(unique(l$linetype)))))
  }
  grDevices::pdf(NULL); on.exit(grDevices::dev.off())
  for (nm in names(figures)) {
    f <- figures[[nm]]; arg <- if (nm == "assess") list(what = "brier") else list()
    p <- do.call(ggplot2::autoplot, c(list(f), arg))
    expect_gte(length(types(p)), 3L)
    expect_true("6" %in% types(do.call(ggplot2::autoplot, c(list(f), arg, list(lty = 6)))), info = nm)
    expect_no_error(do.call(plot, c(list(f), arg))); expect_no_error(do.call(plot, c(list(f), arg, list(lty = c("solid", "33")))))
    expect_error(do.call(plot, c(list(f), arg, list(lty = "wavy"))), "line types"); expect_error(do.call(plot, c(list(f), arg, list(lty = -1))), "line types")
  }
  expect_no_error(hazard_plot(w, lty = "dotdash")); expect_no_error(cif_plot(a, layout = "overlay", lty = c("solid", "33")))
  p <- cif_plot(a1, layout = "overlay", engine = "ggplot2")        # one curve per cause: colour and line type by cause, with a legend
  expect_length(types(p) %||% unique(ggplot2::ggplot_build(p)$data[[length(ggplot2::ggplot_build(p)$data)]]$linetype), 2L)
  expect_equal(p$theme$legend.position, "bottom")
  s <- cif_plot(a1, layout = "stacked", col = c("red", "blue"), engine = "ggplot2")
  expect_setequal(unique(ggplot2::ggplot_build(s)$data[[1L]]$fill), c("red", "blue"))
})
