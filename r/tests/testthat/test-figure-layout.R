# The texts of the base figures do not lie on each other: margins, legend and caption are computed from the texts and the size of the figure.
test_that("the foot of a figure has room for the axis title, the caption and every row of the legend", {
  foot <- SurvX:::.sx_foot_lines; lay <- SurvX:::.sx_lay
  on.exit({ lay$caption <- 0; lay$legend <- TRUE })
  lay$legend <- TRUE; lay$caption <- 0
  one <- foot(1); three <- foot(3, 0.75)
  expect_equal(one, 6.4)
  expect_gt(three, one)
  lay$caption <- 2; expect_gt(foot(3, 0.75), three)
  lay$legend <- FALSE; expect_equal(foot(3, 0.75), 6.4)
})

test_that("legends, titles and captions fit in figures of several widths, and the switches are restored", {
  x <- sample_size_surv(power = 0.8, hr = 0.7, accrual = 2, followup = 3, survival = list(median = 4))
  q <- adaptive_analysis(adaptive_design("inverse_normal", alpha = 0.025, futility = 0.5), p1 = 0.1, events1 = 60, events2 = 60, hr = 0.7, cp = 0.8, events2_min = 30, events2_max = 240)
  note <- strrep("a long note ", 20)
  for (width in c(4.5, 7)) {
    grDevices::pdf(NULL, width = width, height = 5)
    for (m in list(x, q)) for (caption in list(NULL, note)) for (legend in c(TRUE, FALSE)) expect_no_error(plot(m, caption = caption, legend = legend))
    grDevices::dev.off()
  }
  expect_identical(SurvX:::.sx_lay$caption, 0)
  expect_true(SurvX:::.sx_lay$legend)
})

test_that("a legend wider than the figure is drawn with smaller letters", {
  grDevices::pdf(NULL, width = 4, height = 4); on.exit(grDevices::dev.off())
  graphics::plot(1:2); sizes <- numeric()
  room <- graphics::par("fin")[1L] - abs(graphics::par("mai")[2L] - graphics::par("mai")[4L])
  local_mocked_bindings(legend = function(..., cex, plot = TRUE) { if (plot) sizes <<- c(sizes, cex); list(rect = list(w = 2 * room / graphics::par("pin")[1L] * diff(graphics::par("usr")[1:2]), h = 0.1)) }, .package = "graphics")
  SurvX:::.sx_legend("bottom", legend = "wide", cex = 0.8)
  expect_equal(sizes, 0.8 * 0.6)
})

test_that("hazard_plot() with one cause writes its title and the name of the cause on different lines", {
  set.seed(1); d <- data.frame(time = rexp(80), status = rep(0:3 %% 3, 20))
  f <- csc(Event(time, status) ~ 1, d, baseline = "exponential")
  grDevices::pdf(NULL); on.exit(grDevices::dev.off())
  seen <- list()
  local_mocked_bindings(mtext = function(text, side = 3, line = 0, ...) seen[[text]] <<- line, title = function(main = NULL, line = NA, ...) if (!is.null(main)) seen[[main]] <<- line, .package = "graphics")
  hazard_plot(f, cause = 1, title = "Relapse", subtitle = "Below")
  expect_gt(seen[["Relapse"]], seen[["Below"]] + 0.8)
  expect_gt(seen[["Below"]], seen[["Cause 1"]] + 0.8)
})

test_that("the interval of a step curve is one ribbon in ggplot2, without separate rectangles", {
  skip_if_not_installed("ggplot2")
  set.seed(1); d <- data.frame(time = rexp(60), status = rep(0:2, 20), g = rep(c("a", "b"), 30))
  a <- aj(Event(time, status) ~ g, d); g <- cif_plot(a, engine = "ggplot2")
  kinds <- vapply(g$layers, function(l) class(l$geom)[1L], "")
  expect_true("GeomRibbon" %in% kinds); expect_false("GeomRect" %in% kinds)
  r <- g$layers[[which(kinds == "GeomRibbon")[1L]]]$data
  if (!nrow(r)) r <- g$layers[[which(kinds == "GeomRibbon")[2L]]]$data
  one <- r[r$curve == r$curve[1L] & r$cause == r$cause[1L], ]
  expect_false(is.unsorted(one$time))
  # the limits change only where the time stays: vertical edges, horizontal lines
  expect_true(all(diff(one$time) == 0 | (diff(one$lower) == 0 & diff(one$upper) == 0)))
})
