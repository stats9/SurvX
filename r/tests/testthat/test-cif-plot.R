skip_on_cran()   # time on CRAN; the continuous integration runs every test file
test_that("cif_data() reproduces predict() at typical covariate values and on average", {
  d <- sim_cr(); fm <- Event(time, status) ~ x + z; tp <- c(0.5, 1, 2)
  fj <- directcif(fm, d); ff <- fg(fm, d); fs <- csc(fm, d)
  prof <- data.frame(x = mean(d$x), z = mean(d$z))
  expect_close(cif_data(fj, conf.int = FALSE, times = tp)$cif,
               c(predict(fj, prof, times = tp, cause = 1), predict(fj, prof, times = tp, cause = 2)), 1e-10)
  expect_close(cif_data(ff, cause = 1, conf.int = FALSE, times = tp)$cif, predict(ff, prof, times = tp), 1e-10)
  expect_close(cif_data(fs, conf.int = FALSE, times = tp)$cif,
               c(predict(fs, prof, times = tp, cause = 1), predict(fs, prof, times = tp, cause = 2)), 1e-10)
  expect_close(cif_data(fj, type = "marginal", conf.int = FALSE, cause = 1, times = tp)$cif,
               colMeans(predict(fj, times = tp, cause = 1)), 1e-10)
})

test_that("unadjusted cause-specific Cox equals Aalen-Johansen", {
  d <- sim_cr(); tp <- c(0.5, 1, 2)
  fs <- csc(Event(time, status) ~ x + z, d)
  ajr <- summary(aj(Event(time, status) ~ 1, d), times = tp)@tables[[1]]
  expect_close(cif_data(fs, type = "unadjusted", conf.int = FALSE, times = tp)$cif, c(ajr$cif.1, ajr$cif.2), 1e-10)
})

test_that("bootstrap bands are reproducible and contain the estimate", {
  d <- sim_cr(); ff <- fg(Event(time, status) ~ x + z, d)
  b1 <- cif_data(ff, cause = 1, B = 30, seed = 7, times = c(1, 2))
  b2 <- cif_data(ff, cause = 1, B = 30, seed = 7, times = c(1, 2))
  expect_identical(c(b1$lower, b1$upper), c(b2$lower, b2$upper))
  expect_true(all(b1$lower <= b1$cif & b1$cif <= b1$upper))
})

test_that("the subtitle of cif_plot() states the intervals and the band that are drawn", {
  skip_if_not_installed("ggplot2")
  d <- sim_cr(); f <- directcif(Event(time, status) ~ x + z, d); a <- aj(Event(time, status) ~ 1, d, band = "ep", B = 100, seed = 1)
  said <- function(...) gsub("\n", " ", with_null_device(cif_plot(..., engine = "ggplot2"))$labels$subtitle)
  expect_match(said(f, level = 0.9), "^Typical covariate values: .*, 90% pointwise intervals$")
  expect_no_match(said(f, conf.int = FALSE), "intervals")
  expect_match(said(list(model = f, aj = a)), "95% pointwise intervals; dotted: 95% simultaneous band \\(equal precision\\)$")
  expect_no_match(said(list(model = f, aj = a), band = FALSE), "dotted")
})

test_that("the values written at mark.times are computed at these times", {
  skip_if_not_installed("ggplot2")
  d <- sim_cr(); f <- directcif(Event(time, status) ~ x + z, d); g <- fg(Event(time, status) ~ x + z, d); a <- aj(Event(time, status) ~ 1, d); at <- c(1.703, 0.61)
  written <- function(x, ...) {
    p <- with_null_device(cif_plot(x, mark.times = at, conf.int = FALSE, engine = "ggplot2", ...))
    own <- Filter(function(l) inherits(l$geom, "GeomText"), p$layers)
    expect_length(own, 1L)
    own[[1L]]$data
  }
  for (x in list(f, g, a)) {
    m <- written(x)
    expect_equal(m$cif, cif_data(x, times = sort(at), conf.int = FALSE)$cif, tolerance = 1e-12)
    expect_identical(m$text, sprintf("%.3f", m$cif))
  }
  m <- written(list(m = f, n = g), reference = TRUE, cause = 1)
  expect_equal(m$cif[m$model == "Aalen-Johansen"], cif_data(a, times = sort(at), cause = 1)$cif, tolerance = 1e-12)
  expect_no_error(with_null_device(cif_plot(list(m = f, a = a), mark.times = c(at, 1e6), layout = "overlay")))
  expect_null(attr(with_null_device(cif_plot(f, mark.times = at)), "marked"))
})

test_that("the area above a stacked figure of some causes is not called free of events", {
  d <- sim_cr(); f <- directcif(Event(time, status) ~ x + z, d)
  expect_identical(SurvX:::.rest_text(1:2, 2L), "no event yet")
  expect_identical(SurvX:::.rest_text(2L, 2L), "no event of these causes")
  drawn <- with_null_device(cif_plot(f, layout = "stacked", cause = 1))
  expect_null(attr(drawn, "rest"))
})

test_that("plots of every class draw without error", {
  d <- sim_cr(); nd <- data.frame(x = c(0, 1), z = 0); fm <- Event(time, status) ~ x + z
  f1 <- cox(Event(time, dead) ~ x + z, d); f2 <- fg(fm, d); f3 <- csc(fm, d); f4 <- directcif(fm, d)
  expect_no_error(with_null_device({
    plot(f1, newdata = nd); plot(f2, newdata = nd, B = 20); plot(f3, B = 20); plot(f4, newdata = nd)
    cif_plot(list(direct = f4, "Fine-Gray" = f2, CSC = f3), B = 20, layout = "overlay")
    cif_plot(f4, layout = "stacked")
    cif_plot(f4, type = "unadjusted", reference = TRUE)
    cif_plot(f4, main = paste(rep("a long title that must be wrapped", 6), collapse = " "))
  }))
  skip_if_not_installed("ggplot2")
  expect_no_error(with_null_device(print(cif_plot(list(direct = f4, "Fine-Gray" = f2), B = 20, engine = "ggplot2"))))
})
