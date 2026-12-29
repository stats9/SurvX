skip_on_cran()   # time on CRAN; the continuous integration runs every test file
# report() of assess(), compare_models() and model_guide(): a complete, self-contained page whose numbers are those of the result.
page_of <- function(x, ...) { f <- tempfile(fileext = ".html"); on.exit(unlink(f)); expect_message(report(x, file = f, ...), "report written"); paste(readLines(f, encoding = "UTF-8"), collapse = "\n") }
complete <- function(p, figures) {
  for (part in c("Summary", "Figures", "Methods", "Settings", "Code", "References")) expect_match(p, paste0("<h2>", part, "</h2>"), fixed = TRUE)
  expect_match(p, "</body></html>", fixed = TRUE); expect_no_match(p, "Figure not drawn", fixed = TRUE); expect_no_match(p, "(src|href)=['\"]http")
  expect_length(regmatches(p, gregexpr("data:image/png;base64", p, fixed = TRUE))[[1L]], figures)
}
make_report_data <- function(n = 200) {
  set.seed(5); d <- data.frame(x = rnorm(n), z = rnorm(n)); a <- rexp(n, 0.3 * exp(0.6 * d$x)); b <- rexp(n, 0.15); cens <- runif(n, 0.5, 6)
  d$time <- pmin(a, b, cens); d$s <- ifelse(d$time == cens, 0L, ifelse(d$time == a, 1L, 2L)); d$e <- as.integer(d$s == 1L); d$y <- rbinom(n, 1, plogis(d$x)); d
}
test_that("report() of assess(): survival, one time, competing events, one measure, binary outcome", {
  d <- make_report_data(); m <- list(A = cox(Event(time, e) ~ x + z, d), "a <b> & c" = cox(Event(time, e) ~ z, d))
  a <- assess(m, times = c(1, 2), measures = c("brier", "auc", "calibration", "cindex", "slope")); p <- page_of(a)
  complete(p, 5L); expect_match(p, "a &lt;b&gt; &amp; c", fixed = TRUE); expect_no_match(p, "<b>", fixed = TRUE)
  expect_match(p, paste0("<td>", formatC(a@table$brier[1L], format = "f", digits = 4L), "</td>"), fixed = TRUE)
  expect_match(p, "Harrell et al. (1982)", fixed = TRUE); expect_match(p, "method of Holm", fixed = TRUE)
  complete(page_of(assess(csc(Event(time, s) ~ x, d), times = 2)), 6L); complete(page_of(assess(m[1L], times = 2, measures = "cindex"), width = 5, height = 4), 1L)
  b <- page_of(assess(plogis(d$x), outcome = d$y)); complete(b, 6L); expect_match(b, "DeLong et al. (1988)", fixed = TRUE); expect_no_match(b, "Kaplan-Meier", fixed = TRUE)
})
test_that("report() of compare_models()", {
  d <- make_report_data(); m <- list(sx_model("cox"), sx_model("parsurv", scale = "AFT"))
  x <- compare_models(Event(time, e) ~ x, d, models = m, times = c(1, 2), folds = 2, seed = 1); p <- page_of(x); complete(p, 4L)
  expect_match(p, "Cross-validated measures", fixed = TRUE); expect_match(p, "sx_model(&quot;parsurv&quot;, scale = &quot;AFT&quot;)|sx_model\\(\"parsurv\", scale = \"AFT\"\\)")
  expect_match(p, paste0("<td>", formatC(x@table$auc_cv[1L], format = "f", digits = 3L), "</td>"), fixed = TRUE)
  p <- page_of(compare_models(Event(time, e) ~ x, d, models = m, times = 1, folds = 0, measures = "threshold", cutoffs = 0.3)); complete(p, 0L)
  expect_match(p, "no figure is drawn", fixed = TRUE); expect_match(p, "Every model was fitted once", fixed = TRUE)
})
test_that("report() of model_guide(): every kind of figure, and none for interval-censored times", {
  d <- make_report_data(); d$en <- d$time / 3; d$l <- pmax(d$time - 0.3, 0); d$r <- ifelse(d$e == 1, d$time + 0.3, Inf)
  complete(page_of(model_guide(Event(time, e) ~ x, d, goal = "extrapolation", horizon = 10)), 3L); complete(page_of(model_guide(Event(time, s) ~ x, d, goal = "effect", estimand = "rate")), 2L)
  complete(page_of(model_guide(Event(time, s) ~ 1, d, goal = "description", estimand = "risk")), 1L); complete(page_of(model_guide(Event(time, e, entry = en) ~ x, d, goal = "effect")), 1L)
  p <- page_of(model_guide(Interval(l, r) ~ x, d, goal = "effect")); complete(p, 0L); expect_match(p, "exact or right-censored times", fixed = TRUE)
})
test_that("report() names a wrong file, size or object", {
  d <- make_report_data(100); a <- assess(cox(Event(time, e) ~ x, d), times = 1, measures = "brier"); g <- model_guide(Event(time, e) ~ x, d, goal = "effect")
  for (x in list(a, g)) {
    expect_error(report(x, file = 3), "file"); expect_error(report(x, file = c("a", "b")), "file"); expect_error(report(x, file = tempdir()), "is a folder")
    expect_error(report(x, file = file.path(tempdir(), "no", "a.html")), "does not exist")
    for (w in list(0, -1, NA, "a", c(1, 2), Inf)) expect_error(report(x, file = tempfile(), width = w), "width")
  }
  expect_error(report(cox(Event(time, e) ~ x, d), file = tempfile()), "assess\\(\\), compare_models\\(\\), model_guide\\(\\)")
})
test_that("report() without a file name writes to the temporary directory only", {
  d <- make_report_data(100); a <- assess(cox(Event(time, e) ~ x, d), times = 1, measures = "brier")
  here <- tempfile("empty"); dir.create(here); old <- setwd(here); on.exit({ setwd(old); unlink(here, recursive = TRUE) })
  for (x in list(a, sim_surv(20, causes = list(baseline = "exponential", rate = 0.1), seed = 1))) {
    expect_message(f <- report(x), "This file is temporary")
    expect_true(file.exists(f)); expect_null(attributes(f)); expect_identical(normalizePath(dirname(f)), normalizePath(tempdir()))
    unlink(f)
  }
  expect_length(list.files(here, all.files = TRUE, no.. = TRUE), 0L)
  expect_message(f <- report(a, "kept.html"), "kept.html", fixed = TRUE); expect_identical(list.files(here), "kept.html")
})
