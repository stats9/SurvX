# A model that did not converge is named once by every function that computes something from it.
msgs <- function(e) { w <- character(); withCallingHandlers(invisible(capture.output(force(e))), warning = function(k) { w <<- c(w, conditionMessage(k)); invokeRestart("muffleWarning") }); w[grepl("did not converge", w)] }
set.seed(3); n <- 300; x <- rnorm(n); a <- rexp(n, 0.3 * exp(0.8 * x)); b <- rexp(n, 0.2 * exp(-0.4 * x)); cc <- runif(n, 0, 8)
d <- data.frame(x = x, g = factor(rep(c("a", "b"), length.out = n)), time = pmin(a, b, cc), status = ifelse(cc < pmin(a, b), 0L, ifelse(a < b, 1L, 2L)))
d$any <- as.integer(d$status > 0); cr <- Event(time, status) ~ x + g; one <- Event(time, any) ~ x + g
bad <- suppressWarnings(list(cox = cox(one, d, max_iter = 1), csc = csc(cr, d, max_iter = 1), par_csc = csc(cr, d, baseline = "weibull", max_iter = 1), fg = fg(cr, d, max_iter = 1),
  directcif = directcif(cr, d, max_iter = 1), parsurv = parsurv(one, d, max_iter = 1), cure = cure(Event(time, any) ~ x, d, max_iter = 1),
  binreg = cifreg_binom(cr, d, time = 2, max_iter = 1), pseudo = pseudo_glm(cr, d, times = 2, max_iter = 1)))

test_that("predict() and plot() of every model give the warning once", {
  grDevices::pdf(NULL); on.exit(grDevices::dev.off())
  for (m in names(bad)) {
    expect_length(msgs(predict(bad[[m]], d[1:2, ], times = 2)), 1L)
    expect_length(msgs(plot(bad[[m]])), 1L)
  }
  expect_length(msgs(predict(csc(cr, d), d[1:2, ], times = 2)), 0L)
  expect_length(msgs(for (i in 1:2) predict(bad$csc, d[1:2, ], times = 2)), 2L)        # two calls of the user
})

test_that("the functions that take a model give the warning once and name the model", {
  good <- csc(cr, d)
  expect_match(msgs(assess(list(a = bad$csc, b = good, c = bad$fg), data = d, times = 2, cause = 1)), "models 'a', 'c' did not converge")
  expect_match(msgs(decision_curve(list(m = bad$csc), data = d, t = 2)), "model 'm' did not converge")
  expect_match(msgs(cif_coherent(bad$fg, fg(cr, d, cause = 2), newdata = d[1:2, ], times = 2, interval = FALSE)), "model 1 did not converge")
  expect_match(msgs(predictive_bound(good, d[1:150, ], horizon = 3, incidence = bad$csc)), "the model given as incidence did not converge")
  expect_length(msgs(adjusted_risk(bad$csc, d, "g", times = 2, B = 20, seed = 1)), 1L)          # not once for each bootstrap sample
  expect_length(msgs(cif_data(bad$csc, d[1:2, ], times = 2, B = 20, seed = 1)), 1L)
  expect_length(msgs(simulate(bad$par_csc, newdata = d[1:5, ], seed = 1)), 1L)
  expect_length(msgs(cindex(bad$cox)), 1L)
  expect_length(msgs(roc_curve(bad$csc, data = d, times = 2, cause = 1)), 1L)
})

test_that("comparisons report the convergence of their own fits in the result", {
  expect_length(msgs(compare_models(cr, d, models = list(sx_model("csc", max_iter = 1), sx_model("fg")), times = 2, folds = 2, seed = 1)), 0L)
})
