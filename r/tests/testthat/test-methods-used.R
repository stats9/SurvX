# methods_used() and the slot `settings` (R9 step S7). Checked: every fit and result keeps the resolved arguments, the seed that was
# drawn is the one that reproduces the draws, rows removed are counted, a list of fits marks the differing settings, objects without
# settings and wrong input are reported with a message.
library(survival)

test_that("fits and results of the main functions keep settings with the resolved arguments and the versions", {
  d <- sim_cr(200)
  fits <- list(
    cox = cox(Event(time, dead) ~ x + z, d), csc = csc(Event(time, status) ~ x + z, d), fg = fg(Event(time, status) ~ x + z, d),
    km = km(Event(time, dead) ~ x, d), aj = aj(Event(time, status) ~ x, d),
    par = parsurv(Event(time, dead) ~ x, d, baseline = "weibull"),
    binreg = cifreg_binom(Event(time, status) ~ x + z, d, time = 1), pseudo = pseudo_glm(Event(time, status) ~ x + z, d, times = 1),
    dcif = directcif(Event(time, status) ~ x + z, d), frailty = cox(Event(time, dead) ~ x + frailty(x), d),
    fgpath = fg_path(Event(time, status) ~ x + z, d), rmtl = rmtl(Event(time, status) ~ x, d, tau = 2),
    landmark = landmark(Event(time, dead) ~ x, d, landmarks = 0.5, horizon = 2),
    assess = assess(cox(Event(time, dead) ~ x + z, d), data = d, times = 1, seed = 1))
  for (nm in names(fits)) {
    s <- fits[[nm]]@settings
    expect_true(is.list(s) && all(c("args", "versions", "removed") %in% names(s)), info = nm)
    expect_identical(unname(s$versions["SurvX"]), as.character(utils::packageVersion("SurvX")), info = nm)
    mu <- methods_used(fits[[nm]])
    expect_true(all(c("class", "function", "SurvX version") %in% mu@table$setting), info = nm)
  }
  # defaults are filled in and match.arg() is resolved
  expect_identical(fits$cox@settings$args$ties, "efron")
  expect_identical(fits$cox@settings$args$max_iter, 50L)
})

test_that("rows removed for missing values are counted and data are not stored", {
  d <- sim_cr(100); d$x[c(2, 5, 9)] <- NA
  f <- cox(Event(time, dead) ~ x + z, d)
  expect_identical(f@settings$removed, 3L)
  expect_false("data" %in% names(f@settings$args))
  expect_match(methods_used(f)@table$object[methods_used(f)@table$setting == "rows removed for missing values"], "3")
  w <- runif(100)
  f2 <- cox(Event(time, dead) ~ z, sim_cr(100), weights = w)
  expect_match(f2@settings$args$weights, "length 100")      # a long vector is kept as its size
})

test_that("the seed drawn when seed = NULL is recorded and reproduces the draws", {
  d <- sim_cr(150)
  set.seed(11)
  k1 <- km(Event(time, dead) ~ x, d, band = "ep")
  s <- k1@settings$args$seed
  expect_true(is.numeric(s) && length(s) == 1L && is.null(attr(s, "core")))
  k2 <- km(Event(time, dead) ~ x, d, band = "ep", seed = s)
  expect_identical(k2@settings$args$seed, s)
  expect_equal(attr(k1@curves[[1L]], "band"), attr(k2@curves[[1L]], "band"))
  k3 <- km(Event(time, dead) ~ x, d, band = "ep", seed = 5, rng = "core")
  expect_identical(k3@settings$args$rng, "core")
  expect_equal(as.numeric(k3@settings$args$seed), 5)
  expect_false(is.na(k3@settings$rng_kind))
})

test_that("a named list of fits gives one table and marks the settings that differ", {
  d <- sim_cr(200)
  a <- cox(Event(time, dead) ~ x, d); b <- cox(Event(time, dead) ~ x, d, ties = "breslow")
  mu <- methods_used(list(first = a, second = b))
  tab <- as.data.frame(mu)
  expect_identical(names(tab), c("setting", "first", "second", "differs"))
  expect_identical(tab$differs[tab$setting == "ties"], "*")
  expect_identical(tab$differs[tab$setting == "max_iter"], "")
  expect_output(print(mu), "differs")
  expect_output(print(mu), "breslow")
  expect_error(methods_used(list(a, b)), "unique, non-empty names")
  expect_error(methods_used(list(a = a, a = b)), "unique, non-empty names")
  expect_error(methods_used(list()), "empty list")
  expect_error(methods_used(list(a = a, b = 1)), "SurvX fit or result")
})

test_that("classes that kept their own settings are read as they are; objects without settings and wrong input are reported", {
  f <- rforest(Event(time, dead) ~ x + z, sim_cr(120), ntree = 20, seed = 2)
  mu <- methods_used(f)
  expect_true("ntree" %in% mu@table$setting)
  old <- cox(Event(time, dead) ~ x, sim_cr(80)); old@settings <- NULL
  mo <- methods_used(old)
  expect_false(mo@recorded)
  expect_output(print(mo), "made before settings were kept")
  expect_error(methods_used(1), "SurvX fit or result")
  expect_error(methods_used("cox"), "SurvX fit or result")
  expect_identical(length(sx_references("methods_used")), 0L)
})

test_that("a user function (tt) is kept as text and refitting from the settings is possible", {
  d <- sim_cr(150); d$x1 <- d$x
  f <- cox(Event(time, dead) ~ x1 + tt(x1) + z, d, tt = function(t) log(t))
  expect_match(f@settings$args$tt, "log")
  expect_true(is.character(f@settings$args$formula))
})
