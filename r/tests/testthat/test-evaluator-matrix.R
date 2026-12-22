# every evaluator against the kinds of object of the package: a result or a refusal in the words of the package, never an
# internal error
skip_on_cran()   # long-running file: run with NOT_CRAN=true (tools/run_tests.R does)
quiet <- function(e) tryCatch({ suppressWarnings(invisible(capture.output(force(e)))); "ok" }, error = function(z) conditionMessage(z))
internal <- paste0("subscript|number of dimensions|non-conformable|unused argument|could not find|is missing, with no|",
                   "\\$ operator|no applicable method|non-numeric|arguments imply|undefined columns|TRUE/FALSE|formal argument|object '.*' not found")

mx_data <- function() {
  set.seed(3); n <- 200
  d <- data.frame(x = rnorm(n), g = factor(sample(c("a", "b"), n, TRUE)), id = sample(1:40, n, TRUE), z = rbinom(n, 1, 0.5))
  t1 <- rexp(n, 0.1 * exp(0.6 * d$x)); t2 <- rexp(n, 0.06); cc <- runif(n, 1, 25)
  d$time <- pmin(t1, t2, cc); d$status <- ifelse(d$time == cc, 0, ifelse(d$time == t1, 1, 2)); d$ev <- as.integer(d$status == 1)
  d$o <- rnorm(n, 0, 0.1); d$en <- runif(n) * d$time * 0.5
  d
}

test_that("every evaluator answers or refuses every kind of object in the words of the package", {
  d <- mx_data()
  fs <- Event(time, ev) ~ x + g; fc <- Event(time, status) ~ x + g
  obj <- list(
    cox = cox(fs, d), cox_strata = cox(Event(time, ev) ~ x + strata(g), d), cox_off = cox(Event(time, ev) ~ x + offset(o), d),
    cox_entry = cox(Event(time, ev, entry = en) ~ x, d), cox_tt = cox(Event(time, ev) ~ x + tt(x), d, tt = function(t) log(t)),
    csc = csc(fc, d), fg = fg(fc, d), fg_path = fg_path(fc, d, seed = 1), directcif = directcif(fc, d), cure = cure(fs, d),
    parsurv = parsurv(fs, d), binom = cifreg_binom(fc, d, time = 5), pseudo = pseudo_glm(fc, d, times = 5, link = "logit"),
    forest = rforest(fs, d, ntree = 30, seed = 1), landmark = landmark(Event(time, status) ~ g, d, landmarks = c(1, 2), horizon = 3),
    superlm = landmark(Event(time, status) ~ x, d, landmarks = c(1, 2), horizon = 3, model = "csc"),
    km = km(Event(time, ev) ~ g, d), aj = aj(fc, d), rmtl = rmtl(Event(time, status) ~ g, d, tau = 5),
    hazard = hazard_np(Event(time, ev) ~ g, d), turnbull = turnbull(Interval(time, ifelse(ev == 1, time + 0.5, Inf)) ~ 1, d, B = 0),
    causal = causal_forest(Event(time, ev) ~ x + g, d, treatment = "z", horizon = 5, ntree = 60, seed = 1),
    design = gs_design(k = 3, hr = 0.7), roc = roc_curve(d$x, d$time, d$ev, times = 5), risk = risk_input(plogis(d$x), times = 5),
    other = lm(time ~ x, d))
  one <- c("cox", "cox_strata", "cox_off", "cox_entry", "cox_tt", "cure", "parsurv", "forest", "km", "hazard", "causal", "other")
  for (m in names(obj)) {
    f <- obj[[m]]
    dd <- d; if (m %in% one) dd$status <- dd$ev
    fo <- if (m %in% one) fs else fc
    out <- list(
      assess = quiet(assess(f, data = dd, times = 5)),
      cindex = quiet(cindex(f, newdata = dd, times = 5)),
      decision = quiet(decision_curve(f, data = dd, t = 5)),
      roc = quiet(roc_curve(f, data = dd, times = 5)),
      compare = quiet(compare_models(fo, dd, models = list(m = function(formula, data) f), times = 5, folds = 1)),
      scan = quiet(model_scan(fo, dd, times = 5, folds = 2, seed = 1, families = "none", models = list(m = function(formula, data) f))),
      adjusted = quiet(adjusted_risk(f, "g", data = dd, times = 5)),
      time_effects = quiet(time_effects(f)),
      report = quiet(report(f, file = tempfile())),
      references = quiet(sx_references(f)))
    for (e in names(out)) expect_false(grepl(internal, out[[e]]), info = paste(m, e, out[[e]]))
    # objects that predict no risk of an event are never scored
    if (m %in% c("landmark", "superlm", "km", "aj", "rmtl", "hazard", "turnbull", "causal", "design", "roc", "other"))
      for (e in c("decision", "compare", "scan")) expect_true(out[[e]] != "ok", info = paste(m, e))
    # regression models of the risk are evaluated
    if (m %in% c("cox", "cox_strata", "cox_off", "csc", "fg", "fg_path", "directcif", "cure", "parsurv", "forest"))
      for (e in c("assess", "compare", "scan")) expect_identical(out[[e]], "ok", info = paste(m, e))
    # a model of one time is evaluated at that time, not over a time range
    if (m == "binom") {
      for (e in c("assess", "compare", "cindex", "decision")) expect_identical(out[[e]], "ok", info = paste(m, e))
      expect_match(out$scan, "at time 5 only")
    }
  }
})

test_that("model_scan(families = ) restricts or replaces the candidates", {
  d <- mx_data(); fs <- Event(time, ev) ~ x + g
  run <- function(...) suppressWarnings(model_scan(fs, d, times = 5, folds = 3, seed = 1, depth = "quick", ...))
  expect_setequal(as.data.frame(run(families = c("cox", "fg_path")))$model, c("Cox", "penalised Fine-Gray (lasso)"))
  # depth = "full": every penalty, split method and distribution; the coherent incidences with competing risks
  single <- vapply(SurvX:::.scan_select("auto", "single", 1L, "full", 100L, TRUE, 1L, FALSE, 1L), `[[`, "", "name")
  expect_equal(sum(grepl("^penalised", single)), 6L); expect_equal(sum(grepl("^random forest", single)), 3L)
  expect_equal(sum(grepl("^cure", single)), 16L)
  comp <- vapply(SurvX:::.scan_select("auto", "competing", 1L, "full", 100L, FALSE, 2L, FALSE, 1L), `[[`, "", "name")
  expect_true("coherent Fine-Gray" %in% comp); expect_false(anyDuplicated(comp) > 0L)
  expect_equal(sum(grepl("^cause-specific", comp)), 9L)
  one <- model_scan(Event(time, status) ~ x + g, d, times = 5, folds = 2, seed = 1, families = "cif_coherent")
  expect_identical(as.data.frame(one)$model, "coherent Fine-Gray")
  expect_true(is.finite(as.data.frame(one)$ibs_cv))
  own <- run(families = "none", models = list(mine = sx_model("cox")))
  # a model of the package given by the user is scored by its probabilities, as the built-in one
  expect_equal(as.data.frame(own)$ibs_cv, as.data.frame(run(families = "cox"))$ibs_cv)
  expect_error(run(families = "fg"), "does not apply to one event type")
  expect_error(run(families = "forest"), "is not a model family")
  expect_error(run(families = "none"), "needs models")
  expect_error(run(families = "none", models = list(m = function(formula, data) lm(time ~ x, data))), "no model could be compared")
})

test_that("model_scan() reports the measures of compare_models()", {
  d <- mx_data(); fs <- Event(time, ev) ~ x + g
  s <- suppressWarnings(model_scan(fs, d, times = 5, folds = 3, seed = 1, families = "cox", measures = c("brier", "auc", "d", "threshold"), cutoffs = 0.3))
  cm <- compare_models(fs, d, models = list(Cox = sx_model("cox")), times = 5, folds = 3, seed = 1, measures = c("brier", "auc", "d", "threshold"), cutoffs = 0.3)
  pt <- as.data.frame(s, what = "per_time")
  for (v in c("brier_cv", "brier_se_cv", "auc_se_cv", "d_cv")) expect_equal(pt[[v]], as.data.frame(cm)[[v]], info = v)
  expect_equal(as.data.frame(s, what = "threshold")$sensitivity_cv, as.data.frame(cm, what = "threshold")$sensitivity_cv)
  expect_false(any(grepl("^calib|^oe", names(pt))))
  expect_true(is.na(as.data.frame(s)$calib_cv))
  expect_error(model_scan(fs, d, measures = "threshold"), "needs cutoffs")
})

test_that("assess() refits a model from its stored call only when that gives back the model", {
  d <- mx_data(); fs <- Event(time, ev) ~ x + g
  f <- cox(fs, d)
  val <- function(...) as.data.frame(assess(..., times = 5, validation = "cv", folds = 3, seed = 1), what = "validation")
  expect_equal(val(f, data = d), val(f, data = d, fit = function(z) cox(fs, z)))
  expect_error(val(f, data = d[1:120, ]), "does not give back the predictions")
  w <- runif(nrow(d))
  expect_error(val(cox(fs, d, weights = w), data = d), "one value for every row")
  expect_error(val(rforest(fs, d, ntree = 30), data = d), "give fit = function")
})

test_that("delayed entry and unsuitable tt functions are named", {
  d <- mx_data()
  f <- cox(Event(time, ev, entry = en) ~ x, d)
  expect_error(cindex(f, newdata = d), "delayed entry")
  expect_error(assess(f, data = d, times = 5), "landmark = s")
  expect_error(cox(Event(time, ev) ~ x + tt(x), d, tt = function(x, t) x * t), "function of the time only")
  expect_error(Event(d$en, d$time, d$ev), "Event\\(time, status, entry = entry\\)")
})
