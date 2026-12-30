# model_guide() (R9): the question is asked, the rows follow the rules of docs/R9_MODEL_GUIDE_DESIGN.md, the family step and the nested tests
# are checked against parsurv() and the likelihood-ratio test, the checks against ph_test().
skip_on_cran()   # long-running file: run with NOT_CRAN=true (tools/run_tests.R does)
library(survival)

.mg_data <- function(n = 300, seed = 11) {
  set.seed(seed)
  d <- data.frame(x = rnorm(n), g = factor(sample(c("a", "b"), n, TRUE)))
  d$time <- round(rweibull(n, 1.3, 2) * exp(-0.3 * d$x), 2) + 0.01
  cs <- sample(1:2, n, TRUE)
  d$status <- ifelse(runif(n) < 0.3, 0L, cs)
  d$ev <- as.integer(d$status == 1L)
  d
}

test_that("the question is asked: no goal and no estimand are chosen for the user", {
  d <- .mg_data()
  expect_error(model_guide(Event(time, ev) ~ x, d), "say what the model is for")
  expect_error(model_guide(Event(time, status) ~ x, d, goal = "effect"), "rate.*risk|estimand")
  expect_error(model_guide(Event(time, status) ~ x, d, goal = "effect", estimand = "rate", cause = 3), "no events of cause")
  expect_error(model_guide(Event(time, ev) ~ x, d, goal = "effect", cause = 2), "cause must be 1")
  expect_error(model_guide(Event(time, ev) ~ x, d, goal = "effect", horizon = -1), "horizon")
  expect_error(model_guide(cox(Event(time, ev) ~ x, d), d, goal = "effect"), "takes a formula")
})

test_that("one event type: roles follow the goal", {
  d <- .mg_data()
  r <- function(goal, fn, ...) { g <- model_guide(Event(time, ev) ~ x, d, goal = goal, ...); as.data.frame(g)$role[as.data.frame(g)$model == fn] }
  expect_equal(r("effect", "cox"), "recommended")
  expect_equal(r("extrapolation", "parsurv"), "recommended")
  expect_equal(r("extrapolation", "km"), "not for this question")
  expect_equal(r("extrapolation", "cox"), "not for this question"); expect_equal(r("effect", "cox", horizon = 100), "not for this question")   # as the route says
  expect_equal(r("description", "km"), "recommended")
  expect_equal(r("effect", "fg"), "not for this question")
  expect_equal(r("effect", "turnbull"), "not for this question")
  g <- model_guide(Event(time, ev) ~ x, d, goal = "effect")
  expect_equal(nrow(as.data.frame(g)), 18L)
  expect_equal(g@estimand, "none")
})

test_that("competing events: the estimand moves the recommendation (Austin et al. 2016, Table 3)", {
  d <- .mg_data()
  role <- function(est, fn) { g <- model_guide(Event(time, status) ~ x, d, goal = "prediction", estimand = est); m <- as.data.frame(g); m$role[m$model == fn] }
  expect_equal(role("rate", "csc"), "recommended"); expect_equal(role("rate", "fg"), "alternative")
  expect_equal(role("risk", "fg"), "recommended"); expect_equal(role("risk", "csc"), "alternative")
  expect_equal(role("both", "csc"), "recommended"); expect_equal(role("both", "fg"), "recommended")
  expect_equal(role("both", "km"), "not for this question")
  g <- model_guide(Event(time, status) ~ x, d, goal = "effect", estimand = "both")
  expect_true(any(grepl("Latouche", g@advice)))
})

test_that("family step: AIC, BIC and the nested tests equal parsurv() and the likelihood-ratio test", {
  d <- .mg_data()
  g <- model_guide(Event(time, ev) ~ x, d, goal = "extrapolation", horizon = 20)
  fam <- as.data.frame(g, what = "families")
  expect_equal(fam$family, c("exponential", "weibull", "gompertz", "lognormal", "loglogistic", "gengamma", "rp2", "rp3", "rp4"))
  for (b in fam$family) {
    m <- if (startsWith(b, "rp")) parsurv(Event(time, ev) ~ x, d, baseline = "rp", df = as.integer(substring(b, 3L))) else parsurv(Event(time, ev) ~ x, d, baseline = b)
    k <- length(m@coefficients)
    expect_equal(fam$loglik[fam$family == b], m@loglik, tolerance = 1e-10)
    expect_equal(fam$aic[fam$family == b], -2 * m@loglik + 2 * k, tolerance = 1e-10)
    expect_equal(fam$bic[fam$family == b], -2 * m@loglik + log(sum(d$ev)) * k, tolerance = 1e-10)
  }
  expect_equal(min(fam$d_aic), 0)
  expect_true(any(grepl("beyond the longest follow-up", g@notes)))
  nt <- as.data.frame(g, what = "nested")
  expect_equal(nt$smaller, c("weibull", "lognormal", "exponential", "exponential")); expect_equal(nt$df, c(1, 1, 2, 1))
  ll <- stats::setNames(fam$loglik, fam$family)
  i <- 1L; stat <- 2 * (ll[["gengamma"]] - ll[["weibull"]])
  expect_equal(nt$statistic[i], stat, tolerance = 1e-10)
  expect_equal(nt$p[i], stats::pchisq(stat, 1, lower.tail = FALSE), tolerance = 1e-8)
  expect_equal(nt$p[3L], stats::pchisq(2 * (ll[["gengamma"]] - ll[["exponential"]]), 2, lower.tail = FALSE), tolerance = 1e-8)
  # Gompertz and log-logistic are not nested in the generalized gamma: no test for them
  expect_false(any(c("gompertz", "loglogistic") %in% nt$smaller))
  expect_equal(g@horizon, 20)
})

test_that("competing events: the family step is the cause-specific hazard of the cause of interest", {
  d <- .mg_data()
  g <- model_guide(Event(time, status) ~ x, d, goal = "description", estimand = "rate", cause = 2)
  m <- parsurv(Event(time, as.integer(status == 2L)) ~ x, d, baseline = "weibull")
  expect_equal(as.data.frame(g, what = "families")$loglik[2L], m@loglik, tolerance = 1e-10)
  g2 <- model_guide(Event(time, status) ~ x, d, goal = "description", estimand = "risk")
  expect_null(g2@families); expect_error(as.data.frame(g2, what = "families"), "family step runs")
})

test_that("checks are the tests of proportional hazards of the models that answer the question", {
  d <- .mg_data()
  g <- model_guide(Event(time, ev) ~ x, d, goal = "effect")
  ph <- as.data.frame(ph_test(cox(Event(time, ev) ~ x, d)))
  ck <- as.data.frame(g, what = "checks")
  expect_equal(ck$chisq, ph$chisq[ph$term != "GLOBAL"], tolerance = 1e-10)
  g2 <- model_guide(Event(time, status) ~ x, d, goal = "prediction", estimand = "both")
  expect_equal(sort(unique(as.data.frame(g2, what = "checks")$model)), c("csc()", "fg()"))
  expect_error(as.data.frame(model_guide(Event(time, ev) ~ x, d, goal = "description"), what = "checks"), "no 'checks' table")
})

test_that("printing, summary, a formula without covariates and scan = TRUE", {
  d <- .mg_data()
  g <- model_guide(Event(time, ev) ~ 1, d, goal = "description")
  out <- utils::capture.output(print(g)); expect_true(any(grepl("Question asked", out))); expect_true(any(grepl("Family step", out)))
  out2 <- utils::capture.output(summary(g)); expect_true(any(grepl("^Not for this question:", out2)))
  expect_null(g@checks)
  gs <- model_guide(Event(time, ev) ~ x, d, goal = "prediction", scan = TRUE, folds = 3, seed = 1)
})

test_that("the route follows the rules G1-G7 with the level alpha chosen by the user", {
  d <- .mg_data()
  rt <- function(...) as.data.frame(model_guide(...), what = "route")
  # G1: a horizon beyond the follow-up needs a parametric model; semiparametric and non-parametric are refused
  r <- rt(Event(time, ev) ~ x, d, goal = "extrapolation", horizon = 100)
  expect_true(grepl("parametric", r$route[r$verdict == "recommended"][1L]))
  expect_equal(r$verdict[r$route == "semiparametric"], "not for this question")
  expect_equal(r$verdict[r$route == "non-parametric"], "not for this question")
  # G2 and G3: the same data, alpha moves the verdict on proportionality (the p-value is printed in both)
  g <- model_guide(Event(time, ev) ~ x, d, goal = "effect")
  p <- as.data.frame(g, what = "checks")$p_holm
  r1 <- as.data.frame(model_guide(Event(time, ev) ~ x, d, goal = "effect", alpha = p / 2), what = "route")
  r2 <- as.data.frame(model_guide(Event(time, ev) ~ x, d, goal = "effect", alpha = min(0.99, p * 2)), what = "route")
  expect_equal(r1$rule[r1$verdict == "recommended"][1L], "G2")
  expect_equal(r2$rule[r2$verdict == "recommended"][1L], "G3")
  expect_equal(g@alpha, 0.05)
  expect_error(model_guide(Event(time, ev) ~ x, d, goal = "effect", alpha = 2), "alpha")
  # G7: prediction inside the follow-up is decided by the data
  expect_equal(rt(Event(time, ev) ~ x, d, goal = "prediction")$rule[1L], "G7")
  # G0: description is non-parametric
  expect_equal(rt(Event(time, ev) ~ x, d, goal = "description")$route[1L], "non-parametric")
  # G5: competing events state the estimand
  r5 <- rt(Event(time, status) ~ x, d, goal = "effect", estimand = "risk")
  expect_true(any(r5$rule == "G5"))
})

test_that("a Royston-Parmar fit clearly better than the Weibull makes the route flexible (G4)", {
  set.seed(3); n <- 1500
  u <- runif(n); tt <- ifelse(runif(n) < 0.5, rexp(n, 3), 4 + rexp(n, 0.3))   # a hazard that no standard family follows
  d <- data.frame(time = tt, ev = rbinom(n, 1, 0.9), x = rnorm(n))
  g <- model_guide(Event(time, ev) ~ x, d, goal = "extrapolation", horizon = 20)
  fam <- as.data.frame(g, what = "families")
  aw <- fam$aic[fam$family == "weibull"]; ar <- min(fam$aic[startsWith(fam$family, "rp")])
  expect_gt(aw - ar, 2)
  rt <- as.data.frame(g, what = "route")
  expect_equal(rt$route[1L], "flexible parametric"); expect_equal(rt$rule[1L], "G1, G4")
})

test_that("the table of what each function accepts is the behaviour of the functions", {
  set.seed(5); n <- 300
  d <- data.frame(x = rnorm(n), z = rnorm(n), g = sample(1:40, n, TRUE), s = factor(sample(letters[1:3], n, TRUE)))
  d$time <- round(rexp(n, 0.3 * exp(0.3 * d$x)) + 0.05, 2); d$e0 <- round(runif(n, 0, 0.04), 3)
  d$tr <- rbinom(n, 1, 0.5); d$st2 <- rbinom(n, 1, 0.7); d$st3 <- ifelse(runif(n) < 0.25, 0L, sample(1:2, n, TRUE)); d$L <- pmax(d$time - 0.1, 0.01); d$R <- d$time + 0.1
  rhs <- c(entry = "x", cluster = "x + cluster(g)", strata = "x + strata(s)", offset = "x + offset(z)", frailty = "x + frailty(g)", interval = "x")
  mk <- function(st, f) as.formula(paste(if (f == "interval") "Interval(L, R)" else if (f == "entry") paste0("Event(time, ", st, ", entry = e0)") else paste0("Event(time, ", st, ")"),
                                         "~", rhs[[f]]), env = globalenv())
  ok <- function(fun, st, f) !inherits(tryCatch(suppressWarnings(suppressMessages(fun(mk(st, f)))), error = function(e) e), "error")
  fits <- list(
    single = list(
      rmst = function(f) { y <- f[[2L]]; if (length(y) > 3L || y[[1L]] == quote(Interval)) stop("times and status only"); rmst(d$time, d$st2, tau = 2) },
      landmark = function(f) landmark(update(f, . ~ s), d, landmarks = 0.3, horizon = 2, model = "aj"),
      causal_forest = function(f) causal_forest(f, d, treatment = "tr", horizon = 2, ntree = 50, nuisance_trees = 50, seed = 1, rng = "core"),
      km = function(f) km(update(f, . ~ s), d), hazard_np = function(f) hazard_np(update(f, . ~ s), d), cox = function(f) cox(f, d),
      parsurv = function(f) parsurv(f, d), cure = function(f) cure(f, d), turnbull = function(f) turnbull(update(f, . ~ s), d, B = 0),
      rforest = function(f) rforest(f, d, ntree = 5, seed = 1, rng = "core"), pseudo_glm = function(f) pseudo_glm(f, d, times = 1, type = "survival")),
    competing = list(
      aj = function(f) aj(update(f, . ~ s), d), csc = function(f) csc(f, d), fg = function(f) fg(f, d, cause = 1), directcif = function(f) directcif(f, d, cause = 1),
      cifreg_binom = function(f) cifreg_binom(f, d, time = 1), pseudo_glm = function(f) pseudo_glm(f, d, times = 1, type = "cuminc"),
      rmtl = function(f) rmtl(update(f, . ~ s), d, tau = 2), landmark = function(f) landmark(f, d, landmarks = 0.3, horizon = 2, model = "fg"),
      fg_path = function(f) fg_path(f, d, nlambda = 5, select = "none", folds = 3, seed = 1, rng = "core"),
      rforest = function(f) rforest(f, d, ntree = 5, seed = 1, rng = "core"), hazard_np = function(f) hazard_np(update(f, . ~ s), d)))
  for (kind in names(fits)) for (nm in names(fits[[kind]])) {
    cp <- SurvX:::.mg_caps[[kind]][[nm]]
    for (f in names(cp)) {
      if (kind == "competing" && f == "interval") next
      st <- if (kind == "single") "st2" else "st3"
      if (nm == "km" && f != "entry" && f != "interval") next       # km() takes the group from the formula only
      expect_identical(ok(fits[[kind]][[nm]], st, f), unname(cp[[f]]), info = paste(kind, nm, f))
    }
  }
})

test_that("features of the formula move a model to 'not for this data' with the reason, and the calls to run are valid R", {
  d <- .mg_data(); d$e0 <- 0.001
  g <- model_guide(Event(time, ev, entry = e0) ~ x, d, goal = "effect")
  m <- as.data.frame(g)
  expect_equal(m$role[m$model == "km"], "not for this data")
  expect_match(m$why[m$model == "km"], "does not accept delayed entry")
  expect_equal(m$role[m$model == "cox"], "recommended")
  g2 <- model_guide(Event(time, ev) ~ x + cluster(as.integer(g)), d, goal = "prediction")
  m2 <- as.data.frame(g2)
  expect_equal(m2$role[m2$model == "rforest"], "not for this data")
  # every call to run parses, names the data of the user, and (for the recommended model of a formula without <...>) runs
  d$g2 <- d$g
  g3 <- model_guide(Event(time, status) ~ x, d, goal = "prediction", estimand = "both", horizon = 2)
  m3 <- as.data.frame(g3)
  cl <- m3$call[m3$role %in% c("recommended", "alternative")]
  expect_true(all(nzchar(cl)))
  for (k in cl[!grepl("<", cl, fixed = TRUE)]) {
    e <- parse(text = k)[[1L]]
    expect_no_error(suppressWarnings(suppressMessages(eval(e, list(d = d), parent.frame()))))
  }
  expect_true(all(m3$call[m3$role %in% c("not for this question", "not for this data")] == ""))
})

test_that("interval-censored data: the family step runs, parsurv() is the regression model and turnbull() the curve within the intervals", {
  d <- .mg_data(); d$L <- pmax(d$time - 0.2, 0.01); d$R <- ifelse(d$ev == 1L, d$time + 0.2, Inf)
  g <- model_guide(Interval(L, R) ~ x, d, goal = "extrapolation", horizon = 50)
  m <- as.data.frame(g)
  expect_equal(m$role[m$model == "parsurv"], "recommended"); expect_equal(m$role[m$model == "turnbull"], "not for this question"); expect_equal(m$role[m$model == "hazard_np"], "not for this data")
  d$L[1:5] <- 0                                                      # left limits of 0: the default times come from the right limits
  m3 <- as.data.frame(model_guide(Interval(L, R) ~ 1, d, goal = "description")); expect_equal(m3$role[m3$model %in% c("parsurv", "turnbull")], rep("recommended", 2L))
  m2 <- as.data.frame(model_guide(Interval(L, R) ~ x, d, goal = "effect")); expect_equal(m2$role[m2$model %in% c("cox", "km", "rmst")], rep("not for this data", 3L))
  expect_false(is.null(g@families))
  expect_null(g@checks)
})

test_that("compare = TRUE compares the semiparametric, the parametric and the flexible fit by cross-validation", {
  d <- .mg_data(500)
  g <- model_guide(Event(time, ev) ~ x, d, goal = "prediction", compare = TRUE, folds = 3, seed = 1, rng = "core")
  expect_true(S7::S7_inherits(g@comparison))
  expect_equal(length(unique(as.data.frame(g@comparison)$model)), 3L)
  expect_true(any(grepl("Cross-validated comparison", utils::capture.output(print(g)))))
  # delayed entry is not supported by compare_models(): the guide says so and goes on
  d$e0 <- 0.001
  g2 <- model_guide(Event(time, ev, entry = e0) ~ x, d, goal = "prediction", compare = TRUE, folds = 3, seed = 1, rng = "core")
  expect_null(g2@comparison); expect_true(any(grepl("compare = TRUE did not run", g2@notes)))
})

test_that("the short print shows at most three alternatives, summary shows all, and the how-to-report block is present for competing events", {
  d <- .mg_data()
  g <- model_guide(Event(time, status) ~ x, d, goal = "effect", estimand = "both")
  o1 <- utils::capture.output(print(g)); o2 <- utils::capture.output(summary(g))
  expect_true(any(grepl("more: ", o1))); expect_false(any(grepl("more: ", o2)))
  expect_true(any(grepl("^How to report", o1)))
  expect_gt(length(o2), length(o1))
})

test_that("the directcif step equals directcif() and flags incidences that add up to more than 1 (Jeong and Fine 2006, 2007)", {
  d <- .mg_data(500)
  g <- model_guide(Event(time, status) ~ x, d, goal = "extrapolation", estimand = "risk", horizon = 60)
  dt <- as.data.frame(g, what = "directcif")
  expect_equal(nrow(dt), 36L); expect_setequal(unique(dt$estimation), c("joint", "constrained")); expect_setequal(unique(dt$cond), c("", "logistic", "weibull"))
  # a joint fit is the directcif() fit: log-likelihood, AIC, BIC with the events of all causes
  i <- which(dt$baseline == "gompertz" & dt$link == "PO" & dt$estimation == "joint")
  mc <- directcif(Event(time, status) ~ x, d, baseline = "mix_weibull", link = "PO", estimation = "constrained", cond = "weibull", cause = 1)
  ic <- which(dt$baseline == "mix_weibull" & dt$link == "PO" & dt$estimation == "constrained" & dt$cond == "weibull")
  expect_equal(dt$loglik[ic], mc@loglik, tolerance = 1e-10)
  m <- directcif(Event(time, status) ~ x, d, baseline = "gompertz", link = "PO", cause = 1)
  expect_equal(dt$loglik[i], m@loglik, tolerance = 1e-10)
  expect_equal(dt$aic[i], -2 * m@loglik + 2 * length(m@coefficients), tolerance = 1e-10)
  expect_equal(dt$bic[i], -2 * m@loglik + log(sum(d$status > 0)) * length(m@coefficients), tolerance = 1e-10)
  # the incidences at the horizon of a typical subject
  nd <- data.frame(x = mean(d$x))
  cf <- vapply(1:2, function(k) as.numeric(predict(m, newdata = nd, times = 60, cause = k)), numeric(1))
  expect_equal(dt$cif_horizon[i], cf[1L], tolerance = 1e-8); expect_equal(dt$sum_horizon[i], sum(cf), tolerance = 1e-8)
  expect_identical(dt$valid[i], sum(cf) <= 1 + 1e-8)
  # the difference of AIC is taken inside each estimation
  for (e in unique(paste(dt$estimation, dt$cond))) expect_equal(min(dt$d_aic[paste(dt$estimation, dt$cond) == e], na.rm = TRUE), 0)
  # a baseline without a plateau cannot be constrained: said, not hidden
  expect_true(all(is.na(dt$aic[dt$estimation == "constrained" & dt$baseline %in% c("weibull", "spline")])))
  expect_true(any(grepl("not fitted: estimation", g@notes)))
  # the call to run, if narrowed, names a baseline that converged and is a possible distribution
  ok <- dt$converged %in% TRUE & dt$valid %in% TRUE
  cl <- as.data.frame(g)$call[as.data.frame(g)$model == "directcif"]
  if (any(ok)) expect_match(cl, "baseline = ") else expect_false(grepl("baseline = ", cl))
  # printing
  expect_true(any(grepl("^directcif step", utils::capture.output(print(g)))))
  # absent for the rate, for one event type and when the horizon is within the follow-up with goal 'effect'
  expect_null(model_guide(Event(time, status) ~ x, d, goal = "extrapolation", estimand = "rate", horizon = 60)@direct)
  expect_null(model_guide(Event(time, ev) ~ x, d, goal = "extrapolation", horizon = 60)@direct)
  expect_null(model_guide(Event(time, status) ~ x, d, goal = "effect", estimand = "risk")@direct)
  expect_error(as.data.frame(model_guide(Event(time, status) ~ x, d, goal = "effect", estimand = "risk"), what = "directcif"), "directcif step runs")
  # estimand both runs both steps
  gb <- model_guide(Event(time, status) ~ x, d, goal = "extrapolation", estimand = "both", horizon = 60)
  expect_false(is.null(gb@direct)); expect_false(is.null(gb@families))
})

test_that("the constrained directcif step also fits the Weibull for the other causes, which converges where the logistic does not", {
  set.seed(1); n <- 500; x <- rnorm(n)
  d <- data.frame(x = x, time = round(rexp(n, 0.3 * exp(0.3 * x)) + 0.05, 2))   # both causes have the same, almost exponential, timing
  d$status <- ifelse(runif(n) < 0.3, 0L, sample(1:2, n, TRUE))
  dt <- as.data.frame(model_guide(Event(time, status) ~ x, d, goal = "extrapolation", estimand = "risk", horizon = 30), what = "directcif")
  g <- dt[dt$baseline == "gompertz" & dt$link == "PO" & dt$estimation == "constrained", ]
  expect_false(g$converged[g$cond == "logistic"]); expect_true(g$converged[g$cond == "weibull"])
  expect_gt(g$loglik[g$cond == "weibull"], g$loglik[g$cond == "logistic"])
})

test_that("many covariates: the verdict on proportional hazards uses the p-values adjusted by the method of Holm", {
  set.seed(8); n <- 300; d <- as.data.frame(matrix(rnorm(8 * n), n)); d$time <- rexp(n); d$status <- 1L
  g <- model_guide(reformulate(paste0("V", 1:8), quote(Event(time, status))), d, goal = "effect"); k <- as.data.frame(g, what = "checks")
  expect_equal(k$p_holm, stats::p.adjust(k$p, "holm"), tolerance = 1e-12)
  a <- as.data.frame(model_guide(reformulate(paste0("V", 1:8), quote(Event(time, status))), d, goal = "effect", alpha = (min(k$p) + min(k$p_holm)) / 2), what = "route")
  expect_equal(a$rule[1L], "G2")
})

test_that("a dot, a factor status, named arguments of Event(), a data expression, text and logical covariates, frailty()", {
  d <- .mg_data(); d$txt <- rev(as.character(d$g)); d$lg <- d$x > 0; s <- d[c("time", "ev", "x", "g")]
  a <- model_guide(Event(time, ev) ~ ., s, goal = "extrapolation", horizon = 20); b <- model_guide(Event(time, ev) ~ x + g, s, goal = "extrapolation", horizon = 20)
  expect_equal(a@families, b@families); expect_equal(a@models$call, b@models$call); expect_setequal(names(a@call_data), names(s))
  s$x[3] <- NA; expect_equal(model_guide(Event(time, ev) ~ ., s, goal = "description")@n, nrow(s) - 1L)
  d$f <- factor(d$status, labels = c("censored", "relapse", "death")); want <- model_guide(Event(time, status) ~ x, d, goal = "description", estimand = "rate")@families
  expect_equal(model_guide(Event(time, f) ~ x, d, goal = "description", estimand = "rate")@families, want); expect_false(anyNA(want$aic))
  expect_equal(model_guide(Event(status = status, time = time) ~ x, d, goal = "description", estimand = "rate")@families, want)
  expect_match(do.call(model_guide, list(Event(time, ev) ~ x, d, goal = "effect"))@models$call[1L], "data = data", fixed = TRUE)
  # typical subject: the first level of text as in the model matrix, whatever the first row has
  v <- model_guide(Event(time, ev) ~ txt + lg, d, goal = "extrapolation", horizon = 20, times = 1)
  m <- parsurv(Event(time, ev) ~ txt + lg, d); expect_equal(v@families[["S(1)"]][2L], as.numeric(predict(m, data.frame(txt = "a", lg = FALSE), times = 1)), tolerance = 1e-10)
  # the variance of the frailty is a parameter
  d$id <- rep(1:60, 5); w <- model_guide(Event(time, ev) ~ x + frailty(id), d, goal = "description")@families
  expect_equal(w$aic[2L], AIC(parsurv(Event(time, ev) ~ x + frailty(id), d)), tolerance = 1e-10)
})

test_that("the call of csc() for an extrapolation has a parametric baseline and runs", {
  d <- .mg_data(); m <- as.data.frame(model_guide(Event(time, status) ~ x, d, goal = "extrapolation", estimand = "rate", horizon = 20))
  k <- m$call[m$model == "csc"]; expect_match(k, "baseline = "); expect_true(S7::S7_inherits(eval(parse(text = k)[[1L]], list(d = d))))
})

test_that("folds = 1 is refused", expect_error(model_guide(Event(time, ev) ~ x, .mg_data(), goal = "effect", folds = 1), "0 (no cross-validation)", fixed = TRUE))

# ---- figures (stage MG2; project rule 15) ----
.mg_prep <- function(g, what, ...) SurvX:::.mgp_prepare(g, what, SurvX:::.sx_auto, SurvX:::.sx_auto, SurvX:::.sx_auto, SurvX:::.sx_auto, SurvX:::.sx_auto,
                                                       TRUE, TRUE, TRUE, TRUE, NULL, NULL, NULL, 2, TRUE, TRUE)

test_that("figures of one event type are built from km(), hazard_np() and the fitted families", {
  d <- .mg_data(); d$time <- d$time * 3
  g <- model_guide(Event(time, ev) ~ x + g, d, goal = "extrapolation", horizon = 40)
  # F-1: log of the cumulative hazard against log time of the Kaplan-Meier curves by group
  z <- .mg_prep(g, "loglog")$p
  k <- km(Event(time, ev) ~ g, d); a <- k@curves[["a"]]; ok <- a$surv > 0 & a$surv < 1 & a$time > 0
  l <- z$lines[z$lines$series == "a", ]
  expect_equal(l$x, log(a$time[ok]), tolerance = 1e-12); expect_equal(l$y, log(-log(a$surv[ok])), tolerance = 1e-12)
  expect_true("Weibull fit" %in% z$series$name)
  w <- z$lines[z$lines$series == "Weibull fit", ]; expect_equal(diff(diff(w$y) / diff(w$x)), rep(0, nrow(w) - 2L), tolerance = 1e-6)   # straight
  # F-2: observed hazard of all subjects and the fitted hazards of a typical subject
  z <- .mg_prep(g, "hazard")$p; h <- hazard_np(Event(time, ev) ~ 1, d)@hazard[[1L]]
  expect_equal(z$lines$y[z$lines$series == "Observed (smoothed)"], h$hazard, tolerance = 1e-12)
  fam <- setdiff(unique(z$lines$series), "Observed (smoothed)"); expect_gte(length(fam), 1L)
  expect_true(all(fam %in% as.data.frame(g, what = "families")$family))
  # F-3: Kaplan-Meier curve, fitted survival, end of follow-up, horizon, numbers at risk
  z <- .mg_prep(g, "survival")$p; km0 <- km(Event(time, ev) ~ 1, d)
  expect_equal(max(z$lines$x[z$lines$series == "Kaplan-Meier"]), max(km0@time))
  expect_equal(z$vlines$label, c("end of follow-up", "horizon")); expect_equal(z$vlines$x[2L], 40)
  expect_equal(z$atrisk$n[1L], nrow(d)); expect_true(all(diff(z$atrisk$n) <= 0))
  expect_equal(z$atrisk$n[2L], sum(d$time >= z$atrisk$time[2L]))
  s <- z$lines[z$lines$series == fam[1L], ]; ps <- predict(g@fits[[fam[1L]]], newdata = data.frame(x = mean(d$x), g = factor("a", levels = c("a", "b"))), times = s$x[-1L], type = "survival")
  expect_equal(s$y[-1L], as.numeric(ps), tolerance = 1e-8)
})

test_that("figures of competing events are built from aj(), csc() and fg()", {
  d <- .mg_data()
  g <- model_guide(Event(time, status) ~ x + g, d, goal = "effect", estimand = "both")
  z <- .mg_prep(g, "incidence")$p; a <- aj(Event(time, status) ~ g, d)@curves[["a"]]
  l <- z$lines[z$lines$series == "cause 2, a", ]
  expect_equal(max(l$y), max(a$cif.2), tolerance = 1e-12); expect_equal(nrow(z$series), 4L)
  z <- .mg_prep(g, "ratios")$p; cs <- estimates(csc(Event(time, status) ~ x + g, d)); f2 <- estimates(fg(Event(time, status) ~ x + g, d, cause = 2))
  expect_equal(z$points$est[z$points$series == "cause-specific, cause 1" & z$points$term == "x"], cs$exp_estimate[cs$cause == 1 & cs$term == "x"], tolerance = 1e-12)
  expect_equal(z$points$lo[z$points$series == "subdistribution, cause 2" & z$points$term == "x"], f2$exp_lower[f2$term == "x"], tolerance = 1e-12)
  expect_equal(nrow(z$series), 4L)
})

test_that("both engines draw every figure; texts, layers and styles are the user's", {
  skip_if_not_installed("ggplot2")
  d <- .mg_data()
  g <- model_guide(Event(time, ev) ~ x + g, d, goal = "extrapolation", horizon = 40)
  gc <- model_guide(Event(time, status) ~ x + g, d, goal = "effect", estimand = "both")
  pdf(NULL); on.exit(dev.off(), add = TRUE)
  for (w in c("loglog", "hazard", "survival")) { expect_no_error(plot(g, what = w)); expect_s3_class(ggplot2::autoplot(g, what = w), "ggplot") }
  for (w in c("incidence", "ratios")) { expect_no_error(plot(gc, what = w)); expect_s3_class(ggplot2::autoplot(gc, what = w), "ggplot") }
  expect_no_error(plot(g)); expect_s3_class(ggplot2::autoplot(g), "ggplot")                            # auto: survival
  expect_equal(.mg_prep(g, "auto")$p$what, "survival"); expect_equal(.mg_prep(gc, "auto")$p$what, "incidence")
  expect_equal(.mg_prep(model_guide(Event(time, ev) ~ x, d, goal = "effect"), "auto")$p$what, "loglog")
  # texts: default, replaced, removed
  ap <- function(...) ggplot2::autoplot(g, what = "survival", ...)
  expect_match(ap()$labels$title, "Survival"); expect_equal(ap(title = "My title")$labels$title, "My title")
  expect_null(ap(title = NULL)$labels$title); expect_null(ap(caption = NULL)$labels$caption); expect_equal(ap(xlab = "Years")$labels$x, "Years")
  expect_null(ap(subtitle = NULL)$labels$subtitle); expect_equal(ap(ylab = "S")$labels$y, "S")
  # layers off: no band, no marks, no numbers at risk, no fitted curves
  n_layers <- function(p) length(p$layers)
  expect_lt(n_layers(ap(band = FALSE)), n_layers(ap())); expect_lt(n_layers(ap(followup = FALSE)), n_layers(ap()))
  expect_lt(n_layers(ap(atrisk = FALSE)), n_layers(ap()))
  z <- SurvX:::.mgp_prepare(g, "survival", .sx_auto <- SurvX:::.sx_auto, .sx_auto, .sx_auto, .sx_auto, .sx_auto, FALSE, FALSE, FALSE, FALSE, NULL, NULL, NULL, 2, TRUE, TRUE)
  expect_null(z$p$bands); expect_null(z$p$vlines); expect_null(z$p$atrisk); expect_equal(z$p$series$name, "Kaplan-Meier")
  # colours, line types, widths and the families drawn
  z <- SurvX:::.mgp_prepare(g, "hazard", .sx_auto, .sx_auto, .sx_auto, .sx_auto, .sx_auto, TRUE, TRUE, TRUE, TRUE, "all", c("black", "red"), 3, 3, FALSE, TRUE)
  expect_equal(unname(z$st$col[1:2]), c("black", "red")); expect_equal(z$st$lwd, 3); expect_false(z$st$legend)
  expect_equal(sort(setdiff(z$p$series$name, "Observed (smoothed)")), sort(names(g@fits)))
  expect_error(plot(g, what = "hazard", families = "gompertzz"), "not fitted by the guide")
  # the palette is colour-blind safe and lines also differ by type
  z <- .mg_prep(g, "hazard"); expect_equal(unname(z$st$col[1L]), "#0072B2"); expect_equal(length(unique(z$st$lty)), length(z$st$lty))
})

test_that("a figure that does not apply to the question stops with a message that says what to use", {
  d <- .mg_data()
  g <- model_guide(Event(time, ev) ~ x, d, goal = "effect")
  gc <- model_guide(Event(time, status) ~ x, d, goal = "effect", estimand = "both")
  pdf(NULL); on.exit(dev.off(), add = TRUE)
  expect_error(plot(g, what = "incidence"), "figure of competing events.*loglog")
  expect_error(plot(gc, what = "survival"), "figure of one event type.*incidence")
  expect_error(plot(g, what = "nothing"), "must be one of")
  g0 <- model_guide(Event(time, ev) ~ 1, d, goal = "description")
  expect_error(plot(model_guide(Event(time, status) ~ 1, d, goal = "effect", estimand = "both"), what = "ratios"), "no covariates")
  d$e0 <- 0.001
  expect_error(plot(model_guide(Event(time, ev, entry = e0) ~ x, d, goal = "effect"), what = "loglog"), "delayed entry")
  d$L <- pmax(d$time - 0.2, 0.01); d$R <- ifelse(d$ev == 1L, d$time + 0.2, Inf)
  expect_error(plot(model_guide(Interval(L, R) ~ x, d, goal = "extrapolation", horizon = 50), what = "survival"), "interval-censored")
})

test_that("the calls take non-proportional covariates into account and run", {
  set.seed(4); n <- 500; data <- data.frame(x = rnorm(n), z = rnorm(n), g = sample(c("a", "b"), n, TRUE))
  data$time <- 2 * rexp(n)^(ifelse(data$g == "a", 1.4, 0.5) * exp(0.6 * data$x)); data$status <- rbinom(n, 1, 0.85)
  g <- model_guide(Event(time, status) ~ x + z + g, data, goal = "effect"); m <- as.data.frame(g)
  expect_match(m$call[m$model == "cox"], "tt(x)", fixed = TRUE); expect_match(m$call[m$model == "cox"], "strata(g)", fixed = TRUE)
  expect_match(m$call[m$model == "parsurv"], "anc = list(gamma1 = ~", fixed = TRUE)
  for (k in m$call[m$model %in% c("cox", "parsurv")]) expect_no_error(suppressWarnings(eval(str2lang(k))))
  out <- capture.output(print(g)); expect_true(any(grepl("^In short:", out))); expect_true(any(grepl("one hazard ratio does not describe", out)))
  expect_true(all(nchar(out[!grepl("run: |^Tables", out)]) <= 200L))
  p <- as.data.frame(model_guide(Event(time, status) ~ x + z + g, data, goal = "prediction"))
  expect_false(grepl("tt(", p$call[p$model == "cox"], fixed = TRUE))              # predict() is not defined with tt()
})

test_that("without covariates no regression model is recommended", {
  d <- .mg_data()
  for (a in c("effect", "prediction")) { m <- as.data.frame(model_guide(Event(time, ev) ~ 1, d, goal = a)); expect_equal(m$role[m$model == "cox"], "not for this data"); expect_match(m$why[m$model == "cox"], "at least one covariate") }
})

test_that("for a prediction without proportional hazards the spline model with effects changing over time comes first, and every parsurv() call runs", {
  set.seed(4); n <- 500; data <- data.frame(x = rnorm(n), z = rnorm(n))
  data$time <- 2 * rexp(n)^exp(0.6 * data$x); data$status <- rbinom(n, 1, 0.85)
  g <- model_guide(Event(time, status) ~ x + z, data, goal = "prediction", compare = TRUE, folds = 2, seed = 1, rng = "core"); m <- as.data.frame(g)
  expect_equal(m$role[m$model == "parsurv"], "recommended"); expect_equal(m$role[m$model == "cox"], "alternative")
  expect_match(m$call[m$model == "parsurv"], 'baseline = "rp", df = 3, anc = list(gamma1 = ~ x)', fixed = TRUE)
  r <- as.data.frame(g, what = "route"); expect_match(r$route[r$verdict == "recommended"][1L], "change over time")
  expect_true("effects changing with time (rp3)" %in% as.data.frame(g@comparison)$model)
  expect_equal(dim(predict(eval(str2lang(m$call[m$model == "parsurv"])), data[1:3, ], times = 1)), c(3L, 1L))
  # each family has its own shape parameter; those without one take the spline
  for (b in list(NULL, "exponential", "weibull", "gompertz", "lognormal", "loglogistic", "gengamma", "rp2", "rp4")) {
    k <- SurvX:::.mg_calls("parsurv", Event(time, status) ~ x + z, data, "data", 1L, 1L, 1, b, "rate", relax = list(cox = list(num = "x")))
    expect_no_error(suppressWarnings(eval(str2lang(k))))
  }
})
