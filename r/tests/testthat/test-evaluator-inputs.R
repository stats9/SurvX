skip_on_cran()   # time on CRAN; the continuous integration runs every test file
# Which models and which inputs the evaluators accept, and that a wrong input is named and not scored in silence (validation/evaluators).
set.seed(11)
n <- 240L
D <- data.frame(x = rnorm(n), z = rbinom(n, 1, 0.5), g = rep(c("a", "b"), n / 2L), o = rnorm(n, 0, 0.5), w = rep(1:3, n / 3L))
t1 <- rexp(n, 0.25 * exp(0.9 * D$x + D$o)); t2 <- rexp(n, 0.1); cc <- runif(n, 1, 9)
D$time <- pmin(t1, t2, cc); D$status <- ifelse(D$time == cc, 0L, ifelse(t1 < t2, 1L, 2L)); D$ev <- as.integer(D$status == 1L)
said <- function(expr) { w <- character(0); v <- withCallingHandlers(expr, warning = function(z) { w <<- c(w, conditionMessage(z)); invokeRestart("muffleWarning") }); list(value = v, text = paste(w, collapse = "\n")) }
own <- function(risk, class, env = globalenv()) {                                       # a model written by the user, with an S3 method predict()
  f <- risk; environment(f) <- env; registerS3method("predict", class, f, envir = asNamespace("stats"))
  function(formula, data) structure(list(rate = sum(data$ev) / sum(data$time)), class = class)
}
risk <- function(object, newdata, times, cause, ...) 1 - exp(-outer(object$rate * exp(0.6 * newdata$x), times))
cmp <- function(m, ...) compare_models(Event(time, ev) ~ x + z, D, models = list(mine = m, sx_model("cox")), times = 3, folds = 2, seed = 1, rng = "core", ...)

test_that("a class of the user with predict(object, newdata, times, cause) is read alike by assess(), compare_models() and model_scan()", {
  m <- own(risk, "sx_user"); fit <- m(NULL, D); P <- predict(fit, D, times = 3, cause = 1)
  a <- assess(fit, time = "time", status = "ev", data = D, times = 3)@table; b <- assess(risk_input(P, times = 3), time = D$time, status = D$ev)@table
  expect_equal(a$auc, b$auc); expect_equal(a$brier, b$brier)
  k <- cmp(m)@table; expect_equal(k$auc[1L], a$auc); expect_equal(k$brier[1L], a$brier)
  expect_equal(decision_curve(list(m = P[, 1L]), D$time, D$ev, t = 3)$table$net_benefit, assess(fit, time = "time", status = "ev", data = D, times = 3, measures = "decision")@decision$table$net_benefit)
  s <- model_scan(Event(time, ev) ~ x + z, D, times = 3, folds = 2, seed = 1, rng = "core", families = "none", models = list(mine = m))
  expect_true("mine" %in% as.data.frame(s)$model)
})

test_that("models of other packages give the same numbers in assess(), compare_models() and riskRegression", {
  skip_if_not_installed("survival"); skip_if_not_installed("riskRegression")
  f <- survival::Surv(time, ev) ~ x + z + survival::strata(g)
  for (fo in list(survival::Surv(time, ev) ~ x + z, f)) for (nd in list(D, D[1L, ], D[1:2, ])) for (at in list(3, c(1, 3))) {
    plain <- survival::coxph(fo, D); full <- survival::coxph(fo, D, x = TRUE, y = TRUE)       # without x = TRUE riskRegression stops
    expect_equal(.sx_foreign_risk(plain, nd, at, 1L), unname(riskRegression::predictRisk(full, nd, times = at)), tolerance = 1e-12)
  }
  # the data of the call are evaluated again: other data of the same name are refused and never used in silence
  e <- new.env(); e$f <- survival::Surv(time, ev) ~ x + z; environment(e$f) <- e; e$d <- D
  m <- evalq(survival::coxph(f, data = d), e); r <- .sx_foreign_risk(m, D, 3, 1L)
  for (k in c("x", "time")) { e$d <- D; e$d[[k]] <- rev(D[[k]]); expect_error(.sx_foreign_risk(m, D, 3, 1L), "x = TRUE") }
  rm("d", envir = e); expect_error(.sx_foreign_risk(m, D, 3, 1L), "x = TRUE")
  for (fo in list(survival::Surv(time, ev) ~ x + offset(o), survival::Surv(time, ev) ~ x * g + I(z^2), survival::Surv(time, ev) ~ survival::pspline(x), survival::Surv(time, ev) ~ 1))
    expect_equal(dim(.sx_foreign_risk(survival::coxph(fo, D), D, c(1, 3), 1L)), c(n, 2L))
  expect_error(.sx_foreign_risk(survival::coxph(survival::Surv(time, factor(status)) ~ x, transform(D, id = 1:n), id = id), D, 3, 1L), "multi-state")
  cx <- function(formula, data) survival::coxph(survival::Surv(time, ev) ~ x + z, data)
  k <- cmp(cx)@table; expect_equal(k$auc[1L], k$auc[2L], tolerance = 1e-10); expect_equal(k$brier_cv[1L], k$brier_cv[2L], tolerance = 1e-10)
  skip_if_not_installed("flexsurv")
  fo <- survival::Surv(time, ev) ~ x + z; e <- new.env(); e$fo <- fo; e$D <- D
  fs <- evalq(flexsurv::flexsurvreg(fo, data = D, dist = "weibull"), e)                       # a formula given by its name
  expect_equal(.sx_foreign_risk(fs, D, c(1, 3), 1L), 1 - unname(predict(parsurv(Event(time, ev) ~ x + z, D), D, times = c(1, 3), type = "survival")), tolerance = 1e-4)
})

test_that("a prediction without a time is not taken as a risk in silence", {
  skip_if_not_installed("riskRegression")
  b <- glm(ev ~ x, binomial, D)
  expect_warning(assess(b, time = "time", status = "ev", data = D, times = 3), "has no time")
  expect_error(assess(b, time = "time", status = "ev", data = D, times = c(1, 3)), "without a time")
  expect_error(assess(lm(ev ~ x, D), time = "time", status = "ev", data = D, times = 3), "Event\\(time, status\\) ~ lp")
  z <- said(cmp(function(formula, data) lm(ev ~ x, data))); expect_match(z$text, "left out.*no method predict"); expect_true(is.na(z$value@table$auc[1L]))
})

test_that("survival probabilities and a status coded 1, 2 are named", {
  P <- predict(cox(Event(time, ev) ~ x, D), D, times = c(1, 3), type = "survival")
  z <- said(assess(risk_input(P[, 2L], times = 3), time = D$time, status = D$ev)); expect_match(z$text, "below 0.5"); expect_true(any(grepl("LOWER", z$value@notes)))
  expect_match(said(assess(risk_input(P, times = c(1, 3)), time = D$time, status = D$ev))$text, "decreases with time")
  expect_match(said(cmp(own(function(object, newdata, times, ...) exp(-outer(object$rate * exp(0.6 * newdata$x), times)), "sx_user_s")))$text, "model 'mine': the AUC.*1 - survival")
  expect_match(said(assess(risk_input(1 - P[, 2L], times = 3), time = D$time, status = D$ev + 1L))$text, "status - 1")
  expect_identical(said(assess(risk_input(1 - P, times = c(1, 3)), time = D$time, status = D$ev))$text, "")
})

test_that("a model of one type of event on an outcome with competing events is named", {
  one <- cox(Event(time, ev) ~ x, D)
  expect_match(said(assess(one, time = "time", status = "status", data = D, times = 3))$text, "one type of event")
  expect_identical(said(assess(csc(Event(time, status) ~ x, D), data = D, times = 3))$text, "")
  z <- said(compare_models(Event(time, status) ~ x, D, models = list(mine = function(formula, data) cox(Event(time, ev) ~ x, data), sx_model("csc")), times = 3, folds = 1))
  expect_match(z$text, "model 'mine': the model was fitted with one type of event")
  ps <- function(f) pseudo_glm(f, D, times = 3, type = "survival", link = "logit")
  expect_error(assess(ps(Event(time, status) ~ x), data = D, times = 3), "cuminc")
  s <- ps(Event(time, ev) ~ x); r <- 1 - as.double(predict(s, D, times = 3))
  expect_equal(assess(s, data = D, times = 3)@table$auc, assess(risk_input(r, times = 3), time = D$time, status = D$ev)@table$auc)
  expect_equal(cindex(s, newdata = D, times = 3)$concordance, cindex(r, D$time, D$ev)$concordance)
  expect_equal(compare_models(Event(time, ev) ~ x, D, models = list(s = function(formula, data) pseudo_glm(formula, data, times = 3, type = "survival", link = "logit")), times = 3, folds = 1)@table$auc,
               assess(s, data = D, times = 3)@table$auc)
})

test_that("roc_curve(definition = \"incident\") counts the offset of csc() once", {
  f <- csc(Event(time, status) ~ x + offset(o), D); lp <- coef(f)[[1L]][["x"]] * D$x + D$o
  expect_equal(roc_curve(f, data = D, times = 3, definition = "incident")@auc$auc, roc_curve(lp, time = D$time, status = D$status, times = 3, cause = 1, definition = "incident")@auc$auc)
})

test_that("the risk after a landmark of fg() with strata() or weights = data$w", {
  for (m in list(function(formula, data) fg(Event(time, status) ~ x + strata(g), data), function(formula, data) fg(Event(time, status) ~ x, data, weights = data$w))) {
    k <- compare_models(Event(time, status) ~ x + g + w, D, models = list(mine = m), times = 2, folds = 1, landmark = 1)@table
    expect_equal(assess(m(NULL, D), time = "time", status = "status", data = D, times = 2, landmark = 1)@table$auc, k$auc)
  }
})

test_that("inputs: missing covariates with a given outcome, a list as data, functions with one argument", {
  M <- D; M$x[1:4] <- NA; f <- cox(Event(time, ev) ~ x + z, D)
  a <- assess(f, time = "time", status = "ev", data = M, times = 3); expect_equal(a@n, n - 4L); expect_match(paste(a@notes, collapse = " "), "4 subjects")
  expect_equal(a@table$auc, assess(f, data = M, times = 3)@table$auc)
  expect_error(assess(f, data = as.list(D), times = 3), "must be a data frame"); expect_error(cindex(f, newdata = as.list(D)), "must be a data frame")
  expect_error(cmp(function(data) cox(Event(time, ev) ~ x, data)), "two arguments")
  expect_match(said(cmp(function(formula, data) 1))$text, "did not return a fitted model")
  expect_match(said(cmp(own(function(object, newdata, times, ...) list(1), "sx_user_l")))$text, "not a numeric matrix")
  P <- predict(csc(Event(time, status) ~ x, D), D, times = c(1, 3), cause = 1)
  expect_error(assess(f, time = "time", status = "ev", data = D, times = c(1, 3), predict = function(object, newdata) t(P)), "transposed")
})
