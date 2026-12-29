# assess() with models of further families of other packages (study: validation/assess/oracle_families.R).
# Each block skips when the package is absent. Brier score, AUC and their standard errors are compared with
# riskRegression::Score on the same prediction matrix; the route (direct or predict =) is checked as well.
skip_on_cran()   # long-running file: run with NOT_CRAN=true (tools/run_tests.R does)

fam_data <- function() {
  set.seed(11); n <- 300
  x1 <- rnorm(n); x2 <- rbinom(n, 1, 0.5)
  t1 <- rexp(n, 0.2 * exp(0.6 * x1 - 0.4 * x2)); t2 <- rexp(n, 0.1); ct <- runif(n, 0, 9)
  list(cr = data.frame(time = pmin(t1, t2, ct), status = ifelse(ct <= pmin(t1, t2), 0L, ifelse(t1 <= t2, 1L, 2L)), x1 = x1, x2 = x2),
       one = data.frame(time = pmin(t1, ct), ev = as.integer(t1 <= ct), x1 = x1, x2 = x2))
}
fam_times <- c(1.5, 3, 5)

# Breslow baseline of the training rows for a linear predictor
fam_breslow <- function(lp, d, times, lp_new = lp) {
  e <- exp(lp)
  H <- vapply(times, function(t) { u <- d$time[d$time <= t & d$ev == 1]; sum(vapply(u, function(v) 1 / sum(e[d$time >= v]), 0)) }, 0)
  1 - exp(-outer(exp(lp_new), H))
}

# assess() through predict = against Score on the matrix the function returns
fam_check <- function(model, d, pf, cr = FALSE, direct = NULL) {
  skip_if_not_installed("riskRegression"); skip_if_not_installed("prodlim")
  st <- if (cr) d$status else d$ev
  a <- assess(model, data = d, time = d$time, status = st, measures = c("brier", "auc"), times = fam_times, predict = pf)
  R <- if (length(formals(pf)) >= 4L) pf(model, d, fam_times, 1L) else pf(model, d, fam_times)
  Hist <- prodlim::Hist
  Surv <- survival::Surv
  f <- if (cr) Hist(time, status) ~ 1 else Surv(time, ev) ~ 1
  sc <- suppressWarnings(riskRegression::Score(list(m = R), formula = f, data = d, times = fam_times, cause = 1, metrics = c("Brier", "AUC"),
                                                null.model = FALSE, conservative = FALSE))
  tb <- a@table
  expect_close(tb$brier, sc$Brier$score$Brier, 1e-10); expect_close(tb$brier_se, sc$Brier$score$se, 1e-10)
  expect_close(tb$auc, sc$AUC$score$AUC, 1e-10); expect_close(tb$auc_se, sc$AUC$score$se, 1e-10)
  if (isTRUE(direct)) {            # taken directly, same numbers as the predict = route
    b <- assess(model, data = d, time = d$time, status = st, measures = c("brier", "auc"), times = fam_times)
    expect_close(b@table$brier, tb$brier, 1e-12); expect_close(b@table$auc, tb$auc, 1e-12)
  } else if (isFALSE(direct)) {    # needs predict =: refused with a message that names it
    expect_error(assess(model, data = d, time = d$time, status = st, measures = "brier", times = fam_times), "predict =")
  }
  invisible(a)
}

test_that("flexsurv models are taken directly and equal Score", {
  skip_if_not_installed("flexsurv"); skip_if_not_installed("survival")
  d <- fam_data()$one
  pf <- function(object, newdata, times) {
    s <- summary(object, newdata = newdata, t = times, type = "survival", ci = FALSE, tidy = FALSE)
    1 - do.call(rbind, lapply(s, function(z) z$est))
  }
  for (dist in c("weibull", "lnorm"))
    fam_check(flexsurv::flexsurvreg(survival::Surv(time, ev) ~ x1 + x2, data = d, dist = dist), d, pf, direct = TRUE)
  fam_check(flexsurv::flexsurvspline(survival::Surv(time, ev) ~ x1 + x2, data = d, k = 2), d, pf, direct = TRUE)
})

test_that("timereg models are taken directly and equal Score", {
  skip_if_not_installed("timereg"); skip_if_not_installed("survival")
  suppressMessages(library(timereg))                       # const() and prop() are read from the attached package
  on.exit(detach("package:timereg", unload = FALSE), add = TRUE)   # timereg also has an Event(): it must not stay attached
  dd <- fam_data()
  m <- timereg::comp.risk(timereg::Event(time, status) ~ const(x1) + const(x2), data = dd$cr, cause = 1, model = "prop")
  fam_check(m, dd$cr, function(object, newdata, times, cause) as.matrix(predict(object, newdata = newdata, times = times)$P1), cr = TRUE, direct = TRUE)
  m2 <- timereg::cox.aalen(survival::Surv(time, ev) ~ prop(x1) + prop(x2), data = dd$one, max.clust = NULL)
  fam_check(m2, dd$one, function(object, newdata, times) 1 - predict(object, newdata = newdata, times = times)$S0, direct = TRUE)
})

test_that("prodlim objects are taken directly and equal Score", {
  skip_if_not_installed("prodlim"); skip_if_not_installed("riskRegression"); skip_if_not_installed("survival")
  dd <- fam_data(); Hist <- prodlim::Hist
  m <- prodlim::prodlim(Hist(time, status) ~ x2, data = dd$cr)
  fam_check(m, dd$cr, function(object, newdata, times, cause) riskRegression::predictRisk(object, newdata, times, cause), cr = TRUE, direct = TRUE)
})

