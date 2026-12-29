# Penalised Fine-Gray regression, fg_path() (Fu et al. 2017; ADR-033).
skip_on_cran()   # long-running file: run with NOT_CRAN=true (tools/run_tests.R does)

pen_data <- function(n = 250, seed = 2, comp = TRUE) {
  set.seed(seed)
  X <- matrix(rnorm(n * 6), n, 6, dimnames = list(NULL, paste0("x", 1:6)))
  t1 <- rexp(n, exp(0.8 * X[, 1] - 0.6 * X[, 2])); t2 <- if (comp) rexp(n, 0.5) else rep(Inf, n); cens <- runif(n, 0, 3)
  d <- data.frame(time = pmin(t1, t2, cens), status = ifelse(cens < pmin(t1, t2), 0L, ifelse(t1 < t2, 1L, 2L)), X)
  d$w <- rep(1:2, length.out = n); d$g <- factor(rep(c("a", "b", "c"), length.out = n)); d$o <- 0.1 * d$x3
  d$entry <- runif(n, 0, 0.05); d$id <- rep(1:60, length.out = n)
  d
}
pen_form <- Event(time, status) ~ x1 + x2 + x3 + x4 + x5 + x6

test_that("lambda = 0 gives the estimates and predictions of fg() for every data modifier", {
  d <- pen_data(); nd <- d[1:3, ]
  entry_form <- Event(time + entry, status, entry = entry) ~ x1 + x2 + x3 + x4 + x5 + x6
  cases <- list(
    plain = list(pen_form, list()), weights = list(pen_form, list(weights = d$w)),
    strata = list(update(pen_form, . ~ . + strata(g)), list()), offset = list(update(pen_form, . ~ . + offset(o)), list()),
    groups = list(pen_form, list(censoring_strata = ~ g)), censmod = list(pen_form, list(censoring = ~ x1 + x2)),
    entry = list(entry_form, list()), geskus = list(entry_form, list(entry_weights = "geskus", weights = d$w)),
    entrymod = list(entry_form, list(censoring = ~ x1, truncation = ~ x2)))
  for (nm in names(cases)) {
    a <- do.call(fg_path, c(list(cases[[nm]][[1]], quote(d), lambda = 0, select = "none", tol = 1e-10), cases[[nm]][[2]]))
    b <- do.call(fg, c(list(cases[[nm]][[1]], quote(d)), cases[[nm]][[2]]))
    expect_close(coef(a, lambda = 0), coef(b), 1e-7)
    expect_close(predict(a, nd, times = c(0.5, 1), lambda = 0), predict(b, nd, times = c(0.5, 1)), 1e-7)
  }
})

test_that("every solution satisfies the optimality conditions of the penalised objective", {
  d <- pen_data()
  for (pen in c("lasso", "ridge", "enet", "alasso", "scad", "mcp")) {
    f <- fg_path(pen_form, d, penalty = pen, seed = 1)
    expect_true(all(f@converged), info = pen)
    expect_lt(max(f@kkt), 1e-7)
    expect_true(all(f@index > 0 | is.na(f@index)), info = pen)
  }
  f <- fg_path(pen_form, d, select = "none")
  expect_true(all(f@beta[1, ] == 0))                      # the grid starts at the smallest lambda with no variable
  expect_false(all(f@beta[2, ] == 0))
})

test_that("an integer case weight equals replicated rows", {
  d <- pen_data(); dr <- d[rep(seq_len(nrow(d)), d$w), ]
  a <- fg_path(pen_form, d, weights = d$w, lambda = c(0.05, 0.01), select = "none", tol = 1e-10)
  b <- fg_path(pen_form, dr, lambda = c(0.05, 0.01), select = "none", tol = 1e-10)
  expect_close(a@beta, b@beta, 1e-7)
})

test_that("without competing events the path equals that of glmnet (Cox, Breslow ties)", {
  skip_if_not_installed("glmnet"); skip_if_not_installed("survival")
  d <- pen_data(300, comp = FALSE); X <- as.matrix(d[, paste0("x", 1:6)])
  lam <- c(0.2, 0.1, 0.05, 0.01)
  for (a in c(1, 0.5, 0)) {
    f <- fg_path(pen_form, d, penalty = if (a == 1) "lasso" else if (a == 0) "ridge" else "enet", alpha = 0.5,
                 lambda = lam, select = "none", tol = 1e-10)
    G <- suppressWarnings(glmnet::glmnet(X, survival::Surv(d$time, d$status), family = "cox", alpha = a, lambda = lam, thresh = 1e-14))
    expect_close(f@beta, t(as.matrix(G$beta)), 1e-5)
  }
})

test_that("with competing events the path equals that of fastcmprsk", {
  skip_if_not_installed("fastcmprsk"); skip_if_not_installed("survival")
  suppressPackageStartupMessages(library(fastcmprsk))
  d <- pen_data(); X <- as.matrix(d[, paste0("x", 1:6)])
  lam <- c(0.2, 0.1, 0.05, 0.01)
  for (pen in c("lasso", "ridge", "enet")) {
    r <- fastCrrp(Crisk(d$time, d$status) ~ X, penalty = toupper(pen), lambda = lam, alpha = if (pen == "enet") 0.5 else 0,
                  eps = 1e-12, max.iter = 100000)
    f <- fg_path(pen_form, d, penalty = pen, lambda = lam, select = "none", tol = 1e-10)
    expect_close(f@beta, t(r$coef), 1e-6)
  }
})

test_that("cross-validation and BIC choose a value of the path, reproducibly", {
  d <- pen_data()
  a <- fg_path(pen_form, d, seed = 7, nlambda = 30); b <- fg_path(pen_form, d, seed = 7, nlambda = 30)
  expect_identical(a@cv, b@cv)
  expect_identical(a@index[["min"]], which.max(a@cv))
  expect_gte(a@lambda[a@index[["1se"]]], a@lambda[a@index[["min"]]])
  expect_identical(unname(coef(a)), unname(a@beta[a@index[["min"]], ]))
  set.seed(5); u <- fg_path(pen_form, d, nlambda = 20); set.seed(5); v <- fg_path(pen_form, d, nlambda = 20)
  expect_identical(u@cv, v@cv)
  co <- fg_path(pen_form, d, seed = 3, rng = "core", nlambda = 20); expect_true(all(is.finite(co@cv)))
  bic <- fg_path(pen_form, d, select = "bic", nlambda = 30)
  expect_null(bic@cv)
  expect_identical(bic@index[["bic"]], which.min(bic@bic))
  cl <- fg_path(update(pen_form, . ~ . + cluster(id)), d, penalty = "mcp", seed = 1, nlambda = 20)
  expect_true(all(is.na(cl@se)))
  expect_true(all(tapply(cl@folds, d$id, function(f) length(unique(f))) == 1L))
})

test_that("collinear columns and more columns than events are fitted", {
  d <- pen_data(); d$x7 <- d$x1
  f <- fg_path(update(pen_form, . ~ . + x7), d, select = "none", nlambda = 20)
  expect_true(all(f@converged))
  set.seed(9)
  P <- matrix(rnorm(60 * 100), 60, 100); colnames(P) <- paste0("v", 1:100)
  s <- data.frame(time = rexp(60), status = sample(0:2, 60, TRUE, c(.3, .5, .2)), P)
  for (pen in c("lasso", "ridge", "alasso", "scad", "mcp")) expect_true(all(fg_path(Event(time, status) ~ ., s, penalty = pen, select = "none")@converged), info = pen)
  expect_warning(m <- fg_path(Event(time, status) ~ ., s, penalty = "mcp", select = "bic", max_iter = 3), "did not converge")
  expect_true(m@converged[m@index[["bic"]]])
})

test_that("penalty factors and standardisation behave as described", {
  d <- pen_data()
  f <- fg_path(pen_form, d, penalty_factor = c(1, 1, 0, 1, 1, 1), select = "none", nlambda = 10)
  expect_true(f@beta[1, "x3"] != 0)
  d2 <- d; d2$x1 <- 10 * d2$x1
  a <- fg_path(pen_form, d, lambda = 0.05, select = "none", tol = 1e-10); b <- fg_path(pen_form, d2, lambda = 0.05, select = "none", tol = 1e-10)
  expect_close(10 * b@beta[, "x1"], a@beta[, "x1"], 1e-7)
})

test_that("methods, plots and messages", {
  d <- pen_data()
  f <- fg_path(pen_form, d, penalty = "scad", seed = 1, nlambda = 20)
  expect_output(print(f), "Penalised Fine-Gray regression \\(SCAD")
  expect_output(summary(f), "Path")
  expect_identical(nobs(f), nrow(d))
  expect_s3_class(logLik(f), "logLik"); expect_true(is.finite(AIC(f))); expect_true(is.finite(BIC(f)))
  expect_identical(dim(coef(f, lambda = "all")), c(6L, 20L))
  expect_identical(nrow(as.data.frame(f, what = "coef")), 120L)
  expect_identical(nrow(model.matrix(f)), nrow(d))
  expect_identical(update(f, penalty = "lasso")@penalty, "lasso")
  with_null_device({ plot(f); plot(f, "path", title = NULL); plot(f, "select", xlab = "x") })
  if (requireNamespace("ggplot2", quietly = TRUE)) {
    expect_s3_class(ggplot2::autoplot(f), "ggplot"); expect_s3_class(ggplot2::autoplot(f, "select", title = "a"), "ggplot")
  }
  expect_error(vcov(f), "not defined for fg_path"); expect_error(confint(f), "not defined for fg_path")
  expect_error(residuals(f), "not defined for fg_path")
  expect_error(coef(f, lambda = 0.123456), "value of the path")
  expect_error(predict(f, d[1:2, ]), "times")
  expect_error(ph_test(f)); expect_error(time_effects(f)); expect_error(link_test(f)); expect_error(cum_resid_test(f)); expect_error(adjusted_risk(f))
  expect_error(anova(f), "not defined for fg_path"); expect_error(stats::simulate(f), "not defined")
  lp <- drop(model.matrix(f) %*% coef(f))
  expect_close(cindex(f, newdata = d)$concordance, cindex(lp, time = d$time, status = d$status)$concordance, 1e-12)
  tm <- c(0.5, 1)
  a <- assess(f, time = d$time, status = d$status, data = d, times = tm, cause = 1, measures = "brier")
  b <- assess(risk_input(predict(f, d, times = tm), times = tm), time = d$time, status = d$status, data = d, cause = 1, measures = "brier")
  expect_close(a@table$brier, b@table$brier, 1e-12)
  g <- fg_path(pen_form, d, select = "none", nlambda = 5)
  expect_error(predict(g, d[1:2, ], times = 1), "give lambda")
  expect_identical(dim(coef(g)), c(6L, 5L))
  expect_output(print(g), "Path only")
  expect_error(fg_path(pen_form, d, lambda = -1), "lambda")
  expect_error(fg_path(pen_form, d, alpha = 0), "alpha")
  expect_error(fg_path(pen_form, d, penalty = "scad", gamma = 1), "gamma")
  expect_error(fg_path(pen_form, d, penalty_factor = 1), "penalty_factor")
  expect_error(fg_path(update(pen_form, . ~ . + frailty(g)), d), "frailty")
  d$k <- 1
  expect_error(fg_path(update(pen_form, . ~ . + k), d, seed = 1), "column 'k' is constant")
  expect_error(fg_path(pen_form, d, cause = 3, seed = 1), "no events")
  expect_error(fg_path(pen_form, d, folds = 1), "folds")
  expect_true(length(sx_references("fg_path")) > 5)
})

test_that("colours, line types and widths of the figures can be given", {
  d <- sim_cr(120, seed = 6); d$u <- rev(d$x)
  f <- fg_path(Event(time, status) ~ x + u, d, select = "bic", nlambda = 10)
  pdf(NULL); on.exit(dev.off())
  expect_silent(plot(f, col = c("black", "grey40"), lty = 1:2, lwd = 3))
  g <- ggplot2::autoplot(f, type = "path", col = c("black", "grey40"), lty = c("solid", "dotted"), lwd = 2)
  b <- ggplot2::ggplot_build(g)$data[[2]]
  expect_setequal(unique(b$colour), c("black", "grey40")); expect_true(all(b$linewidth == 2))
  expect_error(plot(f, col = "no colour"), "col must be")
  expect_error(plot(f, lwd = -1), "lwd must be")
})

test_that("the solver by columns agrees with the expanded rows of the same model (entry at 0), also with more columns than subjects", {
  same <- function(form, d, tol = 1e-6, ...) {
    lam <- fg_path(form, d, select = "none", nlambda = 12, lambda_min_ratio = 0.05, tol = 1e-10, ...)@lambda
    d$zero <- 0
    left <- form; left[[2]] <- quote(Event(time, status, entry = zero))
    for (pen in c("lasso", "enet", "ridge")) {
      a <- fg_path(form, d, penalty = pen, lambda = lam, select = "none", tol = 1e-10, ...)
      b <- fg_path(left, d, penalty = pen, lambda = lam, select = "none", tol = 1e-10, ...)
      expect_true(all(a@converged) && all(b@converged))
      expect_close(coef(a), coef(b), tol)
      expect_close(a@loglik, b@loglik, 1e-6)
    }
  }
  d <- pen_data()                                                         # no ties: with ties the weights of the two forms differ (ADR-012)
  same(pen_form, d)
  same(update(pen_form, . ~ . + strata(g) + offset(o)), d, weights = d$w, censoring_strata = ~ g)
  set.seed(8); n <- 60; X <- matrix(rnorm(n * 80), n, 80, dimnames = list(NULL, paste0("v", 1:80)))
  e <- data.frame(d[1:n, c("time", "status")], X)
  same(reformulate(colnames(X), quote(Event(time, status))), e)
})

test_that("SCAD and MCP converge with more columns than subjects, where the likelihood becomes flat", {
  for (sd in 1:6) {
    set.seed(sd); P <- matrix(rnorm(60 * 100), 60, 100, dimnames = list(NULL, paste0("v", 1:100)))
    s <- data.frame(time = rexp(60), status = sample(0:2, 60, TRUE, c(.3, .5, .2)), P)
    for (pen in c("scad", "mcp")) expect_true(all(fg_path(Event(time, status) ~ ., s, penalty = pen, select = "none", nlambda = 60)@converged), info = paste(pen, sd))
  }
})
