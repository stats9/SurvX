# time_effects() for fg() with a covariate-dependent censoring model (censoring = ~ ...) and an entry model (truncation = ~ ...)
# (plan R8): the weighted counting-process rows come from the core (sc_fg_expand_ext with the two Cox models); with constant
# effects the Cox fit on these rows is the Fine-Gray estimator of fg(), and the predictions are those of fg().

.te_cens_data <- function(n = 300L, seed = 21L, entry = FALSE) {
  set.seed(seed)
  z1 <- rbinom(n * 3, 1, .5); z2 <- rnorm(n * 3)
  T <- rexp(n * 3) / (0.3 * exp(0.5 * z1 - 0.4 * z2)); eps <- ifelse(runif(n * 3) < 0.6, 1L, 2L)
  C <- rexp(n * 3) / (0.15 * exp(0.6 * z1 + 0.4 * z2))
  L <- if (entry) 0.8 * runif(n * 3)^exp(-0.5 * z2) else rep(0, n * 3)
  X <- pmin(T, C); st <- ifelse(T <= C, eps, 0L); k <- L < X
  d <- data.frame(time = X[k], status = st[k], entry = L[k], z1 = z1[k], z2 = z2[k], g = sample(c("a", "b"), sum(k), TRUE))
  d[seq_len(n), ]
}

test_that("no entry: constant effects reproduce fg(censoring = ~ ...), also with weights, an offset and strata", {
  d <- .te_cens_data(); d$w <- 1 + (seq_len(nrow(d)) %% 3) / 2; d$o <- 0.3 * d$z2
  for (cfg in list(list(f = Event(time, status) ~ z1 + z2, a = list()),
                   list(f = Event(time, status) ~ z1 + z2 + offset(o), a = list(weights = d$w)),
                   list(f = Event(time, status) ~ z1 + z2 + strata(g), a = list()))) {
    fit <- do.call(fg, c(list(cfg$f, d, censoring = ~ z1 + z2, tol = 1e-12, max_iter = 100), cfg$a))
    te <- time_effects(fit, fix = list(z1 = "constant", z2 = "constant"))
    u <- te@units[[1L]]
    cat("  max|coef - fg| ", format(max(abs(u$final$coefficients - coef(fit))), digits = 3), "\n")
    expect_equal(unname(u$final$coefficients), unname(coef(fit)), tolerance = 1e-6)
  }
})

test_that("entry and truncation models: constant effects reproduce fg(); predictions reproduce predict(fg)", {
  d <- .te_cens_data(300L, 5L, entry = TRUE)
  fit <- fg(Event(time, status, entry = entry) ~ z1 + z2, d, censoring = ~ z1 + z2, truncation = ~ z2, tol = 1e-12, max_iter = 100)
  te <- time_effects(fit, fix = list(z1 = "constant", z2 = "constant"))
  u <- te@units[[1L]]
  cat("  max|coef - fg| ", format(max(abs(u$final$coefficients - coef(fit))), digits = 3), "\n")
  expect_equal(unname(u$final$coefficients), unname(coef(fit)), tolerance = 1e-6)
  nd <- data.frame(z1 = 0:1, z2 = c(0, 0.5)); tt <- c(0.3, 0.8, 1.5)
  cat("  max|predict diff| ", format(max(abs(predict(te, nd, times = tt) - predict(fit, nd, times = tt))), digits = 3), "\n")
  expect_equal(unname(predict(te, nd, times = tt)), unname(predict(fit, nd, times = tt)), tolerance = 1e-6)
})

test_that("a time-varying form is estimated and printed; the bootstrap runs; entry with strata is refused by the core", {
  d <- .te_cens_data(250L, 8L)
  fit <- fg(Event(time, status) ~ z1 + z2, d, censoring = ~ z1)
  te <- time_effects(fit, forms = list("constant", "log"), fix = list(z1 = "log"))
  expect_identical(te@kind, "fg")
  expect_output(print(te), "Fine-Gray")
  te_b <- time_effects(fit, forms = list("constant", "log"), fix = list(z1 = "log", z2 = "constant"), bootstrap = 20L, seed = 1)
  expect_true(S7::S7_inherits(te_b, TimeEffects))
  de <- .te_cens_data(200L, 9L, entry = TRUE); de$st <- as.integer(factor(de$g)) - 1L
  r <- .C(SurvX:::SX_fg_expand_ext, as.integer(nrow(de)), as.double(de$time), as.integer(de$status), 1L, as.double(de$entry), 1L, 0L, double(1), 0L, integer(1),
          1L, 0L, 1L, as.integer(de$st), 1L, SurvX:::.rm(as.matrix(de[, "z1", drop = FALSE])), 0L, double(1), 50L, 1e-10, 0L, integer(1), double(1),
          double(1), integer(1), double(1), nrow = integer(1), rc = integer(1), NAOK = TRUE, PACKAGE = "SurvX")
  expect_identical(r$rc, -8L)
})

# The standard errors of the final fit include the estimation of the Cox models: the influence of every case weight (core,
# sc_fg_tv_var) is the derivative of the coefficients of the whole procedure (fg weights, split data, Cox fit) with respect to it.
.te_infl_check <- function(d, fit_args, label) {
  mk <- function(w) {
    f <- do.call(fg, c(list(data = d), fit_args, list(weights = w, tol = 1e-13, max_iter = 100)))
    time_effects(f, forms = list("constant", "log"), fix = list(z1 = "log", z2 = "constant"), times = c(0.2, 0.5))
  }
  n <- nrow(d); te <- mk(rep(1, n)); u <- te@units[[1L]]
  fit <- do.call(fg, c(list(data = d), fit_args, list(tol = 1e-13, max_iter = 100)))
  raw <- SurvX:::.te_raw(fit); et <- u$event_times
  spec <- list(forms = SurvX:::.te_form_specs(list("constant", "log")), fix = list(z1 = "log", z2 = "constant"), screen = "holm", alpha = 0.05,
               criterion = "aic", transform = "km", df = 3L, breaks = NULL, level = 0.95, max_rows = 2e6, terms = c("z1", "z2"))
  # the same design as the final fit: rebuild it through the internal pieces
  uu <- SurvX:::.te_unit(raw, 1L, spec, keep = TRUE)
  expect_equal(unname(uu$final$coefficients), unname(u$final$coefficients), tolerance = 1e-8)
  V <- uu$final$vcov_model
  dsg <- list(map = uu$final$map, B = uu$tv$B, src = uu$tv$src)
  fin <- list(coefficients = uu$final$coefficients, vcov = uu$final$vcov)
  vv <- SurvX:::.te_tv_var(raw, dsg, fin, V, et, 1L, infl = TRUE)
  D <- attr(vv, "infl"); attr(vv, "infl") <- NULL
  h <- 1e-4; worst <- 0
  for (k in c(3L, 25L, 61L, n - 4L)) {
    num <- vapply(c(1, -1), function(s) { w <- rep(1, n); w[k] <- 1 + s * h; unname(mk(w)@units[[1L]]$final$coefficients) }, numeric(ncol(D)))
    dnum <- (num[, 1L] - num[, 2L]) / (2 * h)
    worst <- max(worst, max(abs(dnum - D[k, ])) / max(1, max(abs(dnum))))
  }
  cat("  ", label, ": max |analytic - numerical jackknife| (relative)", format(worst, digits = 3), "\n")
  expect_lt(worst, 1e-5)
  expect_equal(unname(vv), unname(crossprod(D)), tolerance = 1e-10)
  expect_equal(unname(uu$final$vcov), unname(vv), tolerance = 1e-12)
}

test_that("time-varying effects: the influence of the case weights equals the numerical jackknife of the whole procedure", {
  d <- .te_cens_data(130L, 3L, entry = TRUE)
  .te_infl_check(d, list(formula = Event(time, status, entry = entry) ~ z1 + z2, censoring = ~ z1 + z2, truncation = ~ z2), "entry + truncation model")
  d2 <- .te_cens_data(130L, 4L)
  .te_infl_check(d2, list(formula = Event(time, status) ~ z1 + z2, censoring = ~ z1), "censoring model only")
})
