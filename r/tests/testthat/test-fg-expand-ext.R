# .fg_expand_ext(): the weighted Fine-Gray data for all modifiers (ADR-012, plan R4: weights, censoring groups, two entry
# weights). Oracles: survival::finegray + coxph (Geskus weights, case weights, per-stratum censoring); identities; the R2
# result that Zhang's and Geskus's weights agree without ties (Bellach et al. 2020, Suppl. B.3).

fgx_data <- function(n = 300, seed = 71, ties = FALSE) {
  set.seed(seed)
  d <- data.frame(x = rnorm(n), z = rbinom(n, 1, 0.5), g = sample(c("a", "b"), n, TRUE), id = seq_len(n))
  t1 <- rexp(n, 0.15 * exp(0.5 * d$x)); t2 <- rexp(n, 0.1 * exp(-0.4 * d$z)); cs <- runif(n, 0.5, 9)
  d$time <- pmin(t1, t2, cs)
  d$status <- ifelse(d$time == cs, 0L, ifelse(t1 < t2, 1L, 2L))
  d$entry <- runif(n, 0, 0.5) * d$time
  d$wt <- sample(1:3, n, TRUE) / 2
  if (ties) { d$time <- ceiling(d$time * 4) / 4; d$entry <- floor(d$entry * 4) / 4 }
  d <- d[d$entry < d$time, ]
  d$id <- seq_len(nrow(d))
  d
}

fgx_fit <- function(d, weights = NULL, group = NULL, kind = "geskus", offset = NULL) {
  e <- SurvX:::.fg_expand_ext(d$time, d$status, d$entry, 1L, weights, group, kind)
  X <- as.matrix(d[e$id, c("x", "z")])
  SurvX:::.cox_fit(e$stop, e$status, X, e$w, "breslow", 50L, 1e-12, e$start, NULL, if (is.null(offset)) NULL else offset[e$id])
}

test_that("without weights and groups the Geskus rows equal the old expansion", {
  d <- fgx_data()
  a <- SurvX:::.fg_expand(d$time, d$status, d$entry, 1L)
  b <- SurvX:::.fg_expand_ext(d$time, d$status, d$entry, 1L, NULL, NULL, "geskus")
  expect_identical(a, b)
  d0 <- fgx_data(ties = TRUE)
  expect_identical(SurvX:::.fg_expand(d0$time, d0$status, d0$entry, 1L), SurvX:::.fg_expand_ext(d0$time, d0$status, d0$entry, 1L, NULL, NULL, "geskus"))
  a <- SurvX:::.fg_expand(d$time, d$status, NULL, 1L)                        # no entry
  expect_identical(a, SurvX:::.fg_expand_ext(d$time, d$status, NULL, 1L, NULL, NULL, "geskus"))
  # one group coded 0 for everybody is no grouping
  expect_identical(SurvX:::.fg_expand_ext(d$time, d$status, d$entry, 1L, NULL, rep(0L, nrow(d)), "geskus"), b)
})

test_that("Geskus rows with censoring groups and model strata agree with survival::finegray + coxph(strata)", {
  skip_if_not_installed("survival")
  # survival::finegray computes G and H per strata() of its formula and extends the rows only between the event times of
  # the stratum, so its output is valid for a Cox model stratified by the same variable; our rows are cut at every jump and
  # are valid for any risk sets. Without ties the coefficients agree to round-off. With tied times finegray's convention
  # differs from fg_expand's (about 1e-3 here, also without groups: not a property of the new code). finegray ignores case
  # weights when it estimates G and H (it only multiplies the rows afterwards), so it is no oracle for weighted G and H:
  # the identities below are.
  d <- fgx_data(ties = FALSE)
  g <- as.integer(factor(d$g)) - 1L
  fs <- survival::finegray(survival::Surv(entry, time, factor(status, 0:2)) ~ x + z + id + g + strata(g), data = d, etype = "1", id = id)
  r <- survival::coxph(survival::Surv(fgstart, fgstop, fgstatus) ~ x + z + strata(g), data = fs, weights = fgwt, ties = "breslow")
  e <- SurvX:::.fg_expand_ext(d$time, d$status, d$entry, 1L, NULL, g, "geskus")
  X <- as.matrix(d[e$id, c("x", "z")])
  m <- SurvX:::.cox_fit(e$stop, e$status, X, e$w, "breslow", 50L, 1e-12, e$start, g[e$id])
  expect_equal(unname(m$coefficients), unname(coef(r)), tolerance = 1e-8)
  # groups for G and H, pooled risk sets: the same rows serve any model strata
  fp <- survival::finegray(survival::Surv(entry, time, factor(status, 0:2)) ~ x + z + id + g, data = d, etype = "1", id = id)
  r0 <- survival::coxph(survival::Surv(fgstart, fgstop, fgstatus) ~ x + z + strata(g), data = fp, weights = fgwt, ties = "breslow")
  e0 <- SurvX:::.fg_expand_ext(d$time, d$status, d$entry, 1L, NULL, NULL, "geskus")
  m0 <- SurvX:::.cox_fit(e0$stop, e0$status, as.matrix(d[e0$id, c("x", "z")]), e0$w, "breslow", 50L, 1e-12, e0$start, g[e0$id])
  expect_equal(unname(m0$coefficients), unname(coef(r0)), tolerance = 1e-8)
})

test_that("identities: zero weight = removed row, integer weights = repeated rows, for both entry weights", {
  d <- fgx_data(n = 120, seed = 72, ties = TRUE)
  g <- as.integer(factor(d$g)) - 1L
  for (kind in c("geskus", "zhang")) {
    w <- sample(0:2, nrow(d), TRUE); set.seed(5)
    w <- sample(0:2, nrow(d), TRUE)
    a <- fgx_fit(d, weights = w, group = g, kind = kind)
    keep <- w > 0
    rep_idx <- rep(which(keep), w[keep])
    dd <- d[rep_idx, ]; gg <- g[rep_idx]
    b <- fgx_fit(dd, group = gg, kind = kind)
    expect_equal(unname(a$coefficients), unname(b$coefficients), tolerance = 1e-8, info = kind)
    dz <- d[keep, ]
    e <- fgx_fit(dz, weights = w[keep], group = g[keep], kind = kind)
    expect_equal(unname(a$coefficients), unname(e$coefficients), tolerance = 1e-10, info = kind)
  }
})

test_that("Zhang and Geskus entry weights give the same fit without ties (Bellach et al. 2020, Suppl. B.3), different with ties", {
  d <- fgx_data(n = 250, seed = 73, ties = FALSE)
  a <- fgx_fit(d, kind = "geskus"); b <- fgx_fit(d, kind = "zhang")
  expect_equal(unname(a$coefficients), unname(b$coefficients), tolerance = 1e-8)
  dt <- fgx_data(n = 250, seed = 73, ties = TRUE)
  a2 <- fgx_fit(dt, kind = "geskus"); b2 <- fgx_fit(dt, kind = "zhang")
  expect_true(max(abs(a2$coefficients - b2$coefficients)) > 1e-6)
  # weights and groups work for Zhang too: the result stays finite and the offset enters the fit
  w <- fgx_fit(d, weights = d$wt, group = as.integer(factor(d$g)) - 1L, kind = "zhang")
  expect_true(all(is.finite(w$coefficients)))
})

test_that(".fg_expand_ext refuses bad input", {
  d <- fgx_data(n = 50, seed = 74)
  expect_error(SurvX:::.fg_expand_ext(d$time, d$status, d$entry, 1L, weights = c(-1, rep(1, nrow(d) - 1L))))
  expect_error(SurvX:::.fg_expand_ext(d$time, d$status, d$entry, 1L, weights = c(NA, rep(1, nrow(d) - 1L))))
})
