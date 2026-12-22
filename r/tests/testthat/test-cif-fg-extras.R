# cif_data() / cif_plot() for fg() models with weights, strata(), cluster(), offset(), censoring_strata and delayed entry
# (ADR-012, plan R4 consumers). The curves are the predict() curves of the fit; identities need no outside oracle
# (predict() itself is tested against finegray + coxph in test-fg-interface.R). Offset rules as for csc (option A):
# newdata rows carry their offsets, the typical profile uses the mean offset, the sample average uses the sample offsets,
# type = "unadjusted" ignores the offset.

cfx_data <- function(n = 260, seed = 71) {
  set.seed(seed)
  d <- data.frame(x = rnorm(n), z = rbinom(n, 1, 0.5), g = sample(c("a", "b"), n, TRUE), o = rnorm(n, 0, 0.3), cl = sample(1:70, n, TRUE))
  t1 <- rexp(n, 0.15 * exp(0.5 * d$x + d$o)); t2 <- rexp(n, 0.1 * exp(-0.4 * d$z)); cs <- runif(n, 0.5, 9)
  d$time <- pmin(t1, t2, cs)
  d$status <- ifelse(d$time == cs, 0L, ifelse(t1 < t2, 1L, 2L))
  d$entry <- runif(n, 0, 0.4) * d$time
  d$wt <- sample(1:3, n, TRUE)
  d
}

# rows in the order of newdata (labels would sort alphabetically)
cfx_est <- function(cd) do.call(rbind, lapply(split(cd, factor(cd$profile, levels = unique(cd$profile))), function(s) s$cif))

test_that("cif_data(): fg() with every modifier gives the predict() curves (newdata, marginal, profile)", {
  d <- cfx_data()
  f <- fg(Event(time, status, entry = entry) ~ x + z + strata(g) + cluster(cl) + offset(o), d, weights = d$wt)
  tm <- c(1, 2.5, 5, 8)
  nd <- data.frame(x = c(0.3, -0.6), z = c(1, 0), g = c("a", "b"), o = c(0.2, -0.1))
  cd <- cif_data(f, newdata = nd, cause = 1, times = tm, conf.int = FALSE)
  est <- cfx_est(cd)
  p <- predict(f, nd, times = tm)
  expect_equal(unname(est[1, ]), unname(p[1, ]), tolerance = 1e-9)
  expect_equal(unname(est[2, ]), unname(p[2, ]), tolerance = 1e-9)
  # the average over the sample uses the sample offsets and strata
  cm <- cif_data(f, type = "marginal", cause = 1, times = tm, conf.int = FALSE)
  expect_equal(cm$cif, unname(colMeans(predict(f, d, times = tm))), tolerance = 1e-9)
  # the typical subject: mean x and z, mean offset, one curve per model stratum
  cp <- cif_data(f, type = "profile", cause = 1, times = tm, conf.int = FALSE)
  expect_equal(nrow(cp), 2L * length(tm))
  expect_match(attr(cp, "description"), "offset at its sample mean")
  pn <- data.frame(x = mean(d$x), z = mean(d$z), g = c("a", "b"), o = mean(d$o))
  pp <- predict(f, pn, times = tm)
  got <- vapply(c("a", "b"), function(s) cp$cif[grepl(paste0(", ", s, "$"), cp$profile)], numeric(length(tm)))
  expect_equal(unname(got[, "a"]), unname(pp[1, ]), tolerance = 1e-9)
  expect_equal(unname(got[, "b"]), unname(pp[2, ]), tolerance = 1e-9)
  # P1: the offset variable must be in newdata
  expect_error(cif_data(f, newdata = nd[c("x", "z", "g")], cause = 1, times = tm, conf.int = FALSE), "o")
})

test_that("cif_data(): fg() extras without entry, censoring groups, and the same path for entry only", {
  d <- cfx_data(seed = 72)
  tm <- c(1, 3, 6)
  nd <- data.frame(x = c(0.1, 0.8), z = c(0, 1), g = c("b", "a"))
  for (ew in c("zhang", "geskus")) {                       # entry only: the refit path must equal predict() too
    f0 <- fg(Event(time, status, entry = entry) ~ x + z, d, entry_weights = ew)
    c0 <- cif_data(f0, newdata = nd[c("x", "z")], cause = 1, times = tm, conf.int = FALSE)
    expect_equal(unname(cfx_est(c0)[1, ]), unname(predict(f0, nd[1, c("x", "z")], times = tm)[1, ]), tolerance = 1e-9)
  }
  f <- fg(Event(time, status) ~ x + z, d, weights = d$wt, censoring_strata = ~ g)
  expect_false(f@scan)
  cf <- cif_data(f, newdata = nd[c("x", "z")], cause = 1, times = tm, conf.int = FALSE)
  expect_equal(unname(cfx_est(cf)[2, ]), unname(predict(f, nd[2, c("x", "z")], times = tm)[1, ]), tolerance = 1e-9)
  # unadjusted ignores the offset and the covariates: equal to the same weights and strata without the offset
  fo <- fg(Event(time, status) ~ x + z + strata(g) + offset(o), d, weights = d$wt)
  fn <- fg(Event(time, status) ~ x + z + strata(g), d, weights = d$wt)
  uo <- cif_data(fo, type = "unadjusted", cause = 1, times = tm, conf.int = FALSE)
  un <- cif_data(fn, type = "unadjusted", cause = 1, times = tm, conf.int = FALSE)
  expect_equal(uo$cif, un$cif, tolerance = 1e-12)
  expect_equal(nrow(uo), 2L * length(tm))                  # one curve per stratum
})

test_that("cif_data(): fg() bootstrap with the extras is reproducible, resamples clusters and gives finite errors", {
  d <- cfx_data(n = 160, seed = 73)
  f <- fg(Event(time, status) ~ x + z + strata(g) + cluster(cl) + offset(o), d, weights = d$wt)
  nd <- data.frame(x = 0.2, z = 1, g = "a", o = 0.1)
  a <- cif_data(f, newdata = nd, cause = 1, times = c(2, 5), B = 12, seed = 5, rng = "core")
  b <- cif_data(f, newdata = nd, cause = 1, times = c(2, 5), B = 12, seed = 5, rng = "core")
  expect_identical(a, b)
  expect_true(all(is.finite(a$se)))
  expect_match(a$method[1L], "refitted in R")
  # the point estimate is not changed by the bootstrap
  e <- cif_data(f, newdata = nd, cause = 1, times = c(2, 5), conf.int = FALSE)
  expect_equal(a$cif, e$cif, tolerance = 1e-12)
  expect_no_error(cif_plot(f, newdata = nd, cause = 1, B = 5, seed = 1, rng = "core", risk.table = FALSE))
})
