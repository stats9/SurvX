# For large data the core takes subjects together: the incidences of a cause-specific Cox model by a power series (cif_series.hpp), the weighted
# estimator with a link other than PH by interpolation over bands of the linear predictor (directcif_weighted.hpp), the censoring model of fg()
# by classes of equal covariates (fg_cens_cox.hpp). The results are those of the sums over single subjects.
ld_data <- function(n, seed) {
  set.seed(seed)
  d <- data.frame(x = rnorm(n), z = rbinom(n, 1, 0.5))
  t1 <- rexp(n, 0.10 * exp(0.5 * d$x)); t2 <- rexp(n, 0.08 * exp(0.3 * d$z)); cs <- runif(n, 2, 15)
  d$time <- pmin(t1, t2, cs)
  d$status <- ifelse(d$time == cs, 0L, ifelse(t1 <= t2, 1L, 2L))
  d
}

test_that("predict() of a csc() model: many rows at once equal small groups of rows and an independent product", {
  d <- ld_data(1500, 1)
  f <- csc(Event(time, status) ~ x + z, d)
  tt <- c(3, 0.5, 9, 3, seq(0.2, 12, length.out = 30))
  a <- predict(f, d, times = tt)
  parts <- split(seq_len(nrow(d)), rep(1:15, each = 100))
  expect_equal(a, do.call(rbind, lapply(parts, function(i) predict(f, d[i, ], times = tt))), tolerance = 1e-13, ignore_attr = TRUE)
  h <- lapply(1:2, function(k) {
    m <- survival::coxph(survival::Surv(time, status == k) ~ x + z, d, ties = "efron", control = survival::coxph.control(eps = 1e-14, toler.chol = 1e-15, iter.max = 50))
    b <- survival::basehaz(m, centered = FALSE)
    list(t = b$time, d = diff(c(0, b$hazard)), r = exp(as.vector(as.matrix(d[c("x", "z")]) %*% coef(m))))
  })
  i <- 77L
  dH <- cbind(h[[1]]$d * h[[1]]$r[i], h[[2]]$d * h[[2]]$r[i])[order(h[[1]]$t), ]
  s <- if (isTRUE(f@product_limit)) cumprod(1 - rowSums(dH)) else exp(-cumsum(rowSums(dH)))
  F1 <- cumsum(c(1, s[-length(s)]) * dH[, 1])
  u <- sort(h[[1]]$t)
  expect_equal(unname(a[i, ]), vapply(tt, function(v) c(0, F1)[1L + sum(u <= v)], 0), tolerance = 1e-7)
})

test_that("directcif(estimation = 'weighted'): the likelihood with the PO link is the sum over single subjects", {
  d <- ld_data(1200, 2)
  f <- directcif(Event(time, status) ~ x + z, d, link = "PO", estimation = "weighted", baseline = "gompertz")
  # independent: the odds of the incidence are u(t) exp(eta), u(t) = exp(tau) {exp(rho t) - 1} / rho; a subject with a competing event stays at risk with
  # the conditional censoring distribution, the mass of which sits at the censoring times and, for the rest, at the largest time
  km <- survival::survfit(survival::Surv(time, status == 0) ~ 1, d)
  Gm <- function(t) c(1, km$surv)[1L + findInterval(t, km$time, left.open = TRUE)]     # G(t-)
  ct <- km$time[km$n.event > 0]
  mass <- -diff(c(1, km$surv[km$n.event > 0]))
  if (1 - sum(mass) > 1e-12) { ct <- c(ct, max(d$time)); mass <- c(mass, 1 - sum(mass)) }
  loglik <- function(th) {
    e <- exp(drop(as.matrix(d[c("x", "z")]) %*% th[3:4]))
    u <- function(t) exp(th[2]) * expm1(th[1] * t) / th[1]
    v <- ifelse(d$status == 1, th[2] + th[1] * d$time + log(e) - 2 * log1p(u(d$time) * e), -log1p(u(d$time) * e))
    for (i in which(d$status == 2)) { j <- ct >= d$time[i]; v[i] <- -sum(mass[j] * log1p(u(ct[j]) * e[i])) / Gm(d$time[i]) }
    sum(v)
  }
  th <- unname(coef(f))
  expect_equal(as.numeric(logLik(f)), loglik(th), tolerance = 1e-11)
  num <- vapply(1:4, function(k) { h <- replace(numeric(4), k, 1e-4); (loglik(th + h) - loglik(th - h)) / 2e-4 }, 0)
  expect_true(max(abs(num)) < 1e-3)
  H <- outer(1:4, 1:4, Vectorize(function(k, l) {
    a <- replace(numeric(4), k, 1e-3); b <- replace(numeric(4), l, 1e-3)
    -(loglik(th + a + b) - loglik(th + a - b) - loglik(th - a + b) + loglik(th - a - b)) / 4e-6 }))
  expect_equal(unname(f@vcov_model), solve(H), tolerance = 1e-4)
})

test_that("fg(censoring = ~ z): equal censoring covariates taken together equal nearly equal ones taken one by one", {
  d <- ld_data(900, 3)
  d$zz <- d$z + 1e-9 * seq_len(nrow(d)) / nrow(d)
  a <- fg(Event(time, status) ~ x + z, d, censoring = ~z)
  b <- fg(Event(time, status) ~ x + z, d, censoring = ~zz)
  expect_equal(coef(a), coef(b), tolerance = 1e-7)
  expect_equal(vcov(a), vcov(b), tolerance = 1e-7)
})
