# Every test file may use Surv(), strata() and coxph() of survival, whatever files ran before it (each file must work alone).
if (requireNamespace("survival", quietly = TRUE)) suppressPackageStartupMessages(library(survival))

# Shared data and helpers for the tests.

# Largest absolute difference scaled by max(1, |reference|): the measure used by
# inst/validation/check_SurvX.R, so that both report the same thing.
expect_close <- function(ours, ref, tol = 1e-6) {
  ours <- as.numeric(ours); ref <- as.numeric(ref)
  testthat::expect_identical(length(ours), length(ref))
  ok <- is.finite(ours) & is.finite(ref)
  testthat::expect_identical(is.finite(ours), is.finite(ref))
  d <- if (any(ok)) max(abs(ours[ok] - ref[ok]) / pmax(1, abs(ref[ok]))) else 0
  testthat::expect_lte(d, tol)
}

# Simulated competing risks data with two causes and independent censoring (no package needed).
sim_cr <- function(n = 300, seed = 1) {
  set.seed(seed)
  x <- rbinom(n, 1, 0.5); z <- runif(n, -1, 1)
  t1 <- rexp(n, 0.5 * exp(0.5 * x)); t2 <- rexp(n, 0.3 * exp(0.3 * z)); cens <- runif(n, 0, 4)
  d <- data.frame(time = pmin(t1, t2, cens), x = x, z = z)
  d$status <- ifelse(d$time == cens, 0L, ifelse(t1 < t2, 1L, 2L))
  d$dead <- as.integer(d$status > 0)
  d
}

# data drawn from the joint direct model of two causes (Gompertz baselines with plateaus, generalized odds-rate links alpha
# = al; subjects beyond F1(inf) + F2(inf) never fail), as validation/directcif_link_test/independent_check.R
sim_dc_joint <- function(n = 600, al = c(0.5, 0), seed = 1) {
  Fk <- function(t, eta, a, rho, tau) {
    u <- tau * expm1(rho * t) / rho
    if (a == 0) 1 - exp(-exp(eta) * u) else 1 - (1 + a * exp(eta) * u)^(-1 / a)
  }
  Finv <- function(F, eta, a, rho, tau) {
    u <- if (a == 0) -log1p(-F) / exp(eta) else ((1 - F)^(-a) - 1) / (a * exp(eta))
    log1p(rho * u / tau) / rho
  }
  set.seed(seed)
  x <- rbinom(n, 1, 0.5); z <- runif(n, -1, 1)
  e1 <- 0.6 * x + 0.4 * z; e2 <- -0.3 * x + 0.3 * z
  F1 <- Fk(Inf, e1, al[1], -0.5, 0.25); F2 <- Fk(Inf, e2, al[2], -0.6, 0.12)
  stopifnot(all(F1 + F2 < 1))   # the joint model needs sum_k F_k(inf | z) < 1 for every z
  u <- runif(n); c1 <- u < F1; c2 <- !c1 & u < F1 + F2
  tt <- rep(Inf, n)
  tt[c1] <- Finv(u[c1], e1[c1], al[1], -0.5, 0.25); tt[c2] <- Finv(u[c2] - F1[c2], e2[c2], al[2], -0.6, 0.12)
  cs <- runif(n, 0, 8)
  d <- data.frame(x, z, time = pmin(tt, cs), status = ifelse(tt <= cs, ifelse(c1, 1L, 2L), 0L))
  d$w <- rep(c(1, 2, 1, 3), length.out = n); d$id <- rep(seq_len(ceiling(n / 2)), each = 2)[seq_len(n)]
  d$g <- factor(rep(c("a", "b", "b"), length.out = n))
  d
}

# mgus2 from survival with progression (1) and death without progression (2) as competing events,
# the data of the validation script. NULL when survival is not installed.
mgus_cr <- function() {
  if (!requireNamespace("survival", quietly = TRUE)) return(NULL)
  m <- survival::mgus2
  m$time <- ifelse(m$pstat == 0, m$futime, m$ptime)
  m$status <- ifelse(m$pstat == 0, 2L * m$death, 1L)
  d <- stats::na.omit(data.frame(time = m$time, status = m$status, dead = as.integer(m$status > 0),
                                 sex = m$sex, age = m$age - 70, hgb = m$hgb - 13, mspike = m$mspike))
  d[d$time > 0, ]
}

# Draw on a throw-away device.
with_null_device <- function(code) {
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  force(code)
}
