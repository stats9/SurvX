# landmark(): the Aalen-Johansen estimator of the subjects event-free at s, time counted from s.
# Oracles: survival::survfit (etype) on the hand-built landmark data, and mstate::probtrans(predt = s).
skip_if_not_installed("survival")

lm_data <- function() {
  d <- sim_cr(300, seed = 21)
  d$time <- round(d$time, 3) + 0.001 * seq_len(nrow(d)) / nrow(d)   # no ties
  d
}

test_that("landmark equals survfit on the hand-built landmark data (groups, horizon)", {
  d <- lm_data(); set.seed(2); d$g <- factor(sample(c("a", "b"), nrow(d), TRUE))
  s <- stats::quantile(d$time, 0.3, names = FALSE); h <- 1
  lmf <- landmark(Event(time, status) ~ g, d, landmarks = s, horizon = h)
  dd <- d[d$time > s, ]
  dd$t2 <- dd$time - s; cut <- dd$t2 > h; dd$t2[cut] <- h; dd$st <- dd$status; dd$st[cut] <- 0L
  for (lv in c("a", "b")) {
    de <- dd[dd$g == lv, ]
    sf <- survival::survfit(survival::Surv(t2, factor(st, 0:2)) ~ 1, data = de)
    cv <- lmf@fits[[1]]@curves[[lv]]
    pr <- summary(sf, times = cv$time, extend = TRUE)$pstate
    expect_lt(max(abs(cv$cif.1 - pr[, 2])), 1e-12)
    expect_lt(max(abs(cv$cif.2 - pr[, 3])), 1e-12)
  }
  expect_equal(sum(lmf@fits[[1]]@counts$n), nrow(dd))
})

test_that("landmark is invariant to a shifted origin and has clear errors and methods", {
  d <- lm_data()
  a <- landmark(Event(time, status) ~ 1, d, landmarks = c(0, 0.5))
  # landmark 0 = aj from time zero
  aj0 <- aj(Event(time, status) ~ 1, d)
  expect_equal(a@fits[[1]]@curves[[1]]$cif.1, aj0@curves[[1]]$cif.1)
  expect_error(landmark(Event(time, status) ~ 1, d, landmarks = -1), "non-negative")
  expect_error(landmark(Event(time, status) ~ 1, d, landmarks = c(1, 1)), "distinct")
  expect_error(landmark(Event(time, status) ~ 1, d, landmarks = 1, horizon = -2), "horizon")
  expect_error(landmark(Event(time, status) ~ 1, d, landmarks = max(d$time) + 1), "no subject")
  expect_no_error(landmark(Event(time, status, entry = rep(0, nrow(d))) ~ 1, d, landmarks = 1))
  expect_gt(length(capture.output(print(a))), 5L)
  expect_equal(nrow(predict(a, times = c(0.2, 0.4))), 4L)
  expect_true("landmark" %in% names(as.data.frame(a)))
  expect_error(coef(a), "not defined")
  expect_no_error(with_null_device(plot(a)))
  expect_no_error(summary(a, times = 0.3))
})

# delta-method recursion for the competing-risks Aalen-Johansen estimator with Var(d Lambda_l) = d_l / Y^2 (independent of the core).
# after_jump = TRUE reproduces the recursion of mstate::probtrans(method = "aalen"), which evaluates the derivative at P after the jump
.ref_aalen_se <- function(time, status, after_jump = FALSE) {
  ut <- sort(unique(time[status > 0])); p <- c(1, 0, 0); Sig <- matrix(0, 3, 3); out <- matrix(0, length(ut), 2)
  for (m in seq_along(ut)) {
    t <- ut[m]; Y <- sum(time >= t); d1 <- sum(time == t & status == 1); d2 <- sum(time == t & status == 2)
    th <- c(d1, d2) / Y; J <- matrix(c(1 - sum(th), 0, 0, th[1], 1, 0, th[2], 0, 1), 3, 3, byrow = TRUE)
    pn <- c(p[1] * (1 - sum(th)), p[2] + p[1] * th[1], p[3] + p[1] * th[2]); q <- if (after_jump) pn[1] else p[1]
    K <- matrix(c(-q, -q, q, 0, 0, q), 3, 2, byrow = TRUE)
    Sig <- J %*% Sig %*% t(J) + K %*% diag(c(d1, d2) / Y^2) %*% t(K); p <- pn; out[m, ] <- sqrt(diag(Sig)[2:3])
  }
  out
}

test_that("landmark with delayed entry keeps subjects with entry <= s < time", {
  d <- lm_data(); set.seed(3); d$entry <- round(runif(nrow(d), 0, 0.3) * d$time, 4)
  s <- 0.5
  l <- landmark(Event(time, status, entry = entry) ~ 1, d, landmarks = s)
  expect_equal(unname(l@fits[[1]]@counts$n), sum(d$entry <= s & d$time > s))
})
test_that("landmarks of any size and closeness keep their own estimates", {
  set.seed(5); n <- 200
  d <- data.frame(time = round(rexp(n, 0.1), 3), status = rbinom(n, 2, 0.4), g = rbinom(n, 1, 0.5))
  l <- landmark(Event(time, status) ~ g, d, landmarks = c(1, 10))
  pdf(NULL); on.exit(dev.off())
  expect_no_error(plot(l, which = c(1, 10)))
  expect_error(plot(l, which = 3), "landmark times of the fit (1, 10)", fixed = TRUE)
  close <- landmark(Event(time, status) ~ 1, d, landmarks = c(1, 1 + 1e-8, 10))
  expect_length(close@fits, 3L)
  one <- landmark(Event(time, status) ~ 1, d, landmarks = 10)
  p <- predict(close, times = 5)
  expect_equal(p$cif.1[p$landmark == 10], predict(one, times = 5)$cif.1, tolerance = 1e-14)
  expect_error(landmark(Event(time, status) ~ strata(g), d, landmarks = 1), "strata() belongs to the regression models", fixed = TRUE)
  expect_error(landmark(Event(time, status) ~ 1, d, landmarks = 1, horizon = 1e-9), "within the horizon")
})
