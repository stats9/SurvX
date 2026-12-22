# pepe_mori_test(), fixed_time_test() and aj(test = "pepe_mori"): against an independent implementation of Pepe & Mori (1993),
# sec. 3 and Theorem 1 (curves evaluated at the midpoints of the intervals), against the program of Pintilie (2006, appendix B.3.2)
# and the numbers printed in her Table 5.3, against survival::survfit and an explicit quadratic form for the fixed-time test
# (Klein & Moeschberger 2003, eq. 7.8.5), and the behaviour with the other functions of the package.

.pm_indep <- function(time, status, group, cause = 1, weight = "censoring", type = "cif", tau = NULL) {
  lv <- sort(unique(group)); n <- c(sum(group == lv[1]), sum(group == lv[2])); N <- sum(n)
  if (is.null(tau)) tau <- min(max(time[group == lv[1]]), max(time[group == lv[2]]))
  pts <- sort(unique(c(time[time < tau], tau)))          # interval ends
  curves <- function(tt, ss) {                            # step functions as R closures (right-continuous)
    ut <- sort(unique(tt)); S <- 1; F <- 0; Fd <- 0; C <- 1
    rows <- data.frame(t = ut, Y = 0, dR = 0, dD = 0, dC = 0, F = 0, Fd = 0, S = 0, C = 0)
    for (j in seq_along(ut)) {
      y <- sum(tt >= ut[j]); dR <- sum(tt == ut[j] & ss == cause); dD <- sum(tt == ut[j] & ss > 0 & ss != cause)
      dC <- sum(tt == ut[j] & ss == 0)
      F <- F + S * dR / y; Fd <- Fd + S * dD / y; S <- S * (1 - (dR + dD) / y)
      C <- C * (1 - (if (weight == "censoring_competing") dC + dD else dC) / y)
      rows[j, -1] <- c(y, dR, dD, dC, F, Fd, S, C)
    }
    at <- function(col, u) { k <- findInterval(u, rows$t); ifelse(k == 0, if (col %in% c("S", "C")) 1 else 0, rows[[col]][pmax(k, 1)]) }
    list(rows = rows, at = at)
  }
  G <- list(curves(time[group == lv[1]], status[group == lv[1]]), curves(time[group == lv[2]], status[group == lv[2]]))
  # integrand on each interval (a, b) from its midpoint: left-continuous C(u-) at the midpoint equals C at the midpoint
  a <- c(0, pts[-length(pts)]); b <- pts; mid <- (a + b) / 2; len <- b - a
  Wm <- if (weight == "one") rep(1, length(mid)) else {
    c1 <- G[[1]]$at("C", mid); c2 <- G[[2]]$at("C", mid); c1 * c2 / ((n[1] / N) * c1 + (n[2] / N) * c2) }
  val <- function(k, u) if (type == "cif") G[[k]]$at("F", u) else G[[k]]$at("F", u) / (1 - G[[k]]$at("Fd", u))
  area <- sum(Wm * (val(1, mid) - val(2, mid)) * len)
  stat <- sqrt(n[1] * n[2] / N) * area
  s2 <- numeric(2)
  for (k in 1:2) {
    r <- G[[k]]$rows; r <- r[r$t < tau & (r$dR + r$dD) > 0, ]
    tot <- 0
    for (i in seq_len(nrow(r))) {
      keep <- mid > r$t[i]                                   # int_t^tau over the intervals after t
      if (type == "cif") {
        A <- sum((Wm * (1 - G[[k]]$at("F", mid) - r$Fd[i]) * len)[keep]); Bv <- sum((Wm * G[[k]]$at("F", mid) * len)[keep])
        tot <- tot + (A^2 * r$dR[i] + Bv^2 * r$dD[i]) / (r$Y[i] * (r$Y[i] - 1))
      } else {
        A <- sum((Wm * G[[k]]$at("S", mid) / (1 - G[[k]]$at("Fd", mid))^2 * len)[keep])
        tot <- tot + A^2 * ((1 - r$Fd[i])^2 * r$dR[i] + r$F[i]^2 * r$dD[i]) / (r$Y[i] * (r$Y[i] - 1))
      }
    }
    s2[k] <- n[k] * tot
  }
  v <- (n[2] / N) * s2[1] + (n[1] / N) * s2[2]
  c(stat = stat, se = sqrt(v), chisq = stat^2 / v)
}

.compCIF <- function(time, cens, group = rep(1, length(time)), lag = TRUE) {
  ttau <- unlist(by(time, group, max)); tau <- min(ttau)
  ng <- table(group); dd <- table(time, cens, group)
  if (dim(dd)[2] == 2) stop("this copy needs codes 0, 1, 2")
  tt <- sort(unique(time)); tt1 <- c(tt[2:length(tt)], NA)
  nt <- table(tt1 <= tau)[2]; deltat <- tt1 - tt
  dd <- dd[1:nt, , ]; deltat <- deltat[1:nt]; tt <- tt[1:nt]
  res <- list()
  for (i in 1:2) {
    dd1 <- dd[, , i]; dd2 <- apply(dd1, 1, sum)
    nrisk <- ng[i] - cumsum(c(0, dd2[1:(nt - 1)]))
    dev <- dd1[, 2]; dcr <- dd1[, 3]; dcens <- dd1[, 1] + dcr; dall <- dev + dcr
    si <- (nrisk - dall) / nrisk; s <- cumprod(si); sminus <- c(1, s[1:(length(s) - 1)])
    f <- cumsum(dev / nrisk * sminus); fcr <- cumsum(dcr / nrisk * sminus)
    C <- cumprod((nrisk - dcens) / nrisk); Cminus <- c(1, C[1:(length(C) - 1)])
    res[[i]] <- list(nrisk = nrisk, f = f, fcr = fcr, Cw = if (lag) Cminus else C, dall = dall, dev = dev)
  }
  wi <- res[[1]]$Cw * res[[2]]$Cw * sum(ng) / (ng[1] * res[[1]]$Cw + ng[2] * res[[2]]$Cw)
  s <- sqrt(ng[1] * ng[2] / sum(ng)) * sum(wi * (res[[1]]$f - res[[2]]$f) * deltat)
  sig <- sapply(1:2, function(i) { r <- res[[i]]
    rc <- function(x) { x[is.na(x)] <- 0; rev(cumsum(rev(x))) }
    t1i <- rc(wi * (1 - r$f) * deltat) - r$fcr * rc(wi * deltat); t2i <- rc(wi * r$f * deltat)
    sum((r$dev * t1i^2 + (r$dall - r$dev) * t2i^2) / (r$nrisk * (r$nrisk - 1)), na.rm = TRUE) })
  sigma <- ng[1] * ng[2] * sum(sig) / sum(ng)
  c(s = unname(s), chisq = unname(s^2 / sigma), p = unname(1 - pchisq(s^2 / sigma, 1)))
}

.pm_data <- function(n = 120, seed = 1) {
  set.seed(seed)
  g <- rbinom(n, 1, 0.5); t1 <- rexp(n, ifelse(g == 1, 0.2, 0.3)); t2 <- rexp(n, 0.15); cc <- runif(n, 0, 6)
  tm <- round(pmin(t1, t2, cc), 1) + 0.1
  st <- ifelse(tm == round(cc, 1) + 0.1, 0L, ifelse(tm == round(t1, 1) + 0.1, 1L, 2L))
  data.frame(time = tm, status = st, g = g)
}

test_that("pepe_mori_test() equals an independent implementation of Pepe and Mori (1993) for every weight and type", {
  for (s in 1:4) {
    d <- .pm_data(c(40, 90, 150, 220)[s], s)
    for (w in c("censoring", "censoring_competing", "one")) for (ty in c("cif", "conditional")) {
      a <- pepe_mori_test(d$time, d$status, d$g, weight = w, type = ty, timefix = FALSE)
      b <- .pm_indep(d$time, d$status, d$g, 1, w, ty)
      expect_equal(a$estimate, b[["stat"]], tolerance = 1e-10)
      expect_equal(a$se, b[["se"]], tolerance = 1e-10)
      expect_equal(a$statistic, b[["chisq"]], tolerance = 1e-10)
      expect_equal(a$p.value, 2 * pnorm(-abs(a$z)), tolerance = 1e-12)
    }
  }
  # a user tau below the default, and cause 2
  d <- .pm_data(150, 9)
  a <- pepe_mori_test(d$time, d$status, d$g, cause = 2, tau = 2.5, timefix = FALSE)
  expect_equal(a$statistic, .pm_indep(d$time, d$status, d$g, 2, "censoring", "cif", tau = 2.5)[["chisq"]], tolerance = 1e-10)
  expect_identical(a$tau, 2.5)
})

test_that("Pintilie (2006): Table 5.3 is reproduced by her program, and SurvX equals it without the lag of the weight", {
  ev <- c(2,2,0,1,1,0,2,0,1,0,2,1,1,2,2,1,1,1,0,0)
  gr <- c("B","A","A","B","A","A","B","A","B","A","A","A","A","A","B","A","B","A","A","B")
  tb <- 1:20
  expect_equal(round(.compCIF(tb, ev, gr)[["s"]], 4), -1.2186)          # printed in Table 5.3
  a <- pepe_mori_test(tb, ev, gr, weight = "censoring_competing")
  expect_equal(a$estimate, .compCIF(tb, ev, gr, lag = FALSE)[["s"]], tolerance = 1e-12)
  expect_equal(a$statistic, .compCIF(tb, ev, gr, lag = FALSE)[["chisq"]], tolerance = 1e-12)
  expect_identical(a$groups, c("A", "B"))
  expect_lt(a$z, 0)                                                     # group A has the lower curve on most of [0, tau]
})

test_that("fixed_time_test(): Klein and Moeschberger example, survfit, and the quadratic form for K groups", {
  d <- .pm_data(200, 4)
  sf <- summary(survival::survfit(survival::Surv(time, status > 0) ~ g, data = d), times = 2)
  ft <- fixed_time_test(d$time, as.integer(d$status > 0), d$g, t0 = 2, timefix = FALSE)
  expect_equal(ft$estimates$survival, sf$surv, tolerance = 1e-12)
  expect_equal(ft$estimates$se, sf$std.err, tolerance = 1e-10)
  expect_equal(ft$statistic, (sf$surv[1] - sf$surv[2])^2 / sum(sf$std.err^2), tolerance = 1e-10)
  expect_equal(ft$estimates$at_risk, sf$n.risk)
  expect_identical(ft$df, 1L)
  # three groups, cause 2, against the quadratic form with solve() and the curves of aj()
  set.seed(8); n <- 300; g3 <- sample(c("x", "y", "z"), n, TRUE)
  tm <- rexp(n, 0.3); st <- sample(0:2, n, TRUE, prob = c(0.3, 0.4, 0.3))
  f3 <- fixed_time_test(tm, st, g3, t0 = 2, cause = 2, timefix = FALSE)
  fit <- aj(Event(tm, st) ~ g3, data.frame(tm, st, g3))
  th <- sapply(fit@curves, function(cv) cv$cif.2[max(which(cv$time <= 2))])
  v <- sapply(fit@curves, function(cv) cv$se.2[max(which(cv$time <= 2))])^2
  C <- cbind(diag(2), -1); dd <- C %*% th
  expect_equal(f3$statistic, drop(t(dd) %*% solve(C %*% diag(v) %*% t(C)) %*% dd), tolerance = 1e-10)
  expect_identical(f3$df, 2L)
  expect_equal(f3$estimates$cif.2, unname(th), tolerance = 1e-12)
  # delayed entry is accepted (Aalen-Johansen with entry)
  e <- runif(n, 0, 0.3); keep <- tm > e
  expect_no_error(fixed_time_test(tm[keep], st[keep], g3[keep], t0 = 2, entry = e[keep], timefix = FALSE))
})

test_that("the tests refuse what they cannot do with clear messages", {
  d <- .pm_data(100, 2)
  expect_error(pepe_mori_test(d$time, d$status, rep(1:3, length.out = 100)), "exactly two groups")
  expect_error(pepe_mori_test(d$time, d$status, d$g, tau = 1e6), "beyond the follow-up")
  expect_error(pepe_mori_test(d$time, d$status, d$g, cause = 5), "no event of cause 5")
  expect_error(pepe_mori_test(d$time, d$status, d$g, weight = "other"), "should be one of")
  expect_error(pepe_mori_test(d$time[-1], d$status, d$g), "same length")
  expect_error(fixed_time_test(d$time, d$status, d$g, t0 = 1e6), "beyond the follow-up")
  expect_error(fixed_time_test(d$time, d$status, d$g, t0 = 0.01), "variance of the estimate at t0 is 0")
  expect_error(fixed_time_test(d$time, d$status, rep(1, 100), t0 = 1), "at least two groups")
  expect_error(fixed_time_test(d$time, d$status, d$g), "t0 must be")
})

test_that("aj(test = \"pepe_mori\") gives one test per cause and works with print, summary, plot and sx_references", {
  d <- .pm_data(160, 5)
  fit <- aj(Event(time, status) ~ g, d, test = "pepe_mori")
  for (k in 1:2) {
    a <- pepe_mori_test(d$time, d$status, d$g, cause = k)
    expect_equal(fit@tests$statistic[k], a$statistic, tolerance = 1e-12)
    expect_equal(fit@tests$p.value[k], a$p.value, tolerance = 1e-12)
  }
  expect_output(print(fit), "Pepe and Mori test")
  expect_no_error(summary(fit))
  expect_no_error(with_null_device(plot(fit)))
  expect_true("pepe_mori1993" %in% SurvX:::.method_keys(fit))
  expect_true(all(c("pepe_mori1993", "pintilie2006") %in% SurvX:::.topics$pepe_mori_test))
  expect_true("klein2003" %in% SurvX:::.topics$fixed_time_test)
  expect_output(print(sx_references("pepe_mori_test")), "Pepe MS, Mori M")
  d3 <- d; d3$g <- rep(1:3, length.out = nrow(d))
  expect_error(aj(Event(time, status) ~ g, d3, test = "pepe_mori"), "exactly two groups")
  de <- d; de$e <- 0.05
  expect_error(aj(Event(time, status, entry = e) ~ g, de, test = "pepe_mori"), "delayed entry")
})
