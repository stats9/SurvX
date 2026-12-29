# residuals(type = "dfbeta" / "dfbetas") for cox, csc and fg (plan R7 follow-up, 2026-12-01)
mk <- function(n = 150, seed = 3, ties = TRUE) {
  set.seed(seed); x <- rnorm(n); z <- rbinom(n, 1, 0.5); g <- sample(1:2, n, TRUE); o <- 0.2 * rnorm(n)
  t1 <- rexp(n, 0.3 * exp(0.5 * x - 0.4 * z + o)); t2 <- rexp(n, 0.2 * exp(0.3 * z)); cn <- runif(n, 0, 6)
  time <- pmin(t1, t2, cn); if (ties) time <- ceiling(time * 10) / 10
  status <- ifelse(cn < pmin(t1, t2), 0L, ifelse(t1 < t2, 1L, 2L))
  data.frame(time, status, x, z, g, o, w = runif(n, 0.5, 2), id = sample(1:60, n, TRUE))
}

test_that("cox dfbeta and dfbetas equal survival::coxph", {
  d <- mk(); d$ev <- as.integer(d$status == 1L)
  for (ties in c("efron", "breslow")) {
    fit <- cox(Event(time, ev) ~ x + z + strata(g) + offset(o), d, ties = ties, weights = d$w)
    ref <- survival::coxph(survival::Surv(time, ev) ~ x + z + strata(g) + offset(o), d, ties = ties, weights = w)
    a <- residuals(fit, "dfbeta"); b <- residuals(ref, "dfbeta")
    expect_equal(unname(a), unname(b), tolerance = 1e-6)
    expect_equal(unname(residuals(fit, "dfbetas")), unname(residuals(ref, "dfbetas")), tolerance = 1e-6)
    cat("\n cox dfbeta max|diff|", ties, max(abs(a - b)))
  }
})

test_that("csc dfbeta per cause equals coxph of that cause", {
  d <- mk()
  fit <- csc(Event(time, status) ~ x + z, d)
  for (k in 1:2) {
    ref <- survival::coxph(survival::Surv(time, status == k) ~ x + z, d, ties = fit@ties)
    expect_equal(unname(residuals(fit, "dfbeta")[[k]]), unname(residuals(ref, "dfbeta")), tolerance = 1e-6)
  }
})

test_that("fg dfbeta is the derivative of the coefficients per case weight and its cross product is the analytic variance", {
  d <- mk(120, ties = FALSE); d$entry <- runif(nrow(d), 0, 0.3); d <- d[d$entry < d$time, ]; rownames(d) <- NULL
  n <- nrow(d)
  for (en in c(FALSE, TRUE)) {
    fm <- if (en) Event(time, status, entry = entry) ~ x + z + strata(g) + offset(o) else Event(time, status) ~ x + z + strata(g) + offset(o)
    fit <- fg(fm, d, weights = d$w, variance = "analytic")
    D <- residuals(fit, "dfbeta")
    expect_equal(dim(D), c(n, 2L))
    expect_equal(unname(crossprod(D)), unname(fit@vcov_analytic), tolerance = 1e-9)
    h <- 1e-5; err <- 0
    for (i in c(3L, 25L, 60L)) {
      wp <- d$w; wp[i] <- wp[i] + h; wm <- d$w; wm[i] <- wm[i] - h
      bp <- coef(fg(fm, d, weights = wp, variance = "model")); bm <- coef(fg(fm, d, weights = wm, variance = "model"))
      err <- max(err, max(abs(d$w[i] * (bp - bm) / (2 * h) - D[i, ])))   # influence = case weight x derivative per unit weight
    }
    cat("\n fg dfbeta vs numerical derivative, entry =", en, ": max|diff|", err)
    if (en) expect_lt(err, 1e-5)           # exact infinitesimal jackknife
    else expect_lt(err, 5e-4)              # sandwich rows: Nelson-Aalen vs Kaplan-Meier increment, see test-fg-scan.R
  }
})

test_that("fg dfbeta with cluster() has one row per cluster; dfbetas divides by the standard error", {
  d <- mk(150, ties = FALSE)
  fit <- fg(Event(time, status) ~ x + z + cluster(id), d)
  D <- residuals(fit, "dfbeta"); expect_equal(nrow(D), length(unique(d$id))); expect_equal(rownames(D), as.character(unique(d$id)))
  fit2 <- fg(Event(time, status) ~ x + z, d)
  expect_equal(residuals(fit2, "dfbetas"), sweep(residuals(fit2, "dfbeta"), 2, sqrt(diag(fit2@vcov_model)), "/"), tolerance = 1e-10)
})
