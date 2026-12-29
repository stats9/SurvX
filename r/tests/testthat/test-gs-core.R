# Group-sequential core, stage S5 (R8b): crossing probabilities, spending functions, boundaries; oracles gsDesign and rpact.
# These packages are not in Suggests: the comparison is skipped when they are absent.
skip_on_cran()   # long-running file: run with NOT_CRAN=true (tools/run_tests.R does)

test_that("spending functions agree with gsDesign", {
  skip_if_not_installed("gsDesign")
  t <- c(0.1, 0.25, 0.5, 0.8, 1)
  a <- 0.025
  expect_equal(.gs_spend(0, 0, a, t), gsDesign::sfLDOF(a, t, 0)$spend, tolerance = 1e-12)
  expect_equal(.gs_spend(1, 0, a, t), gsDesign::sfLDPocock(a, t, 0)$spend, tolerance = 1e-12)
  expect_equal(.gs_spend(2, -4, a, t), gsDesign::sfHSD(a, t, -4)$spend, tolerance = 1e-12)
  expect_equal(.gs_spend(2, 0, a, t), a * t, tolerance = 1e-12)
  expect_equal(.gs_spend(3, 2, a, t), gsDesign::sfPower(a, t, 2)$spend, tolerance = 1e-12)
  expect_error(.gs_spend(3, -1, a, t), "refused")
})

test_that("boundaries from spending agree with gsDesign and rpact", {
  skip_if_not_installed("gsDesign")
  skip_if_not_installed("rpact")
  for (K in c(2L, 4L, 8L)) {
    info <- seq_len(K) / K
    for (fam in list(list(0, 0, "sfLDOF"), list(1, 0, "sfLDPocock"), list(2, -2, "sfHSD"))) {
      cum <- .gs_spend(fam[[1]], fam[[2]], 0.025, info)
      b <- .gs_bounds_spend(info, cum)$upper
      g <- gsDesign::gsDesign(k = K, test.type = 1, alpha = 0.025, sfu = get(fam[[3]], asNamespace("gsDesign")), sfupar = fam[[2]], timing = info)
      expect_lt(max(abs(b - g$upper$bound)), 1e-6)
    }
  }
  r <- rpact::getDesignGroupSequential(kMax = 5, alpha = 0.025, typeOfDesign = "asOF", sided = 1)
  info <- (1:5) / 5
  b <- .gs_bounds_spend(info, .gs_spend(0, 0, 0.025, info))$upper
  expect_lt(max(abs(b - r$criticalValues)), 1e-6)
  # two-sided symmetric, spending per tail
  r2 <- rpact::getDesignGroupSequential(kMax = 4, alpha = 0.05, typeOfDesign = "asP", sided = 2)
  info <- (1:4) / 4
  b2 <- .gs_bounds_spend(info, .gs_spend(1, 0, 0.025, info), two_sided = TRUE)
  expect_lt(max(abs(b2$upper - r2$criticalValues)), 1e-6)
  expect_equal(b2$lower, -b2$upper)
})

test_that("fixed families reproduce the published constants and gsDesign", {
  skip_if_not_installed("gsDesign")
  K <- 5L; info <- 1:K
  poc <- .gs_bounds_const(info, rep(1, K), alpha_tail = 0.025, two_sided = TRUE)
  expect_equal(poc$c, 2.413, tolerance = 1e-3)                          # Pocock (1977), J&T table
  obf <- .gs_bounds_const(info, sqrt(K / info), alpha_tail = 0.025, two_sided = TRUE)
  expect_equal(obf$c, 2.040, tolerance = 1e-3)                          # O'Brien & Fleming (1979)
  g <- gsDesign::gsDesign(k = K, test.type = 2, alpha = 0.025, sfu = "OF", timing = info / K)
  expect_lt(max(abs(obf$upper - g$upper$bound)), 1e-5)
  # Haybittle-Peto: 3 at the interim analyses, last boundary solved
  hp <- .gs_bounds_const(info, c(rep(3, K - 1), 1), free = c(rep(FALSE, K - 1), TRUE), alpha_tail = 0.025)
  p <- .gs_probs(info, rep(-Inf, K), hp$upper)
  expect_equal(sum(p$upper), 0.025, tolerance = 1e-8)
})

test_that("crossing probabilities: power, futility, wedge, unequal information", {
  skip_if_not_installed("gsDesign")
  g <- gsDesign::gsDesign(k = 4, test.type = 4, alpha = 0.025, beta = 0.1, sfu = gsDesign::sfLDOF, sfl = gsDesign::sfHSD, sflpar = -2)
  info <- g$timing
  th <- g$delta * sqrt(g$n.I[4] / g$n.I[4])            # drift in units where I_k = timing_k
  theta <- g$theta[2]
  inf_k <- g$n.I
  pr <- .gs_probs(inf_k, g$lower$bound, g$upper$bound, theta = theta)
  expect_lt(max(abs(pr$upper - g$upper$prob[, 2])), 1e-7)
  expect_lt(max(abs(pr$lower - g$lower$prob[, 2])), 1e-7)
  pr0 <- .gs_probs(inf_k, g$lower$bound, g$upper$bound, theta = 0)
  expect_lt(max(abs(pr0$upper - g$upper$prob[, 1])), 1e-7)
  # accuracy: refine the grid
  pr2 <- .gs_probs(inf_k, g$lower$bound, g$upper$bound, theta = theta, r = 40L)
  expect_lt(max(abs(pr$upper - pr2$upper)), 1e-7)       # grid error of r = 18 (J&T sec. 31.2: below 1e-6 at r = 16)
  # wedge: probabilities sum to one with the three exits and the last-stage mass
  K <- 3L; info <- c(1, 2, 3)
  w <- .gs_probs(info, rep(-2.5, K), rep(2.5, K), theta = 0.4, inner = list(lower = rep(-0.3, K), upper = rep(0.3, K)))
  expect_true(all(w$inner >= 0) && sum(w$upper + w$lower + w$inner) <= 1 + 1e-9)
  # no continuation region at all except stage 1 and a huge interval: the total is the sum of the three exits
  expect_equal(sum(.gs_probs(c(1, 2), c(-Inf, -Inf), c(Inf, Inf))$upper), 0, tolerance = 1e-12)
})

# ---- stage S6 (R8b): futility by beta spending (binding and non-binding), inner wedge, maximum information ----

test_that("futility by beta spending agrees with gsDesign (binding and non-binding)", {
  skip_if_not_installed("gsDesign")
  for (K in c(2L, 3L, 5L)) for (tt in c(3L, 4L)) for (pw in c(0.8, 0.9)) {
    fr <- seq_len(K) / K
    g <- gsDesign::gsDesign(k = K, test.type = tt, alpha = 0.025, beta = 1 - pw, sfu = gsDesign::sfLDOF, sfl = gsDesign::sfHSD,
                            sflpar = -2, timing = fr)
    th <- g$theta[2]
    cum_a <- .gs_spend(0, 0, 0.025, fr); cum_b <- .gs_spend(2, -2, 1 - pw, fr)
    mode <- if (tt == 3L) 0L else 1L
    im <- .gs_imax(fr, th, cum_a, cum_b, mode)
    bd <- .gs_bounds_beta(fr * im, th, cum_a, cum_b, mode)
    # binding designs of gsDesign over-spend the type I error by about 1e-6
    expect_equal(im, g$n.I[K], tolerance = if (tt == 3L) 5e-5 else 5e-6)
    expect_lt(max(abs(bd$upper - g$upper$bound)), if (tt == 3L) 1e-4 else 5e-6)
    expect_lt(max(abs(bd$lower - g$lower$bound)), if (tt == 3L) 1e-4 else 5e-6)
    expect_equal(bd$kend, K)
    # the boundaries spend exactly the planned errors (own recursion on a fine grid)
    p0 <- .gs_probs(fr * im, bd$lower, bd$upper, 0, r = 48L); p1 <- .gs_probs(fr * im, bd$lower, bd$upper, th, r = 48L)
    if (tt == 3L) expect_equal(sum(p0$upper), 0.025, tolerance = 1e-6)
    expect_equal(sum(p1$lower), 1 - pw, tolerance = 1e-6)
  }
})

test_that("futility by beta spending agrees with rpact", {
  skip_if_not_installed("rpact")
  for (K in c(2L, 4L)) for (bind in c(TRUE, FALSE)) {
    fr <- seq_len(K) / K
    d <- rpact::getDesignGroupSequential(kMax = K, alpha = 0.025, beta = 0.1, sided = 1, typeOfDesign = "asOF",
                                         typeBetaSpending = "bsHSD", gammaB = -2, bindingFutility = bind)
    th <- sqrt(rpact::getDesignCharacteristics(d)$shift)
    cum_a <- .gs_spend(0, 0, 0.025, fr); cum_b <- .gs_spend(2, -2, 0.1, fr)
    mode <- if (bind) 0L else 1L
    expect_equal(.gs_imax(fr, th, cum_a, cum_b, mode), 1, tolerance = 2e-6)
    bd <- .gs_bounds_beta(fr, th, cum_a, cum_b, mode)
    expect_lt(max(abs(bd$upper - d$criticalValues)), 2e-6)
    expect_lt(max(abs(bd$lower[-K] - d$futilityBounds)), 2e-6)
  }
})

test_that("maximum information with no early stopping to accept H0 agrees with gsDesign and rpact", {
  skip_if_not_installed("gsDesign")
  skip_if_not_installed("rpact")
  for (K in c(2L, 5L)) for (pw in c(0.8, 0.9)) {
    fr <- seq_len(K) / K
    g <- gsDesign::gsDesign(k = K, test.type = 1, alpha = 0.025, beta = 1 - pw, sfu = gsDesign::sfLDOF, timing = fr)
    cum_a <- .gs_spend(0, 0, 0.025, fr)
    im <- .gs_imax(fr, g$theta[2], cum_a, c(rep(0, K - 1), 1 - pw), 3L)
    expect_equal(im, g$n.I[K], tolerance = 1e-6)
    d <- rpact::getDesignGroupSequential(kMax = K, alpha = 0.025, beta = 1 - pw, sided = 1, typeOfDesign = "asOF")
    If1 <- ((stats::qnorm(0.975) + stats::qnorm(pw)) / g$theta[2])^2
    expect_equal(im, rpact::getDesignCharacteristics(d)$inflationFactor * If1, tolerance = 2e-6)
  }
})

test_that("inner wedge boundaries spend the planned errors (exact rectangle probabilities)", {
  skip_if_not_installed("mvtnorm")
  rect <- function(info, lim_a, lim_b, th, last) {
    k <- length(info); S <- outer(info, info, function(x, y) pmin(x, y) / sqrt(x * y)); mu <- th * sqrt(info)
    pc <- function(j, kind) if (kind == "cont") list(c(-lim_b[j], -lim_a[j]), c(lim_a[j], lim_b[j]))
                            else if (kind == "up") list(c(lim_b[j], Inf), c(-Inf, -lim_b[j])) else list(c(-lim_a[j], lim_a[j]))
    kinds <- c(rep("cont", k - 1), last); gr <- lapply(seq_len(k), function(j) pc(j, kinds[j]))
    idx <- expand.grid(lapply(gr, seq_along)); s <- 0
    for (i in seq_len(nrow(idx))) {
      lw <- vapply(seq_len(k), function(j) gr[[j]][[idx[i, j]]][1], 0); up <- vapply(seq_len(k), function(j) gr[[j]][[idx[i, j]]][2], 0)
      s <- s + mvtnorm::pmvnorm(lower = lw, upper = up, mean = mu, sigma = S, algorithm = mvtnorm::GenzBretz(abseps = 1e-10, releps = 0))[1]
    }
    s
  }
  for (K in c(2L, 3L)) for (fam in list(c(0, 0), c(2, -2))) {
    fr <- seq_len(K) / K; th <- 3
    cum_a <- .gs_spend(fam[1], fam[2], 0.05, fr); cum_b <- .gs_spend(fam[1], fam[2], 0.1, fr); cum_b[1] <- 0
    im <- .gs_imax(fr, th, cum_a, cum_b, 2L)
    bd <- .gs_bounds_beta(fr * im, th, cum_a, cum_b, 2L)
    expect_equal(bd$kend, K); expect_equal(bd$lower[1], 0); expect_equal(bd$lower[K], bd$upper[K])
    info <- fr * im
    e1 <- sum(vapply(seq_len(K), function(k) rect(info[1:k], bd$lower[1:k], bd$upper[1:k], 0, "up"), 0))
    e2 <- sum(vapply(seq_len(K), function(k) rect(info[1:k], bd$lower[1:k], bd$upper[1:k], th, "in"), 0))
    expect_equal(e1, 0.05, tolerance = 5e-5); expect_equal(e2, 0.1, tolerance = 5e-5)
    expect_gt(im, ((stats::qnorm(0.975) + stats::qnorm(0.9)) / th)^2)     # larger than the fixed-sample information
  }
})

test_that("S6 core functions refuse invalid input and end early when the information is too large", {
  fr <- (1:3) / 3; ca <- .gs_spend(0, 0, 0.025, fr); cb <- .gs_spend(2, -2, 0.1, fr)
  expect_error(.gs_bounds_beta(fr, -1, ca, cb, 0L), "refused")
  expect_error(.gs_bounds_beta(fr, 3, ca, cb, 3L), "refused")
  expect_error(.gs_bounds_beta(fr, 3, rev(ca), cb, 0L), "refused")
  expect_error(.gs_imax(c(0.2, 0.5, 0.9), 3, ca, cb, 0L), "refused")
  expect_error(.gs_imax(fr, 3, ca, cb, 4L), "refused")
  # an information far above the maximum: the futility and efficacy limits meet before the last planned analysis
  bd <- .gs_bounds_beta(fr * 30, 3, ca, cb, 0L)
  expect_lt(bd$kend, 3L)
  expect_equal(bd$lower[bd$kend], bd$upper[bd$kend])
  expect_true(all(is.na(bd$upper[-seq_len(bd$kend)])))
})
