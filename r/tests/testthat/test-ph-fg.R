# ph_test() of a Fine-Gray model: score test of proportional subdistribution hazards (Zhou, Fine & Laird 2013)

psh_data <- function(n = 150, seed = 11) {
  set.seed(seed)
  x1 <- rbinom(n, 1, 0.5); x2 <- round(rnorm(n), 2)
  t1 <- rexp(n, 0.3 * exp(0.6 * x1)); t2 <- rexp(n, 0.2 * exp(0.3 * x2)); cc <- runif(n, 0, 6)
  data.frame(time = round(pmin(t1, t2, cc), 2), status = ifelse(cc < pmin(t1, t2), 0L, ifelse(t1 < t2, 1L, 2L)), x1 = x1, x2 = x2)
}

test_that("ph_test(fg) agrees with crrSC::psh.test (1 df tests, tied data)", {
  d <- psh_data()
  pt <- ph_test(fg(Event(time, status) ~ x1 + x2, d), transform = "identity")
  # crrSC 1.1.2, psh.test(time, status, cbind(x1, x2), D = e_j, tf = function(x) x), printed to 4 decimals
  expect_equal(pt@table$chisq[1:2], c(1.1004, 1.7099), tolerance = 1e-4)
  expect_equal(pt@table$term, c("x1", "x2", "GLOBAL"))
  expect_equal(pt@table$df, c(1L, 1L, 2L))
  expect_equal(pt@table$p, pchisq(pt@table$chisq, pt@table$df, lower.tail = FALSE), tolerance = 1e-12)
})

test_that("ph_test(fg) is invariant to shifts and scales of covariates and of g(t)", {
  d <- psh_data(300, 3)
  d$time <- d$time + 0.01
  a <- ph_test(fg(Event(time, status) ~ x1 + x2, d), "log")
  d2 <- transform(d, x1 = 3 * x1 - 1, x2 = x2 / 2 + 5)
  b <- ph_test(fg(Event(time, status) ~ x1 + x2, d2), "log")
  expect_equal(a@table$chisq, b@table$chisq, tolerance = 1e-6)
  # log(c t) = log(t) + log(c): the efficient score does not change with a constant added to g
  d3 <- transform(d, time = 7 * time)
  c3 <- ph_test(fg(Event(time, status) ~ x1 + x2, d3), "log")
  expect_equal(a@table$chisq, c3@table$chisq, tolerance = 1e-6)
  # one covariate: the column test and the global test coincide
  e <- ph_test(fg(Event(time, status) ~ x1, d), "km")
  expect_equal(e@table$chisq[1], e@table$chisq[2], tolerance = 1e-10)
})

test_that("ph_test(fg) of another cause, transforms, residuals and output", {
  d <- psh_data(300, 5)
  fit <- fg(Event(time, status) ~ x1 + x2, d, cause = 2)
  for (tr in c("km", "rank", "identity")) {
    pt <- ph_test(fit, tr)
    expect_true(all(is.finite(pt@table$chisq)))
    r <- pt@tests[[1]]
    expect_equal(nrow(r$y), sum(d$status == 2))
    expect_equal(r$label, "cause 2 (subdistribution)")
    expect_true(all(diff(r$time) >= 0))
  }
  # km transform: one minus the weighted product-limit estimate before t, so in [0, 1) and non-decreasing
  g <- ph_test(fit, "km")@tests[[1]]$x
  expect_true(all(g >= 0 & g < 1) && all(diff(g) >= -1e-15))
  pt <- ph_test(fit)
  out <- capture.output(print(pt))
  expect_true(any(grepl("proportional subdistribution hazards (score test of Zhou, Fine and Laird", out, fixed = TRUE)))
  expect_true(any(grepl("Zhou et al. (2013)", out, fixed = TRUE)))
  expect_s3_class(as.data.frame(pt), "data.frame")
  expect_output(print(sx_references(pt)), "Zhou B, Fine J, Laird G")
  expect_output(print(sx_references("ph_test")), "Zhou B, Fine J, Laird G")
  pdf(NULL); on.exit(grDevices::dev.off(), add = TRUE)
  expect_silent(plot(pt, "x1"))
})

test_that("ph_test(fg) with modifiers: unit weights and own clusters give the test of the source", {
  d <- psh_data(300, 7)
  base <- ph_test(fg(Event(time, status) ~ x1 + x2, d))@table$chisq
  w1 <- ph_test(fg(Event(time, status) ~ x1 + x2, d, weights = rep(1, nrow(d))))@table$chisq
  d$id <- seq_len(nrow(d))
  c1 <- ph_test(fg(Event(time, status) ~ x1 + x2 + cluster(id), d))@table$chisq
  expect_equal(w1, base, tolerance = 1e-9)
  expect_equal(c1, base, tolerance = 1e-9)
})

test_that("ph_test(fg) with integer case weights equals the replicated data with one cluster per subject", {
  d <- psh_data(200, 9)
  d <- d[d$time > 0, ]
  d$w <- rep(1:3, length.out = nrow(d)); d$id <- seq_len(nrow(d))
  rep_d <- d[rep(seq_len(nrow(d)), d$w), ]
  # "rank" counts every subject once (as survival::cox.zph), so it is left out: replicated rows change the ranks
  for (tr in c("km", "identity", "log")) {
    a <- ph_test(fg(Event(time, status) ~ x1 + x2, d, weights = d$w), tr)@table$chisq
    b <- ph_test(fg(Event(time, status) ~ x1 + x2 + cluster(id), rep_d), tr)@table$chisq
    expect_equal(a, b, tolerance = 1e-8)
  }
})

test_that("ph_test(fg) and vcov(fg) do not change with a constant case weight (censoring model with entry)", {
  d <- psh_data(250, 13)
  d <- d[d$time > 0, ]
  set.seed(2); d$en <- ifelse(runif(nrow(d)) < 0.4, 0.4 * d$time, 0)
  f1 <- fg(Event(time, status, entry = en) ~ x1 + x2, d, censoring = ~ x1, weights = rep(1, nrow(d)))
  f2 <- fg(Event(time, status, entry = en) ~ x1 + x2, d, censoring = ~ x1, weights = rep(2, nrow(d)))
  expect_equal(vcov(f2), vcov(f1), tolerance = 1e-8)
  expect_equal(ph_test(f2)@table$chisq, ph_test(f1)@table$chisq, tolerance = 1e-8)
})

test_that("ph_test(fg) with delayed entry, weights, strata, offset, clusters and censoring groups equals the numerical derivative", {
  # the score of the extended model computed here from the weighted rows of the fit; its derivative in every case weight by
  # central differences with the censoring and entry weights re-estimated (ADR-025, item 7(d); full check in validation/ph_test_fg)
  set.seed(31); n <- 70
  x1 <- rbinom(n, 1, 0.5); x2 <- rnorm(n); t1 <- rexp(n, 0.4 * exp(0.5 * x1)); t2 <- rexp(n, 0.3)
  cc <- pmin(rexp(n, 0.2), 3); en <- ifelse(runif(n) < 0.5, runif(n, 0, 0.3), 0)
  d <- data.frame(time = pmin(t1, t2, cc), status = ifelse(cc < pmin(t1, t2), 0L, ifelse(t1 < t2, 1L, 2L)), x1 = x1, x2 = x2,
                  en = en, w = rep(1:2, length.out = n), st = rep(0:1, each = n / 2), g = rep(0:1, length.out = n),
                  id = rep(seq_len(n / 2), 2), off = 0.1 * sin(seq_len(n)))
  d <- d[d$time > d$en, ]
  fit <- fg(Event(time, status, entry = en) ~ x1 + x2 + strata(st) + offset(off) + cluster(id), d, weights = d$w,
            censoring_strata = ~ g)
  X <- fit@X; m <- nrow(X); p <- ncol(X); b <- fit@coefficients; eta <- drop(X %*% b) + fit@offset; s_of <- fit@strata
  rows_of <- function(w) SurvX:::.fg_expand_ext(fit@time, fit@status, fit@entry, 1L, w, fit@cens_group, "zhang")
  score <- function(R, info = FALSE) {
    U <- numeric(2 * p); I <- matrix(0, 2 * p, 2 * p)
    for (s in unique(s_of)) {
      Rs <- R[s_of[R$id] == s, ]
      for (t in sort(unique(Rs$stop[Rs$status == 1]))) {
        at <- Rs$start < t & Rs$stop >= t; wr <- Rs$w[at] * exp(eta[Rs$id[at]]); Xa <- X[Rs$id[at], , drop = FALSE]
        xb <- colSums(wr * Xa) / sum(wr)
        for (k in which(Rs$status == 1 & Rs$stop == t)) U <- U + Rs$w[k] * c(X[Rs$id[k], ] - xb, t * (X[Rs$id[k], ] - xb))
        if (info) {
          V <- crossprod(Xa * sqrt(wr)) / sum(wr) - tcrossprod(xb)
          I <- I + sum(Rs$w[Rs$status == 1 & Rs$stop == t]) * kronecker(matrix(c(1, t, t, t^2), 2), V)
        }
      }
    }
    list(U = U, I = I)
  }
  S <- score(rows_of(fit@weights), TRUE)
  h <- 1e-5
  D <- t(vapply(seq_len(m), function(k) {
    wp <- wm <- fit@weights; wp[k] <- wp[k] * (1 + h); wm[k] <- wm[k] * (1 - h)
    (score(rows_of(wp))$U - score(rows_of(wm))$U) / (2 * h)
  }, numeric(2 * p)))
  O <- crossprod(rowsum(D, fit@cluster))
  L <- cbind(-S$I[p + 1:p, 1:p] %*% solve(S$I[1:p, 1:p]), diag(p))
  A <- L %*% O %*% t(L); u <- S$U[p + 1:p]
  num <- unname(c(u^2 / diag(A), drop(u %*% solve(A, u))))
  expect_equal(ph_test(fit, "identity")@table$chisq, num, tolerance = 1e-6)
})

test_that("ph_test(fg) accepts every modifier of fg() and keeps its messages", {
  d <- psh_data(300, 7)
  d$w <- runif(nrow(d), 0.5, 1.5); d$g <- rep(1:2, length.out = nrow(d)); d$id <- rep(1:100, each = 3); d$en <- 0
  d$en[1:30] <- pmin(0.5 * d$time[1:30], 0.1)
  fits <- list(fg(Event(time, status) ~ x1 + x2, d, weights = d$w),
               fg(Event(time, status) ~ x1 + strata(g), d),
               fg(Event(time, status) ~ x1 + cluster(id), d),
               fg(Event(time, status) ~ x1 + offset(x2), d),
               fg(Event(time, status, entry = en) ~ x1 + x2, d),
               fg(Event(time, status, entry = en) ~ x1 + x2, d, entry_weights = "geskus"),
               fg(Event(time, status) ~ x1 + x2, d, censoring_strata = ~ g),
               fg(Event(time, status) ~ x1 + x2, d, censoring = ~ x1),
               fg(Event(time, status, entry = en) ~ x1 + x2, d, censoring = ~ x1, truncation = ~ x2))
  for (f in fits) for (tr in c("km", "rank")) {
    pt <- ph_test(f, tr)
    expect_true(all(is.finite(pt@table$chisq) & pt@table$chisq >= 0))
    expect_equal(nrow(pt@tests[[1]]$y), sum(d$status == 1))
  }
  d0 <- transform(d, time = time - min(time))
  expect_error(ph_test(fg(Event(time, status) ~ x1 + x2, d0), "log"), "positive event times")
  lm <- suppressWarnings(landmark(Event(time, status) ~ x1 + x2, d, landmarks = c(0.5, 1), horizon = 2, model = "fg"))
  expect_error(ph_test(lm), "landmark supermodel")
  expect_error(ph_test(fg(Event(time, status) ~ x1 + x2 + frailty(id), d)), "frailty")
})

test_that("without delayed entry every route uses the weights of fg() when times are tied", {
  d <- psh_data(300, 11)
  d$time <- pmax(ceiling(4 * d$time), 1) / 4; d$id <- rep(1:60, each = 5); d$zero <- 0; d$one <- 1
  fit <- fg(Event(time, status) ~ x1 + x2, d)
  # time_effects() screens at the estimate of fg() with the test of ph_test()
  te <- as.data.frame(time_effects(fit, seed = 1), what = "screening")
  expect_equal(te$chisq[1:2], ph_test(fit)@table$chisq[1:2], tolerance = 1e-8)
  # frailty: the fast route and the route over the weighted rows (taken with an offset or weights) are the same model
  a <- fg(Event(time, status) ~ x1 + x2 + frailty(id), d)
  b <- fg(Event(time, status) ~ x1 + x2 + frailty(id) + offset(zero), d)
  expect_equal(coef(b), coef(a), tolerance = 1e-6)
  expect_equal(as.numeric(logLik(b)), as.numeric(logLik(a)), tolerance = 1e-8)
  # the rows followed by a weighted Cox model give the estimate of fg(), whatever the kind of weights
  for (k in c("zhang", "geskus")) {
    r <- SurvX:::.fg_expand_ext(d$time, d$status, NULL, 1L, entry_weights = k)
    x <- as.matrix(d[c("x1", "x2")])[r$id, ]
    f <- survival::coxph(survival::Surv(r$start, r$stop, r$status) ~ x, weights = r$w, ties = "breslow")
    expect_equal(unname(coef(f)), unname(coef(fit)), tolerance = 1e-7)
  }
})

test_that("ph_test() with nearly the same covariates equals the test in the covariate and the difference", {
  set.seed(4)
  n <- 300
  d <- data.frame(x1 = rnorm(n), x3 = rnorm(n), z = rnorm(n), entry = runif(n, 0, 0.05), w = runif(n, 0.5, 2))
  d$t <- round(d$entry + rexp(n, exp(0.5 * d$x1 - 0.3 * d$z)), 6) + 0.01
  d$s <- sample(0:2, n, replace = TRUE, prob = c(0.3, 0.5, 0.2))
  for (eps in c(1e-4, 1e-6)) {
    d$x2 <- d$x1 + eps * d$z
    fits <- list(function(f) cox(f, data = d), function(f) fg(f, data = d), function(f) fg(f, data = d, weights = d$w))
    for (k in seq_along(fits)) for (late in c(FALSE, TRUE)) {
      out <- if (k == 1L) "Event(t, s == 1" else "Event(t, s"
      out <- paste0(out, if (late) ", entry = entry", ") ~ x3 + x1 + ")
      a <- as.data.frame(ph_test(fits[[k]](as.formula(paste0(out, "z")))))
      b <- as.data.frame(ph_test(fits[[k]](as.formula(paste0(out, "x2")))))
      expect_equal(b$chisq[c(1L, 2L, 4L)], a$chisq[c(1L, 2L, 4L)], tolerance = 1e-7)
    }
  }
})
