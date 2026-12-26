skip_on_cran()   # time on CRAN; the continuous integration runs every test file
# separable_effects(): person-interval rows, agreement with an independent implementation (glm() and plain R sums of
# Stensrud et al. 2020, eq. (10)-(12)), identities, bootstrap, messages, S3 generics (validation/separable/).

sep_data <- function(n = 400, seed = 1, obs = FALSE) {
  set.seed(seed)
  L1 <- rnorm(n); L2 <- rbinom(n, 1, 0.4)
  A <- rbinom(n, 1, if (obs) plogis(-0.2 + 0.8 * L1 + 0.6 * L2) else 0.5)
  tt <- st <- integer(n)
  for (i in seq_len(n)) for (k in 0:11) {
    if (runif(1) < plogis(-3.0 + 0.3 * L1[i])) { tt[i] <- k + 1L; st[i] <- 0L; break }                         # censored in interval k
    if (runif(1) < plogis(-2.4 + 0.8 * A[i] + 0.4 * L1[i] + 0.3 * L2[i])) { tt[i] <- k + 1L; st[i] <- 2L; break }
    if (runif(1) < plogis(-2.6 - 0.7 * A[i] + 0.5 * L2[i] + 0.3 * L1[i] + 0.06 * k)) { tt[i] <- k + 1L; st[i] <- 1L; break }
    tt[i] <- 12L
  }
  # censoring within the interval (not at its end point), so that the subject is censored in that interval
  cz <- st == 0L & tt < 12L
  tm <- as.double(tt); tm[cz] <- tm[cz] - 0.5
  data.frame(time = tm, status = st, A = A, L1 = L1, L2 = L2)
}

# independent implementation: person-interval rows written in R, hazards by glm(), estimators as plain sums
sep_indep <- function(d, breaks, ps = TRUE) {
  nk <- length(breaks) - 1L; n <- nrow(d)
  R <- do.call(rbind, lapply(seq_len(n), function(i) {
    t <- d$time[i]; s <- d$status[i]
    j <- if (t > breaks[nk + 1L]) nk else min(which(t <= breaks[-1L])) - 1L
    if (j < nk && s == 0L && t == breaks[j + 2L]) j <- j + 1L
    m <- if (j == nk) nk else j + 1L
    r <- data.frame(id = i, k = seq_len(m) - 1L, y = 0L, dd = 0L, cc = 0L)
    if (j < nk) { if (s == 0L) r$cc[m] <- 1L else if (s == 1L) r$y[m] <- 1L else r$dd[m] <- 1L }
    r
  }))
  R <- cbind(R, d[R$id, c("A", "L1", "L2")])
  fy <- glm(y ~ poly(k, 3, raw = TRUE) + A + L1 + L2, binomial, R[R$cc == 0 & R$dd == 0, ], control = list(epsilon = 1e-14, maxit = 100))
  fd <- glm(dd ~ poly(k, 3, raw = TRUE) + A + L1 + L2, binomial, R[R$cc == 0, ], control = list(epsilon = 1e-14, maxit = 100))
  fc <- glm(cc ~ poly(k, 3, raw = TRUE) + A + L1 + L2, binomial, R, control = list(epsilon = 1e-14, maxit = 100))
  G <- data.frame(id = rep(seq_len(n), each = nk), k = rep(0:(nk - 1L), n)); G <- cbind(G, d[G$id, c("L1", "L2")])
  hz <- function(f, a) { g <- G; g$A <- a; matrix(predict(f, g, type = "response"), n, nk, byrow = TRUE) }
  hy <- list(hz(fy, 0), hz(fy, 1)); hd <- list(hz(fd, 0), hz(fd, 1)); hc <- list(hz(fc, 0), hz(fc, 1))
  gf <- matrix(0, 4, nk); ipd <- ipy <- matrix(0, 4, nk)
  v <- if (ps) { p <- fitted(glm(A ~ L1 + L2, binomial, d, control = list(epsilon = 1e-14))); ifelse(d$A == 1, 1 / p, 1 / (1 - p)) } else rep(1, n)
  last <- tapply(seq_len(nrow(R)), R$id, max)
  for (ay in 0:1) for (ad in 0:1) {
    q <- 2 * ay + ad + 1
    Hy <- hy[[ay + 1]]; Hd <- hd[[ad + 1]]
    F <- t(apply(Hy * t(apply(1 - Hd, 1, cumprod)) * cbind(1, t(apply(1 - Hy, 1, cumprod)))[, 1:nk, drop = FALSE], 1, cumsum))
    gf[q, ] <- colMeans(F)
    for (meth in 2:3) {
      arm <- if (meth == 2) ay else ad
      num <- numeric(nk)
      ids <- which(d$A == arm)
      for (i in ids) {
        r <- R[last[i], ]
        if (r$y != 1L) next
        s <- r$k + 1L; a <- d$A[i]
        W <- 1 / prod(1 - hc[[a + 1]][i, 1:s])
        W <- W * if (meth == 2) prod(1 - Hd[i, 1:s]) / prod(1 - hd[[a + 1]][i, 1:s])
                 else Hy[i, s] * prod(1 - Hy[i, seq_len(s - 1L)]) / (hy[[a + 1]][i, s] * prod(1 - hy[[a + 1]][i, seq_len(s - 1L)]))
        num[s:nk] <- num[s:nk] + v[i] * W
      }
      val <- num / sum(v[ids])
      if (meth == 2) ipd[q, ] <- val else ipy[q, ] <- val
    }
  }
  list(gformula = gf, ipw_d = ipd, ipw_y = ipy, rows = R)
}

test_that("separable_effects() equals the independent implementation (three estimators, with and without treatment model)", {
  skip_on_cran()
  d <- sep_data(400, seed = 2, obs = TRUE)
  br <- 0:12
  ref <- sep_indep(d, br, ps = TRUE)
  fit <- separable_effects(Event(time, status) ~ L1 + L2, d, "A", breaks = br, method = "all", B = 0,
                           time_terms = ~ poly(k, 3, raw = TRUE))
  for (m in c("gformula", "ipw_d", "ipw_y")) {
    e <- fit@estimates[fit@estimates$method == m, ]
    got <- t(sapply(0:3, function(q) e$risk[e$a_y == q %/% 2 & e$a_d == q %% 2]))
    expect_close(got, ref[[m]], 1e-8)
  }
  # randomized = TRUE: the estimators of the sources (no treatment model)
  ref0 <- sep_indep(d, br, ps = FALSE)
  f0 <- separable_effects(Event(time, status) ~ L1 + L2, d, "A", breaks = br, method = "all", B = 0, randomized = TRUE,
                          time_terms = ~ poly(k, 3, raw = TRUE))
  for (m in c("ipw_d", "ipw_y")) {
    e <- f0@estimates[f0@estimates$method == m, ]
    expect_close(t(sapply(0:3, function(q) e$risk[e$a_y == q %/% 2 & e$a_d == q %% 2])), ref0[[m]], 1e-8)
  }
  # the orthogonal polynomial (default) spans the same space: same estimates
  f1 <- separable_effects(Event(time, status) ~ L1 + L2, d, "A", breaks = br, method = "all", B = 0)
  expect_close(f1@estimates$risk, fit@estimates$risk, 1e-8)
})

test_that("person-interval rows: events at end points, censoring inside and at end points, follow-up beyond the grid", {
  d <- data.frame(time = c(1, 1.5, 2, 2, 3.2, 0, 2.5), status = c(1L, 0L, 0L, 2L, 1L, 2L, 0L))
  ex <- SurvX:::.sep_expand(d$time, d$status, 1L, c(0, 1, 2, 3))
  r <- data.frame(sub = ex$sub, k = ex$k, y = ex$y, d = ex$d, c = ex$c)
  # 1: event at 1 -> interval 0; 2: censored inside interval 1; 3: censored at the end of interval 1 -> censored in interval 2;
  # 4: competing event at 2 -> interval 1; 5: beyond the grid -> three rows, no event; 6: time 0 -> interval 0; 7: censored in interval 2
  expect_equal(r$sub, c(0, 1, 1, 2, 2, 2, 3, 3, 4, 4, 4, 5, 6, 6, 6))
  expect_equal(r$k, c(0, 0, 1, 0, 1, 2, 0, 1, 0, 1, 2, 0, 0, 1, 2))
  expect_equal(r$y, c(1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0))
  expect_equal(r$d, c(0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0))
  expect_equal(r$c, c(0, 0, 1, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 1))
  # censored at the last end point: followed through the grid, no censoring row
  ex2 <- SurvX:::.sep_expand(3, 0L, 1L, c(0, 1, 2, 3))
  expect_equal(ex2$c, c(0L, 0L, 0L))
  # same rows as the independent layout on simulated data
  s <- sep_data(150, seed = 4)
  e <- SurvX:::.sep_expand(s$time, s$status, 1L, 0:12)
  R <- sep_indep(s, 0:12)$rows
  expect_equal(e$sub + 1L, R$id); expect_equal(e$k, R$k); expect_equal(e$y, R$y); expect_equal(e$d, R$dd); expect_equal(e$c, R$cc)
})

test_that("identities: total = direct + indirect; weights = repeated subjects; intercept-only treatment model = randomised", {
  d <- sep_data(300, seed = 7, obs = TRUE)
  f <- separable_effects(Event(time, status) ~ L1 + L2, d, "A", breaks = 0:12, method = "all", B = 0, times = c(6, 12))
  for (m in c("gformula", "ipw_d", "ipw_y")) {
    ef <- f@effects[f@effects$method == m, ]
    g <- function(e) ef$difference[ef$effect == e]
    expect_close(g("total"), g("direct (a_D = 1)") + g("indirect (a_Y = 0)"), 1e-14)
    expect_close(g("total"), g("direct (a_D = 0)") + g("indirect (a_Y = 1)"), 1e-14)
  }
  w <- rep(c(1, 2, 0), length.out = nrow(d))
  fw <- separable_effects(Event(time, status) ~ L1 + L2, d, "A", breaks = 0:12, method = "all", B = 0, weights = w)
  dr <- d[rep(seq_len(nrow(d)), w), ]
  fr <- separable_effects(Event(time, status) ~ L1 + L2, dr, "A", breaks = 0:12, method = "all", B = 0)
  expect_close(fw@estimates$risk, fr@estimates$risk, 1e-9)
  f1 <- separable_effects(Event(time, status) ~ L1 + L2, d, "A", breaks = 0:12, method = "all", B = 0, ps_formula = A ~ 1)
  f2 <- separable_effects(Event(time, status) ~ L1 + L2, d, "A", breaks = 0:12, method = "all", B = 0, randomized = TRUE)
  expect_close(f1@estimates$risk, f2@estimates$risk, 1e-12)
  # a factor treatment with reordered levels: a = 0 is the first level
  d$Af <- factor(ifelse(d$A == 1, "drug", "placebo"), levels = c("placebo", "drug"))
  ff <- separable_effects(Event(time, status) ~ L1 + L2, d, "Af", breaks = 0:12, method = "all", B = 0)
  expect_close(ff@estimates$risk, f@estimates$risk, 1e-12)
  expect_identical(ff@levels, c("placebo", "drug"))
  # a treatment effect that changes with time (as the example of the source)
  ft <- separable_effects(Event(time, status) ~ L1 + L2 + A:k, d, "A", breaks = 0:12, B = 0)
  expect_true(all(c("A:k") %in% names(ft@coefficients$y)))
})

test_that("a treatment given as text or factor, decimal grids, '.', and functions without a meaning here", {
  d <- sep_data(300, seed = 3); f <- Event(time, status) ~ L1 + A:k; at <- function(x) x@estimates$risk
  a <- separable_effects(f, d, "A", breaks = 0:12, method = "all", B = 0)
  d$A <- ifelse(d$A == 1, "new", "Control")
  expect_equal(at(separable_effects(f, d, "A", breaks = 0:12, method = "all", B = 0)), at(a), tolerance = 1e-12)
  d$A <- factor(d$A, levels = c("Control", "new"))
  expect_equal(at(separable_effects(f, d, "A", breaks = 0:12, method = "all", B = 0)), at(a), tolerance = 1e-12)
  # recorded times and end points are the results of different operations: 0.3 and the fourth of seq(0, 1.2, 0.1) differ in the last digit
  e <- d; e$time <- e$time / 10
  x <- separable_effects(f, e, "A", breaks = seq(0, 1.2, 0.1), times = c(0.3, 0.7), method = "all", B = 0)
  expect_equal(at(x), at(a), tolerance = 1e-12); expect_length(x@times, 2L)
  one <- d[c("time", "status", "A", "L1")]
  expect_equal(at(separable_effects(Event(time, status) ~ ., one, "A", breaks = 0:12, B = 0)), at(separable_effects(Event(time, status) ~ L1, d, "A", breaks = 0:12, B = 0)), tolerance = 1e-12)
  g <- function(f, ...) separable_effects(f, d, "A", breaks = 0:12, B = 0, ...)
  for (s in c("strata(L2)", "cluster(L2)", "frailty(L2)", "tt(L1)")) expect_error(g(stats::as.formula(paste("Event(time, status) ~ L1 +", s))), "is not supported in formula of separable_effects")
  expect_error(g(Event(time, status) ~ L1, censoring = ~ offset(L1), method = "ipw_d"), "offset\\(\\) is not supported"); expect_error(g(Event(time, status) ~ L1, time_terms = ~ offset(k)), "offset")
  expect_error(g(Event(time, status) ~ L1, ps_formula = A ~ k, method = "ipw_d"), "interval index"); expect_error(g(Event(time, status) ~ L1, weights = rep(0, 300)), "above 0")
  expect_error(separable_effects(Event(time, status) ~ L1, d, "A", breaks = c(0, 6, 12), B = 0), "at least 4 such intervals")
  expect_length(at(separable_effects(Event(time, status) ~ L1, d, "A", breaks = c(0, 12), time_terms = ~ 1, B = 0)), 4L)
})

test_that("an arm without an event of one kind", {
  d <- sep_data(300, seed = 3); f <- Event(time, status) ~ L1; g <- function(d, m) separable_effects(f, d, "A", breaks = 0:12, method = m, B = 0)
  n <- d; n$status[n$A == 1 & n$status == 2L] <- 0L
  expect_warning(x <- g(n, "gformula"), "no subject with A = 1 has the competing event"); expect_true(all(is.finite(x@estimates$risk)))
  y <- d; y$status[y$A == 1 & y$status == 1L] <- 0L
  expect_warning(g(y, "ipw_d"), "has the event of interest"); expect_error(g(y, "ipw_y"), "weights the events of the arm a_D"); expect_error(g(y, "all"), "a_D")
})

test_that("the figure: bands, one method, refused methods", {
  skip_if_not_installed("ggplot2")
  x <- separable_effects(Event(time, status) ~ L1, sep_data(300, seed = 3), "A", breaks = 0:12, method = "all", B = 20, seed = 1); grDevices::pdf(NULL); on.exit(grDevices::dev.off())
  expect_silent(plot(x)); expect_silent(plot(x, method = "ipw_d", interval = FALSE)); expect_error(plot(x, method = "ipw"), "must be one or several of the methods")
  expect_length(ggplot2::autoplot(x)$layers, 2L); expect_length(ggplot2::autoplot(x, interval = FALSE)$layers, 1L); expect_error(ggplot2::autoplot(x, method = "ipw"), "must be one or several")
})

test_that("bootstrap: reproducible, core generator leaves R's alone, intervals contain the estimate", {
  d <- sep_data(250, seed = 9)
  a <- separable_effects(Event(time, status) ~ L1, d, "A", breaks = 0:12, B = 30, seed = 5)
  b <- separable_effects(Event(time, status) ~ L1, d, "A", breaks = 0:12, B = 30, seed = 5)
  expect_identical(a@estimates, b@estimates)
  set.seed(1); r1 <- runif(1); set.seed(1)
  cc <- separable_effects(Event(time, status) ~ L1, d, "A", breaks = 0:12, B = 30, seed = 5, rng = "core")
  expect_identical(runif(1), r1)
  expect_equal(a@ok, 30L)
  e <- a@estimates
  expect_true(all(e$lower <= e$risk + 1e-12 & e$risk <= e$upper + 1e-12))
  expect_true(all(is.finite(a@effects$lower)))
})

test_that("messages: grid, treatment, competing event, entry, times, extrapolation, positivity", {
  d <- sep_data(200, seed = 3)
  f <- Event(time, status) ~ L1
  expect_error(separable_effects(f, d, "A"), "breaks: give the end points")
  expect_error(separable_effects(f, d, "A", breaks = 1:12), "start at 0")
  expect_error(separable_effects(f, d, "A", breaks = c(0, 2, 1)), "strictly increasing")
  d3 <- d; d3$A3 <- rep(1:3, length.out = nrow(d))
  expect_error(separable_effects(f, d3, "A3", breaks = 0:12), "exactly two values")
  d1 <- d; d1$status[d1$status == 2L] <- 0L
  expect_error(separable_effects(f, d1, "A", breaks = 0:12), "no competing event")
  expect_error(separable_effects(f, d, "A", breaks = 0:12, times = 5.5), "end points of the intervals")
  d$e <- 0.1
  expect_error(separable_effects(Event(time, status, entry = e) ~ L1, d, "A", breaks = 0:12), "delayed entry")
  expect_warning(separable_effects(f, d, "A", breaks = 0:15, B = 0), "no subject is followed in 2 interval")
  expect_error(separable_effects(f, d, "A", breaks = 0:12, randomized = TRUE, ps_formula = A ~ L1), "needs none")
  expect_error(separable_effects(f, d, "A", breaks = 0:12, time_terms = ~ poly(L1, 2)), "interval index k only")
  expect_error(separable_effects(f, d, "A", breaks = 0:12, B = 5), "at least 20")
  dz <- d; dz$L3 <- dz$L1 * 2
  expect_error(separable_effects(Event(time, status) ~ L1 + L3, dz, "A", breaks = 0:12, B = 0), "L3|L1")
  # near-deterministic treatment: positivity warning
  dp <- sep_data(400, seed = 11); dp$A <- as.integer(dp$L1 > 0); dp$A[1:6] <- 1L - dp$A[1:6]
  expect_warning(separable_effects(f, dp, "A", breaks = 0:12, method = "ipw_d", B = 0), "near 0 or 1")
})

test_that("SurvXSeparable answers print, summary, plot, as.data.frame, sx_references; the regression generics stop", {
  d <- sep_data(250, seed = 6)
  x <- separable_effects(Event(time, status) ~ L1 + L2, d, "A", breaks = 0:12, method = "all", B = 0)
  expect_output(print(x), "Separable effects of A on cause 1")
  expect_output(summary(x), "Fitted models")
  expect_no_error(with_null_device(plot(x)))
  if (requireNamespace("ggplot2", quietly = TRUE)) expect_s3_class(ggplot2::autoplot(x), "ggplot")
  expect_identical(nrow(as.data.frame(x, what = "curve")), 3L * 4L * 12L)
  expect_true(all(as.data.frame(x)$time %in% x@times))
  expect_true(all(c("effect", "contrast", "difference") %in% names(as.data.frame(x, what = "effect"))))
  expect_true(all(c("stensrud2020", "stensrud2021", "robins2000") %in% SurvX:::.method_keys(x)))
  for (g in list(stats::coef, stats::vcov, stats::confint, stats::logLik, stats::nobs, stats::residuals, stats::formula,
                 stats::model.matrix, stats::predict))
    expect_error(g(x), "separable_effects\\(\\)")
  rf <- tempfile(fileext = ".html")
  expect_message(report(x, file = rf), "report written")
  h <- paste(readLines(rf, warn = FALSE), collapse = "\n"); unlink(rf)
  expect_match(h, "Separable direct and indirect effects", fixed = TRUE)
  expect_match(h, "data:image/png;base64", fixed = TRUE)
  expect_match(h, "Stensrud", fixed = TRUE)
  expect_match(h, "indirect (a_Y = 1)", fixed = TRUE)
  # functions for fitted models refuse the result with a clear message
  expect_error(adjusted_risk(x, d, "A"), "takes a model fitted by")
  expect_error(cif_data(x), "is not one of them")
  expect_error(compare_models(x), "takes a formula")
  expect_error(model_scan(x), "takes a formula")
  expect_error(cox(x), "takes a formula")
  expect_error(assess(x), "result of separable_effects", fixed = TRUE)
})

# ---- time-varying covariates (stage 2b; Stensrud et al. 2021, sec. 7.1)
sep_long <- function(n = 300, seed = 1, nk = 8L) {
  set.seed(seed)
  L <- rnorm(n); Z <- 0.5 * L + rnorm(n); A <- rbinom(n, 1, 0.5)
  rows <- vector("list", nk); alive <- rep(TRUE, n)
  for (k in 0:(nk - 1)) {
    cc <- alive & runif(n) < plogis(-2.8 + 0.3 * Z)
    dd <- alive & !cc & runif(n) < plogis(-2.2 + 0.8 * A + 0.4 * Z + 0.2 * L)
    yy <- alive & !cc & !dd & runif(n) < plogis(-2.4 - 0.7 * A + 0.5 * Z + 0.2 * L + 0.06 * k)
    i <- which(alive)
    rows[[k + 1L]] <- data.frame(id = i, start = k, stop = ifelse(cc[i], k + 0.5, k + 1), status = ifelse(dd[i], 2L, ifelse(yy[i], 1L, 0L)),
                                 A = A[i], L = L[i], Z = Z[i])
    alive <- alive & !cc & !dd & !yy
    Z <- 0.6 * Z + 0.8 * A + rnorm(n, 0, 0.5)
  }
  d <- do.call(rbind, rows); d[order(d$id, d$start), ]
}

# independent: one person-interval row per data row (the rows are the intervals here), glm() hazards, plain weight sums
sep_indep_tv <- function(d, nk, tfun = NULL) {
  R <- d; R$k <- R$start
  R$y <- as.integer(R$status == 1L); R$dd <- as.integer(R$status == 2L); R$cc <- as.integer(R$status == 0L & R$stop != R$start + 1)
  ctl <- list(epsilon = 1e-14, maxit = 100)
  fy <- glm(y ~ poly(k, 3, raw = TRUE) + A + L + Z, binomial, R[R$cc == 0 & R$dd == 0, ], control = ctl)
  fd <- glm(dd ~ poly(k, 3, raw = TRUE) + A + L + Z, binomial, R[R$cc == 0, ], control = ctl)
  fc <- glm(cc ~ poly(k, 3, raw = TRUE) + A + L + Z, binomial, R, control = ctl)
  p <- function(f, a) { g <- R; g$A <- a; predict(f, g, type = "response") }
  hy <- list(p(fy, 0), p(fy, 1)); hd <- list(p(fd, 0), p(fd, 1)); hc <- predict(fc, R, type = "response")
  ids <- unique(R$id); out <- list(ipw_d = matrix(0, 4, nk), ipw_y = matrix(0, 4, nk))
  for (ay in 0:1) for (ad in 0:1) for (m in c("ipw_d", "ipw_y")) {
    arm <- if (m == "ipw_d") ay else ad
    num <- numeric(nk); sub <- ids[vapply(ids, function(i) R$A[R$id == i][1] == arm, logical(1))]
    for (i in sub) {
      r <- which(R$id == i); lr <- r[length(r)]
      if (R$y[lr] != 1L) next
      s <- length(r); a <- R$A[lr]
      W <- 1 / prod(1 - hc[r])
      # sensitivity (Stensrud et al. 2021, sec. 7.3): hazard under (a_Y, a_D), a_Y != a_D, = hazard of arm a_Y + (-1)^a_D t
      hya <- hy[[ay + 1]][r] + if (!is.null(tfun) && ay != ad) (-1)^ad * tfun(R$k[r], ay, R[r, ]) else 0
      W <- W * if (m == "ipw_d") prod((1 - hd[[ad + 1]][r]) / (1 - hd[[a + 1]][r]))
               else hya[s] / hy[[a + 1]][lr] * prod((1 - hya[-s]) / (1 - hy[[a + 1]][r[-s]]))
      num[s:nk] <- num[s:nk] + W
    }
    out[[m]][2 * ay + ad + 1, ] <- num / length(sub)
  }
  out
}

test_that("time-varying covariates: the two weighted estimators equal the independent implementation", {
  skip_on_cran()
  d <- sep_long(300, seed = 2)
  f <- separable_effects(Event(stop, status, entry = start) ~ L + Z, d, "A", breaks = 0:8, id = "id", method = "all",
                         randomized = TRUE, B = 0, time_terms = ~ poly(k, 3, raw = TRUE))
  expect_identical(unique(f@estimates$method), c("ipw_d", "ipw_y"))
  expect_identical(f@diagnostics$time_varying, "Z")
  ref <- sep_indep_tv(d, 8L)
  for (m in c("ipw_d", "ipw_y")) {
    e <- f@estimates[f@estimates$method == m, ]
    expect_close(t(sapply(0:3, function(q) e$risk[e$a_y == q %/% 2 & e$a_d == q %% 2])), ref[[m]], 1e-8)
  }
  expect_output(print(f), "Time-varying covariates (Z)", fixed = TRUE)
})

test_that("time-varying covariates: rows split without a change of covariates give the one-row results; messages", {
  d <- sep_data(200, seed = 8)
  one <- separable_effects(Event(time, status) ~ L1 + L2, d, "A", breaks = 0:12, method = "all", B = 0)
  # split every subject at an arbitrary time inside follow-up (also not at a break)
  cut <- pmin(d$time / 2, 3.3)
  dl <- rbind(data.frame(id = seq_len(nrow(d)), start = 0, stop = cut, status = 0L, A = d$A, L1 = d$L1, L2 = d$L2),
              data.frame(id = seq_len(nrow(d)), start = cut, stop = d$time, status = d$status, A = d$A, L1 = d$L1, L2 = d$L2))
  dl <- dl[order(dl$id, dl$start), ]
  two <- separable_effects(Event(stop, status, entry = start) ~ L1 + L2, dl, "A", breaks = 0:12, method = "all", B = 0, id = "id")
  expect_close(two@estimates$risk, one@estimates$risk, 1e-12)
  dt <- sep_long(150, seed = 3)
  f <- Event(stop, status, entry = start) ~ L + Z
  expect_error(separable_effects(f, dt, "A", breaks = 0:8, id = "id", B = 0), "g-formula needs models of the covariate")
  expect_error(separable_effects(f, dt, "A", breaks = 0:8, B = 0), "delayed entry")
  expect_error(separable_effects(Event(stop, status) ~ L + Z, dt, "A", breaks = 0:8, id = "id", method = "ipw_y", B = 0), "entry = start")
  bad <- dt; bad$status[match(unique(bad$id), bad$id)[1]] <- 1L
  if (sum(bad$id == bad$id[1]) > 1L) expect_error(separable_effects(f, bad, "A", breaks = 0:8, id = "id", method = "ipw_y", B = 0), "status must be 0 on every row")
  gap <- dt; j <- which(duplicated(gap$id))[1]; gap$start[j] <- gap$start[j] + 0.25
  expect_error(separable_effects(f, gap, "A", breaks = 0:8, id = "id", method = "ipw_y", B = 0), "contiguous")
  tr <- dt; tr$A[j] <- 1L - tr$A[j]
  expect_error(separable_effects(f, tr, "A", breaks = 0:8, id = "id", method = "ipw_y", B = 0), "same on every row")
  expect_error(separable_effects(f, dt, "A", breaks = 0:8, id = "id", method = "ipw_y", B = 0, weights = seq_len(nrow(dt))), "same on every row")
  expect_error(separable_effects(f, dt, "A", breaks = 0:8, id = "nope", method = "ipw_y", B = 0), "id: the name")
  # bootstrap resamples subjects (all their rows)
  b <- separable_effects(f, dt, "A", breaks = 0:8, id = "id", method = "ipw_y", B = 20, seed = 1)
  expect_true(all(is.finite(b@estimates$lower)))
})

# ---- sensitivity analysis (Stensrud et al. 2021, sec. 7.3, eq. (26), corrected form; ADR-024)
test_that("sensitivity: ipw_y with a bias function equals the independent implementation; t = 0 changes nothing", {
  skip_on_cran()
  d <- sep_long(300, seed = 2)
  f <- Event(stop, status, entry = start) ~ L + Z
  tfun <- function(k, a_y, data) 0.002 * plogis(data$Z) - 0.0002 * k + 0.0005 * a_y
  s <- separable_effects(f, d, "A", breaks = 0:8, id = "id", method = "all", randomized = TRUE, B = 0,
                         time_terms = ~ poly(k, 3, raw = TRUE), sensitivity = tfun)
  ref <- sep_indep_tv(d, 8L, tfun)
  e <- s@estimates[s@estimates$method == "ipw_y", ]
  expect_close(t(sapply(0:3, function(q) e$risk[e$a_y == q %/% 2 & e$a_d == q %% 2])), ref$ipw_y, 1e-8)
  # ipw_d and the observed combinations of ipw_y are not changed
  n0 <- separable_effects(f, d, "A", breaks = 0:8, id = "id", method = "all", randomized = TRUE, B = 0,
                          time_terms = ~ poly(k, 3, raw = TRUE))
  expect_identical(s@estimates$risk[s@estimates$method == "ipw_d"], n0@estimates$risk[n0@estimates$method == "ipw_d"])
  same <- s@estimates$method == "ipw_y" & s@estimates$a_y == s@estimates$a_d
  expect_identical(s@estimates$risk[same], n0@estimates$risk[same])
  expect_true(all(s@estimates$risk[s@estimates$method == "ipw_y" & !same] != n0@estimates$risk[s@estimates$method == "ipw_y" & !same]))
  # t = 0 gives the estimator of eq. (22); a constant equals the function returning it
  z <- separable_effects(f, d, "A", breaks = 0:8, id = "id", method = "ipw_y", randomized = TRUE, B = 0, sensitivity = 0)
  z0 <- separable_effects(f, d, "A", breaks = 0:8, id = "id", method = "ipw_y", randomized = TRUE, B = 0)
  expect_identical(z@estimates$risk, z0@estimates$risk)
  c1 <- separable_effects(f, d, "A", breaks = 0:8, id = "id", method = "ipw_y", randomized = TRUE, B = 0, sensitivity = 0.002)
  c2 <- separable_effects(f, d, "A", breaks = 0:8, id = "id", method = "ipw_y", randomized = TRUE, B = 0,
                          sensitivity = function(k, a_y, data) rep(0.002, length(k)))
  expect_identical(c1@estimates$risk, c2@estimates$risk)
  # sign of t: a positive t raises the hazard under (1, 0) and lowers it under (0, 1)
  r10 <- function(x, ay, ad) x@estimates$risk[x@estimates$a_y == ay & x@estimates$a_d == ad & x@estimates$time == 8]
  expect_gt(r10(c1, 1, 0), r10(z0, 1, 0)); expect_lt(r10(c1, 0, 1), r10(z0, 0, 1))
  expect_output(print(c1), "Sensitivity analysis (Stensrud et al. 2021, sec. 7.3; ipw_y only): bias function t of dismissible condition (14) = 0.002", fixed = TRUE)
  expect_identical(c1@diagnostics$sensitivity, 0.002)
  # baseline covariates, treatment model and bootstrap
  db <- sep_data(300, seed = 5)
  b <- separable_effects(Event(time, status) ~ L1 + L2, db, "A", breaks = 0:12, method = "ipw_y", B = 20, seed = 1, sensitivity = -0.005)
  expect_true(all(is.finite(b@estimates$lower)))
})

test_that("sensitivity: messages", {
  d <- sep_data(200, seed = 8)
  f <- Event(time, status) ~ L1 + L2
  expect_error(separable_effects(f, d, "A", breaks = 0:12, B = 0, sensitivity = 0.01), "use method = \"ipw_y\" or \"all\"", fixed = TRUE)
  expect_error(separable_effects(f, d, "A", breaks = 0:12, method = "ipw_d", B = 0, sensitivity = 0.01), "sec. 7.3, eq. (26)", fixed = TRUE)
  expect_error(separable_effects(f, d, "A", breaks = 0:12, method = "ipw_y", B = 0, sensitivity = c(0.01, 0.02)), "one finite number")
  expect_error(separable_effects(f, d, "A", breaks = 0:12, method = "ipw_y", B = 0, sensitivity = NA_real_), "one finite number")
  expect_error(separable_effects(f, d, "A", breaks = 0:12, method = "ipw_y", B = 0, sensitivity = "a"), "one finite number")
  expect_error(separable_effects(f, d, "A", breaks = 0:12, method = "ipw_y", B = 0, sensitivity = function(k, a_y, data) 0.01),
               "must return 2400 finite numbers")
  expect_error(separable_effects(f, d, "A", breaks = 0:12, method = "ipw_y", B = 0, sensitivity = function(k, a_y, data) rep(NA_real_, length(k))),
               "missing or infinite")
  expect_error(separable_effects(f, d, "A", breaks = 0:12, method = "ipw_y", B = 0, sensitivity = 0.9), "falls outside [0, 1]", fixed = TRUE)
})
