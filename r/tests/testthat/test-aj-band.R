skip_on_cran()   # time on CRAN; the continuous integration runs every test file
# Simultaneous confidence bands of aj() and km() (Lin 1997; Dobler, Beyersmann & Pauly 2017)
sim_band <- function(n = 200, seed = 3, entry = FALSE) {
  set.seed(seed)
  t1 <- rexp(n); t2 <- rexp(n); cs <- runif(n, 0, 1.5)
  time <- pmin(t1, t2, cs); status <- ifelse(cs < pmin(t1, t2), 0L, ifelse(t1 < t2, 1L, 2L))
  d <- data.frame(time = time, status = status, g = gl(2, n / 2, labels = c("a", "b")))
  if (entry) { d$entry <- runif(n, 0, 0.05); d$time <- d$time + d$entry }
  d
}

test_that("aj(band =) returns a band around the estimate, wider than the pointwise interval", {
  d <- sim_band()
  for (ty in c("ep", "hw")) {
    f <- aj(Event(time, status) ~ 1, d, band = ty, B = 400, seed = 1, rng = "core")
    cv <- f@curves[[1]]
    expect_true(all(c("band.lower.1", "band.upper.1", "band.lower.2", "band.upper.2") %in% names(cv)))
    i <- !is.na(cv$band.lower.1)
    expect_true(sum(i) > 20)
    expect_true(all(cv$band.lower.1[i] <= cv$cif.1[i] + 1e-12 & cv$cif.1[i] <= cv$band.upper.1[i] + 1e-12))
    expect_true(all(cv$band.lower.1[i] >= 0 & cv$band.upper.1[i] <= 1))
    mid <- i & cv$cif.1 > 0.1
    expect_true(all((cv$band.upper.1 - cv$band.lower.1)[mid] >= (cv$upper.1 - cv$lower.1)[mid] - 1e-9))
    bd <- attr(f@curves, "band")
    expect_equal(bd$type, ty)
    expect_true(is.finite(bd$q[1, 1]) && bd$q[1, 1] > 0)
    if (ty == "ep") expect_true(bd$q[1, 1] > 1.96)
  }
})

test_that("the band is reproducible, depends on the seed and respects band_range", {
  d <- sim_band()
  a <- aj(Event(time, status) ~ 1, d, band = "hw", B = 300, seed = 5, rng = "core")
  b <- aj(Event(time, status) ~ 1, d, band = "hw", B = 300, seed = 5, rng = "core")
  c2 <- aj(Event(time, status) ~ 1, d, band = "hw", B = 300, seed = 6, rng = "core")
  expect_identical(a@curves[[1]]$band.lower.1, b@curves[[1]]$band.lower.1)
  expect_false(isTRUE(all.equal(a@curves[[1]]$band.lower.1, c2@curves[[1]]$band.lower.1)))
  r <- aj(Event(time, status) ~ 1, d, band = "hw", band_range = c(0.3, 0.8), B = 300, seed = 5, rng = "core")
  cv <- r@curves[[1]]; i <- !is.na(cv$band.lower.1)
  expect_true(all(cv$time[i] >= 0.3 & cv$time[i] <= 0.8))
  # the R generator: the session's stream is left as it was with seed = , and the result repeats
  r1 <- aj(Event(time, status) ~ 1, d, band = "ep", B = 200, seed = 9)
  r2 <- aj(Event(time, status) ~ 1, d, band = "ep", B = 200, seed = 9)
  expect_identical(r1@curves[[1]]$band.upper.2, r2@curves[[1]]$band.upper.2)
})

test_that("groups, delayed entry and print", {
  d <- sim_band()
  f <- aj(Event(time, status) ~ g, d, band = "ep", B = 200, seed = 1)
  expect_equal(dim(attr(f@curves, "band")$q), c(2L, 2L))
  expect_output(print(f), "Simultaneous 95% band, equal precision")
  de <- sim_band(entry = TRUE)
  fe <- aj(Event(time, status, entry = entry) ~ 1, de, band = "hw", B = 200, seed = 2, rng = "core")
  cv <- fe@curves[[1]]; i <- !is.na(cv$band.lower.1)
  expect_true(any(i))
  expect_true(all(cv$band.lower.1[i] <= cv$cif.1[i] + 1e-12 & cv$cif.1[i] <= cv$band.upper.1[i] + 1e-12))
  expect_equal(ncol(as.data.frame(f)), ncol(as.data.frame(aj(Event(time, status) ~ g, d))) + 4L)
})

test_that("km(band =) is one minus the band of the cumulative incidence (no competing event)", {
  d <- sim_band(); d$st1 <- as.integer(d$status == 1L)
  k <- km(Event(time, st1) ~ 1, d, band = "ep", B = 300, seed = 4, rng = "core")
  a <- aj(Event(time, st1) ~ 1, d, band = "ep", B = 300, seed = 4, rng = "core")
  ck <- k@curves[[1]]; ca <- a@curves[[1]]
  expect_equal(ck$band.lower, 1 - ca$band.upper.1, tolerance = 1e-12)
  expect_equal(ck$band.upper, 1 - ca$band.lower.1, tolerance = 1e-12)
  expect_output(print(k), "Simultaneous 95% band")
  expect_null(attr(km(Event(time, st1) ~ 1, d)@curves, "band"))
})

test_that("arguments are validated", {
  d <- sim_band()
  expect_error(aj(Event(time, status) ~ 1, d, band = "ep", B = 50), "B must be a whole number >= 100")
  expect_error(aj(Event(time, status) ~ 1, d, band = "ep", band_range = c(2, 1)), "band_range")
  expect_error(aj(Event(time, status) ~ 1, d, band = "xx"), "must be one of")
  expect_error(aj(Event(time, status) ~ 1, d, band = "ep", rng = "core", B = 100), "whole number as seed")
  expect_error(km(Event(time, st) ~ 1, transform(d, st = status == 1), band = "ep", B = 10), "B must be")
})

test_that("the band equals an independent implementation of the process (no ties)", {
  d <- sim_band(n = 120, seed = 8)
  B <- 600
  f <- aj(Event(time, status) ~ 1, d, band = "hw", B = B, seed = 3, rng = "core")
  cv <- f@curves[[1]]; n <- nrow(d); q <- attr(f@curves, "band")$q[1, 1]
  o <- order(d$time); tt <- d$time[o]; ss <- d$status[o]
  Y <- n - seq_len(n) + 1; dN1 <- ss == 1; dN2 <- ss == 2; dL <- (dN1 + dN2) / Y
  S <- cumprod(1 - dL); Sm <- c(1, S[-n]); F1 <- cumsum(Sm * dN1 / Y)
  ev <- which(ss >= 1)
  s2 <- vapply(ev, function(k) {
    idx <- seq_len(k)
    a1 <- Sm[idx] / Y[idx] - (F1[k] - F1[idx]) / (Y[idx] * (1 - dL[idx])); a2 <- -(F1[k] - F1[idx]) / (Y[idx] * (1 - dL[idx]))
    n * (sum(dN1[idx] * a1^2) + sum(dN2[idx] * a2^2)) / (1 - F1[k])^2 }, 0)
  Fe <- F1[ev]; rngset <- which(tt[ev] >= min(tt[ss == 1]) & tt[ev] <= max(tt[ss == 1]) & Fe > 0 & Fe < 1 & is.finite(s2))   # the last subject: (1 - dLambda) = 0 in the exact derivative, the core sets that term to 0
  hw <- 1 / ((1 - Fe) * (1 + s2))
  half <- q / (sqrt(n) * hw * (1 - Fe) * abs(log1p(-Fe)))
  lo <- 1 - (1 - Fe)^exp(-half); up <- 1 - (1 - Fe)^exp(half)
  m <- match(tt[ev], cv$time)
  expect_equal(cv$band.lower.1[m][rngset], lo[rngset], tolerance = 1e-10)
  expect_equal(cv$band.upper.1[m][rngset], up[rngset], tolerance = 1e-10)
})

test_that("cif_data() and cif_plot() carry and draw the simultaneous band of aj()", {
  d <- sim_band()
  fb <- aj(Event(time, status) ~ 1, d, band = "hw", B = 200, seed = 1, rng = "core")
  f0 <- aj(Event(time, status) ~ 1, d)
  cd <- cif_data(fb, cause = 1)
  expect_true(all(c("band_lower", "band_upper") %in% names(cd)))
  i <- is.finite(cd$band_lower)
  expect_true(sum(i) > 20)
  expect_true(all(cd$band_lower[i] <= cd$cif[i] + 1e-12 & cd$cif[i] <= cd$band_upper[i] + 1e-12))
  cv <- fb@curves[[1]]
  j <- which(is.finite(cv$band.lower.1))[5]
  expect_equal(cd$band_lower[cd$time == cv$time[j]], cv$band.lower.1[j])
  expect_false("band_lower" %in% names(cif_data(f0)))
  # a model without a band next to one with a band gets missing values
  cm <- cif_data(list(with = fb, without = f0), cause = 1)
  expect_true(all(is.na(cm$band_lower[cm$model == "without"])))
  expect_true(any(is.finite(cm$band_lower[cm$model == "with"])))
  pdf(NULL); on.exit(dev.off())
  expect_no_error(cif_plot(fb))
  expect_no_error(cif_plot(fb, band = FALSE, reference = TRUE))
  expect_no_error(cif_plot(list(with = fb, without = f0), layout = "overlay"))
  expect_error(cif_plot(fb, band = NA), "band must be TRUE or FALSE")
  skip_if_not_installed("ggplot2")
  expect_s3_class(cif_plot(fb, engine = "ggplot2"), "ggplot")
})

test_that("aj(test = 'ks') gives the Kolmogorov-Smirnov type test and the band of the difference of two groups (Lin 1997)", {
  d <- sim_band(240, seed = 5)
  f <- aj(Event(time, status) ~ g, d, test = "ks", B = 300, seed = 2, rng = "core")
  expect_identical(attr(f@tests, "method"), "ks")
  db <- attr(f@tests, "diff_band")
  expect_equal(db$groups, c("a", "b"))
  for (j in 1:2) {
    u <- db$curves[db$curves$cause == j, ]
    cv <- lapply(f@curves, function(z) z[[paste0("cif.", j)]])
    Fa <- stats::stepfun(f@curves[[1]]$time, c(0, cv[[1]]))(u$time); Fb <- stats::stepfun(f@curves[[2]]$time, c(0, cv[[2]]))(u$time)
    expect_equal(u$diff, Fa - Fb, tolerance = 1e-12)
    expect_equal(f@tests$statistic[j], max(abs(u$diff)), tolerance = 1e-12)
    expect_equal(u$upper - u$diff, rep(unname(db$q[j]), nrow(u)), tolerance = 1e-12)   # additive band, K = 1 (Lin 1997, sec. 4)
    expect_true(f@tests$p.value[j] > 0 && f@tests$p.value[j] <= 1)
  }
  # the p-value and the band are the two sides of one resampled distribution: the null value 0 lies outside the band exactly when p <= 0.05
  # (up to the quantile rule of the boundary value)
  f2 <- aj(Event(time, status) ~ g, d, test = "ks", B = 300, seed = 2, rng = "core")
  expect_identical(f@tests, f2@tests)
  expect_output(print(f), "Kolmogorov-Smirnov type test")
  # delayed entry
  de <- sim_band(240, seed = 5, entry = TRUE)
  fe <- aj(Event(time, status) ~ g, de, test = "ks", B = 150, seed = 2, rng = "core")
  expect_true(all(is.finite(fe@tests$p.value)))
  # a restricted range
  fr <- aj(Event(time, status) ~ g, d, test = "ks", band_range = c(0.2, 0.8), B = 150, seed = 2, rng = "core")
  u <- attr(fr@tests, "diff_band")$curves
  expect_true(all(u$time >= 0.2 & u$time <= 0.8))
  # the printed column says what the band is and how it is read
  shown <- capture.output(print(aj(Event(time, status) ~ g, d, test = "ks", B = 200, level = 0.9, seed = 1, rng = "core")))
  expect_true(any(grepl("90% band of the difference", shown, fixed = TRUE)))
  expect_true(any(grepl("Band: difference of the curves F(", shown, fixed = TRUE)))
  # refusals
  d3 <- d; d3$g <- gl(3, 80)
  expect_error(aj(Event(time, status) ~ g, d3, test = "ks"), "exactly two groups")
  expect_error(aj(Event(time, status) ~ g, d, test = "ks", B = 10), "B must be a whole number >= 100")
})
