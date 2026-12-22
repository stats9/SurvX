# representative_tree(): the distances between trees (Banerjee et al. 2012, sec. 3; Laabs et al. 2024, sec. 3) written out in R
# from the tables of the trees and compared with the core; the choice, the report, the messages and the figure.

.rt_data <- function(n = 60) {
  set.seed(21)
  d <- data.frame(x1 = rnorm(n), x2 = runif(n), g = factor(sample(c("a", "b", "c"), n, TRUE)), z = rnorm(n))
  t1 <- rexp(n, exp(d$x1 + (d$g == "b"))); t2 <- rexp(n, exp(d$x2)); cc <- runif(n, 0, 3)
  d$time <- pmin(t1, cc); d$status <- as.integer(t1 <= cc)
  d$tcr <- pmin(t1, t2, cc); d$scr <- ifelse(d$tcr == cc, 0L, ifelse(d$tcr == t1, 1L, 2L))
  d$y <- d$x1^2 + d$x2 + rnorm(n, 0, 0.3)
  d
}

# distances by their definitions, from the tables of the trees
.rt_brute <- function(f, tabs, leaf, est, p) {
  B <- length(tabs)
  vars <- lapply(tabs, function(t) { v <- t$variable[!t$leaf]; match(v, colnames(f@X)) })
  used <- lapply(vars, function(v) seq_len(p) %in% v)
  U <- lapply(seq_len(B), function(b) {
    t <- tabs[[b]]; u <- numeric(p)
    L <- max(t$depth[!t$leaf] + 1L, 0L)
    for (h in which(!t$leaf)) u[vars[[b]][which(which(!t$leaf) == h)]] <- u[vars[[b]][which(which(!t$leaf) == h)]] + 1 / 2^t$depth[h] / L
    u
  })
  n <- nrow(leaf)
  co <- lapply(seq_len(B), function(b) outer(leaf[, b], leaf[, b], "=="))
  m <- function(fun) { o <- matrix(0, B, B); for (a in 1:(B - 1)) for (b in (a + 1):B) o[a, b] <- o[b, a] <- fun(a, b); o }
  d0 <- m(function(a, b) sum(used[[a]] != used[[b]]) / p)
  d1 <- m(function(a, b) sum(abs(co[[a]][upper.tri(co[[a]])] - co[[b]][upper.tri(co[[b]])])) / choose(n, 2))
  list(d0 = d0, d1 = d1, d1w = d1 * d0, wsv = m(function(a, b) sum((U[[a]] - U[[b]])^2)),
       d2 = m(function(a, b) mean((est[, a] - est[, b])^2, na.rm = TRUE)))
}

test_that("the distances equal their definitions written out from the tables of the trees", {
  d <- .rt_data()
  f <- rforest(Event(time, status) ~ x1 + x2 + g + z, d, ntree = 7, seed = 3, rng = "core", nodesize = 6)
  B <- 7L; tabs <- lapply(seq_len(B), function(b) forest_tree(f, b, times = 0.3))
  leaf <- predict(f, type = "leaf") + 1L
  est <- vapply(seq_len(B), function(b) tabs[[b]]$estimate[leaf[, b]], numeric(f@n))
  bf <- .rt_brute(f, tabs, leaf, est, ncol(f@X))
  for (ds in c("d0", "d1", "d1w", "wsv", "d2")) {
    r <- representative_tree(f, ds, times = 0.3, matrix = TRUE)
    D <- attr(r, "representative")$dist
    expect_equal(D, bf[[ds]], tolerance = 1e-12, info = ds)
    expect_equal(unname(attr(r, "representative")$mean_distance), unname(rowSums(bf[[ds]]) / (B - 1L)), tolerance = 1e-12)
    expect_equal(attr(r, "representative")$tree, which.min(rowSums(bf[[ds]])), info = ds)
    expect_equal(attr(r, "info")$tree, attr(r, "representative")$tree)
  }
})

test_that("competing risks, regression and classification forests, and the report", {
  d <- .rt_data(80); d$cl <- factor(ifelse(d$x1 + rnorm(80, 0, 0.5) > 0, "yes", "no"))
  fc <- rforest(Event(tcr, scr) ~ x1 + x2 + g, d, ntree = 9, seed = 1, rng = "core", nodesize = 8)
  r <- representative_tree(fc, "d2", cause = 2, times = c(0.4, 1))
  rp <- attr(r, "representative")
  expect_identical(rp$cause, 2L)
  expect_length(rp$error_tree, 2L)                    # one 1 - C for each cause
  expect_true(all(is.finite(rp$error_tree)) && all(is.finite(rp$error_forest)))
  expect_true(rp$mean_distance[rp$tree] <= min(rp$mean_distance, na.rm = TRUE) + 1e-15)
  expect_true(rp$median_distance >= rp$mean_distance[rp$tree])
  # the competing-risks node summary agrees with the node estimate of the table
  tab <- forest_tree(fc, rp$tree, cause = 2, times = c(0.4, 1))
  expect_identical(as.data.frame(r), as.data.frame(tab))
  fr <- rforest(y ~ x1 + x2 + g, d, ntree = 9, seed = 1, rng = "core", nodesize = 8)
  expect_s3_class(representative_tree(fr, "d2"), "SurvXRepTree")
  fk <- rforest(cl ~ x1 + x2 + g, d, ntree = 9, seed = 1, rng = "core", nodesize = 8)
  expect_s3_class(representative_tree(fk), "SurvXRepTree")
  # the selected tree is one of the trees of the forest: its table is the table of forest_tree()
  f <- rforest(Event(time, status) ~ x1 + x2 + g, d, ntree = 9, seed = 2, rng = "core", nodesize = 8)
  rr <- representative_tree(f)
  expect_identical(as.data.frame(rr), as.data.frame(forest_tree(f, attr(rr, "representative")$tree)))
  # new rows: the same trees and distances that do not use rows do not change
  expect_identical(attr(representative_tree(f, "wsv"), "representative")$tree, attr(representative_tree(f, "wsv", newdata = d[1:5, ]), "representative")$tree) |>
    suppressWarnings()
  expect_warning(representative_tree(f, "wsv", newdata = d[1:5, ]), "newdata is not used")
})

test_that("the structure distances ignore rows and the row distances need them", {
  d <- .rt_data(80)
  f <- rforest(Event(time, status) ~ x1 + x2 + g, d, ntree = 6, seed = 5, rng = "core", nodesize = 8)
  a <- attr(representative_tree(f, "d1", matrix = TRUE), "representative")$dist
  b <- attr(representative_tree(f, "d1", newdata = d[1:30, ], matrix = TRUE), "representative")$dist
  expect_false(isTRUE(all.equal(a, b)))
  expect_equal(diag(a), rep(0, 6))
  expect_equal(a, t(a))
})

test_that("messages name the reason", {
  d <- .rt_data()
  f <- rforest(Event(time, status) ~ x1 + x2, d, ntree = 4, seed = 1, rng = "core", nodesize = 8)
  one <- rforest(Event(time, status) ~ x1 + x2, d, ntree = 1, seed = 1, rng = "core")
  expect_error(representative_tree(one), "at least 2 trees")
  expect_error(representative_tree(f, "zz"), "should be one of")
  expect_error(representative_tree(f, cause = 2), "one event type")
  expect_error(representative_tree(f, "d2", times = -1), "non-negative")
  expect_error(representative_tree(f, matrix = NA), "matrix must be TRUE or FALSE")
  expect_error(representative_tree(f, "d1", newdata = d[1, ]), "at least 2 rows")
  u <- rforest(~ x1 + x2, d, ntree = 4, seed = 1, rng = "core")
  expect_error(representative_tree(u), "unsupervised forest")
})

test_that("print and the figure of the representative tree", {
  d <- .rt_data(120)
  f <- rforest(Event(time, status) ~ x1 + x2 + g, d, ntree = 12, seed = 1, rng = "core", nodesize = 10)
  r <- representative_tree(f)
  out <- capture.output(print(r))
  expect_match(out[1L], "^Representative tree: tree [0-9]+ of 12$")
  expect_true(any(grepl("^Mean distance to the other trees:", out)))
  expect_true(any(grepl("^Out-of-bag 1 - C: this tree", out)))
  pdf(NULL); on.exit(dev.off(), add = TRUE)
  expect_no_error(plot(r))
  fig <- SurvX:::.rf_fig_tree(r)
  expect_match(fig$lb$title, "^Representative tree")
  expect_match(fig$lb$sub, "mean weighted splitting-variable distance")
  skip_if_not_installed("ggplot2")
  expect_s3_class(ggplot2::autoplot(r), "ggplot")
})
