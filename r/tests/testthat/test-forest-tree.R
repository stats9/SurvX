# forest_tree(): the table of one tree (R9, step S5). Identities with the forest itself, counts, messages and the figure.

.ft_data <- function(n = 400) {
  set.seed(11)
  d <- data.frame(x1 = rnorm(n), x2 = runif(n), g = factor(sample(c("a", "b", "c"), n, TRUE)), z = rnorm(n))
  t1 <- rexp(n, exp(d$x1 + (d$g == "b"))); t2 <- rexp(n, exp(d$x2)); cc <- runif(n, 0, 3)
  d$time <- pmin(t1, cc); d$status <- as.integer(t1 <= cc)
  d$tcr <- pmin(t1, t2, cc); d$scr <- ifelse(d$tcr == cc, 0L, ifelse(d$tcr == t1, 1L, 2L))
  d$y <- d$x1^2 + d$x2 + (d$g == "b") + rnorm(n, 0, 0.3)
  d$cl <- factor(ifelse(d$x1 + rnorm(n, 0, 0.5) > 0, "yes", "no"))
  d
}

# terminal node of every training row by walking the table
.ft_walk <- function(tt, f) {
  X <- f@X; nm <- colnames(X)
  vapply(seq_len(nrow(X)), function(i) {
    h <- 1L
    while (!tt$leaf[h]) {
      j <- match(tt$variable[h], nm)
      left <- if (!is.na(tt$cut[h])) X[i, j] <= tt$cut[h]
              else {
                lv <- f@xlevels[[nm[j]]]$levels
                set <- strsplit(sub(".*\\{(.*)\\}", "\\1", tt$split[h]), ", ", fixed = TRUE)[[1L]]
                lv[X[i, j] + 1L] %in% set
              }
      h <- if (left) tt$left[h] else tt$right[h]
    }
    h
  }, 1L)
}

test_that("walking the table reproduces the terminal nodes of the forest, for every family", {
  d <- .ft_data()
  fits <- list(
    surv = rforest(Event(time, status) ~ x1 + x2 + g + z, d, ntree = 12, seed = 1, rng = "core", nodesize = 25),
    cr = rforest(Event(tcr, scr) ~ x1 + x2 + g, d, ntree = 12, seed = 2, rng = "core", nodesize = 25),
    reg = rforest(y ~ x1 + x2 + g, d, ntree = 12, seed = 3, rng = "core", nodesize = 20),
    cls = rforest(cl ~ x1 + x2 + g, d, ntree = 12, seed = 4, rng = "core", nodesize = 20))
  for (nm in names(fits)) {
    f <- fits[[nm]]
    for (b in c(1L, 7L)) {
      tt <- forest_tree(f, b)
      lf <- predict(f, type = "leaf")[, b]
      expect_identical(.ft_walk(tt, f), as.integer(lf) + 1L, info = paste(nm, b))
      expect_equal(sum(tt$n[tt$leaf]), tt$n[1L])                              # leaves partition the root
      expect_equal(tt$n[tt$parent[!is.na(tt$parent)]][1L], tt$n[1L])
      for (h in which(!tt$leaf)) expect_equal(tt$n[h], tt$n[tt$left[h]] + tt$n[tt$right[h]])
      expect_true(all(is.na(tt$estimate[!tt$leaf]) | nm == "cls"))
    }
  }
})

test_that("counts are the in-bag counts and the estimate is the estimate of the node", {
  d <- .ft_data()
  f <- rforest(Event(time, status) ~ x1 + x2 + g, d, ntree = 6, seed = 5, rng = "core", nodesize = 30)
  b <- 3L
  tt <- forest_tree(f, b, times = c(0.2, 0.6))
  code <- f@inbag[(b - 1L) * f@n + seq_len(f@n)]
  expect_equal(tt$n[1L], sum(code[code > 0]))
  expect_equal(tt$events[1L], sum(code[code > 0 & f@status > 0]))
  # a forest of this one tree gives the node estimate for any row that falls in the node
  one <- rforest(Event(time, status) ~ x1 + x2 + g, d, ntree = 1, seed = 5, rng = "core", nodesize = 30, sample = "none")
  t1 <- forest_tree(one, 1L, times = c(0.2, 0.6))
  p <- predict(one, newdata = d[1:20, ], times = c(0.2, 0.6))
  w <- .ft_walk(t1, one)[1:20]
  expect_equal(unname(as.matrix(t1[w, c("estimate.0.2", "estimate.0.6")])), unname(p), tolerance = 1e-12)
  expect_equal(sum(t1$n[t1$leaf]), nrow(d))
  expect_equal(sum(t1$events[t1$leaf]), sum(d$status))
})

test_that("competing risks: the cause, its events and the cumulative incidence", {
  d <- .ft_data()
  one <- rforest(Event(tcr, scr) ~ x1 + x2, d, ntree = 1, seed = 6, rng = "core", nodesize = 40, sample = "none")
  t2 <- forest_tree(one, 1L, cause = 2, times = 0.8)
  expect_equal(t2$events_cause[1L], sum(d$scr == 2))
  expect_equal(t2$events[1L], sum(d$scr > 0))
  p <- predict(one, newdata = d[1:15, ], type = "cif", cause = 2, times = 0.8)
  expect_equal(as.vector(t2$estimate[.ft_walk(t2, one)[1:15]]), as.vector(p), tolerance = 1e-12)
  expect_match(attr(t2, "info")$what, "cause 2")
  expect_error(forest_tree(one, 1L, cause = 3), "cause must be between 1 and 2")
})

test_that("messages name the reason", {
  d <- .ft_data()
  f <- rforest(Event(time, status) ~ x1 + x2, d, ntree = 3, seed = 1, rng = "core")
  expect_error(forest_tree(f, 4L), "tree must be between 1 and 3")
  expect_error(forest_tree(f, 0), "tree must be a whole number")
  expect_error(forest_tree(f, 1, cause = 2), "one event type")
  expect_error(forest_tree(f, 1, times = -1), "non-negative")
  r <- rforest(y ~ x1 + x2, d, ntree = 3, seed = 1, rng = "core")
  expect_error(forest_tree(r, 1, cause = 1), "competing-risks forests only")
  u <- rforest(~ x1 + x2, d, ntree = 3, seed = 1, rng = "core")
  expect_error(forest_tree(u, 1), "unsupervised forest")
})

test_that("oblique splits and a root-only tree", {
  d <- .ft_data()
  o <- rforest(y ~ x1 + x2 + z, d, ntree = 3, seed = 2, rng = "core", nodesize = 20, splitmethod = "oblique", oblique = 2)
  tt <- forest_tree(o, 1L)
  expect_true(any(tt$variable == "linear combination", na.rm = TRUE))
  expect_match(tt$split[which(tt$variable == "linear combination")[1L]], "\\*")
  big <- rforest(Event(time, status) ~ x1 + x2, d, ntree = 2, seed = 1, rng = "core", nodesize = 1000, sample = "none")
  r <- forest_tree(big, 1L)
  expect_equal(nrow(r), 1L)
  expect_true(r$leaf)
  pdf(NULL); on.exit(dev.off(), add = TRUE)
  expect_no_error(plot(r))
})

test_that("the figure: both engines, the switches, the depth limit and the texts", {
  d <- .ft_data()
  f <- rforest(Event(tcr, scr) ~ x1 + x2 + g, d, ntree = 4, seed = 3, rng = "core", nodesize = 25)
  tt <- forest_tree(f, 2L, cause = 1, times = c(0.3, 0.9))
  pdf(NULL); on.exit(dev.off(), add = TRUE)
  expect_no_error(plot(tt))
  expect_no_error(plot(tt, time = 0.9, hide = c("curves", "branch labels"), title = NULL, caption = "A note"))
  expect_no_error(plot(tt, time = 0.9, max_depth = 1))
  expect_error(plot(tt, time = 5), "time must be one of the times")
  expect_error(plot(tt, hide = "nothing"), "optional parts")
  expect_error(plot(tt, max_depth = -1), "max_depth")
  fig <- SurvX:::.rf_fig_tree(tt, max_depth = 1L)
  expect_true(any(vapply(fig$layers, function(l) identical(l$name, "terminal labels"), logical(1))))
  expect_true(isFALSE(fig$axes))
  skip_if_not_installed("ggplot2")
  g <- ggplot2::autoplot(tt, max_depth = 1)
  expect_s3_class(g, "ggplot")
  expect_no_error(ggplot2::ggplot_build(g))
  r <- rforest(y ~ x1 + x2 + g, d, ntree = 3, seed = 1, rng = "core", nodesize = 30)
  expect_no_error(plot(forest_tree(r, 1L)))
  cl <- rforest(cl ~ x1 + x2 + g, d, ntree = 3, seed = 1, rng = "core", nodesize = 30)
  expect_no_error(plot(forest_tree(cl, 1L)))
})

test_that("print and as.data.frame", {
  d <- .ft_data()
  f <- rforest(Event(time, status) ~ x1 + x2 + g, d, ntree = 3, seed = 1, rng = "core", nodesize = 40)
  tt <- forest_tree(f, 1L)
  out <- capture.output(print(tt))
  expect_match(out[1L], "^Tree 1 of 3 of a survival forest")
  expect_match(out[2L], "survival probability at time")
  df <- as.data.frame(tt)
  expect_identical(class(df), "data.frame")
  expect_true(all(c("node", "parent", "depth", "leaf", "variable", "split", "cut", "left", "right", "gain", "n", "events") %in% names(df)))
  cv <- as.data.frame(tt, what = "curves")
  expect_true(all(cv$node %in% which(tt$leaf)))
  expect_true(all(cv$value >= 0 & cv$value <= 1))
})
