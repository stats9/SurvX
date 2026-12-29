# area_test(): statistic against survfit (independent oracle), bootstrap against a plain-R brute-force
# implementation of the same definition with the same multipliers, and basic behaviour.

.at_data <- function(n = 80, seed = 3, entry = FALSE, ties = FALSE) {
  set.seed(seed)
  arm <- rep(c("a", "b"), length.out = n)
  t <- rexp(n, ifelse(arm == "a", 1, 1.5))
  cs <- sample(1:2, n, TRUE, prob = c(0.6, 0.4))
  cen <- runif(n, 0.3, 3)
  time <- pmin(t, cen); status <- ifelse(t <= cen, cs, 0L)
  if (ties) time <- ceiling(time * 10) / 10
  e <- if (entry) runif(n, 0, 0.5) else NULL
  if (entry) { keep <- time > e; time <- time[keep]; status <- status[keep]; arm <- arm[keep]; e <- e[keep] }
  list(time = time, status = status, arm = arm, entry = e)
}

# F_k step function of one group from survfit (multi-state, possibly with entry)
.at_F <- function(d, g, cause, t) {
  i <- d$arm == g
  y <- if (is.null(d$entry)) survival::Surv(d$time[i], factor(d$status[i], 0:2)) else
    survival::Surv(d$entry[i], d$time[i], factor(d$status[i], 0:2))
  f <- survival::survfit(y ~ 1, id = seq_len(sum(i)))   # id: survival >= 3.8-13 needs it with entry
  pm <- f$pstate; k <- which(f$states == as.character(cause))
  ix <- findInterval(t, f$time)
  ifelse(ix == 0, 0, pm[pmax(ix, 1), k])
}

.at_stat <- function(d, cause, t1, t2) {
  Fa <- function(t) .at_F(d, "a", cause, t); Fb <- function(t) .at_F(d, "b", cause, t)
  ev <- sort(unique(d$time[d$status > 0 & d$time > t1 & d$time < t2]))
  nodes <- sort(unique(c(t1, ev))); w <- diff(c(nodes, t2))
  sqrt(length(d$time)) * sum(abs(Fa(nodes) - Fb(nodes)) * w)
}

test_that("area_test statistic equals the survfit integral (no entry, entry, ties)", {
  for (cfg in list(list(), list(entry = TRUE), list(ties = TRUE), list(entry = TRUE, ties = TRUE))) {
    d <- do.call(.at_data, cfg)
    r <- area_test(d$time, d$status, d$arm, cause = 1, entry = d$entry, B = 0, timefix = FALSE)
    ref <- .at_stat(d, 1, r$interval[1], r$interval[2])
    expect_lt(abs(r$statistic - ref), 1e-12)
    r2 <- area_test(d$time, d$status, d$arm, cause = 2, entry = d$entry, B = 0, timefix = FALSE)
    expect_lt(abs(r2$statistic - .at_stat(d, 2, r2$interval[1], r2$interval[2])), 1e-12)
  }
})

# brute force bootstrap statistic for given multipliers: W_j(t) = sum_q G_q [c1_q - (F(t) - F(u_q)) c2_q]
.at_boot <- function(d, cause, t1, t2, G) {
  n <- length(d$time); out <- list()
  grp <- list()
  for (g in c("a", "b")) {
    i <- which(d$arm == g); tm <- d$time[i]; st <- d$status[i]; en <- if (is.null(d$entry)) rep(-Inf, length(i)) else d$entry[i]
    ut <- sort(unique(tm[st > 0])); S <- 1; F <- 0; Fv <- numeric(0); rows <- list()
    for (u in ut) {
      Y <- sum(en < u & tm >= u); dall <- sum(tm == u & st > 0); dk <- sum(tm == u & st == cause)
      Sb <- S; F <- F + Sb * dk / Y; Gj <- if (Y > dall) Y / (Y - dall) else 0
      for (q in which(tm == u & st > 0))
        rows[[length(rows) + 1]] <- c(time = u, c1 = (if (st[q] == cause) Sb else 0) / Y, c2 = Gj / Y, Fu = F)
      S <- S * (1 - dall / Y); Fv <- c(Fv, F)
    }
    grp[[g]] <- list(ut = ut, Fv = Fv, rows = do.call(rbind, rows))
  }
  Fat <- function(g, t) { k <- findInterval(t, grp[[g]]$ut); if (k == 0) 0 else grp[[g]]$Fv[k] }
  nodes <- sort(unique(c(t1, grp$a$ut[grp$a$ut > t1 & grp$a$ut < t2], grp$b$ut[grp$b$ut > t1 & grp$b$ut < t2])))
  w <- diff(c(nodes, t2)); pos <- 0; Wg <- list()
  for (g in c("a", "b")) {
    R <- grp[[g]]$rows; m <- nrow(R); Gg <- G[pos + seq_len(m)]; pos <- pos + m
    Wg[[g]] <- sapply(nodes, function(s) { k <- R[, "time"] <= s
      sum(Gg[k] * (R[k, "c1"] - (Fat(g, s) - R[k, "Fu"]) * R[k, "c2"])) })
  }
  sqrt(n) * sum(abs(Wg$a - Wg$b) * w)
}

test_that("area_test bootstrap statistics equal the brute-force definition with the same multipliers", {
  for (cfg in list(list(), list(entry = TRUE, ties = TRUE))) {
    d <- do.call(.at_data, cfg)
    r <- area_test(d$time, d$status, d$arm, cause = 1, entry = d$entry, B = 4, multiplier = "rademacher",
                   seed = 11, timefix = FALSE)
    # the same draws: R_unif_index(2) is sample.int(2, 1); event subjects of group a, then group b, per replicate
    ma <- sum(d$status[d$arm == "a"] > 0); mb <- sum(d$status[d$arm == "b"] > 0)
    set.seed(11); ref <- numeric(4)
    for (b in 1:4) { G <- c(-1, 1)[sample.int(2, ma + mb, replace = TRUE)]
      ref[b] <- .at_boot(d, 1, r$interval[1], r$interval[2], G) }
    expect_lt(max(abs(r$boot - ref)), 1e-12)
  }
})

test_that("area_test: reproducibility, rng = core, multipliers, errors", {
  d <- .at_data()
  a <- area_test(d$time, d$status, d$arm, B = 200, seed = 5); b <- area_test(d$time, d$status, d$arm, B = 200, seed = 5)
  expect_identical(a$boot, b$boot)
  c1 <- area_test(d$time, d$status, d$arm, B = 200, seed = 5, rng = "core"); c2 <- area_test(d$time, d$status, d$arm, B = 200, seed = 5, rng = "core")
  expect_identical(c1$boot, c2$boot)
  expect_error(area_test(d$time, d$status, d$arm, B = 10, rng = "core"), "whole number as seed")
  for (m in c("normal", "rademacher", "poisson")) {
    r <- area_test(d$time, d$status, d$arm, B = 100, multiplier = m, seed = 1)
    expect_true(r$p.value > 0 && r$p.value <= 1)
  }
  expect_error(area_test(d$time, d$status, rep("a", length(d$time))), "two groups")
  expect_error(area_test(d$time, d$status, d$arm, cause = 5), "no event")
  expect_error(area_test(d$time, d$status, d$arm, t1 = 2, t2 = 1), "")
  e <- .at_data(entry = TRUE)
  expect_error(area_test(e$time, e$status, e$arm, entry = e$entry, t1 = 0, B = 0), "under observation")
})

test_that("area_test: identical groups give a large p-value, a strong difference a small one", {
  set.seed(2); n <- 300
  arm <- rep(c("a", "b"), each = n)
  t <- c(rexp(n, 1), rexp(n, 3)); cs <- sample(1:2, 2 * n, TRUE, prob = c(0.7, 0.3))
  cen <- runif(2 * n, 0.5, 3); time <- pmin(t, cen); status <- ifelse(t <= cen, cs, 0L)
  expect_lt(area_test(time, status, arm, B = 500, seed = 1)$p.value, 0.01)
  arm2 <- sample(arm)
  expect_gt(area_test(time, status, arm2, B = 500, seed = 1)$p.value, 0.05)
})

test_that("aj(test = 'area') gives the area test per cause, also with delayed entry", {
  for (en in c(FALSE, TRUE)) {
    d <- .at_data(n = 150, entry = en)
    df <- data.frame(time = d$time, status = d$status, arm = d$arm)
    if (en) df$entry <- d$entry
    f <- if (en) Event(time, status, entry = entry) ~ arm else Event(time, status) ~ arm
    fit <- aj(f, df, test = "area", B = 200, seed = 4, rng = "core")
    expect_equal(attr(fit@tests, "method"), "area")
    a1 <- area_test(d$time, d$status, d$arm, cause = 1, entry = d$entry, B = 200, seed = 4, rng = "core", timefix = FALSE)
    expect_equal(fit@tests$statistic[1], a1$statistic)
    expect_equal(fit@tests$p.value[1], a1$p.value)
    expect_output(print(fit), "Area-between-curves")
    expect_true(is.null(aj(f, df)@tests) == en)       # default: Gray's test, not available with entry
  }
  expect_error(aj(Event(time, status) ~ 1, data.frame(time = 1:5, status = c(1, 0, 2, 1, 0)), test = "area"), "two groups")
})

test_that("aj warns when the risk set at the first event is tiny under delayed entry", {
  df <- data.frame(entry = c(0, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1), time = c(0.5, 2:12), status = c(1, 1, 2, 0, 1, 0, 2, 1, 0, 1, 2, 1))
  expect_warning(aj(Event(time, status, entry = entry) ~ 1, df), "at risk at the first event time")
  d <- .at_data(n = 150, entry = TRUE)
  df2 <- data.frame(time = d$time, status = d$status, entry = d$entry + 0.0)
  df2$entry <- 0.01 * df2$entry                       # everyone enters at once, large risk set
  expect_silent(aj(Event(time, status, entry = entry) ~ 1, df2))
  expect_silent(aj(Event(time, status) ~ 1, df2))
})
