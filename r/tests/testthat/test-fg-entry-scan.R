# Fine-Gray fits with delayed entry are computed on the subjects (core finegray_entry.hpp). The weighted counting-process rows with coxph() are an
# independent route to the same estimates.
sim_entry <- function(n, seed, ties) {
  set.seed(seed)
  x <- rnorm(n); a <- rexp(n, exp(0.5 * x)); b <- rexp(n, 0.5); cens <- rexp(n, 1 / 3); t <- pmin(a, b, cens)
  s <- ifelse(t == cens, 0L, ifelse(a < b, 1L, 2L)); e <- runif(n) * t * rbinom(n, 1, 0.7)
  if (ties) { t <- ceiling(4 * t) / 4; e <- pmin(floor(4 * e) / 4, t - 0.25) }
  data.frame(entry = e, time = t, status = s, x = x, z = rbinom(n, 1, 0.5), g = sample(0:1, n, TRUE), h = sample(0:2, n, TRUE), w = round(runif(n, 0, 3), 2),
             id = seq_len(n))
}

test_that("fg() with delayed entry equals the weighted Cox fit of the expanded rows, with every modifier", {
  for (ties in c(FALSE, TRUE)) for (kind in c("zhang", "geskus")) {
    d <- sim_entry(200, 7, ties)
    f <- fg(Event(time, status, entry = entry) ~ x + z + strata(g) + offset(0.2 * x), d, weights = d$w, censoring_strata = ~h, entry_weights = kind, variance = "robust")
    r <- SurvX:::.fg_expand_ext(d$time, d$status, d$entry, 1L, d$w, d$h, kind)
    dd <- cbind(d[r$id, c("x", "z", "g", "id")], start = r$start, stop = r$stop, ev = r$status, rw = r$w)
    cx <- survival::coxph(survival::Surv(start, stop, ev) ~ x + z + strata(g) + offset(0.2 * x) + cluster(id), dd, weights = rw, ties = "breslow",
                          control = survival::coxph.control(eps = 1e-12, toler.chol = 1e-13))
    expect_equal(unname(coef(f)), unname(coef(cx)), tolerance = 1e-8)
    expect_equal(unname(vcov(f)), unname(vcov(cx)), tolerance = 1e-7)
    expect_equal(as.numeric(logLik(f)), cx$loglik[2L], tolerance = 1e-9)
  }
})

test_that("a subject with a very large risk that leaves the risk set does not spoil the later risk sets", {
  # the sums over the risk sets were updated by subtraction: the score at the estimate was then far from zero
  d <- sim_entry(60, 3, FALSE)
  d$o <- 0; early <- which(d$entry > 0)[1:3]; d$o[early] <- 45
  f <- fg(Event(time, status, entry = entry) ~ x + offset(o), d, entry_weights = "geskus")
  r <- SurvX:::.fg_expand_ext(d$time, d$status, d$entry, 1L, NULL, NULL, "geskus")
  score <- 0; size <- 0
  for (i in which(d$status == 1L)) {
    k <- r$start < d$time[i] & r$stop >= d$time[i]
    eta <- coef(f) * d$x[r$id[k]] + d$o[r$id[k]]; p <- r$w[k] * exp(eta - max(eta)); p <- p / sum(p)
    u <- d$x[i] - sum(p * d$x[r$id[k]]); score <- score + u; size <- size + abs(u)
  }
  expect_lt(abs(score) / size, 1e-8)
})
