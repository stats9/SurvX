# ph_test() with tied event times against survival::cox.zph (request of 2026-12-01: every difference from an oracle needs a
# reason). Cause of the earlier difference (about 5% to 25% in the statistic for Efron fits with ties): cox.zph (survival >= 3.0)
# computes the score test of the Efron partial likelihood (its C code takes `fit$method == "efron"`), while SurvX used the Breslow
# risk-set moments for every fit. SurvX now uses Efron's moments (Efron 1977) for an Efron fit.

zph_tied <- function(n = 300, seed = 3) {
  set.seed(seed)
  d <- data.frame(x = rnorm(n), z = rbinom(n, 1, 0.5), g = sample(c("a", "b"), n, TRUE), w = as.double(sample(1:3, n, TRUE)))   # survival::cox.zph needs double weights
  tt <- rexp(n, 0.2 * exp(0.5 * d$x)); cs <- runif(n, 0.5, 8)
  d$time <- round(pmin(tt, cs), 0) + 1; d$status <- as.integer(tt <= cs)
  d$entry <- pmax(0, d$time - 1 - rpois(n, 1))
  d
}
tab <- function(p, t) p@table$chisq[p@table$term == t]

test_that("ph_test() = cox.zph with tied times, Breslow and Efron, every transform", {
  skip_if_not_installed("survival")
  d <- zph_tied()
  for (ties in c("breslow", "efron")) for (tr in c("identity", "rank", "km", "log")) {
    a <- ph_test(cox(Event(time, status) ~ x + z, d, ties = ties), transform = tr)
    z <- survival::cox.zph(survival::coxph(survival::Surv(time, status) ~ x + z, d, ties = ties), transform = tr)$table
    for (v in c("x", "z", "GLOBAL")) expect_equal(tab(a, v), unname(z[v, "chisq"]), tolerance = 1e-9)
  }
})

test_that("ph_test() = cox.zph with ties and strata, delayed entry, case weights", {
  skip_if_not_installed("survival")
  d <- zph_tied(seed = 4)
  for (ties in c("breslow", "efron")) {
    cases <- list(
      strata = list(f = Event(time, status) ~ x + z + strata(g), f2 = survival::Surv(time, status) ~ x + z + strata(g), w = FALSE),
      entry = list(f = Event(time, status, entry = entry) ~ x + z, f2 = survival::Surv(entry, time, status) ~ x + z, w = FALSE),
      weights = list(f = Event(time, status) ~ x + z, f2 = survival::Surv(time, status) ~ x + z, w = TRUE))
    for (nm in names(cases)) {
      cs <- cases[[nm]]
      a <- ph_test(if (cs$w) cox(cs$f, d, ties = ties, weights = d$w) else cox(cs$f, d, ties = ties), transform = "identity")
      b <- if (cs$w) survival::coxph(cs$f2, d, ties = ties, weights = d$w) else survival::coxph(cs$f2, d, ties = ties)
      z <- survival::cox.zph(b, transform = "identity")$table
      for (v in c("x", "z", "GLOBAL")) expect_equal(tab(a, v), unname(z[v, "chisq"]), tolerance = 1e-8,
                                                    label = paste(ties, nm, v))
    }
  }
})
