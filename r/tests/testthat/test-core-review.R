skip_on_cran()   # time on CRAN; the continuous integration runs every test file
# Defects of the core corrected by the review of 2026-12: every case is compared with an equivalent analysis or an exact value.
rv_data <- function(n = 200, seed = 1, cr = TRUE) {
  set.seed(seed)
  x <- rnorm(n); z <- rbinom(n, 1, 0.5)
  a <- 0.3 * exp(0.6 * x - 0.4 * z); b <- 0.2 * exp(-0.3 * x + 0.2 * z)
  t <- rexp(n, a + if (cr) b else 0) + 0.05; cs <- runif(n, 0.5, 6)
  data.frame(time = pmin(t, cs), status = ifelse(t <= cs, if (cr) ifelse(runif(n) < a / (a + b), 1L, 2L) else 1L, 0L), x = x, z = z)
}
rv_se <- function(f) unname(sqrt(diag(vcov(f))))
rv_jack <- function(fit, n, h = 1e-3) {
  D <- vapply(seq_len(n), function(i) { a <- b <- rep(1, n); a[i] <- 1 + h; b[i] <- 1 - h; unname(coef(fit(a)) - coef(fit(b))) / (2 * h) }, numeric(2))
  sqrt(rowSums(D^2))
}

test_that("a row of weight 0 is a removed row in cox(), ph_test() and assess()", {
  d <- rv_data(cr = FALSE); set.seed(2); w <- sample(0:2, 200, TRUE)
  i <- which.max(d$time); d$time[i] <- d$time[i] + 5; d$status[i] <- 1L; w[i] <- 0
  for (ties in c("efron", "breslow")) {
    a <- cox(Event(time, status) ~ x + z, d, weights = w, ties = ties); b <- cox(Event(time, status) ~ x + z, d[w > 0, ], weights = w[w > 0], ties = ties)
    expect_equal(coef(a), coef(b), tolerance = 1e-9); expect_equal(vcov(a), vcov(b), tolerance = 1e-9)
    expect_equal(ph_test(a)@tests[[1]]$table$chisq, ph_test(b)@tests[[1]]$table$chisq, tolerance = 1e-8)
    p <- assess(a, times = c(1, 2), weights = w); q <- assess(b, times = c(1, 2), weights = w[w > 0])
    expect_equal(p@table$calib_error, q@table$calib_error, tolerance = 1e-9); expect_equal(p@events, q@events)
  }
})

test_that("fg(censoring = ): strata without events, one dominating subject and no censored subject", {
  d <- rv_data(120, 9); set.seed(3); d$s <- ifelse(runif(120) < 0.3, "b", "a")
  e <- d; e$status[e$s == "b" & e$status == 1L] <- 0L
  fit <- function(w) fg(Event(time, status) ~ x + z + strata(s), e, censoring = ~ x, weights = w, tol = 1e-13)
  expect_equal(rv_se(fit(rep(1, 120))), rv_jack(fit, 120), tolerance = 1e-5)
  o <- d; o$x[which.max(o$time)] <- 1000
  fit <- function(w) fg(Event(time, status) ~ x + z, o, censoring = ~ x, weights = w, tol = 1e-13)
  expect_equal(rv_se(fit(rep(1, 120))), rv_jack(fit, 120), tolerance = 1e-4)
  n <- d; n$status[n$status == 0L] <- 1L
  expect_equal(coef(fg(Event(time, status) ~ x + z, n, censoring = ~ x)), coef(fg(Event(time, status) ~ x + z, n)), tolerance = 1e-9)
})

test_that("small tail probabilities of group-sequential designs keep their relative accuracy", {
  t <- c(0.05, 0.1, 0.2, 0.5)
  r <- .C(SurvX:::SX_gs_spend, 0L, 0, 0.025, 4L, t, out = double(4), rc = integer(1), NAOK = TRUE, PACKAGE = "SurvX")
  expect_equal(r$out, 2 * pnorm(qnorm(0.0125, lower.tail = FALSE) / sqrt(t), lower.tail = FALSE), tolerance = 1e-12)
})

test_that("a diverging estimate is announced in the print", {
  d <- rv_data(cr = FALSE); d$status[d$z == 1] <- 0L
  expect_output(print(cox(Event(time, status) ~ x + z, d, robust = TRUE)), "NOTE: the search ended, but an estimate is not reliable", fixed = TRUE)
})

# ---- second pass of the review ----
test_that("cox() with a dominating late entrant equals the maximum found with direct sums", {
  d <- rv_data(300, 4, cr = FALSE); set.seed(5); d$entry <- d$time * runif(300) * 0.5; d$o <- 0
  j <- order(d$time)[298]; d$entry[j] <- sort(d$time)[293]; d$status[j] <- 0L
  for (o in c(0, 35, 40)) {
    d$o[j] <- o
    score <- function(b) sum(vapply(which(d$status == 1L), function(i) {
      r <- d$entry < d$time[i] & d$time >= d$time[i]; a <- b * d$x[r] + d$o[r]; a <- exp(a - max(a)); d$x[i] - sum(a * d$x[r]) / sum(a) }, 0))
    b <- uniroot(score, c(-3, 3), tol = 1e-13)$root
    expect_equal(unname(coef(cox(Event(time, status, entry) ~ x + offset(o), d, ties = "breslow"))), b, tolerance = 1e-8)
  }
})

test_that("a group without information is left out of the log-rank test as in survdiff()", {
  d <- rv_data(cr = FALSE); d$g <- ifelse(d$z == 1, "b", "a")
  e <- rbind(d[c("time", "status", "g")], data.frame(time = rep(0.001, 5), status = 0L, g = "c"))
  a <- logrank_test(e$time, e$status, e$g)
  s <- survival::survdiff(survival::Surv(time, status) ~ g, e)
  expect_equal(a$statistic, unname(s$chisq), tolerance = 1e-10); expect_equal(a$df, 1L); expect_equal(a$p.value, s$pvalue, tolerance = 1e-10)
  expect_output(print(km(Event(time, status) ~ g, e)))
})

test_that("the median of a curve that reaches exactly 0.5 is the time at which it does", {
  m <- vapply(seq(2, 80, 2), function(n) km(Event(t, s) ~ 1, data.frame(t = seq_len(n), s = 1L))@counts$median, 0)
  expect_equal(m, seq(1, 40))
})

test_that("the scale of case weights has no effect", {
  d <- rv_data(300, 2, cr = FALSE); set.seed(3); w <- runif(300, 0.1, 1)
  for (b in c("lognormal", "weibull")) expect_equal(coef(parsurv(Event(time, status) ~ x, d, baseline = b, weights = w * 1e-9)),
    coef(parsurv(Event(time, status) ~ x, d, baseline = b, weights = w)), tolerance = 1e-8)
})
