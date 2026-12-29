# time_effects() against an independent implementation (2026-12-01): the final model of
# time_effects() is a Cox model on follow-up split at every event time with the columns x * B(t). The oracle builds the
# same model with survival::survSplit + survival::coxph (offset, strata, delayed entry; ties as in the fitted model) and,
# for fg(), survival::finegray rows split the same way. B(t) = log(t / median event time) is written out here, not taken from SurvX.

teo_data <- function(n = 220, seed = 77) {
  set.seed(seed)
  d <- data.frame(x = rnorm(n), z = rbinom(n, 1, 0.5), g = sample(c("a", "b"), n, TRUE), o = rnorm(n, 0, 0.3), o1 = runif(n, -0.3, 0.3))
  t1 <- rexp(n, 0.2 * exp(0.5 * d$x + d$o + d$o1)) ; t2 <- rexp(n, 0.1 * exp(-0.4 * d$z + d$o)); cs <- runif(n, 0.5, 9)
  d$time <- pmin(t1, t2, cs)
  d$status <- ifelse(d$time == cs, 0L, ifelse(t1 < t2, 1L, 2L))
  d$entry <- runif(n, 0, 0.3) * d$time
  d$id <- seq_len(n)
  d
}

# counting-process rows (start, stop, event, ...) split at `cut`, with xl = x * log(stop / tm); fitted by coxph
teo_oracle <- function(rows, ties, cut, rhs, weights = NULL) {
  Surv <- survival::Surv                               # survSplit reads the unqualified name
  tm <- stats::median(cut)
  sp <- survival::survSplit(Surv(start, stop, event) ~ ., data = rows, cut = cut, start = "start", end = "stop", event = "event")
  sp$xl <- sp$x * log(sp$stop / tm)
  f <- stats::as.formula(paste("survival::Surv(start, stop, event) ~ x + z + xl +", rhs))
  survival::coxph(f, data = sp, ties = ties, weights = if (is.null(weights)) NULL else sp[[weights]])
}

teo_compare <- function(te, oracle, tol_coef = 1e-6, tol_ll = 1e-6) {
  fin <- te@units[[1L]]$final
  expect_equal(unname(fin$coefficients), unname(coef(oracle)), tolerance = tol_coef)
  expect_equal(fin$loglik, unname(oracle$loglik[2L]), tolerance = tol_ll)
}

test_that("time_effects(cox) with offset, strata and delayed entry = survSplit + coxph", {
  skip_if_not_installed("survival")
  d <- teo_data()
  d$ev <- as.integer(d$status == 1L)
  for (ties in c("breslow", "efron")) {
    fit <- cox(Event(time, ev, entry = entry) ~ x + z + strata(g) + offset(o), d, ties = ties)
    te <- time_effects(fit, forms = c("constant", "log"), fix = list(x = "log"))
    rows <- data.frame(start = d$entry, stop = d$time, event = d$ev, x = d$x, z = d$z, g = d$g, o = d$o)
    ora <- teo_oracle(rows, ties, sort(unique(d$time[d$ev == 1L])), "strata(g) + offset(o)")
    teo_compare(te, ora)
    expect_equal(unname(te@units[[1L]]$final$vcov), unname(vcov(ora)), tolerance = 1e-5)
  }
})

test_that("time_effects(csc) with shared and cause offsets = survSplit + coxph per cause", {
  skip_if_not_installed("survival")
  d <- teo_data(seed = 78)
  fit <- csc(Event(time, status) ~ x + z + strata(g) + offset(o), d, cause_offset = list("1" = ~ o1), ties = "breslow")
  te <- time_effects(fit, forms = c("constant", "log"), fix = list(x = "log"))
  for (k in 1:2) {
    ev <- as.integer(d$status == k)
    rows <- data.frame(start = 0, stop = d$time, event = ev, x = d$x, z = d$z, g = d$g, off = d$o + if (k == 1) d$o1 else 0)
    ora <- teo_oracle(rows, "breslow", sort(unique(d$time[ev == 1L])), "strata(g) + offset(off)")
    fin <- te@units[[k]]$final
    expect_equal(unname(fin$coefficients), unname(coef(ora)), tolerance = 1e-6)
    expect_equal(fin$loglik, unname(ora$loglik[2L]), tolerance = 1e-6)
  }
})

test_that("time_effects(fg) with strata, cluster, offset and delayed entry = finegray rows + survSplit + coxph", {
  skip_if_not_installed("survival")
  d <- teo_data(seed = 79)
  d$cl <- sample(1:70, nrow(d), TRUE)
  fit <- fg(Event(time, status, entry = entry) ~ x + z + strata(g) + cluster(cl) + offset(o), d, entry_weights = "geskus")
  te <- time_effects(fit, forms = c("constant", "log"), fix = list(x = "log"))
  fs <- survival::finegray(survival::Surv(entry, time, factor(status, 0:2)) ~ x + z + g + o + cl + id + strata(g), data = d, etype = "1", id = id)
  rows <- data.frame(start = fs$fgstart, stop = fs$fgstop, event = fs$fgstatus, x = fs$x, z = fs$z, g = fs$g, o = fs$o, cl = fs$cl, fgwt = fs$fgwt)
  ora <- teo_oracle(rows, "breslow", sort(unique(d$time[d$status == 1L])), "strata(g) + offset(o)", weights = "fgwt")
  teo_compare(te, ora, tol_coef = 1e-5, tol_ll = 1e-5)
})
