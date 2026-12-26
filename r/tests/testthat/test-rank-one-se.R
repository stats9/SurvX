# One-standard-error ranking with the paired standard error (ADR-022): the core routine against a
# plain-R implementation of the rule, on random fold losses with non-finite entries.
skip_on_cran()   # long-running file: run with NOT_CRAN=true (tools/run_tests.R does)
rank_one_se_r <- function(loss, fold_loss) {
  M <- length(loss); fin <- is.finite(loss)
  out <- list(rank = integer(M), diff = rep(NaN, M), se = rep(NaN, M), equivalent = logical(M))
  if (!any(fin)) return(out)
  best <- which(fin)[which.min(loss[fin])]
  for (m in which(fin)) {
    dk <- fold_loss[m, ] - fold_loss[best, ]; dk <- dk[is.finite(dk)]
    out$diff[m] <- loss[m] - loss[best]
    out$se[m] <- if (m == best) 0 else if (length(dk) >= 2) sd(dk) / sqrt(length(dk)) else NaN
    out$equivalent[m] <- m == best || (is.finite(out$se[m]) && out$diff[m] <= out$se[m])
  }
  eq <- which(out$equivalent); rest <- setdiff(which(fin), eq)
  out$rank[eq] <- 1L
  out$rank[rest[order(loss[rest])]] <- length(eq) + seq_along(rest)
  out
}

test_that("sc_rank_one_se equals the plain-R one-standard-error rule with the paired SE", {
  set.seed(7)
  for (r in 1:200) {
    M <- sample(1:6, 1); K <- sample(2:10, 1)
    fl <- matrix(runif(M * K, 0.1, 0.2), M, K) + rnorm(M, 0, 0.01)
    fl[sample(length(fl), rbinom(1, length(fl), 0.05))] <- NA
    loss <- rowMeans(fl, na.rm = TRUE); loss[sample(M, rbinom(1, M, 0.1))] <- NA
    cc <- .C(SurvX:::SX_rank_one_se, as.integer(M), as.integer(K), as.double(loss), as.double(t(fl)), rank = integer(M),
             diff = double(M), se = double(M), equivalent = integer(M), rc = integer(1), NAOK = TRUE, PACKAGE = "SurvX")
    ref <- rank_one_se_r(loss, fl)
    expect_equal(cc$rc, 0L)
    expect_identical(cc$rank, ref$rank)
    expect_identical(cc$equivalent == 1L, ref$equivalent)
    expect_equal(cc$diff, ref$diff, tolerance = 1e-14)
    expect_equal(cc$se, ref$se, tolerance = 1e-12)
  }
})
