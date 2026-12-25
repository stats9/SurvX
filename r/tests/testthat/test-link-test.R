# link_test(): Wald, likelihood ratio and score tests of the link parameter alpha of directcif() fits (Jeong & Fine 2007, sec.
# 5; Klein & Moeschberger 2003, eq. (8.5.1)-(8.5.3); Lin & Wei 1989, sec. 1).
skip_on_cran()   # long-running file: run with NOT_CRAN=true (tools/run_tests.R does)
skip_if_not_installed("survival")

ll_at <- function(fit, d, theta) {
  cl <- fit@model_call; cl$data <- d; cl$init <- unname(theta); cl$max_iter <- 0L
  as.numeric(eval(cl)@loglik)
}

test_that("the three statistics equal independent computations", {
  d <- sim_dc_joint(600)
  fit <- directcif(Event(time, status) ~ x + z, data = d, link = "GOR")
  expect_true(fit@converged)
  for (null in c("PH", "PO")) {
    a0 <- if (null == "PH") 0 else 1
    tab <- as.data.frame(link_test(fit, null))
    expect_equal(tab$cause, c("1", "2", "all"))
    expect_equal(tab$df, c(1, 1, 2))
    pos <- which(fit@index$role == "alpha")
    for (k in 1:2) {
      expect_equal(tab$wald[k], unname((coef(fit)[pos[k]] - a0)^2 / vcov(fit)[pos[k], pos[k]]), tolerance = 1e-10)
      expect_equal(tab$alpha[k], unname(coef(fit)[pos[k]]))
      lk <- list("GOR", "GOR"); lk[[k]] <- a0
      f0 <- directcif(Event(time, status) ~ x + z, data = d, link = lk)
      expect_equal(tab$lr[k], 2 * (as.numeric(logLik(fit)) - as.numeric(logLik(f0))), tolerance = 1e-8)
      expect_equal(tab$p_lr[k], pchisq(tab$lr[k], 1, lower.tail = FALSE), tolerance = 1e-10)
    }
    d0 <- coef(fit)[pos] - a0
    expect_equal(tab$wald[3], as.numeric(t(d0) %*% solve(vcov(fit)[pos, pos], d0)), tolerance = 1e-10)
    f00 <- directcif(Event(time, status) ~ x + z, data = d, link = list(a0, a0))
    expect_equal(tab$lr[3], 2 * (as.numeric(logLik(fit)) - as.numeric(logLik(f00))), tolerance = 1e-8)
    expect_true(all(tab$score_type == "model"))
    expect_true(all(tab$converged))
  }
})

test_that("the score statistic equals the score and information of the log-likelihood by numerical differences", {
  d <- sim_dc_joint(400, seed = 4)
  fit <- directcif(Event(time, status) ~ x, data = d, link = list("GOR", "PH"))
  tab <- as.data.frame(link_test(fit))
  f0 <- directcif(Event(time, status) ~ x, data = d, link = list("PH", "PH"))
  th <- coef(fit); th[names(coef(f0))] <- coef(f0); pos <- which(fit@index$role == "alpha"); th[pos] <- 0
  f <- function(t) ll_at(fit, d, t)
  d4 <- function(g, h) (8 * (g(h) - g(-h)) - (g(2 * h) - g(-2 * h))) / (12 * h)
  P <- length(th); E <- diag(P)
  # gradient step 1e-4 (large higher derivatives of the baseline parameters), Hessian step 1e-3 (smaller adds rounding error)
  grad <- function(t) vapply(seq_len(P), function(j) d4(function(s) f(t + s * E[, j]), 1e-4), numeric(1))
  U <- grad(th)
  H <- sapply(seq_len(P), function(j) d4(function(s) grad(th + s * E[, j]), 1e-3)); I <- -(H + t(H)) / 2
  ref <- as.numeric(U[pos]^2 * solve(I)[pos, pos])
  expect_equal(tab$score[1], ref, tolerance = 1e-5)
})

test_that("weighted, robust and clustered fits give the statistics that apply", {
  d <- sim_dc_joint(500, seed = 2)
  fw <- directcif(Event(time, status) ~ x + z, data = d, link = "GOR", estimation = "weighted")
  tw <- as.data.frame(lt <- link_test(fw))
  expect_equal(nrow(tw), 1L)
  expect_true(is.finite(tw$wald) && is.na(tw$lr) && is.na(tw$score))
  pos <- which(fw@index$role == "alpha")
  expect_equal(tw$wald, unname(coef(fw)[pos]^2 / vcov(fw)[pos, pos]), tolerance = 1e-10)
  expect_match(lt@notes, "Wald test only", all = FALSE)
  fr <- directcif(Event(time, status) ~ x + z, data = d, link = "GOR", robust = TRUE)
  tr <- as.data.frame(lr <- link_test(fr))
  expect_true(all(is.na(tr$lr)))
  expect_true(all(is.finite(tr$score)))
  expect_equal(tr$score_type, rep("robust", 3L))
  expect_match(lr@notes, "no likelihood ratio", all = FALSE)
  fc <- directcif(Event(time, status) ~ x + z + cluster(id), data = d, link = "GOR")
  tc <- as.data.frame(link_test(fc))
  expect_true(all(is.finite(tc$wald)) && all(is.finite(tc$score)) && all(is.na(tc$lr)))
  expect_equal(tc$score_type, rep("robust", 3L))
  expect_equal(tc$wald[1], unname(coef(fc)[which(fc@index$role == "alpha")[1]]^2 / vcov(fc)[which(fc@index$role == "alpha")[1],
                                                                                              which(fc@index$role == "alpha")[1]]),
               tolerance = 1e-10)
})

test_that("the restricted fit keeps the modifiers of the model", {
  d <- sim_dc_joint(500, seed = 3)
  d$e <- pmin(runif(nrow(d), 0, 0.2), d$time / 2); d$off <- 0.1 * d$z
  fits <- list(
    weights = directcif(Event(time, status) ~ x + z, data = d, link = list("GOR", "PH"), weights = d$w),
    entry = directcif(Event(time, status, entry = e) ~ x + z, data = d, link = list("GOR", "PH")),
    offset = directcif(Event(time, status) ~ x + z + offset(off), data = d, link = list("GOR", "PH")),
    strata = directcif(Event(time, status) ~ x + z + strata(g), data = d, link = list("GOR", "PH")),
    spline_tvc = directcif(Event(time, status) ~ x + z, data = d, link = list("GOR", "PH"), baseline = c("spline", "gompertz"),
                           tvc = list("1" = ~ x)))
  for (nm in names(fits)) {
    fit <- fits[[nm]]
    tab <- as.data.frame(link_test(fit))
    expect_equal(nrow(tab), 1L, info = nm)
    expect_true(is.finite(tab$wald) && is.finite(tab$lr) && is.finite(tab$score), info = nm)
    # the restricted fit through update(): the same model with alpha fixed at 0
    f0 <- update(fit, link = list(0, "PH"))
    expect_equal(tab$lr, 2 * (as.numeric(logLik(fit)) - as.numeric(logLik(f0))), tolerance = 1e-6, info = nm)
  }
  # interval-censored data
  di <- d; di$L <- ifelse(di$status > 0, di$time * 0.9, di$time); di$R <- ifelse(di$status > 0, di$time, Inf)
  fi <- directcif(Interval(L, R, cause = status) ~ x + z, data = di, link = list("GOR", "PH"))
  ti <- as.data.frame(link_test(fi))
  expect_true(is.finite(ti$lr) && is.finite(ti$score))
})

test_that("link_test() refuses what it cannot test, with a precise message", {
  d <- sim_dc_joint(300, seed = 5)
  expect_error(link_test(fg(Event(time, status) ~ x, data = d)), "takes a directcif\\(\\) fit")
  expect_error(link_test(directcif(Event(time, status) ~ x, data = d)), "no cause of the fit has an estimated alpha")
  expect_error(link_test(directcif(Event(time, status) ~ x, data = d, estimation = "constrained", cond = "weibull")),
               "constrained model has no link parameter")
  fnc <- suppressWarnings(directcif(Event(time, status) ~ x, data = d, link = "GOR", max_iter = 1L))
  expect_false(fnc@converged)
  expect_error(link_test(fnc), "did not converge")
  expect_error(link_test(directcif(Event(time, status) ~ x, data = d, link = "GOR"), null = "GOR"), "must be one of")
})

test_that("print and references of the result", {
  d <- sim_dc_joint(400, seed = 6)
  lt <- link_test(directcif(Event(time, status) ~ x + z, data = d, link = "GOR"), "PO")
  out <- utils::capture.output(print(lt))
  expect_match(out[2], "alpha = 1 \\(proportional odds\\)")
  expect_true(any(grepl("^Reading:", out)))
  refs <- utils::capture.output(print(r <- sx_references(lt)))
  expect_true(any(grepl("Jeong JH, Fine JP \\(2007\\)", r)))
  expect_true(any(grepl("Klein JP, Moeschberger ML \\(2003\\)", r)))
})

test_that("origin and unit of the covariates and the unit of time change no statistic", {
  d <- sim_dc_joint(400)
  tab <- function(D) as.matrix(as.data.frame(link_test(directcif(Event(time, status) ~ x + z, data = D, link = "GOR")))[, c("wald", "lr", "score")])
  r0 <- tab(d)
  for (D in list(transform(d, z = z + 1e6), transform(d, z = z * 1e-8), transform(d, time = time * 1e9)))
    expect_equal(tab(D), r0, tolerance = 1e-5)
})
