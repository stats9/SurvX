# A covariate that does not vary within the strata has no effect next to a baseline hazard per stratum: the model is refused (project rule 5)

sc_data <- function(n = 240) {
  set.seed(4); d <- data.frame(x = stats::rnorm(n), centre = factor(rep(letters[1:6], length.out = n)), arm = stats::rbinom(n, 1, 0.5))
  d$region <- as.integer(d$centre) %/% 3; d$time <- stats::rexp(n, exp(0.4 * d$x)); d$two <- sample(0:2, n, TRUE); d$status <- as.integer(d$two > 0); d$entry <- d$time * 0.2; d
}

test_that("every model with strata names the covariate", {
  d <- sc_data()
  for (call in expression(cox(Event(time, status) ~ x + region + strata(centre), d), cox(Event(time, status, entry) ~ x + region + strata(centre) + cluster(arm), d),
                          fg(Event(time, two) ~ x + region + strata(centre), d), csc(Event(time, two) ~ x + region + strata(centre), d),
                          csc(Event(time, two) ~ x + region + strata(centre), d, baseline = "weibull"), parsurv(Event(time, status) ~ x + region + strata(centre), d),
                          directcif(Event(time, two) ~ x + region + strata(centre), d)))
    expect_error(eval(call), "covariates and strata (its effect cannot be separated from theirs): region;", fixed = TRUE, info = deparse(call)[1L])
  expect_error(cox(Event(time, status) ~ x + tt(region) + strata(centre), d, tt = function(t) log(t)), "tt(region)", fixed = TRUE)
  expect_error(cox(Event(time, status) ~ x + I(x + region) + strata(centre), d), "I(x + region)", fixed = TRUE)      # equal to x within every stratum
})

test_that("covariates that vary within some stratum are kept, and the fit equals coxph()", {
  skip_if_not_installed("survival")
  d <- sc_data(); d$some <- d$region; d$some[1:3] <- d$some[1:3] + 1
  f <- cox(Event(time, status) ~ x + some + arm + strata(centre), d)
  expect_equal(unname(coef(f)), unname(stats::coef(survival::coxph(survival::Surv(time, status) ~ x + some + arm + strata(centre), d))), tolerance = 1e-8)
  expect_no_error(cox(Event(time, status) ~ x + tt(arm) + strata(centre), d, tt = function(t) log(t)))
  one <- transform(d, centre = "a")                                                                                  # one stratum: as without strata
  expect_equal(unname(coef(cox(Event(time, status) ~ x + region + strata(centre), one))), unname(coef(cox(Event(time, status) ~ x + region, one))), tolerance = 1e-10)
})
