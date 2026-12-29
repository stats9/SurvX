# Models of the risk at chosen times (cifreg_binom(), pseudo_glm()) in the functions that compare, simulate and standardise models
data_ct <- function(n = 300L, seed = 5L) {
  set.seed(seed); z <- rnorm(n); a <- rbinom(n, 1, plogis(0.4 * z))
  t1 <- rexp(n, 0.12 * exp(0.4 * a + 0.3 * z)); t2 <- rexp(n, 0.08); cens <- runif(n, 2, 14)
  data.frame(time = pmin(t1, t2, cens), status = ifelse(cens < pmin(t1, t2), 0L, ifelse(t1 < t2, 1L, 2L)), a = factor(a, labels = c("c", "t")), z = z, id = rep(seq_len(n / 3), 3))
}
scenario_ct <- function(...) list(s = list(n = 200, covariates = list(x = sim_binary(0.5)), censoring = cens_exponential(0.05), times = c(2, 4),
                                           causes = list(a = list(baseline = "exponential", rate = 0.2, formula = ~ x, coef = 0.4), b = list(baseline = "exponential", rate = 0.1)), ...))
fx <- Event(time, status) ~ x

test_that("sim_study() compares the risks of models of chosen times with the truth at these times", {
  m <- list(joint = list(fit = "cifreg_binom", formula = Event(time, status) ~ 1, time = c(2, 3, 4), exposure = "x"), one = list(fit = "cifreg_binom", formula = fx, time = 4),
            pseudo = list(fit = "pseudo_glm", formula = fx, times = c(2, 4)), user = function(d) list(estimate = c(u = 1)))
  r <- sim_study(scenario_ct(), m, nrep = 40, targets = "cif", cause = 2, seed = 1, rng = "core"); s <- r@summary
  expect_equal(as.integer(table(s$method)[c("joint", "one", "pseudo")]), c(2L, 1L, 2L))
  own <- s[s$method != "user", ]
  expect_true(all(abs(own$bias) < 4 * own$bias_mcse + 0.01))
  expect_true(all(s$coverage[s$method == "joint"] > 0.8)); expect_true(all(is.na(s$coverage[s$method == "one"])))
  truth <- sim_surv(n = 5, covariates = scenario_ct()$s$covariates, censoring = cens_exponential(0.05), times = c(2, 4), causes = scenario_ct()$s$causes, seed = 1, rng = "core")
  expect_equal(own$truth[own$method == "joint"], as.double(attr(truth, "truth")$cif[1, , 2]), tolerance = 1e-12)
  # a time of the fit that is not a time of the truth: a failure with its reason, not an empty table
  bad <- sim_study(scenario_ct(), list(b = list(fit = "cifreg_binom", formula = fx, time = 3)), nrep = 2, targets = "cif", seed = 1, rng = "core")
  expect_match(bad@results$error, "model of the time 3 only, and the truth of the scenario is known at 2, 4", all = TRUE)
})

test_that("sim_study() names a method without a result and stops when no method has one", {
  km <- list(fit = "km", formula = Event(time, status) ~ 1); fg1 <- list(fit = "fg", formula = fx)
  expect_error(sim_study(scenario_ct(), list(k = km), nrep = 1, targets = "cif", seed = 1), "no method gives any of the targets asked (\"cif\"): method 'k' (km()) gives \"survival\"", fixed = TRUE)
  expect_error(sim_study(scenario_ct(), list(p = list(fit = "pseudo_glm", formula = fx, times = 2, type = "survival")), nrep = 1, targets = "cif", seed = 1), "type = \"survival\"", fixed = TRUE)
  expect_warning(sim_study(scenario_ct(), list(k = km, f = fg1), nrep = 1, targets = "cif", seed = 1), "no rows of method 'k'", fixed = TRUE)
  expect_warning(sim_study(scenario_ct(), list(f = fg1), nrep = 1, targets = c("cif", "rmst"), seed = 1), "no method gives the target \"rmst\"", fixed = TRUE)
  expect_silent(sim_study(scenario_ct(), list(k = km), nrep = 1, targets = list(function(fit, truth) list(estimate = 1)), seed = 1))
})

test_that("sx_model() fits models of chosen times at the times of the comparison", {
  d <- data_ct(); f <- Event(time, status) ~ a + z
  joint <- sx_model("cifreg_binom", exposure = "a"); expect_output(print(joint), "joint binomial, RR of a")
  cm <- compare_models(f, d, times = c(3, 5), folds = 3, seed = 1, rng = "core", models = list(joint, sx_model("pseudo_glm", link = "cloglog"), sx_model("fg")))
  expect_true(all(is.finite(cm@table$brier_cv)))
  fit <- cifreg_binom(Event(time, status) ~ z, d, time = c(3, 5), exposure = "a")
  expect_equal(predict(joint(f, d, times = c(3, 5)), d), predict(fit, d))                       # the exposure is taken out of the formula
  expect_equal(coef(sx_model("cifreg_binom")(f, d, cause = 2, times = 4)), coef(cifreg_binom(f, d, time = 4, cause = 2)))
  expect_error(sx_model("cifreg_binom")(f, d, times = c(3, 5)), "model of one time")
  expect_error(sx_model("pseudo_glm")(f, d), "needs times")
  sc <- model_scan(f, d, times = c(3, 5), folds = 3, seed = 1, rng = "core", families = "fg", models = list(joint))
  row <- sc@table[sc@table$model == "joint binomial, RR of a", ]
  expect_true(is.na(row$ibs_cv) && is.finite(row$auc_cv) && is.finite(row$calib_cv))
  expect_output(print(sc), "No integrated score and no rank for joint binomial, RR of a")
  for (w in c("ranking", "fit", "brier", "calibration")) { grDevices::pdf(NULL); expect_no_error(plot(sc, w)); grDevices::dev.off() }
  expect_error(term_value(fit), "no likelihood to compare models with")
})

test_that("model_guide() proposes cifreg_binom() when subdistribution hazards are not proportional", {
  set.seed(22); n <- 500L; a <- rep(0:1, length.out = n); x <- rnorm(n)
  u1 <- ifelse(a == 1, 3 * rweibull(n, 3), 3 * rweibull(n, 0.6)); u2 <- rexp(n, 0.1); cens <- runif(n, 2, 9); tm <- pmin(u1, u2, cens)
  d <- data.frame(time = tm, s = ifelse(tm == cens, 0L, ifelse(tm == u1, 1L, 2L)), arm = c("old", "new")[a + 1L], x = x)
  g <- model_guide(Event(time, s) ~ arm + x, d, goal = "effect", estimand = "risk", horizon = 4)
  m <- g@models
  expect_identical(m$role[match(c("cifreg_binom", "fg"), m$model)], c("recommended", "alternative"))
  expect_match(m$call[m$model == "cifreg_binom"], "~ x, data = d, time = 4, exposure = \"arm\"", fixed = TRUE)
  expect_s3_class(as.data.frame(eval(str2lang(m$call[m$model == "cifreg_binom"]))), "data.frame")
  p <- model_guide(Event(time, s) ~ arm + x, d, goal = "prediction", estimand = "risk", horizon = 4)@models
  expect_false("recommended" %in% p$role[p$model == "cifreg_binom"])
})

test_that("adjusted_risk() standardises cifreg_binom() models", {
  d <- data_ct(); one <- cifreg_binom(Event(time, status) ~ a + z, d, time = 5); joint <- cifreg_binom(Event(time, status) ~ z, d, time = c(3, 5), exposure = "a")
  r <- adjusted_risk(one, d, "a", B = 0); set <- function(l) { x <- d; x$a[] <- l; x }
  expect_equal(r@risk$risk, c(mean(predict(one, set("c"))), mean(predict(one, set("t")))), tolerance = 1e-12)
  # delta method and variation of the covariates, by hand
  p <- lapply(c("c", "t"), function(l) as.double(predict(one, set(l)))); D <- unname(residuals(one))
  U <- sapply(1:2, function(k) { X <- cbind(1, k == 2, d$z); (p[[k]] - mean(p[[k]])) / nrow(d) + D %*% colMeans(p[[k]] * (1 - p[[k]]) * X) })
  expect_equal(r@risk$se, sqrt(colSums(U^2)), tolerance = 1e-10); expect_equal(r@contrast$se, sqrt(sum((U[, 2] - U[, 1])^2)), tolerance = 1e-10)
  j <- adjusted_risk(joint, d, "a", cause = 2, B = 0)
  expect_equal(j@risk$risk[j@risk$level == "t"], unname(colMeans(predict(joint, set("t"), cause = 2))), tolerance = 1e-12); expect_true(all(j@risk$se > 0))
  sum12 <- j@risk$risk + adjusted_risk(joint, d, "a", B = 0)@risk$risk; expect_true(all(sum12 < 1))
  cl <- adjusted_risk(cifreg_binom(Event(time, status) ~ a + z + cluster(id), d, time = 5), d, "a", B = 0); expect_equal(cl@risk$risk, r@risk$risk); expect_false(isTRUE(all.equal(cl@risk$se, r@risk$se)))
  expect_true(all(is.na(adjusted_risk(one, d, "a", B = 0, estimand = "overlap")@risk$se)))
  b <- adjusted_risk(joint, d, "a", B = 100, seed = 1, rng = "core"); a <- adjusted_risk(joint, d, "a", B = 0)
  expect_true(all(b@risk$se / a@risk$se > 0.7 & b@risk$se / a@risk$se < 1.4))
  expect_error(adjusted_risk(joint, d, "a", times = 4, B = 0), "at times 3, 5 only", fixed = TRUE); expect_error(adjusted_risk(joint, d, "a", cause = 3, B = 0), "between 1 and 2")
  expect_error(adjusted_risk(one, d, "a", method = "aiptw", B = 0), "aiptw"); expect_error(adjusted_risk(pseudo_glm(Event(time, status) ~ a, d, times = 5), d, "a", B = 0), "cifreg_binom")
  expect_output(print(sx_references(j)), "Tanaka")
  # few subjects at risk at the last time: no solution, no standardised risks
  p <- transform(subset(survival::pbc, !is.na(trt)), years = time / 365.25, swelling = ifelse(edema > 0, "yes", "no"))
  none <- cifreg_binom(Event(years, status) ~ age + log(bili) + albumin + log(protime), p, time = c(5, 10), exposure = "swelling", constant = FALSE)
  expect_false(none@converged); expect_error(adjusted_risk(none, p, "swelling", cause = 2, B = 0), "did not converge, so its risks cannot be standardised")
  x <- adjusted_risk(joint, d, "a", method = "both", B = 0); grDevices::pdf(NULL); on.exit(grDevices::dev.off())
  expect_no_error(plot(x)); expect_no_error(plot(x, method = "gformula", interval = FALSE, legend = FALSE, title = "T", xlab = NULL))
  if (requireNamespace("ggplot2", quietly = TRUE)) { g <- ggplot2::autoplot(x); expect_s3_class(g, "ggplot"); expect_no_error(ggplot2::ggplot_build(g)) }
})
