# new data after strata()/cluster()/frailty() terms are dropped from the terms object (stats::drop.terms keeps "predvars" by the
# position of the term, not of the variable; .sx_drop_terms repairs it). With the training data as new data, newX must give X.

methods::setClass("SpecialsFit", representation(X = "ANY", terms = "ANY", xlevels = "ANY", contrasts = "ANY"))

specials_data <- function(n = 40, seed = 11) {
  set.seed(seed)
  data.frame(time = rexp(n, 0.2) + 0.1, status = rep(c(1, 0, 1), length.out = n), age = round(rnorm(n, 60, 10), 1),
             w = round(rnorm(n), 2), sex = rep(c("f", "m"), length.out = n), site = rep(c("a", "b", "c", "d"), length.out = n),
             stringsAsFactors = FALSE)
}

test_that("new-data design matrices are right when terms and variables are in a different order", {
  d <- specials_data()
  for (rhs in c("age:sex + strata(site) + w", "age:sex + strata(site) + splines::ns(w, 3)", "strata(site) + sex:age",
                "age:sex + w + strata(site)")) {
    f <- stats::as.formula(paste("Event(time, status) ~", rhs))
    fit <- .sx_frame(f, d, specials_ok = TRUE)
    obj <- methods::new("SpecialsFit", X = fit$X, terms = fit$terms, xlevels = fit$xlevels, contrasts = fit$contrasts)
    X2 <- .sx_newX(obj, d)
    expect_identical(colnames(X2), colnames(fit$X), info = rhs)
    expect_equal(as.numeric(X2), as.numeric(fit$X), info = rhs)
  }
})

test_that(".sx_drop_terms keeps predvars and dataClasses by variable", {
  tt <- stats::terms(y ~ age:sex + strata(site) + w, specials = "strata")
  attr(tt, "predvars") <- attr(tt, "variables")
  new <- .sx_drop_terms(tt, 1L, keep.response = TRUE)
  expect_identical(vapply(as.list(attr(new, "predvars"))[-1L], deparse, ""), vapply(as.list(attr(new, "variables"))[-1L], deparse, ""))
})
