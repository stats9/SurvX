# Guard rail (plan R7): Fine-Gray fits of different causes can give cumulative incidences that add up to more than 1.
test_that("cif_data warns when Fine-Gray CIFs of the causes add up to more than 1", {
  set.seed(1); n <- 300; x <- rnorm(n)
  t1 <- rexp(n, 0.3 * exp(0.8 * x)); t2 <- rexp(n, 0.3 * exp(0.8 * x)); cn <- runif(n, 0, 6)
  time <- pmin(t1, t2, cn); status <- ifelse(cn < pmin(t1, t2), 0, ifelse(t1 < t2, 1, 2))
  d <- data.frame(time, status, x)
  f <- fg(Event(time, status) ~ x, d, cause = 1)
  expect_warning(cif_data(f, newdata = data.frame(x = 4), conf.int = FALSE), "add up to more than 1")
  expect_warning(cif_data(f, newdata = data.frame(x = 0), conf.int = FALSE), NA)
  expect_warning(cif_data(f, newdata = data.frame(x = 4), cause = 1, conf.int = FALSE), NA)   # one cause: nothing to add
})
