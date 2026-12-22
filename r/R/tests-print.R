# Printing of the results of the test functions: logrank_test(), gray_test(), pepe_mori_test(), fixed_time_test(),
# area_test() and rmtl_test(). The object stays a list, so that its elements are read as before; the bootstrap
# replicates and the record used by methods_used() are not printed.

.sx_test <- function(x) {
  class(x) <- "SurvXTest"
  x
}

#' @export
print.SurvXTest <- function(x, digits = 4L, ...) {
  num <- function(v) format(signif(v, digits))
  pval <- function(p) if (is.na(p)) "not computed" else format.pval(p, digits = digits, eps = 1e-4)
  cat(x$method, "\n", sep = "")
  if (!is.null(x$cause)) cat("  cause:", x$cause, "\n")
  if (!is.null(x$t0)) cat("  time t0:", num(x$t0), "\n")
  if (!is.null(x$statistic))
    cat("  statistic = ", paste(num(x$statistic), collapse = ", "), if (!is.null(x$df)) paste0(" on ", x$df, " df"),
        if (length(x$p.value) == 1L) paste0(", p = ", pval(x$p.value)), "\n", sep = "")
  if (!is.null(x$observed)) {
    cat("\n")
    print(data.frame(group = names(x$observed), observed = as.vector(x$observed), expected = num(as.vector(x$expected))),
          row.names = FALSE)
  }
  if (!is.null(x$estimates)) {
    cat("\n")
    print(x$estimates, row.names = FALSE, digits = digits)
  }
  if (!is.null(x$z))                    # Pepe and Mori test
    cat("  difference of the weighted areas = ", num(x$estimate), " (se ", num(x$se), "), integrated up to ", num(x$tau),
        "; groups ", paste(x$groups, collapse = " and "), "\n", sep = "")
  if (!is.null(x$interval))             # area between the curves
    cat("  integrated from ", num(x$interval[1L]), " to ", num(x$interval[2L]), "; ", x$B, " bootstrap replicates (",
        x$multiplier, " multipliers)\n", sep = "")
  if (!is.null(x$difference)) {         # restricted mean times lost
    cat("\n  restricted mean time lost:\n")
    print(signif(x$estimate, digits))
    level <- paste0(format(100 * x$level), "% interval")
    if (length(x$tau) == 1L) {
      cat("  difference = ", num(x$difference), " (se ", num(x$se), "), ", level, " ", num(x$conf.int[1L]), " to ",
          num(x$conf.int[2L]), "\n", sep = "")
    } else {
      cat("\n  difference at each horizon (", level, "s):\n", sep = "")
      print(x$by_tau, row.names = FALSE, digits = digits)
      if (!is.null(x$max_z))
        cat("  largest |z| = ", num(x$max_z$statistic), ", p = ", pval(x$max_z$p.value), " (", x$max_z$B,
            " simulated draws); critical value of the simultaneous bands ", num(x$max_z$critical), "\n", sep = "")
    }
  }
  invisible(x)
}
