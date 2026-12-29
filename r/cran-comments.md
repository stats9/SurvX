## Resubmission

This is a resubmission, with the version number increased to 1.2.0. In reply to the comments of the review of 2026-11-21:

* References in the Description field are written as `Author (year) <doi:...>`, with the year in parentheses.
* `sx_references()` no longer writes to the console itself: it returns an object of class `SurvXReferences`
  whose `print()` method writes the references.
* Examples, vignettes and scripts in `inst/` restore `options()` and `par()` after changing them.
* Examples and vignettes use no more than 2 cores; the default number of workers of the scripts in `inst/` and
  `vignettes/precompute` is at most 2, and the tests use at most 2 threads on CRAN.
* The scripts in `inst/` write to the temporary directory of the session unless an output directory is given.
* Also changed: `report()` writes no file unless `file` is given; the minimal version of S7 is stated;
  packages used by the tests are listed in Suggests.

SurvX provides estimators, tests and regression models for survival and competing risks data, prediction
performance, random forests, ROC analysis, trial design and a simulator, in a C++ core without external C++
dependencies, with an S7 interface.

## Test environments and R CMD check results

`R CMD check --as-cran` of the submitted file on Windows 11 (local, R 4.6.2, 2026-12-29) gives 0 errors, 0 warnings and
1 note ("New submission"). The complete test suite, including the long-running files that are skipped on CRAN, passes there.

The same version was checked with GitHub Actions on 2026-12-29:

* `R CMD check --as-cran` on Windows Server and Ubuntu with R 4.6.2, and on Ubuntu with R-devel (2026-12-27 r91164):
  0 errors, 0 warnings and 1 note ("New submission");
* `R CMD check` with the complete test suite on macOS (arm64), Windows and Ubuntu with the current release of R, and on
  Ubuntu with R-devel: no error.

With the settings of CRAN the timed steps of these checks, without the manual, took 8.9 minutes on Windows and 5.4 (R 4.6.2) and 7.1 (R-devel)
on Ubuntu; the difference between the last two is mainly the speed of the machine. The C++ core was also run under the address and undefined-behaviour sanitizers, without a report.

## Notes for the reviewers

* The package uses `.C()` registered routines (see `src/init.cpp`); all inputs are validated in R and again in C++.
* Six vignettes are stored with their output to keep the check short; their sources and the program that makes them are in
  `vignettes/source`.
* The methods were compared with established reference implementations (survival, cmprsk, riskRegression, flexsurv,
  flexsurvcure, frailtyEM, icenReg, randomForestSRC and others); the comparison is described in the README of the
  GitHub repository and in the vignette `validation`.
