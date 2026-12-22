## Resubmission

This is a resubmission. In reply to the comments of the review of 2026-11-21:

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

Local, Windows 11, R 4.6.2 (2026-12-22): `R CMD check --as-cran` gives 0 errors, 0 warnings and 1 note ("New submission"). The
results of the other platforms (Ubuntu release and devel, macOS release, Windows, from the continuous-integration runs) are to be added
from their runs of the resubmitted version.

## Notes for the reviewers

* The package uses `.C()` registered routines (see `src/init.cpp`); all inputs are validated in R and again in C++.
* The methods were compared with established reference implementations (survival, cmprsk, riskRegression, flexsurv,
  flexsurvcure, frailtyEM, icenReg, randomForestSRC and others); the comparison is described in the README of the
  GitHub repository and in the vignette `validation`.
