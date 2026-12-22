Golden files written by `Rscript tools/export_golden.R` (inputs and results of the R package).
`stage1.json` is not in the repository until it is generated on a machine with R and SurvX installed.
`python/tests/test_golden_stage1.py` skips (and says so) when it is missing; with it present the test compares every
case and `agreement_report.txt` lists max |difference| per function after each pytest run.
