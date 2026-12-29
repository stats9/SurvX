# Results of the R package

Written by `Rscript tools/export_golden.R` (inputs and results; the version of SurvX is in each file) and kept in the repository.

| file | content | test |
|---|---|---|
| `stage1.json` | `Event`, `Interval`, tests, `rmst`, performance measures | `test_golden_stage1.py` |
| `stage2.json` | formulas, model frames, design matrices, new data | `test_golden_formula.py` |
| `p0.json` | every option of the performance measures, prints, references, messages | `test_golden_p0.py` |
| `p1.json` | curves, tests of incidence curves, times lost, `turnbull()` | `test_golden_p1.py` |
| `p2.json` | `cox()`, `fg()`, `frailty()`, `tt_effect()`, `anova()`, `update()`, messages (`Rscript tools/export_golden_p2.R`) | `test_golden_p2.py` |

`agreement_report.txt` lists the largest |difference| per function after each run of pytest. The interface of the R package (arguments,
defaults, classes) is in `../contract/api.json`, written by `Rscript tools/export_api.R` and checked with `--check`.
