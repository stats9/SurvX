# Validation of the Python package

The comparisons reported in the README files and in the article on the Python package.

| Program | What it does |
| --- | --- |
| `validate_python.py` | all of the following with one command and one report; an interrupted run continues |
| `article/case_study.py` | the analyses of the R article in Python, compared number by number with R (`article/case_study.R`) |
| `python_oracles/compare.py` | accuracy and time against published Python packages |
| `python_oracles/stability.py` | the same on hard data: extreme units, few events, ties, separation |
| `python_oracles/features.py` | which package has a function for which task |
| `python_oracles/gray_size.py`, `python_oracles/sklearn_layer.py` | size of Gray's test; the estimators of `survx.sklearn` |
| `python_oracles/cif_plot_hard.py`, `python_oracles/dist_plot_hard.py` | figures on hard data |
| `identities/` | the same analysis written in two ways |
| `softwarex/` | example, tables and figures of the article |

    pip install "./python[test,pandas]" -r validation/python_oracles/requirements.txt
    python validation/validate_python.py --level quick --run jss2026        # a few minutes
    python validation/validate_python.py --level article --run jss2026      # complete
    python validation/softwarex/make_results.py

The results that are reported come from the run `jss2026` of 2026-12-25 on one computer (Windows 11, Python 3.14.8):
`article/results/jss2026/python/REPORT.md`, `python_packages.csv` and `python_features.csv`; the results of R for the case study are in
`article/results/jss2026/R/article/`. A new run under the same name replaces them; under another name the case study needs the results of
`article/case_study.R` in `article/results/<name>/R/article/`. The stored results of R that the test suite repeats are in `python/tests/golden/`.
Times differ between computers.
