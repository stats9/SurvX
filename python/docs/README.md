# Documentation of survx

* `guides/`: 19 executable guides (Quarto documents: text and Python cells), each starting from a question, with interpretation, limitations and references. They correspond to the
  vignettes of the R package; `other-packages.qmd`, `scikit-learn.qmd` and `validation.qmd` are written for Python.
* `precomputed/`: results of the simulation studies, written by `r/vignettes/precompute/*.R` (both packages call the same C++ library), and of the comparisons with other Python packages,
  written by `validation/python_oracles/export_guide.py`.
* `data/`: public data sets of the R packages survival (`colon`, `rotterdam`, `pbc`, `mgus2`, `veteran`, `lung`, `kidney`) and boot (`channing`), unchanged; their help pages describe
  the variables and sources.
* `build_reference.py`: writes `reference/`, one page per public function, from the docstrings.

Build the site into `_site/` (needs [Quarto](https://quarto.org) 1.4 or later and `pip install jupyter matplotlib pandas scikit-learn statsmodels lifelines`):

```sh
python build_reference.py
quarto render
```

The notebooks of the package (`src/survx/guides/`, `survx.guide()`) are made from the same texts by `python build_notebooks.py`; run it after a change of a guide. The cells of all guides are run by `python/tests/test_guides.py`.
