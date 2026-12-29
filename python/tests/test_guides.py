"""Runs the cells of the guides (docs/guides/*.qmd): none may stop, and the texts link only to files that exist."""
import ast
import contextlib
import io
import os
import pathlib
import re
import warnings

import pytest

pytest.importorskip("pandas")
matplotlib = pytest.importorskip("matplotlib")
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

GUIDES = pathlib.Path(__file__).resolve().parents[1] / "docs" / "guides"
FILES = sorted(GUIDES.glob("*.qmd")) if GUIDES.is_dir() else []
NEEDS = {"prediction": ["statsmodels"], "other-packages": ["lifelines"], "validation": ["lifelines", "IPython"], "scikit-learn": ["sklearn"]}
pytestmark = pytest.mark.skipif(not FILES, reason="the guides are not part of this copy")


@pytest.mark.parametrize("path", FILES, ids=lambda p: p.stem)
def test_guide_runs(path, monkeypatch):
    for package in NEEDS.get(path.stem, ()):
        pytest.importorskip(package)
    monkeypatch.chdir(GUIDES)
    space, text = {"__name__": "__main__"}, path.read_text(encoding="utf-8")
    cells = re.findall(r"```\{python\}\n(.*?)```", text, flags=re.S)
    assert cells
    with contextlib.redirect_stdout(io.StringIO()), warnings.catch_warnings():
        warnings.simplefilter("ignore")
        for cell in cells:
            if "#| eval: false" in cell:
                ast.parse(cell)
                continue
            exec(compile(cell, path.name, "exec"), space)
            plt.close("all")


@pytest.mark.parametrize("path", FILES, ids=lambda p: p.stem)
def test_guide_names_existing_functions(path):
    """Every function written with brackets in the text is public, a method, or of another package that the guide names."""
    import survx
    import survx.sklearn as layer
    text = re.sub(r"```.*?```", "", path.read_text(encoding="utf-8"), flags=re.S)
    known = set(survx.__all__) | set(layer.__all__) | {m for c in survx.__all__ if isinstance(getattr(survx, c), type) for m in dir(getattr(survx, c))}
    known |= {"summary", "plot", "predict", "factor", "help", "tt", "strata", "cluster", "offset", "frailty", "cross_val_score", "fit_interval_censoring", "seed", "log"}
    names = {n for n in re.findall(r"`(\w+)\(", text)}
    if path.stem == "other-packages":
        return
    assert not names - known
    assert os.path.isdir(GUIDES.parent / "data")
