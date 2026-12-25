"""Forests in the functions of the other stages against R (golden/p6_links.json, written by tools/export_golden_p6_links.R): assessment, concordance, ROC curves, adjusted risks, coherent incidences,
predictive bounds, comparisons and scans, with the refusals."""
import json
import os
import re
import warnings
from pathlib import Path

import numpy as np
import pytest

import survx
from survx import SurvXError

GOLDEN = Path(os.environ.get("SURVX_GOLDEN_P6_LINKS", Path(__file__).parent / "golden" / "p6_links.json"))
DOC = json.loads(GOLDEN.read_text(encoding="utf-8")) if GOLDEN.exists() else {"cases": {}, "data": {"x": []}}
pytestmark = pytest.mark.skipif(not DOC["cases"], reason="no golden file")
D = {k: np.array(v) for k, v in DOC["data"].items()}
N, TT = len(D["x"]), [0.3, 0.8]
FORMULA = dict(survival="Event(time, st) ~ x + z + arm", competing="Event(time, s) ~ x + z + arm", entry="Event(time, st, entry = start) ~ x + z + arm", trained="Event(time, s) ~ x + z + arm", regression="y ~ x + z", pseudo="Event(time, s) ~ x + z")
FITS = {}


def rows(i):
    return {k: v[i] for k, v in D.items()}


def fit(name):
    if name not in FITS:
        FITS[name] = survx.rforest(FORMULA[name], rows(slice(0, N // 2)) if name == "trained" else D, ntree=50, rng=5, **({"pseudo_time": 0.5} if name == "pseudo" else {}))
    return FITS[name]


def concordance(v):
    return {k: [getattr(v, k)] for k in ("concordance", "se", "lower", "upper")}


def adjusted(f, **a):
    return survx.adjusted_risk(f, D, "arm", times=TT, **a).to_frame()


CALLS = dict(assess=lambda f: survx.assess(f, data=D, times=TT).to_frame(), assess2=lambda f: survx.assess(f, data=D, times=TT, cause=2).to_frame(), landmark=lambda f: survx.assess(f, data=D, times=0.8, landmark=0.2).to_frame(),
             cindex=lambda f: concordance(survx.cindex(f)), cindex_new=lambda f: concordance(survx.cindex(f, newdata=D, times=0.5, method="uno")), roc=lambda f: survx.roc_curve(f, data=D, times=TT).auc,
             gformula=lambda f: adjusted(f, B=0), ipw=lambda f: adjusted(f, method="ipw", B=0), aiptw=lambda f: adjusted(f, method="aiptw", B=0), boot=lambda f: adjusted(f, B=20, rng=3),
             coherent=lambda f: survx.cif_coherent(f, newdata=rows(slice(0, 5)), times=TT).estimates, bound=lambda f: survx.predictive_bound(f, rows(slice(N // 2, None)), horizon=1).to_frame())


def same(got, want, drop=()):
    names = [k for k in want if k not in drop]
    have = list(getattr(got, "names", None) or got)
    assert [k for k in have if k not in drop] == names
    for k in names:
        w, g = want[k] if isinstance(want[k], list) else [want[k]], np.asarray(got[k])
        if any(isinstance(v, str) for v in w):
            assert [None if v is None or v != v else str(v) for v in g.tolist()] == [None if v is None else str(v) for v in w], k
        else:
            np.testing.assert_allclose(g.astype(float), np.array(w, dtype=float), rtol=1e-9, atol=1e-9, err_msg=k)


def words(text):
    """A message in one form for both languages."""
    text = re.sub(r"\s*=\s*", "=", " ".join(text.split()).replace("TRUE", "True").replace("FALSE", "False").replace("NULL", "None"))
    return re.sub(r"c\((.*?)\)", r"[\1]", text)


@pytest.mark.parametrize("call", CALLS)
@pytest.mark.parametrize("name", list(DOC["cases"]))
def test_the_calls_equal_r(name, call):
    want = DOC["cases"][name][call]
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        if "error" in want:
            with pytest.raises(SurvXError) as e:
                CALLS[call](fit(name))
            assert words(str(e.value)) == words(want["error"])
        else:
            same(CALLS[call](fit(name)), want)


@pytest.mark.parametrize("what", ["compare", "scan", "full"])
def test_comparisons_and_scans_equal_r(what):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        if what == "compare":
            f = survx.compare_models("Event(time, s) ~ x + z", D, models=[survx.sx_model("rforest", ntree=40, rng=1), survx.sx_model("fg")], times=TT, folds=3, rng=4)
        elif what == "scan":
            f = survx.model_scan("Event(time, st) ~ x + z", D, families=["rforest", "cox"], times=0.5, folds=3, rng=4)
        else:
            f = survx.model_scan("Event(time, s) ~ x + z", D, families="rforest", depth="full", times=0.5, folds=3, rng=4)
    want = DOC[what]
    same(f.table, want["table"])
    fix = lambda v: words(v).replace('as.data.frame(x, what="differences")', 'x.to_frame(what="differences")').replace("(see ?compare_models)", "(see the help of compare_models)")
    assert [words(v) for v in repr(f).split("\n")] == [fix(v) for v in want["print"]]
