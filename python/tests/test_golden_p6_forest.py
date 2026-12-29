"""rforest() and its companions against R (golden/p6_forest.json, written by tools/export_golden_p6_forest.R): trees, predictions, errors, importance, partial dependence, prints and figures."""
import json
import os
import warnings
from pathlib import Path

import numpy as np
import pytest

import survx

GOLDEN = Path(os.environ.get("SURVX_GOLDEN_P6_FOREST", Path(__file__).parent / "golden" / "p6_forest.json"))
DOC = json.loads(GOLDEN.read_text(encoding="utf-8")) if GOLDEN.exists() else {"cases": {}, "se": {}, "data": {}}
pytestmark = pytest.mark.skipif(not DOC["cases"], reason="no golden file")


def frame(raw, new=False):
    pd = pytest.importorskip("pandas")
    d = pd.DataFrame(raw)
    lv = ["l", "m", "u"]
    d["o"] = pd.Categorical(d["o"] if new else [lv[k - 1] for k in d["o"]], categories=lv, ordered=True)
    for k in ("g", "k", "b"):
        d[k] = pd.Categorical(d[k], categories=sorted(set(DOC["data"][k])))
    d["xm"] = d["xm"].astype(float)
    return d


def grown(name, ntree=60):
    c = DOC["cases"][name]
    d, args = frame(DOC["data"]), dict(c["args"])
    if c["only"]:
        d = d[c["only"]]
    for k in ("id", "cluster", "weights"):
        if k in args:
            args[k] = DOC["data"][args[k]]
    return survx.rforest(c["formula"], d, ntree=ntree, rng=7, **args)


FITS = {}


@pytest.fixture(params=list(DOC["cases"]))
def case(request):
    if request.param not in FITS:
        FITS[request.param] = grown(request.param)
    return FITS[request.param], DOC["cases"][request.param]


def close(a, b, tol=1e-9):
    """b: nested lists of R, null for a missing value."""
    if isinstance(b, dict):
        assert set(k.replace("se.fit", "se") for k in b) == set(a), (list(b), list(a))
        for k, v in b.items():
            close(a[k], v, tol)
        return
    if isinstance(a, dict):                                          # one matrix per cause; in R an array
        close(np.stack([np.asarray(v) for v in a.values()], axis=-1), b, tol)
        return
    a = np.asarray(a)
    if a.dtype.kind in "OU":
        assert [None if v is None else str(v) for v in a.reshape(-1)] == list(np.atleast_1d(np.array(b, dtype=object)).reshape(-1))
        return
    b = np.array(b, dtype=float).reshape(-1)
    np.testing.assert_allclose(np.asarray(a, dtype=float).reshape(-1), b, rtol=tol, atol=tol)


def test_trees_errors_and_prints(case):
    f, c = case
    assert (f.family, f.splitrule, len(f.trees["var"])) == (c["family"], c["splitrule"], c["nodes"])
    close(np.nansum(f.trees["cut"]), c["cut"] if c["cut"] is not None else np.nansum(f.trees["cut"]))
    if f.oob is not None:
        close(f.oob, c["oob"])
        assert f.error.names == list(c["error"])
        close(f.error.values, list(c["error"].values()))
    if f.time is not None:
        close(f.grid, c["grid"])
    text = lambda v: [k.rstrip() for k in v]
    assert text(repr(f).split("\n")) == text(c["print"])
    assert text(str(f.summary()).split("\n")) == text(c["summary"])


def test_predictions(case):
    f, c = case
    new, surv = frame(DOC["new"], True), f.family in ("survival", "competing")
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        for t, r in c["predict"].items():
            at = surv and t != "years_lost"
            close(f.predict(new, type=t, **({"times": [1, 0.3]} if at else {})), r["new"])
            if "oob" in r:
                close(f.predict(type=t, **({"times": 0.7} if at else {})), r["oob"])
        if "se" in c:
            close(f.predict(new, se_fit=True, **({"times": 0.5} if surv else {})), c["se"], 1e-7)


def test_companions(case):
    f, c = case
    m = survx.min_depth(f)
    close(m["depth"], c["depth"])
    close(m.attrs["threshold"], c["threshold"])
    P = survx.proximity(f)
    close([P.sum(), *P[0, 1:6]], c["proximity"])
    if "proximity_oob" in c:
        close(np.nansum(survx.proximity(f, oob=True)), c["proximity_oob"])
    for t, v in c.get("importance", {}).items():
        close(survx.importance(f, type=t)["importance"], v)
    if "single" in c:
        close(survx.importance(f, ensemble=False, rng=3)["importance"], c["single"])
        assert [k.rstrip() for k in repr(survx.importance(f)).split("\n")] == [k.rstrip() for k in c["imp_print"]]
    if "brier" in c:
        close(survx.importance(f, measure="brier")["importance"], c["brier"])
    if "partial" in c:
        p = survx.partial_dependence(f, f.covariates[0], ice=True, ngrid=6, max_ice=20)
        close(p.average, c["partial"]["average"])
        close([p.ice.sum(), *p.ice.shape], c["partial"]["ice"])
        assert p.ylab == c["partial"]["ylab"]
        assert [k.rstrip() for k in repr(p).split("\n")] == [k.rstrip() for k in c["partial"]["print"]]
        close(survx.partial_dependence(f, f.covariates[:2], ngrid=4)._table()["value"], c["surface"])


def test_figures(case):
    """The texts of every figure, and which figures are refused."""
    pytest.importorskip("matplotlib")
    from survx._plot._forests import forest_figure
    f, c = case
    for what, r in c["figures"].items():
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            try:
                g = forest_figure(f, what, None, None, None, None, None, None, 0.95, True, True, None)
            except survx.SurvXError as e:
                assert "error" in r, (what, str(e))
                assert str(e).replace('"', "").replace("=", " = ").replace("  ", " ") == r["error"].replace('"', ""), what
                continue
        assert "error" not in r, (what, r)
        t = {**r["texts"], "subtitle": r["texts"].get("sub")}
        for k in ("title", "subtitle", "xlab", "ylab", "caption"):
            assert (g.texts[k] or None) == (t.get(k) or None), (what, k)


@pytest.mark.parametrize("kind", list(DOC["se"]))
def test_standard_errors_of_the_importance(kind):
    f = grown({"subsample": "cr", "bootstrap": "reg", "weighted": "crw"}.get(kind, "surv"), 40)
    more = {"groups": dict(groups={"num": ["x", "z"], "rest": "g"}), "condition": dict(type="conditional", condition={"x": "z", "z": ["x", "g"]}), "weighted": dict(se="delete_d"),
            "bootstrap": dict(se="bootstrap", level=0.9)}.get(kind, dict(se=kind))
    v, r = survx.importance(f, B=12, **more), DOC["se"][kind]
    assert v.names == list(r)
    for k in r:
        close(v[k], r[k], 1e-8)
