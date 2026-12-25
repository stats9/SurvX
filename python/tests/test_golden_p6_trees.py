"""forest_tree(), representative_tree(), causal_forest() and average_effect() against R (golden/p6_trees.json, written by tools/export_golden_p6_trees.R)."""
import json
import os
import warnings
from pathlib import Path

import numpy as np
import pytest

import survx

GOLDEN = Path(os.environ.get("SURVX_GOLDEN_P6_TREES", Path(__file__).parent / "golden" / "p6_trees.json"))
DOC = json.loads(GOLDEN.read_text(encoding="utf-8")) if GOLDEN.exists() else {"trees": {}, "causal": {}}
pytestmark = pytest.mark.skipif(not DOC["trees"], reason="no golden file")
FITS = {}


def frame(raw):
    pd = pytest.importorskip("pandas")
    d = pd.DataFrame(raw)
    for k in ("g", "k", "arm"):
        d[k] = pd.Categorical(d[k], categories=sorted(set(DOC["data"][k])))
    return d


def close(a, b, tol=1e-9):
    a, b = np.asarray(a), np.array(b if isinstance(b, list) else [b], dtype=object)
    if a.dtype.kind in "OU":
        assert list(a.reshape(-1)) == list(b)
        return
    np.testing.assert_allclose(a.astype(float).reshape(-1), b.astype(float), rtol=tol, atol=tol)


def text(v):
    return [k.rstrip() for k in v]


def texts(r):
    return {dict(ttl="title", main="title", sub="subtitle").get(k, k): v for k, v in r.items()}


@pytest.fixture(params=list(DOC["trees"]))
def tree(request):
    c = DOC["trees"][request.param]
    if request.param not in FITS:
        FITS[request.param] = survx.rforest(c["formula"], frame(DOC["data"]), ntree=25, nodesize=20, rng=9, **dict(c["args"]))
    return FITS[request.param], c


@pytest.fixture(params=list(DOC["causal"]))
def causal(request):
    c = DOC["causal"][request.param]
    if request.param not in FITS:
        d, args = frame(DOC["data"]), dict(c["args"])
        if "cluster" in args:
            args["cluster"] = DOC["data"][args["cluster"]]
        FITS[request.param] = survx.causal_forest(c["formula"], d[c["only"]] if c["only"] else d, c["treatment"], ntree=100, nuisance_trees=60, rng=9, **args)
    return FITS[request.param], c


def test_the_table_of_a_tree(tree):
    f, c = tree
    t = survx.forest_tree(f, **c["tree"])
    assert t.names == list(c["table"])
    for k, v in c["table"].items():
        close(t[k], [0 if x is None else x for x in v] if k in ("parent", "left", "right") else v)
    assert text(repr(t).split("\n")) == text(c["print"])
    if c["curves"]:
        cv = t.to_frame("curves")
        close([len(cv), cv["value"].sum()], c["curves"])


def test_representative_trees(tree):
    f, c = tree
    ask = {k: c["tree"].get(k) for k in ("times", "cause")}
    for k, r in c["reps"].items():
        t = survx.representative_tree(f, k, **ask)
        i = t.attrs["representative"]
        assert i["tree"] == r["tree"]
        close(i["mean_distance"], r["mean"])
        close(i["median_distance"], r["median"])
        close(i["error_tree"].values, r["error"])
        assert text(repr(t).split("\n")) == text(r["print"])
    new = survx.representative_tree(f, "d2", newdata=frame(DOC["new"]), matrix=True, cause=ask["cause"]).attrs["representative"]
    assert new["tree"] == c["new"]["tree"]
    close(new["dist"].sum(), c["new"]["dist"])


def test_figures_of_trees(tree):
    pytest.importorskip("matplotlib").use("Agg")
    import matplotlib.pyplot as plt
    f, c = tree
    t = survx.forest_tree(f, **c["tree"])
    for g, r in ((t.plot(), "full"), (t.plot(max_depth=1), "cut"), (survx.representative_tree(f, "d1").plot(), "rep")):
        r = c["figures"][r]["texts"]
        for k, v in texts(r).items():
            assert (g.texts[k].get_text().replace("\n", " ") if k in g.texts else "") == (v or ""), k
    plt.close("all")


def test_the_effects(causal):
    f, c = causal
    for k in ("e", "m", "num", "den", "tau"):
        close(getattr(f, k), c[k])
    close(f.variance, c["variance"], 1e-8)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        p, o = f.predict(frame(DOC["new"]), se_fit=True, level=0.9), f.predict(se_fit=True)
    assert list(p) == list(c["new"])
    for k, v in c["new"].items():
        close(p[k], v, 1e-8)
    close(o["se"], c["se"], 1e-8)


def test_the_average_effect(causal):
    f, c = causal
    for a, r in ((survx.average_effect(f), "effect"), (survx.average_effect(f, subset=[*range(30), 76], level=0.8), "part")):
        assert a.names == list(c[r])
        for k, v in c[r].items():
            close(a[k], v)


def test_prints_and_importance(causal):
    f, c = causal
    r = [k.replace('plot(x, "groups")', 'plot("groups")') for k in text(c["print"])]
    assert text(repr(f).split("\n")) == r
    assert text(str(f.summary()).split("\n")) == [k.replace('plot(x, "groups")', 'plot("groups")') for k in text(c["summary"])]
    i = survx.importance(f)
    close(i["importance"], c["importance"])
    assert text(repr(i).split("\n")) == text(c["imp_print"])
    assert list(f.to_frame().columns) == c["frame"]


def test_figures_of_effects(causal):
    pytest.importorskip("matplotlib").use("Agg")
    import matplotlib.pyplot as plt
    f, c = causal
    for what, r in c["figures"].items():
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            g = f.plot(what)
        for k, v in texts(r["texts"]).items():
            v = (v or "").replace('plot(x, "groups")', 'plot("groups")').replace("\n", " ")
            assert (g.texts[k].get_text().replace("\n", " ") if k in g.texts else "") == v, (what, k)
        plt.close("all")
