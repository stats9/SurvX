"""A model that did not converge is named once by every function that computes something from it (R: test-convergence-warning.R); the checks of model_scan(); the warning of
predictive_bound() about the outcome model."""
import warnings

import numpy as np
import pytest

import survx

pytest.importorskip("matplotlib").use("Agg")
CR, ONE = "Event(time, status) ~ x + g", "Event(time, any) ~ x + g"


@pytest.fixture(scope="module")
def d():
    r = np.random.default_rng(3)
    n = 300
    x = r.normal(size=n)
    a, b, c = r.exponential(1 / (0.3 * np.exp(0.8 * x))), r.exponential(1 / (0.2 * np.exp(-0.4 * x))), r.uniform(0, 8, n)
    status = np.where(c < np.minimum(a, b), 0, np.where(a < b, 1, 2))
    return {"x": x, "g": np.array(["a", "b"] * (n // 2)), "time": np.minimum(np.minimum(a, b), c), "status": status, "any": (status > 0).astype(int)}


@pytest.fixture(scope="module")
def bad(d):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return dict(cox=survx.cox(ONE, d, max_iter=1), csc=survx.csc(CR, d, max_iter=1), par_csc=survx.csc(CR, d, baseline="weibull", max_iter=1), fg=survx.fg(CR, d, max_iter=1),
                    directcif=survx.directcif(CR, d, max_iter=1), parsurv=survx.parsurv(ONE, d, max_iter=1), cure=survx.cure("Event(time, any) ~ x", d, max_iter=1),
                    binreg=survx.cifreg_binom(CR, d, time=2, max_iter=1), pseudo=survx.pseudo_glm(CR, d, times=2, max_iter=1))


def said(fn, word="did not converge"):
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        fn()
    return [str(v.message) for v in w if word in str(v.message)]


def test_predict_and_plot(d, bad):
    two = {k: v[:2] for k, v in d.items()}
    for name, m in bad.items():
        assert len(said(lambda: m.predict(two, times=2))) == 1, name
        assert len(said(lambda: m.plot())) == 1, name
    assert not said(lambda: survx.csc(CR, d).predict(two, times=2))
    assert len(said(lambda: [bad["csc"].predict(two, times=2) for _ in range(2)])) == 2           # two calls of the user


def test_functions_name_the_model(d, bad):
    good, two = survx.csc(CR, d), {k: v[:2] for k, v in d.items()}
    assert "models 'a', 'c' did not converge" in said(lambda: survx.assess({"a": bad["csc"], "b": good, "c": bad["fg"]}, data=d, times=2, cause=1))[0]
    assert "model 'm' did not converge" in said(lambda: survx.decision_curve({"m": bad["csc"]}, data=d, t=2))[0]
    assert "model 1 did not converge" in said(lambda: survx.cif_coherent(bad["fg"], survx.fg(CR, d, cause=2), newdata=two, times=2, interval=False))[0]
    half = {k: v[:150] for k, v in d.items()}
    assert "the model given as incidence did not converge" in said(lambda: survx.predictive_bound(good, half, horizon=3, incidence=bad["csc"]))[0]
    for fn in (lambda: survx.adjusted_risk(bad["csc"], d, "g", times=2, B=20, rng=1), lambda: survx.cif_data(bad["csc"], two, times=2, B=20, rng=1),
               lambda: bad["par_csc"].simulate(newdata=two, rng=1), lambda: survx.cindex(bad["cox"]), lambda: survx.roc_curve(bad["csc"], data=d, times=2, cause=1)):
        assert len(said(fn)) == 1
    assert not said(lambda: survx.compare_models(CR, d, models=[survx.sx_model("csc", max_iter=1), survx.sx_model("fg")], times=2, folds=2, rng=1))


def test_a_failed_call_leaves_no_trace(d, bad):
    with pytest.raises(survx.SurvXError):
        bad["csc"].predict({"x": [0.0]}, times=2)
    assert len(said(lambda: bad["csc"].predict({k: v[:2] for k, v in d.items()}, times=2))) == 1


def test_outcome_model_of_the_bound(d):
    fit, half = survx.csc(CR, {k: v[:150] for k, v in d.items()}), {k: v[150:] for k, v in d.items()}
    say = lambda **kw: said(lambda: survx.predictive_bound(fit, half, horizon=3, **kw), "also the outcome model")
    assert "the censoring model alone" in say()[0] and "a model that may be wrong there" in say(method="cor")[0]
    assert not say(method="ipcw") and not say(incidence=fit)
    assert not said(lambda: survx.predictive_bound(CR, d, horizon=3, split=0.5, rng=1), "also the outcome model")


def test_checks_of_the_scan():
    r = np.random.default_rng(5)
    n = 600
    x = r.normal(size=n)
    a, b, c = r.exponential(1 / (0.3 * np.exp(0.2 * x))), 1.5 * r.exponential(size=n) ** np.exp(0.8 * x), r.uniform(0, 6, n)       # the effect of x on cause 2 changes with time
    d = {"x": x, "time": np.minimum(np.minimum(a, b), c), "status": np.where(c < np.minimum(a, b), 0, np.where(a < b, 1, 2))}
    s = survx.model_scan("Event(time, status) ~ x", d, cause=2, families=["csc", "fg", "directcif", "cif_coherent", "rforest"], depth="quick", folds=2, rng=1)
    checks = dict(zip(s.table["model"], s.table["checks"]))
    assert all("PH doubtful" in checks[k] for k in ("Fine-Gray", "cause-specific Cox", "coherent Fine-Gray"))
    assert checks["random forest"] == "ok" and len(checks) > 6
    assert all(("constant effects not tested" in v) == (k.startswith("direct ") or k == "cause-specific Weibull") for k, v in checks.items())
    assert "not a finding" in " ".join(str(s).split()) and 'fits["coherent' not in str(s)
