"""Which models and which inputs the evaluators accept, and that a wrong input is named and not scored in silence (validation/evaluators)."""
import warnings

import numpy as np
import pandas as pd
import pytest

import survx as S

g = np.random.default_rng(11); n = 240
D = pd.DataFrame(dict(x=g.normal(size=n), z=g.integers(0, 2, n), g=np.tile(["a", "b"], n // 2), o=g.normal(0, 0.5, n), w=np.tile([1.0, 2.0, 3.0], n // 3)))
t1, t2, cc = g.exponential(1 / (0.25 * np.exp(0.9 * D.x + D.o))), g.exponential(10, n), g.uniform(1, 9, n)
D["time"] = np.minimum(np.minimum(t1, t2), cc); D["status"] = np.where(D.time == cc, 0, np.where(t1 < t2, 1, 2)); D["ev"] = (D.status == 1).astype(int)


def said(f):
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        v = f()
    return v, "\n".join(str(k.message) for k in w)


class Own:
    """A model written by the user."""
    how = staticmethod(lambda p: p)

    def __init__(self, d):
        self.rate = d["ev"].sum() / d["time"].sum()

    def predict(self, newdata, times, cause=1):
        return self.how(1 - np.exp(-self.rate * np.outer(np.exp(0.6 * np.asarray(newdata["x"])), times)))


def kind(f):
    return lambda formula, data: type("Own", (Own,), {"how": staticmethod(f)})(data)


def cmp(m):
    return S.compare_models("Event(time, ev) ~ x + z", D, models={"mine": m, "cox": S.sx_model("cox")}, times=[3], folds=2, rng=1)


one = lambda f, **k: S.assess(f, **{**dict(time="time", status="ev", data=D, times=[3]), **k})


def test_a_class_of_the_user_is_read_alike():
    fit = Own(D); a = one(fit).table; b = S.assess(S.risk_input(fit.predict(D, [3]), times=[3]), time=D.time, status=D.ev).table; k = cmp(kind(lambda p: p)).table
    for c in ("auc", "brier"):
        assert a[c][0] == pytest.approx(b[c][0], abs=1e-14) and k[c][0] == pytest.approx(a[c][0], abs=1e-14)
    s = S.model_scan("Event(time, ev) ~ x + z", D, times=[3], folds=2, rng=1, families="none", models={"mine": lambda formula, data: Own(data)})
    assert "mine" in list(s.table["model"])


def test_lifelines_gives_the_numbers_of_the_core():
    lifelines = pytest.importorskip("lifelines")
    fit = lambda formula, data: lifelines.CoxPHFitter().fit(data[["x", "z", "time", "ev"]], "time", "ev")
    k = cmp(fit).table
    assert k["auc"][0] == pytest.approx(k["auc"][1], abs=1e-6) and one(fit(None, D)).table["auc"][0] == pytest.approx(k["auc"][0], abs=1e-12)


def test_survival_probabilities_and_a_status_coded_1_2_are_named():
    P = np.asarray(S.cox("Event(time, ev) ~ x", D).predict(D, times=[1, 3], type="survival")); r = lambda p, t, s=D.ev: said(lambda: S.assess(S.risk_input(p, times=t), time=D.time, status=s))
    v, text = r(P[:, 1], [3]); assert "below 0.5" in text and any("LOWER" in str(k) for k in v.notes)
    assert "decreases with time" in r(P, [1, 3])[1]
    assert "model 'mine': the AUC" in said(lambda: cmp(kind(lambda p: 1 - p)))[1]
    assert "status - 1" in r(1 - P[:, 1], [3], D.ev + 1)[1]
    assert r(1 - P, [1, 3])[1] == ""


def test_one_type_of_event_on_a_competing_outcome_is_named():
    assert "one type of event" in said(lambda: one(S.cox("Event(time, ev) ~ x", D), status="status"))[1]
    assert said(lambda: S.assess(S.csc("Event(time, status) ~ x", D), data=D, times=[3]))[1] == ""
    f = lambda formula, data: S.cox("Event(time, ev) ~ x", data)
    assert "model 'mine': the model was fitted with one type" in said(lambda: S.compare_models("Event(time, status) ~ x", D, models={"mine": f, "csc": S.sx_model("csc")}, times=[3], folds=1))[1]
    ps = lambda formula, data=D: S.pseudo_glm(formula, data, times=[3], type="survival", link="logit")
    with pytest.raises(S.InvalidInputError, match="cuminc"):
        S.assess(ps("Event(time, status) ~ x"), data=D, times=[3])
    s = ps("Event(time, ev) ~ x"); r = 1 - np.asarray(s.predict(D, times=[3])).ravel(); auc = S.assess(s, data=D, times=[3]).table["auc"][0]
    assert auc == pytest.approx(S.assess(S.risk_input(r, times=[3]), time=D.time, status=D.ev).table["auc"][0], abs=1e-14)
    assert S.cindex(s, newdata=D, times=[3]).concordance == pytest.approx(S.cindex(r, D.time, D.ev).concordance, abs=1e-14)
    assert S.compare_models("Event(time, ev) ~ x", D, models={"s": ps}, times=[3], folds=1).table["auc"][0] == pytest.approx(auc, abs=1e-14)


@pytest.mark.parametrize("rhs, weights", [("x + strata(g)", False), ("x", True)])
def test_the_risk_after_a_landmark_of_fg(rhs, weights):
    m = lambda formula, data: S.fg(f"Event(time, status) ~ {rhs}", data, **({"weights": data["w"]} if weights else {}))
    k = S.compare_models("Event(time, status) ~ x + g + w", D, models={"mine": m}, times=[2], folds=1, landmark=1).table
    assert one(m(None, D), status="status", times=[2], landmark=1).table["auc"][0] == pytest.approx(k["auc"][0], abs=1e-14)


def test_warnings_of_the_folds_are_not_shown():
    one_risk = kind(lambda p: (warnings.warn("said by the model"), p)[1])
    assert said(lambda: S.model_scan("Event(time, ev) ~ x", D, times=[3], folds=3, rng=1, families="none", models={"mine": one_risk}))[1].count("said by the model") <= 1


def test_inputs():
    M = D.copy(); M.loc[:3, "x"] = np.nan; f = S.cox("Event(time, ev) ~ x + z", D); a = one(f, data=M)
    assert a.n == n - 4 and any("4 subjects" in str(k) for k in a.notes) and a.table["auc"][0] == S.assess(f, data=M, times=[3]).table["auc"][0]
    with pytest.raises(S.InvalidTypeError, match="must be numeric"):
        one(f, time=D.time.astype(str))
    with pytest.raises(S.InvalidTypeError, match="two arguments"):
        cmp(lambda data: f)
    assert "did not return a fitted model" in said(lambda: cmp(lambda formula, data: 1))[1]
    assert "not a numeric matrix" in said(lambda: cmp(kind(lambda p: {"a": 1})))[1]
    P = np.asarray(f.predict(D, times=[1, 3], type="survival"))
    with pytest.raises(S.InvalidInputError, match="transposed"):
        one(f, times=[1, 3], predict=lambda object, newdata: 1 - P.T)

    class NoTimes(Own):
        def predict(self, newdata):
            return super().predict(newdata, [3])
    assert "no method predict(newdata, times, cause)" in said(lambda: cmp(lambda formula, data: NoTimes(data)))[1]
    with pytest.raises(S.InvalidTypeError, match="Event\\(time, status\\) ~ lp"):
        one(NoTimes(D))
