"""cindex(), decision_curve(), risk_input() and the register of assess(): against direct numpy code over all pairs and all thresholds, the figures, the
combinations with the models and the messages."""
import numpy as np
import pandas as pd
import pytest

import survx
from reference import aj_cif, km
from survx import SurvXError


@pytest.fixture(scope="module")
def d():
    g = np.random.default_rng(12)
    n = 150
    x = np.round(g.normal(size=n), 1)
    a, b, c = g.exponential(3 * np.exp(-0.7 * x)), g.exponential(6, n), g.uniform(1, 8, n)
    t = np.ceil(4 * np.minimum(np.minimum(a, b), c)) / 4
    return pd.DataFrame({"time": t, "status": np.where(c <= np.minimum(a, b), 0, np.where(a < b, 1, 2)), "x": x, "z": g.normal(size=n), "g": np.where(np.arange(n) % 2 == 0, "a", "b"),
                         "w": g.integers(1, 4, n).astype(float), "id": np.arange(n) // 3, "p": 1 / (1 + np.exp(0.5 - x))}).assign(event=lambda k: (k.status == 1).astype(int))


def before(t, s, at):
    """Kaplan-Meier estimate of the censoring distribution just before each time; events come before censorings at the same time."""
    out = np.ones(len(at))
    for u in np.unique(t[s == 0]):
        risk = np.sum(t > u) + np.sum((t == u) & (s == 0))
        out[at > u] *= 1 - np.sum((t == u) & (s == 0)) / risk
    return out


def pairs_by_hand(x, t, s, uno, tau=np.inf, exclude=False):
    """Harrell (Wolbers 2009) and Uno (Wolbers 2014, eqs. 3.2 and 3.4): the weighted numbers of concordant and tied pairs, and of all pairs."""
    G = before(t, s, t)
    after = lambda i: 1 - 0 if not uno else before(t, s, np.array([np.nextafter(t[i], np.inf)]))[0]
    con = tie = tot = 0.0
    for i in np.flatnonzero((s == 1) & (t <= tau)):
        for j in range(len(t)):
            if j == i:
                continue
            later = t[j] > t[i] or (t[j] == t[i] and s[j] == 0 and not exclude)
            other = s[j] > 1 and t[j] <= t[i]
            if not (later or other):
                continue
            w = 1.0 if not uno else 1 / (G[i] * G[j]) if other else 1 / (G[i] * (after(i) if exclude else G[i]))
            tot += w
            con += w * (x[i] > x[j])
            tie += w * (x[i] == x[j])
    return con, tie, tot


@pytest.mark.parametrize("status", ["event", "status"])
@pytest.mark.parametrize("uno", [False, True])
@pytest.mark.parametrize("exclude", [False, True])
@pytest.mark.parametrize("tau", [np.inf, 3.0])
def test_concordance_equals_the_sum_over_all_pairs(d, status, uno, exclude, tau):
    x, t, s = d.x.to_numpy(), d.time.to_numpy(), d[status].to_numpy()
    con, tie, tot = pairs_by_hand(x, t, s, uno, tau, exclude)
    r = survx.cindex(x, t, s, method="uno" if uno else "harrell", tau=tau, tied_censoring="exclude" if exclude else "control")
    assert r.concordance == pytest.approx((con + tie / 2) / tot, abs=1e-12)


def test_whole_number_weights_are_repeated_subjects(d):
    k = np.repeat(np.arange(len(d)), d.w.astype(int))
    r, many = survx.cindex(d.p, d.time, d.status, weights=d.w), survx.cindex(d.p[k], d.time[k], d.status[k])
    assert r.concordance == pytest.approx(many.concordance, abs=1e-12)
    a = survx.decision_curve(d.p, d.time, d.status, t=3, weights=d.w).table["net_benefit"]
    np.testing.assert_allclose(a, survx.decision_curve(d.p[k], d.time[k], d.status[k], t=3).table["net_benefit"], atol=1e-12)


def test_standard_error_is_that_of_the_jackknife(d):
    n, x, t, s = len(d), d.x.to_numpy(), d.time.to_numpy(), d.status.to_numpy()
    each = np.array([survx.cindex(np.delete(x, i), np.delete(t, i), np.delete(s, i)).concordance for i in range(n)])
    r = survx.cindex(x, t, s)
    assert r.se == pytest.approx(np.sqrt((n - 1) / n * np.sum((each - each.mean()) ** 2)), rel=0.02)
    c = survx.cindex(x, t, s, cluster=d.id)
    assert c.se == pytest.approx(np.sqrt(np.sum(np.bincount(d.id, r.dfbeta) ** 2)), rel=1e-10)


@pytest.mark.parametrize("status, cause", [("event", 1), ("status", 1), ("status", 2)])
def test_net_benefit_by_hand(d, status, cause):
    t, s, p, h = d.time.to_numpy(), d[status].to_numpy(), d.p.to_numpy(), 3.0
    dc = survx.decision_curve(p, t, s, t=h, cause=cause, thresholds=[0.2, 0.4, 0.6])
    hand = []
    for q in (0.2, 0.4, 0.6):
        k = p >= q
        F = aj_cif(t[k], s[k], cause, h)
        hand.append(k.mean() * (F - (1 - F) * q / (1 - q)))
    np.testing.assert_allclose(dc.table["net_benefit"][:3], hand, atol=1e-12)
    F = aj_cif(t, s, cause, h)
    np.testing.assert_allclose(dc.table["net_benefit"][3:6], [F - (1 - F) * q / (1 - q) for q in (0.2, 0.4, 0.6)], atol=1e-12)
    assert (dc.table["net_benefit"][6:] == 0).all()


def test_missing_rows_leave_all_sources_together(d):
    fit = survx.cox("Event(time, event) ~ x + z", d)
    gap = d.copy()
    gap.loc[:4, "z"] = np.nan
    used = d.iloc[5:]
    risk = 1 - fit.predict(used, times=2.0, type="survival").values.ravel()
    a = survx.decision_curve({"cox": fit, "rule": gap.p}, data=gap, t=2, weights=gap.w)
    b = survx.decision_curve({"cox": risk, "rule": used.p}, used.time, used.event, t=2, weights=used.w)
    assert a.n == len(used)
    np.testing.assert_allclose(a.table["net_benefit"], b.table["net_benefit"], atol=1e-14)
    assert survx.cindex(fit, newdata=gap, weights=gap.w).concordance == survx.cindex(fit, newdata=gap, weights="w").concordance


def test_curve_figure_and_its_layers(d):
    pytest.importorskip("matplotlib").use("Agg")
    import matplotlib.pyplot as plt
    dc = survx.decision_curve({"score": d.p, "half": d.p / 2}, d.time, d.status, t=3)
    f = dc.plot()
    assert [k.get_text() for k in f.legend.get_texts()] == ["score", "half", "treat all", "treat none"]
    assert f.texts["title"].get_text() == "Decision curve at time 3"
    f = dc.plot(reference=False, title="Own", caption=None, col=["#000000", "#D55E00"], legend=False)
    assert f.legend is None and len(f.ax.lines) == 2 and f.ax.lines[0].get_color() == "#000000"
    r = survx.risk_input(np.outer(d.p, [0.2, 0.4, 0.5, 0.8, 1.0]), [1, 2, 3, 4, 5])
    f = r.plot()
    assert len(np.atleast_1d(f.ax)) == 5
    b = f.plot_data()
    assert [b["count"][b["time"] == k].sum() for k in r.times] == [len(d)] * 5
    assert survx.risk_input(np.full(5, 0.3), 1).plot().plot_data()["count"].sum() == 5      # one value for all
    plt.close("all")


def test_the_classes_are_histogram_classes_closed_on_the_right():
    pytest.importorskip("matplotlib").use("Agg")
    v = np.array([0.0, 0.1, 0.1, 0.2, 0.2, 0.3, 0.4, 0.5])
    b = survx.risk_input(v, 1).plot().plot_data()
    low, high = np.asarray(b["lower"]), np.asarray(b["upper"])
    want = [np.sum((v > a + 1e-9) & (v <= c + 1e-9)) + (np.sum(v <= a + 1e-9) if i == 0 else 0) for i, (a, c) in enumerate(zip(low, high))]
    assert np.asarray(b["count"]).tolist() == want


def test_register():
    class Base:
        pass

    class Mine(Base):
        pass
    from survx.risk_input import _registered
    f = lambda object, newdata, times: None
    assert "Mine" in survx.assess_register("Mine", f)
    assert _registered(Mine())["predict"] is f and _registered(Base()) is None
    with pytest.raises(SurvXError, match="already registered"):
        survx.assess_register("Mine", f)
    survx.assess_register(Base, f, score=f)
    assert _registered(Base())["score"] is f
    assert survx.assess_registered() == sorted(survx.assess_registered())
    survx.assess_unregister(Base)
    assert "Mine" not in survx.assess_unregister("Mine")
    with pytest.raises(SurvXError, match="takes no argument"):
        survx.assess_register("Mine", lambda: None)


@pytest.mark.parametrize("make", [lambda d: survx.km("Event(time, event) ~ g", d), lambda d: survx.aj("Event(time, status) ~ g", d), lambda d: survx.logrank_test(d.time, d.event, d.g),
                                  lambda d: survx.hazard_np("Event(time, event) ~ g", d), lambda d: survx.risk_input(d.p, 2), lambda d: survx.cindex(d.p, d.time, d.event),
                                  lambda d: survx.decision_curve(d.p, d.time, d.event, t=2), lambda d: survx.rmtl("Event(time, status) ~ g", d, tau=3)])
def test_results_that_predict_no_risk_are_refused_by_name(d, make):
    x = make(d)
    for call in (lambda: survx.cindex(x), lambda: survx.decision_curve(x, d.time, d.event, t=2)):
        with pytest.raises(SurvXError) as e:
            call()
        assert len(str(e.value)) > 40


def test_one_subject_group_and_strings(d):
    with pytest.raises(SurvXError, match="missing or infinite for 1 of"):
        survx.cindex(np.r_[np.nan, d.p[1:]], d.time, d.event)
    r = survx.cindex(d.p, d.time, d.event * 0)                        # no event: no comparable pair
    assert np.isnan(r.concordance) and np.isnan(r.dfbeta).all() and "NA" in repr(r)


@pytest.mark.parametrize("name", ["cox", "parsurv", "fg", "csc", "directcif"])
def test_names_that_need_backticks(name):
    """Columns with a space or an operator in their names: every function that reads the variables of a model again finds them."""
    r = np.random.default_rng(3)
    z, x, o, g = r.normal(size=150), r.normal(size=150), r.uniform(size=150), np.where(np.arange(150) % 2, "a", "b")
    t, s = r.exponential(np.exp(-z)), r.integers(0, 3, 150)
    if name in ("cox", "parsurv"):
        s = (s > 0).astype(int)
    odd = {"body mass": z, "x-y": x, "my-site": g, "off set": o, "t-s": t, "s": s, "x": x * 9, "y": z * 9}        # x and y are there: `x-y` must not become x - y
    plain = {"bm": z, "xy": x, "site": g, "off": o, "t": t, "s": s}
    more = name in ("cox", "fg", "csc")
    a = getattr(survx, name)("Event(`t-s`, s) ~ `body mass` + `x-y`" + " + strata(`my-site`) + offset(`off set`)" * more, odd)
    b = getattr(survx, name)("Event(t, s) ~ bm + xy" + " + strata(site) + offset(off)" * more, plain)
    for f in (lambda m, d: m.predict({k: v[:4] for k, v in d.items()}, times=[0.5, 1]), lambda m, d: survx.assess(m, data=d, times=[0.5, 1]).integrated["ibs"],
              lambda m, d: survx.cindex(m, newdata=d).concordance):
        np.testing.assert_allclose(np.asarray(f(a, odd)), np.asarray(f(b, plain)), rtol=1e-12)



def test_the_same_prediction_for_everybody_is_no_wrong_direction():
    """Its AUC is 0.5 up to rounding: no warning; an AUC that is lower is named alone."""
    from survx._risk import reversed_text
    assert reversed_text("m", [1, 2], [0.5, 0.5], [0.5, 0.5 - 1e-15]) is None
    assert "at time 1 is 0.400, with" in reversed_text("m", [1, 2], [0.4, 0.5], [0.45, 0.5 - 1e-15])
