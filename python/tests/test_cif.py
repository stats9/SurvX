"""cif_data(): the curves against the predictions of the fits, the bootstrap against refitted samples, and the rules for lists, seeds and new data."""
import warnings

import numpy as np
import pytest

import survx
from survx import _core

E2, AT = "Event(time, status) ~ x + z", np.array([0.3, 1.0, 2.5])


@pytest.fixture(scope="module")
def d():
    g = np.random.default_rng(21)
    n = 160
    x, z = g.normal(size=n), g.integers(0, 2, n).astype(float)
    a, b, c = g.exponential(1 / (0.4 * np.exp(0.5 * x))), g.exponential(1 / 0.3, n), g.uniform(0, 6, n)
    t = np.minimum(np.minimum(a, b), c)
    return {"time": t, "status": np.where(t == c, 0, np.where(a < b, 1, 2)), "x": x, "z": z, "g": np.tile(["u", "v"], n // 2), "id": np.repeat(np.arange(40), 4), "w": g.uniform(0.5, 2, n),
            "entry": g.uniform(0, 0.3, n) * t}


NEW = {"x": [0.0, 1.0], "z": [1.0, 0.0]}
FITS = {"fg": lambda d: survx.fg(E2, d), "fg_strata": lambda d: survx.fg(E2 + " + strata(g)", d), "csc": lambda d: survx.csc(E2, d), "par": lambda d: survx.csc(E2, d, baseline="weibull"),
        "direct": lambda d: survx.directcif(E2, d)}


@pytest.mark.parametrize("name", FITS)
def test_curves_are_the_predictions_of_the_fit(d, name):
    fit, new = FITS[name](d), {**NEW, "g": ["u", "v"]}
    t = survx.cif_data(fit, new, times=AT, conf_int=False)
    for k in (1, 2):
        at = fit if k == 1 or not name.startswith("fg") else survx.fg(E2 + (" + strata(g)" if "strata" in name else ""), d, cause=2)
        own = {} if name.startswith("fg") else {"cause": k}
        np.testing.assert_allclose(t["cif"][t["cause"] == k], at.predict(new, times=AT, **own).values.reshape(-1), atol=1e-9)
        mean = survx.cif_data(fit, cause=k, type="marginal", times=AT, conf_int=False)
        np.testing.assert_allclose(mean["cif"], at.predict(times=AT, **own).values.mean(axis=0), atol=1e-9)
    assert np.isnan(t["se"]).all() and "seed" not in t.attrs


@pytest.mark.parametrize("extra", [dict(), dict(rhs=" + strata(g)"), dict(rhs=" + cluster(id)"), dict(weights="w"), dict(lhs="Event(time, status, entry)")])
def test_the_bootstrap_of_a_fine_gray_model_is_that_of_refitted_samples(d, extra):
    f = f"{extra.get('lhs', 'Event(time, status)')} ~ x + z{extra.get('rhs', '')}"
    fit = lambda rows: survx.fg(f, rows, **({"weights": rows["w"]} if "weights" in extra else {}), max_iter=50, tol=1e-9)
    new, B = {"x": [0.5], "z": [1.0], "g": ["v"]}, 15
    t = survx.cif_data(fit(d), new, cause=1, times=AT, B=B, rng=8, interval="percentile")
    cluster = "cluster" in extra.get("rhs", "")
    draws = []
    for s in _core.resample(40 if cluster else 160, B, 8):
        rows = np.concatenate([np.flatnonzero(d["id"] == k) for k in s]) if cluster else s
        draws.append(fit({k: v[rows] for k, v in d.items()}).predict(new, times=AT).values[0])
    np.testing.assert_allclose(t["se"], np.std(draws, axis=0, ddof=1), rtol=1e-6)
    np.testing.assert_allclose(t["lower"], np.quantile(draws, 0.025, axis=0), rtol=1e-6)
    assert t["method"][0] == "bootstrap (15 samples)" and t.attrs["seed"] == 8


def test_without_covariates_cox_hazards_give_the_aalen_johansen_estimate(d):
    aj = survx.cif_data(survx.aj("Event(time, status) ~ 1", d), times=AT)
    t = survx.cif_data(survx.csc(E2, d), type="unadjusted", times=AT, conf_int=False)
    np.testing.assert_allclose(t["cif"], aj["cif"], atol=1e-12)


def test_a_stratum_without_events_of_a_cause_has_the_incidence_0(d):
    d = {**d, "status": np.where((d["g"] == "u") & (d["status"] == 2), 0, d["status"])}
    fit = survx.fg("Event(time, status) ~ x + strata(g)", d, cause=2)
    t = survx.cif_data(fit, cause=2, times=AT, B=10, rng=1)
    assert (t["cif"][:3] == 0).all() and (t["cif"][3:] > 0).all()
    np.testing.assert_array_equal(fit.predict({"x": [0.0], "g": ["u"]}, times=AT).values, 0)


def test_random_numbers_are_asked_for_only_by_a_bootstrap(d):
    with pytest.raises(survx.SurvXError, match="rng"):
        survx.cif_data(FITS["fg"](d), times=AT)
    for fit in (FITS["par"](d), FITS["direct"](d), survx.aj("Event(time, status) ~ g", d)):
        assert np.isfinite(survx.cif_data(fit, times=AT)["se"]).all()
    a, b = (survx.cif_data(FITS["csc"](d), times=AT, B=5, rng=np.random.default_rng(3)) for _ in range(2))
    np.testing.assert_array_equal(a["se"], b["se"])


def test_times_keep_their_order_and_a_table_goes_to_pandas(d):
    one, two = (survx.cif_data(FITS["fg"](d), times=t, conf_int=False)["cif"] for t in ([2.5, 0.3], [0.3, 2.5]))
    np.testing.assert_array_equal(one.reshape(2, 2)[:, ::-1], two.reshape(2, 2))
    pd = pytest.importorskip("pandas")
    t = survx.cif_data(FITS["direct"](d), pd.DataFrame(NEW, index=["low", "high"]), times=AT)
    assert isinstance(t.to_frame(), pd.DataFrame) and list(dict.fromkeys(t["profile"])) == ["low", "high"]
    assert "cif_data" in repr(survx.methods_used(t))


def test_names_of_the_models(d):
    a, b = FITS["direct"](d), FITS["par"](d)
    assert list(dict.fromkeys(survx.cif_data([a, b], times=AT)["model"])) == ["model 1", "model 2"]
    assert survx.cif_data(a, times=AT)["model"][0] == "direct gompertz PH"
    with pytest.raises(survx.InvalidInputError, match="names of the models"):
        survx.cif_data({1: a, "1": b}, times=AT)


def test_other_objects_and_missing_new_data_are_refused(d):
    event = {**d, "status": (d["status"] > 0).astype(int)}
    for x in (survx.cox(E2, event), survx.parsurv(E2, event), survx.cox("Event(time, status) ~ x + frailty(id)", event), "fg", None, {}, [], d):
        with pytest.raises(survx.SurvXError):
            survx.cif_data(x, times=AT)
    hole = {"x": [0.0, np.nan], "z": [1.0, 1.0]}
    for f in (*FITS.values(), ):
        with pytest.raises(survx.InvalidInputError, match=r"row\(s\) 2"):
            survx.cif_data(f(d), {**hole, "g": ["u", "u"]}, times=AT, conf_int=False)


def test_figures_refuse_new_data_with_missing_values(d):
    pytest.importorskip("matplotlib").use("Agg")
    event = {**d, "status": (d["status"] > 0).astype(int)}
    hole = {"x": [np.nan], "z": [1.0]}
    fits = [survx.cox(E2, event), survx.parsurv(E2, event), FITS["fg"](d), FITS["csc"](d), FITS["par"](d), FITS["direct"](d)]
    for f in fits:
        with pytest.raises(survx.InvalidInputError, match="missing values"):
            f.plot(newdata=hole)
        kw = {} if type(f).__name__ in ("CoxFit", "ParSurvFit", "FineGrayFit") else {"cause": 1}
        assert np.isnan(np.asarray(f.predict(hole, times=AT, **kw).values)).all()                # a prediction of an unknown value is missing
    for model in (survx.cox, survx.parsurv):
        with pytest.raises(survx.InvalidInputError, match="missing values"):
            model(E2 + " + frailty(id)", event).plot(which="survival", newdata=hole)


def test_incidences_that_add_up_to_more_than_1_are_reported():
    g = np.random.default_rng(4)
    n = 300
    x = g.normal(size=n)
    d = {"time": g.exponential(size=n), "status": np.where(g.uniform(size=n) < 1 / (1 + np.exp(-3 * x)), 1, 2), "x": x}
    with warnings.catch_warnings(record=True) as told:
        warnings.simplefilter("always")
        survx.cif_data({"both": survx.fg("Event(time, status) ~ x", d)}, {"x": [-3.0, 0.0, 3.0]}, conf_int=False)
    assert [str(w.message).startswith("both: the cumulative incidences of the causes add up to more than 1") for w in told] == [True]


def test_interval_censored_times(d):
    left = np.where(d["time"] > 0.4, d["time"] - 0.3, 0.0)
    ic = {"left": left, "right": np.where(d["status"] == 0, np.inf, d["time"] + 0.2), "status": d["status"], "x": d["x"]}
    ic["left"] = np.where(d["status"] == 0, d["time"], left)
    fit = survx.directcif("Interval(left, right, status) ~ x", ic)
    t = survx.cif_data(fit)
    assert len(t) == 402 and np.isfinite(t["cif"]).all()


# ---- covariates far from 0 and far outside the data
def shifted(by):
    r = np.random.default_rng(4)
    n = 300
    x = r.normal(size=n)
    return dict(t=r.exponential(np.exp(-0.5 * x)), s=r.integers(0, 3, n), x=x + by, g=np.arange(n) % 2, e=np.zeros(n))


@pytest.mark.parametrize("fit", [lambda d: survx.cox("Event(t, s > 0) ~ x", d), lambda d: survx.cox("Event(t, s > 0) ~ x + strata(g)", d), lambda d: survx.fg("Event(t, s) ~ x", d),
                                 lambda d: survx.fg("Event(t, s) ~ x + strata(g)", d), lambda d: survx.fg("Event(t, s) ~ g", d, censoring="~ x"), lambda d: survx.csc("Event(t, s) ~ x", d),
                                 lambda d: survx.csc("Event(t, s) ~ x + strata(g)", d)])
def test_predictions_do_not_depend_on_the_origin_of_a_covariate(fit):
    out = [fit(shifted(by)).predict(dict(x=[by - 1.0, by + 1.0], g=[0, 0]), times=[0.1, 0.5, 1.0]).values for by in (0.0, 1e6)]
    assert np.isfinite(out[1]).all() and np.abs(out[0] - out[1]).max() < 1e-9


@pytest.mark.parametrize("strata", ["", " + strata(g)"])
@pytest.mark.filterwarnings("ignore")
def test_the_incidence_far_outside_the_data_is_its_limit(strata):
    f = survx.csc("Event(t, s) ~ x" + strata, shifted(0.0))
    p = [f.predict(dict(x=[-3000.0, 3000.0], g=[0, 0]), times=[0.0, 2.0], cause=k).values for k in (1, 2)]
    assert np.allclose(p[0] + p[1], [[0, 0], [0, 1]], atol=1e-12)


def test_a_frailty_model_far_from_0_stops_with_the_remedy():
    f = survx.cox("Event(t, s > 0) ~ x + frailty(g)", shifted(1e6))
    with pytest.raises(survx.InvalidInputError, match="measure them from a central value"):
        f.predict(dict(x=[1e6], g=[0]), times=[1.0])


def test_limits_of_aj_against_the_formula_written_out():
    """F^exp(-/+ z se / (F log F)) with the functions of numpy, from very small to large incidences; no limits at 0 and 1."""
    from survx import _core
    F = np.r_[np.logspace(-280, -1, 500), np.linspace(0.1, 1 - 1e-9, 500), 0.0, 1.0, np.nan, 0.3]
    se = np.r_[np.tile([0.0, 0.01, 0.4, 2.0], 250) * F[:1000], 0.1, 0.1, 0.1, np.nan]
    lower, upper = _core.cif_interval(F, se, 1.959963984540054)
    f = F[:1000]
    a = np.exp(1.959963984540054 * se[:1000] / (f * np.log(f)))
    with np.errstate(under="ignore"):
        want = np.exp(np.log(f) / a), np.exp(np.log(f) * a)
    big = want[0] > 1e-300
    np.testing.assert_allclose(lower[:1000][big], want[0][big], rtol=1e-12)
    np.testing.assert_allclose(upper[:1000], want[1], rtol=1e-12)
    assert (lower[:1000][~big] <= 1e-300).all() and np.isnan(lower[1000:]).all() and np.isnan(upper[1000:]).all()
