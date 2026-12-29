"""Models of the risk at chosen times (cifreg_binom(), pseudo_glm()) in the functions that compare, simulate and standardise models, against independent numpy code."""
import pathlib

import numpy as np
import pytest

import survx

F = "Event(time, status) ~ a + z"
JOINT = "Event(time, status) ~ z"
X = "Event(time, status) ~ x"


@pytest.fixture(scope="module")
def d():
    r = np.random.default_rng(5)
    n = 300
    z = r.normal(size=n)
    a = r.uniform(size=n) < 1 / (1 + np.exp(-0.4 * z))
    t1, t2, c = r.exponential(1 / (0.12 * np.exp(0.4 * a + 0.3 * z))), r.exponential(1 / 0.08, n), r.uniform(2, 14, n)
    t = np.minimum(np.minimum(t1, t2), c)
    return {"time": t, "status": np.where(c == t, 0, np.where(t1 == t, 1, 2)), "a": np.where(a, "t", "c"), "z": z, "id": np.repeat(np.arange(n // 3), 3)}


def with_arm(d, level):
    return {**d, "a": np.full(len(d["z"]), level)}


def scenario():
    return {"s": dict(n=200, covariates=dict(x=survx.sim_binary(0.5)), censoring=survx.cens_exponential(0.05), times=[2, 4],
                      causes=dict(a=dict(baseline="exponential", rate=0.2, formula="~ x", coef=0.4), b=dict(baseline="exponential", rate=0.1)))}


def test_the_standard_errors_of_the_standardised_risk_are_those_of_the_delta_method(d):
    fit = survx.cifreg_binom(F, d, time=5)
    x = survx.adjusted_risk(fit, d, "a", B=0)
    n, D = len(d["z"]), np.asarray(fit.residuals())
    U, psi = [], []
    for k, level in enumerate(("c", "t")):
        p = np.asarray(fit.predict(with_arm(d, level)))
        design = np.column_stack([np.ones(n), np.full(n, k), d["z"]])
        psi.append(p.mean())
        U.append((p - p.mean()) / n + D @ (p * (1 - p) @ design / n))
    np.testing.assert_allclose(x.risk["risk"], psi, rtol=1e-12)
    np.testing.assert_allclose(x.risk["se"], [np.sqrt(u @ u) for u in U], rtol=1e-10)
    np.testing.assert_allclose(x.contrast["se"], [np.sqrt(((U[1] - U[0]) ** 2).sum())], rtol=1e-10)
    ratio = U[1] / psi[1] - U[0] / psi[0]
    half = np.log(x.contrast["ratio_upper"][0] / x.contrast["ratio"][0])
    np.testing.assert_allclose(half, 1.959963984540054 * np.sqrt(ratio @ ratio), rtol=1e-9)


def test_the_joint_model_is_standardised_with_risks_that_add_up_to_less_than_1(d):
    fit = survx.cifreg_binom(JOINT, d, time=[3, 5], exposure="a")
    one, two = (survx.adjusted_risk(fit, d, "a", cause=k, B=0) for k in (1, 2))
    np.testing.assert_allclose(two.risk["risk"][two.risk["level"] == "t"], np.asarray(fit.predict(with_arm(d, "t"), cause=2)).mean(axis=0), rtol=1e-12)
    assert (one.risk["risk"] + two.risk["risk"] < 1).all() and (one.risk["se"] > 0).all()
    boot = survx.adjusted_risk(fit, d, "a", B=100, rng=1)
    assert ((boot.risk["se"] / one.risk["se"] > 0.7) & (boot.risk["se"] / one.risk["se"] < 1.4)).all()
    assert np.isnan(survx.adjusted_risk(fit, d, "a", B=0, estimand="overlap").risk["se"]).all()
    f = survx.adjusted_risk(fit, d, "a", method="both", B=0).plot()
    assert len(f.fig.axes) == 2 and [t.get_text() for t in f.fig.axes[0].get_xticklabels()] == ["3", "5"]
    assert not survx.adjusted_risk(fit, d, "a", B=0).plot(interval=False, title="T").bands


def test_wrong_calls_of_adjusted_risk_say_why(d):
    one, joint = survx.cifreg_binom(F, d, time=5), survx.cifreg_binom(JOINT, d, time=[3, 5], exposure="a")
    for call, said in ((lambda: survx.adjusted_risk(joint, d, "a", times=4, B=0), "at times 3, 5 only"), (lambda: survx.adjusted_risk(joint, d, "a", cause=3, B=0), "between 1 and 2"),
                       (lambda: survx.adjusted_risk(one, d, "a", method="aiptw", B=0), "aiptw"), (lambda: survx.adjusted_risk(survx.pseudo_glm(F, d, times=5), d, "a", B=0), "cifreg_binom"),
                       (lambda: survx.term_value(joint, rng=1), "no likelihood to compare models with")):
        with pytest.raises(survx.SurvXError, match=said):
            call()


def test_sx_model_fits_at_the_times_of_the_comparison(d):
    joint = survx.sx_model("cifreg_binom", exposure="a")
    np.testing.assert_array_equal(joint(F, d, times=[3, 5]).coefficients.values, survx.cifreg_binom(JOINT, d, time=[3, 5], exposure="a").coefficients.values)
    np.testing.assert_array_equal(survx.sx_model("cifreg_binom")(F, d, cause=2, times=4).coefficients.values, survx.cifreg_binom(F, d, time=4, cause=2).coefficients.values)
    with pytest.raises(survx.SurvXError, match="model of one time"):
        survx.sx_model("cifreg_binom")(F, d, times=[3, 5])
    with pytest.raises(survx.SurvXError, match="needs times"):
        survx.sx_model("pseudo_glm")(F, d)


def test_sim_study_compares_the_risks_at_the_times_of_the_fit():
    m = dict(joint=dict(fit="cifreg_binom", formula="Event(time, status) ~ 1", time=[2, 3, 4], exposure="x"), one=dict(fit="cifreg_binom", formula=X, time=4),
             pseudo=dict(fit="pseudo_glm", formula=X, times=[2, 4]))
    s = survx.sim_study(scenario(), m, nrep=40, targets="cif", cause=2, rng=1).measures
    assert s["method"].tolist() == ["joint"] * 2 + ["one"] + ["pseudo"] * 2
    assert (np.abs(s["bias"]) < 4 * s["bias_mcse"] + 0.01).all() and (s["coverage"][:2] > 0.8).all() and np.isnan(s["coverage"][2])
    bad = survx.sim_study(scenario(), dict(b=dict(fit="cifreg_binom", formula=X, time=3)), nrep=2, targets="cif", rng=1)
    assert all("model of the time 3 only, and the truth of the scenario is known at 2, 4" in e for e in bad.results["error"])


def test_sim_study_names_a_method_without_a_result():
    km, fg = dict(fit="km", formula="Event(time, status) ~ 1"), dict(fit="fg", formula=X)
    with pytest.raises(survx.SurvXError, match="no method gives any of the targets asked"):
        survx.sim_study(scenario(), dict(k=km), nrep=1, targets="cif", rng=1)
    with pytest.warns(UserWarning, match="no rows of method 'k'"):
        survx.sim_study(scenario(), dict(k=km, f=fg), nrep=1, targets="cif", rng=1)
    with pytest.warns(UserWarning, match='no method gives the target "rmst"'):
        survx.sim_study(scenario(), dict(f=fg), nrep=1, targets=["cif", "rmst"], rng=1)


def test_a_model_without_convergence_is_not_standardised():
    pd = pytest.importorskip("pandas")
    p = pd.read_csv(pathlib.Path(survx.__file__).parent / "guides" / "data" / "pbc.csv").dropna(subset=["trt"])
    p["years"], p["swelling"] = p["time"] / 365.25, np.where(p["edema"] > 0, "yes", "no")
    fit = survx.cifreg_binom("Event(years, status) ~ age + log(bili) + albumin + log(protime)", p, time=[5, 10], exposure="swelling", constant=False)
    assert not fit.converged
    with pytest.raises(survx.SurvXError, match="did not converge, so its risks cannot be standardised"):
        survx.adjusted_risk(fit, p, "swelling", cause=2, B=0)
