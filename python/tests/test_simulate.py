"""The simulator against distributions and formulas computed here with scipy and numpy (the counterpart of test-simulate.R and test-simulate-options.R), and with the other functions
of the package. The comparison with R draw by draw is in test_golden_p8_simulate.py and test_golden_p8_study.py."""
import numpy as np
import pytest
from scipy import stats

import survx
from survx import SurvXError

pytestmark = pytest.mark.filterwarnings("ignore")
N = 20000
ONE, TWO = "Event(time, status > 0) ~ x", "Event(time, status) ~ x"


def times(rng, **cause):
    return survx.sim_surv(n=N, causes=cause, rng=rng, truth=False, tau=40 if cause["baseline"] == "user" else 1e6).data["time"]


@pytest.mark.parametrize("cause, cdf", [
    (dict(baseline="exponential", rate=0.7), lambda t: stats.expon.cdf(t, scale=1 / 0.7)),
    (dict(baseline="weibull", rate=0.4, shape=1.7), lambda t: 1 - np.exp(-0.4 * t ** 1.7)),
    (dict(baseline="weibull", scale="AFT", location=0.5, shape=2), lambda t: stats.weibull_min.cdf(t, 2, scale=np.exp(0.5))),
    (dict(baseline="gompertz", rate=0.3, shape=0.4), lambda t: 1 - np.exp(-0.3 * np.expm1(0.4 * t) / 0.4)),
    (dict(baseline="lognormal", location=0.2, shape=0.8), lambda t: stats.norm.cdf((np.log(t) - 0.2) / 0.8)),
    (dict(baseline="loglogistic", location=0.2, shape=0.6), lambda t: stats.logistic.cdf((np.log(t) - 0.2) / 0.6)),
    (dict(baseline="pwexp", cuts=1, rates=[1, 3]), lambda t: 1 - np.exp(-np.minimum(t, 1) - 3 * np.maximum(t - 1, 0))),
    (dict(baseline="rp", theta=[-0.5, 1.4], knots=[-1, 2]), lambda t: 1 - np.exp(-np.exp(-0.5) * t ** 1.4)),
    # Prentice (1974): Q > 0, w = (log t - mu) / sigma, exp(Q w) / Q^2 is gamma distributed with shape 1 / Q^2
    (dict(baseline="gengamma", location=0.3, shape=0.9, Q=0.7), lambda t: stats.gamma.cdf(np.exp(0.7 * (np.log(t) - 0.3) / 0.9) / 0.49, 1 / 0.49)),
    (dict(baseline="user", hazard=lambda t: 0.2 + 0.1 * t, grid=np.linspace(0.05, 40, 800)), lambda t: 1 - np.exp(-0.2 * t - 0.05 * t ** 2)),
])
def test_the_times_follow_the_exact_distribution(cause, cdf):
    assert stats.kstest(times(7, **cause), cdf).pvalue > 1e-3


def test_competing_causes_agree_with_their_truth():
    n = 60000
    x = np.arange(n) % 2.0
    s = survx.sim_surv(data={"x": x}, causes=dict(a=dict(baseline="weibull", rate=0.3, shape=1.5, formula="~ x", coef=0.5), b=dict(baseline="gompertz", rate=0.1, shape=-0.1)),
                       rng=12, times=[0.5, 1, 2, 4])
    cif, d = s.truth["cif"], s.data
    t = np.linspace(1e-9, 2, 200001)                                                         # cumulative incidence of cause 1 at x = 1, by the trapezoidal rule
    h = 0.45 * np.exp(0.5) * t ** 0.5
    f = h * np.exp(-0.3 * np.exp(0.5) * t ** 1.5 - 0.1 * np.expm1(-0.1 * t) / -0.1)
    row = int(np.flatnonzero(np.asarray(s.truth["at"]["x"]) == 1)[0])
    assert cif[row, 2, 0] == pytest.approx(np.trapezoid(f, t), abs=1e-6)
    np.testing.assert_allclose(cif.sum(axis=2) + s.truth["survival"], 1, atol=2e-6)
    for r in range(2):
        g = x == s.truth["at"]["x"][r]
        for j, u in enumerate((0.5, 1, 2, 4)):
            for k in range(2):
                assert abs(np.mean((d["time"][g] <= u) & (d["status"][g] == k + 1)) - cif[r, j, k]) < 4.5 * np.sqrt(0.25 / g.sum())


def test_a_fine_gray_design_has_its_closed_form_and_gives_back_the_coefficient():
    s = survx.sim_surv(n=8000, covariates=dict(x=survx.sim_binary(0.5)), rng=3, times=[1, 3], truth_at={"x": [0, 1]},
                       causes=dict(a=dict(scale="subdistribution", plateau=0.4, baseline="exponential", rate=0.5, formula="~ x", coef=0.6), b=dict(baseline="exponential", rate=0.5)))
    for r, x in enumerate((0, 1)):                                                           # Fine and Gray (1999), section 6
        np.testing.assert_allclose(s.truth["cif"][r, :, 0], 1 - (1 - 0.4 * -np.expm1(-0.5 * np.array([1.0, 3.0]))) ** np.exp(0.6 * x), rtol=1e-8)
    f = survx.fg(TWO, s)
    assert abs(f.coef()["x"] - 0.6) < 4 * np.sqrt(np.asarray(f.vcov())[0, 0])


def test_the_measures_of_a_study_follow_their_formulas():
    build = lambda n: dict(n=n, covariates=dict(x=survx.sim_normal()), causes=dict(baseline="weibull", rate=0.1, shape=1.2, formula="~ x", coef=0.5), censoring=survx.cens_exponential(0.05))
    scenarios = survx.expand_scenarios(n=[100, 200], build=build)
    r = survx.sim_study(scenarios, dict(cox=dict(fit="cox", formula=TWO), bad=dict(fit="cox", formula="Event(time, status) ~ nothing")), nrep=30, rng=1)
    d, m = r.to_frame(), r.summary().to_frame()
    first = next(iter(scenarios))
    d = d[(d.scenario == first) & (d.method == "cox")]
    row = m[(m.scenario == first) & (m.method == "cox")].iloc[0]
    e, se, k, z = d.estimate.to_numpy(float), d.se.to_numpy(float), 30, stats.norm.ppf(0.975)
    sq = (e - 0.5) ** 2                                                                      # Morris, White and Crowther (2019), table 6
    want = {"truth": 0.5, "bias": e.mean() - 0.5, "bias_mcse": e.std(ddof=1) / np.sqrt(k), "empirical_se": e.std(ddof=1), "empirical_se_mcse": e.std(ddof=1) / np.sqrt(2 * (k - 1)),
            "mse": sq.mean(), "mse_mcse": np.sqrt(((sq - sq.mean()) ** 2).sum() / (k * (k - 1))), "mean_model_se": np.sqrt((se ** 2).mean()),
            "mean_model_se_mcse": np.sqrt((se ** 2).var(ddof=1) / (4 * k * (se ** 2).mean())), "coverage": np.mean(np.abs(e - 0.5) <= z * se),
            "be_coverage": np.mean(np.abs(e - e.mean()) <= z * se), "rejection": np.mean(2 * stats.norm.sf(np.abs(e / se)) <= 0.05)}
    for name, value in want.items():
        assert row[name] == pytest.approx(value, rel=1e-12), name
    assert (m[m.method == "bad"].failures == 30).all() and "bad" in r.summary().attrs["failures"]["failure"][0]


def fail(data):
    raise ValueError("own error")


def test_a_study_continues_from_its_file_and_in_parallel(tmp_path, capsys):
    scenario = lambda n: dict(a=dict(n=n, covariates=dict(x=survx.sim_normal()), causes=dict(baseline="exponential", rate=0.1, formula="~ x", coef=0.5)))
    methods, f = dict(cox=dict(fit="cox", formula=TWO)), tmp_path / "study.json"
    study = lambda nrep, **kw: survx.sim_study(scenario(60), methods, nrep=nrep, rng=3, **kw).results["estimate"]
    full = study(8)
    np.testing.assert_array_equal(study(4, file=str(f)), full[:4])
    np.testing.assert_array_equal(study(8, file=str(f), workers=2, progress=True), full)
    assert "replicates run" in "".join(capsys.readouterr())
    with pytest.raises(SurvXError, match="another study"):
        survx.sim_study(scenario(70), methods, nrep=4, rng=3, file=str(f))
    with pytest.raises(SurvXError, match="replicate 1: own error"):
        survx.sim_study(scenario(60), dict(own=fail), nrep=2, rng=3, on_error="stop")


def test_the_figures_of_a_study(tmp_path):
    pytest.importorskip("matplotlib").use("Agg")
    r = survx.sim_study(dict(a=dict(n=60, covariates=dict(x=survx.sim_normal()), causes=dict(baseline="exponential", rate=0.1, formula="~ x", coef=0.5))),
                        dict(cox=dict(fit="cox", formula=TWO)), nrep=5, rng=3)
    for kind in ("bias", "coverage", "rejection", "time"):
        r.plot(kind, title=None, legend=False).save(tmp_path / f"{kind}.svg")
        assert (tmp_path / f"{kind}.svg").stat().st_size > 1000


def test_simulated_data_are_accepted_as_data_everywhere():
    s = survx.sim_surv(n=150, covariates=dict(x=survx.sim_normal(), g=survx.sim_binary(0.5)), rng=4, censoring=survx.cens_exponential(0.05),
                       causes=dict(a=dict(baseline="exponential", rate=0.2, formula="~ x", coef=0.5), b=dict(baseline="exponential", rate=0.1)))
    calls = {"km": lambda d: survx.km("Event(time, status > 0) ~ g", d), "aj": lambda d: survx.aj("Event(time, status) ~ g", d), "cox": lambda d: survx.cox(ONE, d),
             "parsurv": lambda d: survx.parsurv(ONE, d), "cure": lambda d: survx.cure(ONE, d), "csc": lambda d: survx.csc(TWO, d), "fg": lambda d: survx.fg(TWO, d),
             "directcif": lambda d: survx.directcif(TWO, d), "binom": lambda d: survx.cifreg_binom(TWO, d, time=3), "pseudo": lambda d: survx.pseudo_glm(TWO, d, times=3),
             "rmtl": lambda d: survx.rmtl("Event(time, status) ~ g", d, tau=4), "hazard": lambda d: survx.hazard_np("Event(time, status) ~ g", d),
             "forest": lambda d: survx.rforest(TWO, d, ntree=20, rng=1), "path": lambda d: survx.fg_path(TWO, d, nlambda=5, rng=1),
             "landmark": lambda d: survx.landmark(TWO, d, landmarks=[0, 1], horizon=2), "scan": lambda d: survx.model_scan(TWO, d, families="fg", folds=2, rng=1),
             "compare": lambda d: survx.compare_models(TWO, d, [survx.sx_model("fg")], times=[1, 2], folds=0), "risk": lambda d: survx.fg(TWO, s.data).predict(newdata=d, times=[1, 2]),
             "adjusted": lambda d: survx.adjusted_risk(survx.csc("Event(time, status) ~ x + g", d), d, "g", times=2, B=0), "assess": lambda d: survx.assess(survx.fg(TWO, d), times=2, data=d),
             "guide": lambda d: survx.model_guide(ONE, d, goal="extrapolation", horizon=20)}
    for name, f in calls.items():
        assert str(f(s)) == str(f(s.data)), name


def test_simulate_follows_the_predicted_curves():
    d = survx.sim_surv(n=300, covariates=dict(x=survx.sim_normal()), rng=5, censoring=survx.cens_exponential(0.05),
                       causes=dict(a=dict(baseline="weibull", rate=0.2, shape=1.3, formula="~ x", coef=0.5), b=dict(baseline="exponential", rate=0.1)))
    new = {"x": np.full(20000, 0.4)}
    for f in (survx.csc(TWO, d, baseline="weibull"), survx.directcif(TWO, d)):
        risk = np.asarray(f.predict(newdata={"x": [0.4]}, times=[2])).ravel()[0]
        x = f.simulate(newdata=new, rng=6)
        assert abs(np.mean((x["time"] <= 2) & (x["status"] == 1)) - risk) < 4.5 * np.sqrt(0.25 / 20000)


def test_statements_without_a_meaning():
    s = survx.sim_surv(n=20, causes=dict(baseline="exponential", rate=1), rng=1)
    study = survx.sim_study(dict(a=dict(n=30, causes=dict(baseline="exponential", rate=1))), dict(k=dict(fit="km", formula="Event(time, status) ~ 1")), nrep=2, targets="survival", times=[1], rng=1)
    for x in (s, survx.sim_describe(s), study):
        with pytest.raises(SurvXError, match="is not defined"):
            x.coef()
    for wrong in (dict(cor=2), dict(cor=-1)):
        with pytest.raises(SurvXError, match="above -1 and below 1"):
            survx.sim_surv(n=5, covariates=dict(x=survx.sim_normal()), causes=dict(baseline="exponential", rate=1), rng=1, **wrong)
    for name in ("time", "status"):
        with pytest.raises(SurvXError, match="rename"):
            survx.sim_surv(n=5, covariates={name: survx.sim_normal()}, causes=dict(baseline="exponential", rate=1), rng=1)
    with pytest.raises(SurvXError, match="rng"):
        survx.sim_surv(n=5, causes=dict(baseline="exponential", rate=1))
