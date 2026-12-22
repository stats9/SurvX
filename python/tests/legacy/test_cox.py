import numpy as np
import pytest
from scipy.optimize import minimize

import survx
import survx._legacy as legacy
from conftest import make_data
import reference as ref

CASES = [
    ("efron", dict(), 11),
    ("breslow", dict(), 12),
    ("efron", dict(strata=True), 13),
    ("breslow", dict(strata=True, entry=True), 14),
    ("efron", dict(entry=True), 15),
]


@pytest.mark.parametrize("ties,opts,seed", CASES)
def test_cox_matches_independent_partial_likelihood(ties, opts, seed):
    d = make_data(n=250, seed=seed, **opts)
    kw = {k: d[k] for k in ("strata", "entry") if k in d}
    fit = legacy.CoxPH(ties=ties).fit(d["X"], d["time"], d["event"], **kw)
    f = lambda b: ref.cox_loglik(b, d["X"], d["time"], d["event"], d.get("strata"), d.get("entry"),
                                 ties=ties)
    assert fit.converged_ and not fit.flags_
    assert abs(f(fit.coef_) - fit.loglik_) < 1e-8 * abs(fit.loglik_)
    assert abs(f(np.zeros(3)) - fit.loglik_null_) < 1e-8 * abs(fit.loglik_null_)
    assert np.max(np.abs(ref.num_grad(f, fit.coef_))) < 1e-4
    opt = minimize(lambda b: -f(b), np.zeros(3), method="BFGS", options={"gtol": 1e-9})
    np.testing.assert_allclose(fit.coef_, opt.x, rtol=1e-4, atol=1e-5)
    cov = np.linalg.inv(-ref.num_hessian(f, fit.coef_))
    np.testing.assert_allclose(fit.cov_, cov, rtol=1e-4)


def test_cox_weights_breslow():
    d = make_data(n=200, seed=21)
    w = np.random.default_rng(1).integers(1, 4, 200).astype(float)
    fit = legacy.CoxPH(ties="breslow").fit(d["X"], d["time"], d["event"], weights=w)
    f = lambda b: ref.cox_loglik(b, d["X"], d["time"], d["event"], w=w, ties="breslow")
    assert abs(f(fit.coef_) - fit.loglik_) < 1e-8 * abs(fit.loglik_)
    assert np.max(np.abs(ref.num_grad(f, fit.coef_))) < 1e-3


def test_row_permutation_invariance():
    d = make_data(n=200, seed=22, strata=True)
    a = legacy.CoxPH().fit(d["X"], d["time"], d["event"], strata=d["strata"])
    p = np.random.default_rng(5).permutation(200)
    b = legacy.CoxPH().fit(d["X"][p], d["time"][p], d["event"][p], strata=d["strata"][p])
    np.testing.assert_allclose(a.coef_, b.coef_, rtol=1e-10, atol=1e-12)
    np.testing.assert_allclose(a.cov_, b.cov_, rtol=1e-9, atol=1e-12)


def test_duplicate_rows_equal_weight_two_breslow():
    d = make_data(n=150, seed=23)
    dup = np.arange(150) < 50
    idx = np.concatenate([np.arange(150), np.arange(50)])
    a = legacy.CoxPH(ties="breslow").fit(d["X"][idx], d["time"][idx], d["event"][idx])
    b = legacy.CoxPH(ties="breslow").fit(d["X"], d["time"], d["event"], weights=np.where(dup, 2.0, 1.0))
    np.testing.assert_allclose(a.coef_, b.coef_, rtol=1e-8, atol=1e-10)


def test_scale_invariance():
    d = make_data(n=200, seed=24)
    X2 = d["X"] * np.array([1e-6, 1.0, 1e6])
    a = legacy.CoxPH().fit(d["X"], d["time"], d["event"])
    b = legacy.CoxPH().fit(X2, d["time"], d["event"])
    np.testing.assert_allclose(b.coef_ * np.array([1e-6, 1.0, 1e6]), a.coef_, rtol=1e-6)


def test_summary_and_predict_survival_breslow():
    d = make_data(n=250, seed=25, ties=False)
    fit = legacy.CoxPH(ties="breslow").fit(d["X"], d["time"], d["event"], feature_names=list("abc"))
    s = fit.summary()
    assert s.index == ["a", "b", "c"]
    np.testing.assert_allclose(s.columns["hr"], np.exp(fit.coef_))
    assert np.all((fit.p_values_ >= 0) & (fit.p_values_ <= 1))
    t, e, X = d["time"], d["event"], d["X"]
    lp = X @ fit.coef_
    times = np.array([0.0, 0.2, 0.7, 1.4])
    Xn = X[:4]
    H0 = np.array([sum(((t == u) & (e == 1)).sum() / np.exp(lp[t >= u]).sum()
                       for u in np.unique(t[(e == 1) & (t <= q)])) for q in times])
    expected = np.exp(-np.outer(np.exp(Xn @ fit.coef_), H0))
    np.testing.assert_allclose(fit.predict_survival(Xn, times), expected, rtol=1e-9)


def test_pandas_input_keeps_names():
    pd = pytest.importorskip("pandas")
    d = make_data(n=100, seed=26)
    df = pd.DataFrame(d["X"], columns=["age", "sex", "bmi"])
    fit = legacy.CoxPH().fit(df, d["time"], d["event"])
    assert fit.feature_names_ == ["age", "sex", "bmi"]
    assert list(fit.summary().to_frame().index) == ["age", "sex", "bmi"]
