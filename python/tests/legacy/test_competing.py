import numpy as np
from scipy.stats import chi2

import survx
import survx._legacy as legacy
from conftest import make_data
import reference as ref


def test_fine_gray_without_competing_events_equals_cox_breslow():
    d = make_data(n=250, seed=31, ties=False)
    fg = legacy.FineGray().fit(d["X"], d["time"], d["event"])
    cox = legacy.CoxPH(ties="breslow").fit(d["X"], d["time"], d["event"])
    np.testing.assert_allclose(fg.coef_, cox.coef_, rtol=1e-6, atol=1e-8)
    np.testing.assert_allclose(fg.cov_model_, cox.cov_, rtol=1e-6)


def test_fine_gray_competing_sanity():
    d = make_data(n=400, seed=32, ties=False)
    cause = d["event"] * np.random.default_rng(3).integers(1, 3, 400)
    fg = legacy.FineGray().fit(d["X"], d["time"], cause, interest=1)
    assert fg.converged_ and np.all(fg.std_err_ > 0)
    cif = fg.predict_cif(d["X"][:5], np.array([0.0, 0.5, 1.0, 3.0]))
    assert cif.shape == (5, 4) and np.all(cif[:, 0] == 0)
    assert np.all(np.diff(cif, axis=1) >= -1e-12) and np.all((cif >= 0) & (cif <= 1))


def test_logrank_matches_hand_computation():
    d = make_data(n=300, seed=33)
    g = (d["X"][:, 0] > 0).astype(int)
    res = legacy.logrank_test(d["time"], d["event"], g)
    stat, O1, E1, V = ref.logrank_two(d["time"], d["event"], g)
    assert abs(res.statistic - stat) < 1e-9 * stat
    assert abs(res.observed[0] - O1) < 1e-12 and abs(res.expected[0] - E1) < 1e-9
    assert res.df == 1
    assert abs(res.p_value - chi2.sf(stat, 1)) < 1e-10


def test_gray_test_score_equals_logrank_o_minus_e_without_competing_events():
    d = make_data(n=300, seed=34, ties=False)
    g = (d["X"][:, 0] > 0).astype(int)
    gr = legacy.gray_test(d["time"], d["event"], g)
    lr = legacy.logrank_test(d["time"], d["event"], g)
    assert gr.df == 1 and 0 <= gr.p_value <= 1
    # Gray's variance estimator differs from the hypergeometric one, so only the score is identical.
    np.testing.assert_allclose(gr.score[0], lr.observed[0] - lr.expected[0], rtol=1e-9)
    assert abs(gr.statistic / lr.statistic - 1) < 0.05
    cause = d["event"] * np.random.default_rng(4).integers(1, 3, 300)
    gr2 = legacy.gray_test(d["time"], cause, g, interest=1)
    assert np.isfinite(gr2.statistic) and 0 <= gr2.p_value <= 1
