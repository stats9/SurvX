"""rforest(), importance(), min_depth(), partial_dependence() and proximity() against independent numpy code, and their behaviour with other functions and with wrong input."""
import copy
import pickle

import numpy as np
import pytest

import survx
from survx import SurvXError

rng = np.random.default_rng(5)
N = 150
D = {"x": rng.normal(size=N), "z": rng.normal(size=N), "g": np.array(["a", "b", "c"], dtype=object)[rng.integers(0, 3, N)], "id": np.arange(N) % 30}
_t1, _t2 = rng.exponential(np.exp(-D["x"])), rng.exponential(2, N)
D["time"] = np.round(np.minimum(np.minimum(_t1, _t2), 2.5), 3) + 0.001
D["status"] = np.where(D["time"] >= 2.5, 0, np.where(_t1 < _t2, 1, 2))
D["event"] = (D["status"] > 0).astype(int)
D["y"] = D["x"] ** 2 + rng.normal(size=N) * 0.2
S = survx.rforest("Event(time, event) ~ x + z + g", D, ntree=60, rng=2)
C = survx.rforest("Event(time, status) ~ x + z + g", D, ntree=60, rng=2)
R = survx.rforest("y ~ x + z + g", D, ntree=60, rng=2)


def leaf_of(f, b, row):
    """The terminal node of a row by walking down tree b."""
    t, start, k = f.trees, f.trees["tree_start"][b], 0
    while t["var"][start + k] >= 0:
        j = start + k
        v = t["var"][j]
        if t["level_start"][j] >= 0:
            code = int(row[v])
            left = bool((int(t["level_bits"][t["level_start"][j] + code // 32]) >> (code % 32)) & 1)
        else:
            left = row[v] <= t["cut"][j]
        k = t["left"][j] if left else t["right"][j]
    return k


def test_the_leaves_are_those_of_the_stored_trees():
    leaf = S.predict(type="leaf")
    assert leaf.shape == (N, 60)
    for b in range(0, 60, 7):
        assert [leaf_of(S, b, x) for x in S.X] == leaf[:, b].tolist()


def test_a_regression_prediction_is_the_mean_of_the_leaf_means():
    bag, leaf, new = R.inbag.reshape(60, N), R.predict(type="leaf"), {"x": [0.0, 1.5], "z": [0.0, 1.0], "g": ["a", "c"]}
    at = R.predict(new, type="leaf")
    each = np.array([[D["y"][np.repeat(np.arange(N), bag[b])][leaf[np.repeat(np.arange(N), bag[b]), b] == at[i, b]].mean() for b in range(60)] for i in range(2)])
    np.testing.assert_allclose(R.predict(new), each.mean(axis=1), rtol=1e-12)
    out = [np.mean([D["y"][(bag[b] > 0) & (leaf[:, b] == leaf[i, b])].mean() for b in range(60) if bag[b, i] == 0]) for i in range(5)]
    np.testing.assert_allclose(R.predict()[:5], out, rtol=1e-12)
    np.testing.assert_allclose(R.error["mean squared error"], np.mean((D["y"] - R.predict()) ** 2), rtol=1e-12)
    np.testing.assert_allclose(R.residuals(), D["y"] - R.predict(), rtol=1e-12)
    W = R.predict(new, type="weights")
    np.testing.assert_allclose(W.sum(axis=1), 1)
    np.testing.assert_allclose(W @ D["y"], R.predict(new), rtol=1e-12)


def test_survival_is_the_mean_of_the_kaplan_meier_estimates_of_the_leaves():
    bag, leaf, t0 = S.inbag.reshape(60, N), S.predict(type="leaf"), 0.6
    new = {"x": [0.3], "z": [-0.2], "g": ["b"]}
    at, out = S.predict(new, type="leaf")[0], []
    for b in range(60):
        use = (bag[b] > 0) & (leaf[:, b] == at[b])
        t, e, s = D["time"][use], D["event"][use], 1.0
        for u in np.unique(t[(e == 1) & (t <= t0)]):
            s *= 1 - ((t == u) & (e == 1)).sum() / (t >= u).sum()
        out.append(s)
    np.testing.assert_allclose(S.predict(new, times=t0).values[0, 0], np.mean(out), rtol=1e-12)
    np.testing.assert_allclose(S.predict(new, type="risk", times=t0).values[0, 0], 1 - np.mean(out), rtol=1e-12)


def test_the_error_is_one_minus_harrell_c():
    risk, t, e = S.oob[:, 0], D["time"], D["event"]
    hit = pairs = 0.0
    for i in np.flatnonzero(e):
        for j in range(N):
            if t[j] > t[i] or (t[j] == t[i] and e[j] == 0):
                pairs += 1
                hit += 1.0 if risk[i] > risk[j] else 0.5 if risk[i] == risk[j] else 0.0
    np.testing.assert_allclose(S.error["1 - C"], 1 - hit / pairs, atol=2e-3)


def test_partial_dependence_is_the_mean_prediction():
    p = survx.partial_dependence(S, "x", times=[0.5, 1], type="risk", ngrid=5)
    for k, x in enumerate(p.x):
        np.testing.assert_allclose(p.average[k], S.predict({**D, "x": np.full(N, x)}, type="risk", times=[0.5, 1]).values.mean(axis=0), rtol=1e-12)
    q = survx.partial_dependence(C, ["x", "g"], times=0.5, cause=2, ngrid=3)
    np.testing.assert_allclose(q.surface[1, 2, 0], C.predict({**D, "x": np.full(N, q.x[1]), "g": np.full(N, "c", dtype=object)}, times=0.5, cause=2).values.mean(), rtol=1e-12)
    assert q.to_frame().shape == (9, 4)


def test_proximity_counts_the_common_leaves():
    leaf = S.predict(type="leaf")
    np.testing.assert_allclose(survx.proximity(S), (leaf[:, None, :] == leaf[None, :, :]).mean(axis=2))


def test_the_result_does_not_depend_on_threads_or_the_kind_of_data():
    pd = pytest.importorskip("pandas")
    f = survx.rforest("Event(time, event) ~ x + z + g", pd.DataFrame(D), ntree=60, rng=2, threads=3)
    for k in f.trees:
        np.testing.assert_array_equal(f.trees[k], S.trees[k])
    np.testing.assert_array_equal(f.oob, S.oob)


def test_copies_updates_and_generics():
    f = pickle.loads(pickle.dumps(S))
    np.testing.assert_array_equal(f.predict(times=1), S.predict(times=1))
    with pytest.raises(SurvXError, match="does not hold its data"):
        f.update(ntree=30)
    np.testing.assert_array_equal(copy.copy(S).oob, S.oob)
    g = S.update("~ . - g", ntree=30)
    assert (g.ntree, g.covariates) == (30, ["x", "z"])
    assert S.nobs() == N and S.model_matrix().shape == (N, 3) and S.to_frame().shape == (N, 1)
    assert "breiman2001" in S._method_keys() and "Ishwaran" in repr(survx.sx_references(S))
    assert survx.methods_used(S) is not None and survx.methods_used(survx.importance(S)) is not None
    for m in ("coef", "vcov", "confint", "logLik", "AIC", "BIC", "anova", "simulate"):
        with pytest.raises(SurvXError, match="not defined for a forest"):
            getattr(S, m)()


def test_a_dot_and_transformations():
    d = {k: D[k] for k in ("time", "event", "x", "z")}
    f = survx.rforest("Event(time, event) ~ .", d, ntree=20, rng=1)
    assert f.covariates == ["x", "z"]
    np.testing.assert_array_equal(f.oob, survx.rforest("Event(time, event) ~ x + z", d, ntree=20, rng=1).oob)
    g = survx.rforest("Event(time, event) ~ I(x^2) + log(abs(z))", d, ntree=20, rng=1)
    assert g.predict({"x": [1.0], "z": [2.0]}, times=1).shape == (1, 1)


def test_a_missing_covariate_of_new_data_follows_the_larger_daughter():
    p = S.predict({"x": [np.nan, 0.0], "z": [0.0, np.nan], "g": ["a", None]}, times=1)
    assert np.isfinite(p.values).all()


def test_importance_with_the_weights_of_the_causes():
    a = survx.rforest("Event(time, status) ~ x + z", D, ntree=40, rng=1, cause_weights=[1, 0], mtry=2)
    b = survx.rforest("Event(time, status) ~ x", D, ntree=40, rng=1, cause_weights=[1, 0], mtry=1)
    h = survx.importance(a, type="holdout")
    np.testing.assert_allclose(h["importance"][h["variable"] == "z"], b.error.values - a.error.values, atol=1e-12)


@pytest.mark.parametrize("make, text", [
    (lambda: survx.rforest("Event(time, event) ~ x", D), "rng is required"),
    (lambda: survx.rforest("Event(time, event) ~ x * z", D, rng=1), "interaction terms are not needed"),
    (lambda: survx.rforest("Event(time, event) ~ x + strata(g)", D, rng=1), "are not used in forests"),
    (lambda: survx.rforest("Event(time, event) ~ x + offset(z)", D, rng=1), "offset"),
    (lambda: survx.rforest("Event(time, event) ~ ns(x, 3)", D, rng=1), "is a matrix"),
    (lambda: survx.rforest("Interval(time, time) ~ x", D, rng=1), "interval-censored"),
    (lambda: survx.rforest("Event(time, event) ~ x", {**D, "x": np.r_[np.nan, D["x"][1:]]}, rng=1), "missing values in x"),
    (lambda: survx.rforest("Event(time, event) ~ x", D, splitrule="gini", rng=1), "splitrule of a survival forest"),
    (lambda: survx.rforest("Event(time, event) ~ x", D, cause_weights=[1, 0], rng=1), "for competing risks"),
    (lambda: survx.rforest("Event(time, event) ~ x", D, mtry=2, rng=1), "mtry cannot exceed"),
    (lambda: survx.rforest("Event(time, event) ~ x + g", D, splitmethod="oblique", rng=1), "nominal factors"),
    (lambda: survx.rforest("Event(time, event) ~ x", D, bags=7, rng=1), "multiple of bags"),
    (lambda: survx.rforest("g ~ x", D, class_rule="vote", rng=1), "for ordinal forests"),
    (lambda: survx.rforest("y ~ x", D, sample="balanced", rng=1), "for classification"),
    (lambda: S.predict({"x": [1.0]}, times=1), "does not have the variables of the forest: z, g"),
    (lambda: S.predict({"x": [1.0], "z": [1.0], "g": ["new"]}, times=1), "has not seen: new"),
    (lambda: S.predict(type="cif"), "type of a survival forest must be one of"),
    (lambda: S.predict(cause=2), "the forest has one event type"),
    (lambda: C.predict(cause=3), "cause must be between 1 and 2"),
    (lambda: R.predict(type="weights", se_fit=True), "standard errors are not available"),
    (lambda: survx.importance(S, groups={"a": ["x", "q"]}), "not covariates of the forest: q"),
    (lambda: survx.importance(S, groups={"a": ["x"], "b": ["x"]}), "one group only"),
    (lambda: survx.importance(S, type="split", se="delete_d"), "se is not available"),
    (lambda: survx.importance(S, measure="gmean"), "is for classes"),
    (lambda: survx.importance(S, condition={"x": "z"}), "condition is used with"),
    (lambda: survx.partial_dependence(S, "q"), "variable must be one or two of: x, z, g"),
    (lambda: survx.min_depth(5), "object must be a forest"),
    (lambda: S.plot("observed"), "for regression forests"),
    (lambda: R.plot("curves"), "needs a survival or competing-risks forest"),
    (lambda: S.plot(hide="band"), "hide must name optional parts of this figure: legend, reference"),
    (lambda: S.plot("curves", rows=[500]), "row numbers of the training data"),
])
def test_refusals(make, text):
    with pytest.raises(SurvXError, match=text):
        make()


def test_figures_are_edited_and_layers_left_out():
    pytest.importorskip("matplotlib").use("Agg")
    import matplotlib.pyplot as plt
    g = S.plot("calibration", hide="rug", interval=False, title="T", caption=None, col="k", xlim=(0, 1))
    assert set(g.plot_data()["layer"].tolist()) == {"reference", "line", "point"} and g.texts["title"].get_text() == "T" and "caption" not in g.texts
    assert g.ax.get_xlim() == (0, 1) and g.lines[next(iter(g.lines))][0].get_color() == "k"
    fig, ax = plt.subplots(1, 2)
    assert C.plot("importance", ax=ax).fig is fig
    assert survx.partial_dependence(C, ["x", "z"], ngrid=4).plot(col=["white", "black"]).fig is not None
    with pytest.raises(SurvXError, match="col of a heat map"):
        C.plot("surface", col="blue")
    plt.close("all")


# ---------------------------------------------------------------------------------------------- with the other functions
SX = {**D, "start": D["time"] / 3, "arm": np.where(D["id"] % 2 == 0, "a", "b")}
A = survx.rforest("Event(time, event) ~ x + z + arm", SX, ntree=60, rng=2)
B = survx.rforest("Event(time, status) ~ x + z + arm", SX, ntree=60, rng=2)
E = survx.rforest("Event(time, event, entry=start) ~ x + z + arm", SX, ntree=60, rng=2)
P = survx.rforest("Event(time, status) ~ x + z", SX, ntree=60, rng=2, pseudo_time=0.5)
T = survx.causal_forest("Event(time, event) ~ x + z", SX, "arm", horizon=1, ntree=100, nuisance_trees=60, rng=1)


def test_concordance_is_out_of_bag():
    m = np.quantile(D["time"], 0.5)
    r = A.predict(type="risk", times=m).values[:, 0]
    assert survx.cindex(A).concordance == survx.cindex(r, D["time"], D["event"]).concordance < survx.cindex(A, newdata=SX).concordance


def test_assessment_adjusted_risks_and_coherent_incidences():
    risk = B.predict(SX, times=[0.5], cause=2).values
    a = survx.assess(B, data=SX, times=0.5, cause=2)
    b = survx.assess(survx.risk_input(risk, times=0.5, cause=2), time=D["time"], status=D["status"], data=SX, times=0.5, cause=2)
    np.testing.assert_allclose(a.to_frame().select_dtypes("number"), b.to_frame().select_dtypes("number"), rtol=1e-12)
    t = survx.adjusted_risk(A, SX, "arm", times=0.5, B=0).to_frame()
    by_hand = [A.predict({**SX, "arm": np.full(N, k)}, times=0.5, type="risk").values.mean() for k in ("a", "b")]
    np.testing.assert_allclose(sorted(t["risk"][:2]), sorted(by_hand), rtol=1e-12)
    c = survx.cif_coherent(B, newdata=SX, times=0.5).estimates
    np.testing.assert_allclose(c["coherent"][c["cause"] == 2], risk[:, 0], rtol=1e-9)          # one forest is coherent by itself


def test_delayed_entry_is_not_forgotten():
    a = survx.adjusted_risk(E, SX, "arm", times=0.5, method="ipw", B=0).to_frame()["risk"]
    b = survx.adjusted_risk(survx.cox("Event(time, event, entry=start) ~ x + z + arm", SX), SX, "arm", times=0.5, method="ipw", B=0).to_frame()["risk"]
    np.testing.assert_allclose(a, b, rtol=1e-12)
    np.testing.assert_allclose(E.entry, SX["start"])
    assert A.entry is None
    for f in (survx.cindex, lambda f: survx.assess(f, data=SX, times=0.5)):
        with pytest.raises(SurvXError, match="delayed entry"):
            f(E)


def test_forests_in_comparisons_and_scans():
    m = survx.compare_models("Event(time, status) ~ x + z", SX, models=[survx.sx_model("rforest", ntree=30, rng=1), survx.sx_model("fg")], times=0.5, folds=3, rng=1)
    assert set(m.table["model"]) == {"random forest", "Fine-Gray"} and np.isfinite(m.table["brier_cv"]).all()
    s = survx.model_scan("Event(time, event) ~ x + z", SX, families="rforest", times=0.5, folds=3, rng=1)
    assert s.table["model"].tolist() == ["random forest"]


@pytest.mark.parametrize("make, text", [
    (lambda: survx.cindex(P), "pseudo-value forest predicts no risk"),
    (lambda: survx.assess(R, data=SX, times=0.5), "regression forest predicts no risk"),
    (lambda: survx.adjusted_risk(R, SX, "arm", times=0.5, B=0), "needs a forest of an Event"),
    (lambda: survx.adjusted_risk(B, SX, "arm", times=0.5, method="aiptw", B=0), "takes an outcome model fitted by"),
    (lambda: survx.cif_coherent(A, newdata=SX, times=0.5), "fitted to competing risks"),
    (lambda: survx.predictive_bound(E, SX, horizon=1), "delayed entry"),
    (lambda: survx.assess(T, data=SX, times=0.5), "effect of a treatment"),
    (lambda: survx.cindex(T), "gives no risk score"),
    (lambda: survx.proximity(T), "not SurvXCausalForest"),
    (lambda: T.predict(times=2), "times"),
    (lambda: survx.importance(T, type="permute"), "only the split importance"),
    (lambda: survx.importance(T, groups={"a": ["x"]}), "groups is not used"),
    (lambda: survx.forest_tree(P), "carry no estimate"),
    (lambda: survx.forest_tree(A, 99), "between 1 and 60"),
    (lambda: survx.forest_tree(R, times=1), "times applies to"),
    (lambda: survx.causal_forest("Event(time, status) ~ x", SX, "arm", horizon=1, rng=1), "one event type"),
    (lambda: survx.causal_forest("Event(time, event) ~ x", SX, "arm", horizon=9, rng=1), "beyond the follow-up"),
    (lambda: survx.causal_forest("y ~ x + arm", SX, "arm", rng=1), "must not be among"),
    (lambda: survx.causal_forest("y ~ x", SX, "g", rng=1), "exactly two values"),
    (lambda: survx.causal_forest("y ~ x", SX, "arm", propensity=[0.2, 0.4], rng=1), "propensity must be"),
    (lambda: survx.average_effect(T, subset=[1]), "fewer than two rows"),
])
def test_refusals_of_combinations(make, text):
    with pytest.raises(SurvXError, match=text):
        make()


def test_the_average_effect_by_hand():
    c = survx.causal_forest("y ~ x + z", SX, "arm", ntree=200, nuisance_trees=100, rng=1)
    g = c.tau + (c.W - c.e) / (c.e * (1 - c.e)) * (D["y"] - c.m - (c.W - c.e) * c.tau)            # Athey and Wager (2019), eq. 8
    ok = np.isfinite(g)                                                                               # rows without an out-of-bag effect are left out
    a = survx.average_effect(c)
    np.testing.assert_allclose([a["estimate"][0], a["se"][0]], [g[ok].mean(), g[ok].std(ddof=1) / np.sqrt(ok.sum())], rtol=1e-9)
    b = survx.average_effect(c, subset=D["x"] > 0)
    np.testing.assert_allclose(b["estimate"][0], g[ok & (D["x"] > 0)].mean(), rtol=1e-9)


def test_the_usage_score_of_the_representative_tree_by_hand():
    f, u = survx.rforest("y ~ x + z", D, ntree=8, nodesize=30, rng=3), []
    for b in range(1, 9):                                                                             # Laabs et al. (2024), sec. 3
        t = survx.forest_tree(f, b)
        inner = ~t["leaf"]
        u.append([sum(0.5 ** k for k in t["depth"][inner & (t["variable"] == v)]) / (len(set(t["depth"][inner])) or 1) for v in ("x", "z")])
    u = np.array(u)
    r = survx.representative_tree(f, matrix=True).attrs["representative"]
    np.testing.assert_allclose(r["dist"], ((u[:, None] - u[None]) ** 2).sum(axis=2), atol=1e-12)
    np.testing.assert_allclose(r["mean_distance"], r["dist"].sum(axis=1) / 7, atol=1e-12)


def test_a_bootstrap_sample_has_as_many_rows_as_the_data():
    size = lambda **k: np.asarray(survx.rforest("y ~ x + z", D, ntree=5, sample="bootstrap", rng=1, **k).inbag).reshape(5, N).sum(axis=1).tolist()
    assert size() == [N] * 5 and size(sample_fraction=0.5) == [round(N / 2)] * 5


def test_the_threshold_of_the_minimal_depth_is_the_mean_under_no_effect():
    f = survx.rforest("y ~ x + z", D, ntree=1, sample="none", nodesize=12, rng=3)                      # Ishwaran et al. (2010), sec. 2.3: every split node takes a covariate at random
    t = survx.forest_tree(f, 1)
    deep, total, mean = int(max(t["depth"])), 0.0, 0.0
    for k in range(deep):
        above, here = (np.count_nonzero(~t["leaf"] & (t["depth"] < k)), np.count_nonzero(~t["leaf"] & (t["depth"] == k)))
        p = 0.5 ** above * (1 - 0.5 ** here)
        total, mean = total + p, mean + k * p
    np.testing.assert_allclose(survx.min_depth(f).attrs["threshold"], mean + deep * (1 - total), rtol=1e-12)


def test_a_forest_does_not_depend_on_the_unit_of_the_data():
    k = 2.0 ** -40                                                                                      # a power of two: no rounding
    one = dict(ntree=10, rng=4)
    d = dict(D, t=D["y"] - D["y"].min() + 1, s=np.arange(N) % 3)
    d["u"], d["v"] = d["y"] * k, d["z"] * k
    d["same"] = np.full(N, 0.1)
    new = {c: d[c][:9] for c in ("x", "z", "v", "g")}
    of = lambda f, **a: np.asarray(survx.rforest(f, d, **{**one, **a}).predict(new, **({"type": "cif", "cause": 1} if "Event" in f else {})))
    np.testing.assert_array_equal(of("u ~ x + z") / k, of("y ~ x + z"))
    np.testing.assert_array_equal(of("y ~ x + v"), of("y ~ x + z"))
    np.testing.assert_array_equal(of("Event(t, s) ~ x + z", cause_weights=[k, 2 * k]), of("Event(t, s) ~ x + z", cause_weights=[1, 2]))
    assert survx.rforest("same ~ x + z", d, **one).trees["tree_start"].tolist() == list(range(11))      # no split: the outcome varies by rounding only


@pytest.mark.parametrize("ties", [False, True])
def test_the_out_of_bag_error_counts_every_pair(ties):
    g = np.random.default_rng(5)
    x, t, s = g.normal(size=90), g.exponential(size=90), g.integers(0, 2, 90)
    t = np.ceil(4 * t) if ties else t
    f = survx.rforest("Event(t, s) ~ x", dict(x=x, t=t, s=s), ntree=6, nodesize=15, rng=1)
    r = np.ravel(np.asarray(f.predict(type="mortality")))
    pairs = [(r[i], r[j]) for i in range(90) for j in range(90) if s[i] == 1 and i != j and not np.isnan(r[i] + r[j]) and (t[i] < t[j] or (t[i] == t[j] and s[j] == 0))]
    np.testing.assert_allclose(np.ravel(f.error)[0], 1 - np.mean([1.0 if a > b else 0.5 if a == b else 0.0 for a, b in pairs]), rtol=1e-12)
