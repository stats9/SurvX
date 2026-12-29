"""survx.sklearn: the estimators give the numbers of the functions of the package, and work inside pipelines, cross-validation, grid search, clone() and pickle."""
import inspect
import pickle
import warnings

import numpy as np
import pandas as pd
import pytest

pytest.importorskip("sklearn", minversion="1.6")
from sklearn.base import clone
from sklearn.compose import ColumnTransformer
from sklearn.exceptions import NotFittedError
from sklearn.feature_selection import SelectFromModel
from sklearn.impute import SimpleImputer
from sklearn.model_selection import GridSearchCV, KFold, cross_val_predict, cross_val_score, cross_validate
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import OneHotEncoder, StandardScaler

import survx
from survx import SurvXError
from survx import sklearn as sk

r = np.random.default_rng(5)
N = 240
D = pd.DataFrame({"age": r.normal(60, 9, N), "x": r.normal(size=N), "body mass": r.normal(25, 3, N)})
G = pd.Series(np.where(np.arange(N) % 3 == 0, "a", "b"))
A, B, C = r.exponential(4 * np.exp(-0.7 * D.x)), r.exponential(6, N), r.uniform(0.5, 9, N)
T = np.minimum(np.minimum(A, B), C)
S = np.where(T == C, 0, np.where(T == A, 1, 2))
Y, Y1 = sk.make_outcome(T, S), sk.make_outcome(T, S == 1)
DATA = {**{k: D[k] for k in D}, "g": G, "time": T, "status": S, "event": (S == 1).astype(int)}
ALL = "age + x + `body mass`"
TIMES = [1.0, 2.0, 4.0]
CASES = {"cox": (sk.CoxSurvival(), Y1, lambda: survx.cox(f"Event(time, event) ~ {ALL}", DATA)),
         "parametric": (sk.ParametricSurvival(baseline="loglogistic"), Y1, lambda: survx.parsurv(f"Event(time, event) ~ {ALL}", DATA, baseline="loglogistic")),
         "finegray": (sk.FineGraySurvival(cause=2), Y, lambda: survx.fg(f"Event(time, status) ~ {ALL}", DATA, cause=2)),
         "penalized": (sk.PenalizedFineGray(select="bic"), Y, lambda: survx.fg_path(f"Event(time, status) ~ {ALL}", DATA, select="bic")),
         "csc": (sk.CauseSpecificSurvival(cause=2), Y, lambda: survx.csc(f"Event(time, status) ~ {ALL}", DATA)),
         "csc_weibull": (sk.CauseSpecificSurvival(baseline="weibull"), Y, lambda: survx.csc(f"Event(time, status) ~ {ALL}", DATA, baseline="weibull")),
         "directcif": (sk.DirectCIFSurvival(), Y, lambda: survx.directcif(f"Event(time, status) ~ {ALL}", DATA))}
FUNCTIONS = {"CoxSurvival": survx.cox, "ParametricSurvival": survx.parsurv, "FineGraySurvival": survx.fg, "PenalizedFineGray": survx.fg_path, "CauseSpecificSurvival": survx.csc,
             "DirectCIFSurvival": survx.directcif}


@pytest.mark.parametrize("name", CASES)
def test_estimators_give_the_numbers_of_the_functions(name):
    est, y, make = CASES[name]
    est, fit = clone(est).fit(D, y), make()
    cause = getattr(est, "cause", 1) or 1
    by = {"cause": cause} if name in ("csc", "csc_weibull", "directcif") else {}
    c = fit.coef()
    c = c[f"cause{cause}"] if name.startswith("csc") else c
    at = [f"{cause}:{k}" if name == "directcif" else k for k in ("age", "x", "`body mass`")]
    np.testing.assert_array_equal(est.coef_, [c.values[list(c.names).index(k)] for k in at])
    new = D.iloc[:7]
    F = est.predict_cumulative_incidence(new, TIMES)
    want = 1 - np.asarray(fit.predict(DATA_NEW(7), times=TIMES, type="survival")) if name in ("cox", "parametric") else np.asarray(fit.predict(DATA_NEW(7), times=TIMES, **by))
    assert F.shape == (7, 3)
    np.testing.assert_allclose(F, want, atol=1e-14)
    if name in ("cox", "parametric"):
        np.testing.assert_allclose(est.predict_survival(new, TIMES), 1 - F, atol=1e-14)
    if name == "cox":
        np.testing.assert_array_equal(est.predict(new), fit.predict(DATA_NEW(7), type="lp"))
    else:
        assert est.horizon_ == np.median(T)
        np.testing.assert_array_equal(est.predict(new), est.predict_cumulative_incidence(new, est.horizon_)[:, 0])
    assert est.score(D, y) == survx.cindex(est.predict(D), time=T, status=y["event"].astype(int), cause=cause).concordance == survx.cindex(fit, cause=cause).concordance
    np.testing.assert_allclose(clone(est).fit(D.to_numpy(), y).predict(new.to_numpy()), est.predict(new), rtol=1e-12)
    copy = pickle.loads(pickle.dumps(est))
    np.testing.assert_array_equal(copy.predict(new), est.predict(new))
    assert list(est.feature_names_in_) == list(D) and est.n_features_in_ == 3


def test_forest():
    est = clone(sk.ForestSurvival(cause=2, ntree=60, rng=1)).fit(D, Y)
    fit = survx.rforest(f"Event(time, status) ~ {ALL}", DATA, ntree=60, rng=1)
    new = D.iloc[:7]
    np.testing.assert_array_equal(est.predict_cumulative_incidence(new, TIMES), fit.predict(DATA_NEW(7), times=TIMES, cause=2).values)
    assert est.score(D, Y) == survx.cindex(est.predict(D), time=T, status=S, cause=2).concordance
    t = survx.importance(fit)
    want = {str(v).strip("`"): x for v, o, x in zip(t["variable"], t["outcome"], t["importance"]) if o.endswith("cause 2")}
    np.testing.assert_array_equal(est.feature_importances_, [want[k] for k in D])
    np.testing.assert_array_equal(pickle.loads(pickle.dumps(est)).predict(new), est.predict(new))
    assert not hasattr(est, "coef_") and np.isfinite(cross_val_score(sk.ForestSurvival(ntree=30, rng=1), D, Y1, cv=3)).all()
    with pytest.raises(SurvXError, match="rng is required"):
        sk.ForestSurvival().fit(D, Y)


def DATA_NEW(n):
    return {k: v[:n] for k, v in DATA.items()}


@pytest.mark.parametrize("name", FUNCTIONS)
def test_parameters_are_those_of_the_function(name):
    cls, f = getattr(sk, name), inspect.signature(FUNCTIONS[name]).parameters
    have = cls().get_params()
    assert set(f) - set(have) <= {"data", "weights", "tt"} and set(have) - set(f) <= {"horizon", "cause"}
    assert all(have[k] == f[k].default or have[k] is None and type(f[k].default).__name__.startswith("Unset") for k in have if k in f and k != "formula")
    import sklearn.utils.estimator_checks as checks
    for check in ("check_parameters_default_constructible", "check_no_attributes_set_in_init", "check_get_params_invariance", "check_set_params", "check_estimator_cloneable", "check_estimator_repr"):
        if hasattr(checks, check):
            getattr(checks, check)(name, cls())
    assert set(clone(cls()).get_params()) == set(have) and all(k in cls.__doc__ or "..." in cls.__doc__ for k in have)
    with pytest.raises(TypeError):
        cls(no_such_parameter=1)


def test_pipelines_searches_and_scorers():
    X = D.assign(g=G)
    X.loc[3, "age"] = np.nan
    pre = ColumnTransformer([("numbers", make_pipeline(SimpleImputer(), StandardScaler()), ["age", "x", "body mass"]), ("groups", OneHotEncoder(drop="first"), ["g"])])
    pipe = make_pipeline(pre, sk.FineGraySurvival())
    cv = KFold(4, shuffle=True, random_state=1)
    assert np.isfinite(cross_val_score(pipe, X, Y, cv=cv)).all()
    out = cross_validate(pipe, X, Y, cv=cv, scoring={"c": sk.concordance_scorer(), "uno": sk.concordance_scorer("uno", tau=5), "brier": sk.brier_scorer(3), "ipa": sk.brier_scorer(3, ipa=True),
                                                     "ibs": sk.integrated_brier_scorer(TIMES), "auc": sk.auc_scorer(3)}, error_score="raise")
    assert all(np.isfinite(out[f"test_{k}"]).all() for k in ("c", "uno", "brier", "ipa", "ibs", "auc")) and (out["test_brier"] < 0).all() and (out["test_c"] > 0.5).all()
    search = GridSearchCV(sk.PenalizedFineGray(select="bic"), {"lambda_": [0.001, 0.05, 0.3], "penalty": ["lasso", "ridge"]}, scoring=sk.brier_scorer(3), cv=cv, error_score="raise").fit(D, Y)
    assert search.best_params_["lambda_"] < 0.3
    assert sk.cumulative_incidence(search, D, TIMES).shape == sk.cumulative_incidence(clone(pipe).fit(X, Y), X, TIMES).shape == (N, 3)
    assert cross_val_predict(sk.CoxSurvival(), D, Y1, cv=cv).shape == (N,)
    assert SelectFromModel(sk.CoxSurvival(), threshold=0.3).fit(D, Y1).get_support().tolist() == [False, True, False]


def test_scorers_give_the_numbers_of_the_functions():
    est = sk.CauseSpecificSurvival().fit(D, Y)
    F = est.predict_cumulative_incidence(D, TIMES)
    w = np.where(np.arange(N) % 2, 1.0, 2.0)
    for weights in (None, w):
        b = survx.brier_score(T, S, F[:, 1], 2, weights=weights)
        assert sk.brier_scorer(2)(est, D, Y, weights) == -b["brier"] and sk.brier_scorer(2, ipa=True)(est, D, Y, weights) == b["ipa"]
        assert sk.auc_scorer(2)(est, D, Y, weights) == survx.auc_t(T, S, F[:, 1], 2, weights=weights)
        assert est.score(D, Y, weights) == survx.cindex(est.predict(D), time=T, status=S, weights=weights).concordance
    a = survx.assess(est.model_, times=TIMES)
    row = {k: np.asarray(a.integrated[k])[0] for k in ("ibs", "ipa")}
    np.testing.assert_allclose([-sk.integrated_brier_scorer(TIMES)(est, D, Y), sk.integrated_brier_scorer(TIMES, ipa=True)(est, D, Y)], [row["ibs"], row["ipa"]], rtol=1e-12)
    assert sk.auc_scorer(2, cause=1)(est, D, Y) == sk.auc_scorer(2)(est, D, Y) and repr(sk.auc_scorer(2)) == "auc_scorer(time=2.0, cause=None)"
    assert pickle.loads(pickle.dumps(sk.auc_scorer(2)))(est, D, Y) == sk.auc_scorer(2)(est, D, Y)


def test_polars():
    pl = pytest.importorskip("polars")
    P = pl.DataFrame({**{k: D[k].to_numpy() for k in D}, "g": G.tolist()})
    np.testing.assert_array_equal(sk.CoxSurvival().fit(P, Y1).predict(P), sk.CoxSurvival().fit(D.assign(g=G), Y1).predict(D.assign(g=G)))


def test_formulas_weights_entry_and_the_outcomes_of_other_packages():
    X = D.assign(g=G)
    w, entry = np.where(np.arange(N) % 2, 1.0, 2.0), 0.3 * T
    est = sk.CoxSurvival("~ x + ns(age, 3) + strata(g)", ties="breslow").fit(X, sk.make_outcome(T, S == 1, entry), sample_weight=w)
    fit = survx.cox("Event(time, event, entry = entry) ~ x + ns(age, 3) + strata(g)", {**DATA, "entry": entry}, ties="breslow", weights=w)
    np.testing.assert_array_equal(np.asarray(est.model_.coef()), np.asarray(fit.coef()))
    with pytest.raises(AttributeError, match="model_.coef"):
        est.coef_
    with pytest.raises(SurvXError, match="delayed entry"):
        est.score(X, sk.make_outcome(T, S == 1, entry))
    late = clone(sk.FineGraySurvival()).fit(D, sk.make_outcome(T, S, entry)).model_                     # the default of the variance is known as such after clone()
    assert late.variance == survx.fg(f"Event(time, status, entry = entry) ~ {ALL}", {**DATA, "entry": entry}).variance
    other = np.array(list(zip(S == 1, T)), dtype=[("death", "?"), ("days", "<f8")])                     # as sksurv.util.Surv
    swapped = np.array(list(zip(T, S)), dtype=[("time", "<f8"), ("event", "<i8")])                      # as comprisk.Surv
    np.testing.assert_array_equal(sk.CoxSurvival().fit(D, other).coef_, sk.CoxSurvival().fit(D, Y1).coef_)
    np.testing.assert_array_equal(sk.FineGraySurvival().fit(D, swapped).coef_, sk.FineGraySurvival().fit(D, Y).coef_)
    numbered = sk.CoxSurvival().fit(pd.DataFrame(D.to_numpy()), Y1)
    np.testing.assert_allclose(numbered.predict(pd.DataFrame(D.to_numpy()[:5])), sk.CoxSurvival().fit(D, Y1).predict(D[:5]), rtol=1e-12)


@pytest.mark.parametrize("call, words", [
    (lambda: sk.CoxSurvival().fit(D, T), "make_outcome"), (lambda: sk.CoxSurvival().fit(D, Y1[:9]), "240 rows but y has 9"), (lambda: sk.CoxSurvival().fit(D[["x"]].assign(x=np.nan), Y1), "SimpleImputer"),
    (lambda: sk.CoxSurvival().fit(D["x"].to_numpy(), Y1), "2D"), (lambda: sk.CoxSurvival().fit(D.to_numpy() * np.nan, Y1), "NaN"), (lambda: sk.CoxSurvival("x").fit(D, Y1), "one-sided"),
    (lambda: sk.CoxSurvival().fit(D.rename(columns={"x": ".time"}), Y1), "rename"), (lambda: sk.CoxSurvival().fit(D, Y1).predict(D[["x"]]), "feature"), (lambda: sk.CoxSurvival().fit(D, Y1).predict(D[["x", "age", "body mass"]]), "order"),
    (lambda: sk.CoxSurvival().fit(D, Y), "0/1|competing|status"), (lambda: sk.FineGraySurvival(horizon=-1).fit(D, Y), "horizon"), (lambda: sk.CoxSurvival().fit(D, Y1, sample_weight=[1, 2]), "sample_weight"),
    (lambda: sk.CoxSurvival().fit(D, Y1).predict_survival(D, [-1]), "times"), (lambda: sk.CoxSurvival(ties="no").fit(D, Y1), "ties"), (lambda: sk.CoxSurvival(max_iter=None).fit(D, Y1), "max_iter"), (lambda: sk.make_outcome([1, 2], [1]), "status"), (lambda: sk.make_outcome([1, -2], [1, 0]), "time"),
    (lambda: sk.make_outcome([1, 2], [1, 0.5]), "status"), (lambda: sk.make_outcome([1, 2], [1, 0], [2, 0]), "entry"), (lambda: sk.concordance_scorer("kendall"), "method"), (lambda: sk.concordance_scorer(tau=-1), "tau"),
    (lambda: sk.brier_scorer([1, 2]), "time"), (lambda: sk.brier_scorer(1, ipa=2), "ipa"), (lambda: sk.auc_scorer(1, cause=0), "cause"), (lambda: sk.integrated_brier_scorer([1]), "times"),
    (lambda: sk.cumulative_incidence(StandardScaler().fit(D), D, 1), "StandardScaler"), (lambda: sk.CauseSpecificSurvival(cause=3).fit(D, Y).predict(D), "cause")])
def test_invalid_input_is_refused_by_name(call, words):
    with pytest.raises((SurvXError, ValueError), match=words):
        call()


def test_an_estimator_that_was_not_fitted_says_so():
    for f in ("predict", "predict_cumulative_incidence"):
        with pytest.raises(NotFittedError):
            getattr(sk.CoxSurvival(), f)(D, *([[1]] if f != "predict" else []))


def test_the_package_does_not_import_scikit_learn():
    import subprocess
    import sys
    code = "import sys, survx; print('sklearn' in sys.modules)"
    assert subprocess.run([sys.executable, "-c", code], capture_output=True, text=True, check=True).stdout.strip() == "False"
