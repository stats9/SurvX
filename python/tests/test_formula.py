"""Stage 2: the formula layer against expectations built by hand (R's rules) and independent numpy/scipy references."""
import warnings

import numpy as np
import pytest

from reference import contr_poly_ref, ns_basis_ref, quantile7_ref
from survx._errors import SurvXError
from survx._formula import (drop_terms, model_frame, model_matrix, sx_frame, sx_groups, sx_new_strata, sx_new_x, terms_formula)
from survx._rlang import FormulaError, deparse, parse_expression, parse_formula

pd = pytest.importorskip("pandas")
LHS = "Event(time, status) ~ "


def make(n=24, seed=0):
    rng = np.random.default_rng(seed)
    d = {"time": rng.exponential(5, n) + 0.1, "status": (np.arange(n) % 3 != 0).astype(float), "x": rng.normal(size=n),
         "w": rng.normal(size=n) + 3.0, "g": np.tile(np.array(list("abc"), dtype=object), n // 3),
         "h": np.tile(np.array(list("pq"), dtype=object), n // 2), "flag": np.tile([True, False, False, True], n // 4),
         "id": np.tile(np.arange(6), n // 6),
         "grade": pd.Categorical(np.array(["lo", "mid", "hi"])[np.r_[0, 1, 2, rng.integers(0, 3, n - 3)]],
                                 categories=["lo", "mid", "hi"], ordered=True)}
    return pd.DataFrame(d)


D = make()


def frame(rhs, data=D, **kw):
    return sx_frame(LHS + rhs, data, **kw)


def mm(rhs, data=D):
    tt = terms_formula(parse_formula("~ " + rhs), data_names=list(data.columns))
    mf = model_frame(tt, data)
    return model_matrix(tt, mf) + (tt,)


# ---------------------------------------------------------------------------------------------- syntax
@pytest.mark.parametrize("text,out", [
    ("y~a*b-1", "y ~ a * b - 1"), ("y ~ I(age/10)", "y ~ I(age/10)"), ("y ~ x^2", "y ~ x^2"), ("y ~ x**2", "y ~ x^2"),
    ("y ~ log(x,base=2)", "y ~ log(x, base = 2)"), ("y ~ splines::ns(x,3)", "y ~ splines::ns(x, 3)"),
    ("y ~ I(a%%2 + b%/%3)", "y ~ I(a%%2 + b%/%3)"), ("y ~ I(a %in% c(1,2))", "y ~ I(a %in% c(1, 2))"),
    ("y ~ I(-x) + I(!a)", "y ~ I(-x) + I(!a)"), ("y ~ `my var`", "y ~ `my var`"), ("y ~ I(1e5 + 0.5 + 10L)", "y ~ I(1e+05 + 0.5 + 10L)"),
    ("y ~ I(a == 'b')", 'y ~ I(a == "b")'), ("~ x", "~x"), ("y ~ (a + b)^2", "y ~ (a + b)^2"),
])
def test_deparse_follows_r(text, out):
    assert deparse(parse_formula(text)) == out


@pytest.mark.parametrize("bad", ["y ~ x z", "y x", "y ~ ", "y ~ x[1]", "y ~ (x", "y ~ if", "y ~ x ~ z", "y ~ 1x", "Event(a, b)"])
def test_unparsable_formulas_raise(bad):
    with pytest.raises(FormulaError):
        parse_formula(bad)


def test_precedence_of_unary_minus_and_power():
    assert deparse(parse_expression("-x^2")) == "-x^2"
    assert parse_expression("-x^2").fn.name == "-" and len(parse_expression("-x^2").args) == 1
    assert parse_expression("-a:b").fn.name == ":"
    assert parse_expression("a + b * c").fn.name == "+"
    assert parse_expression("2^3^2").args[1].fn.name == "^"


# ---------------------------------------------------------------------------------------------- terms
@pytest.mark.parametrize("rhs,labels,intercept", [
    ("b:a + a + b*c - a", ["b", "c", "b:a", "b:c"], 1), ("a/b + (c+d)^2", ["a", "c", "d", "a:b", "c:d"], 1),
    ("(a+b+c)^2", ["a", "b", "c", "a:b", "a:c", "b:c"], 1), ("a*b*c", ["a", "b", "c", "a:b", "a:c", "b:c", "a:b:c"], 1),
    ("a + b - 1", ["a", "b"], 0), ("0 + a", ["a"], 0), ("a + 0", ["a"], 0), ("a - 0", ["a"], 1), ("-1 + a", ["a"], 0),
    ("1 + a", ["a"], 1), ("a + b + a", ["a", "b"], 1), ("x^2", ["x"], 1), ("(a+b)/c", ["a", "b", "a:b:c"], 1),
    ("a:b + a", ["a", "a:b"], 1), ("(a + b) * c - a:c", ["a", "b", "c", "b:c"], 1),
])
def test_terms_labels_and_intercept(rhs, labels, intercept):
    t = terms_formula(parse_formula("y ~ " + rhs))
    assert t.term_labels == labels and t.intercept == intercept


def test_factors_matrix_codes():
    t = terms_formula(parse_formula("y ~ b:a + a + b*c - a"))             # variables y, b, a, c; terms b, c, b:a, b:c
    assert t.var_names == ["y", "b", "a", "c"]
    assert t.factors.tolist() == [[0, 0, 0, 0], [1, 0, 2, 1], [0, 0, 1, 0], [0, 1, 0, 1]]
    t = terms_formula(parse_formula("y ~ a:b"))                           # no margins: both coded by indicators
    assert t.factors[:, 0].tolist() == [0, 2, 2]


def test_variables_removed_by_minus_stay_in_the_model_frame():
    t = terms_formula(parse_formula("y ~ a - b"))
    assert t.var_names == ["y", "a", "b"] and t.term_labels == ["a"]


def test_dot_expands_to_data_columns_without_the_response_symbols():
    t = terms_formula(parse_formula("Event(time, status) ~ ."), data_names=["time", "status", "x", "g"])
    assert t.term_labels == ["x", "g"]
    t = terms_formula(parse_formula("Event(time, status) ~ . - x"), data_names=["time", "status", "x", "g"])
    assert t.term_labels == ["g"]
    t = terms_formula(parse_formula("y ~ .^2"), data_names=["y", "a", "b", "c"])
    assert t.term_labels == ["a", "b", "c", "a:b", "a:c", "b:c"]
    with pytest.raises(FormulaError, match="'.'"):
        terms_formula(parse_formula("y ~ ."))


@pytest.mark.parametrize("rhs,msg", [("a + 2", "only 0 and 1"), ("a %in% b", "%in%"), ("a^x", "power"),
                                     ("(a+b)^0", "power"), ("y", "response"), ("'a'", "invalid term")])
def test_invalid_terms_are_refused(rhs, msg):
    with pytest.raises(FormulaError, match=msg):
        terms_formula(parse_formula("y ~ " + rhs))


def test_long_formulas():
    names = [f"v{j}" for j in range(600)]
    t = terms_formula(parse_formula("y ~ " + " + ".join(names) + " - v3 + v1 + v0:v2"))
    assert t.term_labels == names[:3] + names[4:] + ["v0:v2"] and t.factors.shape == (601, 600)
    with pytest.raises(FormulaError, match="response ~ ."):
        terms_formula(parse_formula("y ~ " + " + ".join(f"v{j}" for j in range(3000))))


def test_drop_terms_rebuilds_the_formula_from_the_labels():
    t = terms_formula(parse_formula("y ~ s(g) + b:a + c"), specials=("s",))
    new = drop_terms(t, [0])
    assert new.term_labels == ["c", "b:a"] and new.var_names == ["y", "c", "b", "a"] and new.specials == {}


# ---------------------------------------------------------------------------------------------- model matrix
def test_treatment_contrasts_and_names():
    X, names, assign, ctr, _ = mm("g + x")
    assert names == ["(Intercept)", "gb", "gc", "x"] and assign.tolist() == [-1, 0, 0, 1] and ctr == {"g": "contr.treatment"}
    g = D["g"].to_numpy()
    expect = np.column_stack([np.ones(len(g)), g == "b", g == "c", D["x"]]).astype(float)
    assert np.array_equal(X, expect)


def test_no_intercept_codes_the_first_factor_by_indicators():
    X, names, _, _, _ = mm("0 + g")
    assert names == ["ga", "gb", "gc"] and np.array_equal(X.sum(axis=1), np.ones(len(X)))
    _, names, _, _, _ = mm("0 + g + h")
    assert names == ["ga", "gb", "gc", "hq"]
    _, names, _, _, _ = mm("g + h - 1")
    assert names == ["ga", "gb", "gc", "hq"]


def test_interactions_names_order_and_values():
    X, names, assign, _, _ = mm("g * x")
    assert names == ["(Intercept)", "gb", "gc", "x", "gb:x", "gc:x"] and assign.tolist() == [-1, 0, 0, 1, 2, 2]
    assert np.allclose(X[:, 4], (D["g"] == "b") * D["x"])
    _, names, _, _, _ = mm("x:g")
    assert names == ["(Intercept)", "x:ga", "x:gb", "x:gc"]
    _, names, _, _, _ = mm("g:h")                                        # the first factor varies fastest
    assert names == ["(Intercept)", "ga:hp", "gb:hp", "gc:hp", "ga:hq", "gb:hq", "gc:hq"]
    _, names, _, _, tt = mm("h + g:h")                                    # variables h, g: g has its margin h, h has not
    assert tt.term_labels == ["h", "h:g"] and names == ["(Intercept)", "hq", "hp:gb", "hq:gb", "hp:gc", "hq:gc"]


def test_ordered_factor_uses_polynomial_contrasts():
    X, names, _, ctr, _ = mm("grade")
    assert names == ["(Intercept)", "grade.L", "grade.Q"] and ctr == {"grade": "contr.poly"}
    codes = pd.Categorical(D["grade"]).codes
    assert np.allclose(X[:, 1:], contr_poly_ref(3)[codes], atol=1e-12)


def test_logical_variables_and_comparisons_are_indicator_columns():
    _, names, _, ctr, _ = mm("flag + I(x > 0)")
    assert names == ["(Intercept)", "flagTRUE", "I(x > 0)TRUE"] and ctr == {"flag": "contr.treatment", "I(x > 0)": "contr.treatment"}


def test_transformations_and_labels():
    X, names, _, _, _ = mm("log(w) + I(x/10) + sqrt(w) + exp(x) + abs(x) + log(w, base = 2) + log1p(w)")
    assert names[1:] == ["log(w)", "I(x/10)", "sqrt(w)", "exp(x)", "abs(x)", "log(w, base = 2)", "log1p(w)"]
    assert np.allclose(X[:, 6], np.log2(D["w"])) and np.allclose(X[:, 2], D["x"] / 10)


def test_factor_function_levels_labels_and_ordered():
    _, names, _, ctr, _ = mm("factor(id)")
    assert names[1] == "factor(id)1" and len(names) == 6
    _, names, _, _, _ = mm("factor(g, levels = c('c', 'b', 'a'))")
    assert names == ["(Intercept)", "factor(g, levels = c(\"c\", \"b\", \"a\"))b", "factor(g, levels = c(\"c\", \"b\", \"a\"))a"]
    _, names, _, ctr, _ = mm("factor(g, labels = c('x', 'y', 'z'))")
    assert names[1].endswith("y") and names[2].endswith("z")
    _, names, _, ctr, _ = mm("factor(g, ordered = TRUE)")
    assert names[1].endswith(".L") and list(ctr.values()) == ["contr.poly"]


def test_character_columns_become_factors_and_missing_rows_are_omitted():
    d = D.copy()
    d["x"] = d["x"].astype(float)
    d.loc[2, "x"] = np.nan
    d["g"] = d["g"].astype(object)
    d.loc[5, "g"] = None
    fr = sx_frame(LHS + "x + g", d)
    assert fr.mf.nrow == len(d) - 2 and list(fr.mf.omitted) == [2, 5] and fr.xlevels == {"g": ["a", "b", "c"]}


def test_levels_of_factor_calls_are_taken_before_rows_are_omitted():
    d = D.copy()
    d["g"] = d["g"].astype(object)
    d.loc[0, "g"] = "z"
    d.loc[0, "x"] = np.nan
    fr = sx_frame(LHS + "x + g", d)
    assert fr.xlevels == {"g": ["a", "b", "c"]}                          # a character column: the levels of the kept rows
    with pytest.raises(FormulaError, match="constant in the data.*factor\\(g\\)z"):
        sx_frame(LHS + "x + factor(g)", d)                               # factor() sees the row that is omitted afterwards


def test_one_level_factor_and_unknown_contrasts_are_errors():
    d = D.copy()
    d["k"] = "one"
    with pytest.raises(FormulaError, match="2 or more levels"):
        sx_frame(LHS + "k + x", d)


def test_unknown_variable_function_and_data():
    with pytest.raises(FormulaError, match=r"variable 'xx' not found in data; did you mean 'x'\?"):
        frame("xx")
    with pytest.raises(FormulaError, match="could not find function \"foo\".*supported|available in a formula"):
        frame("foo(x)")
    with pytest.raises(SurvXError, match="data is required"):
        sx_frame(LHS + "x", None)
    with pytest.raises(SurvXError, match="dict of columns"):
        sx_frame(LHS + "x", [1, 2, 3])


def test_collinearity_messages():
    d = D.copy()
    d["k"] = 1.0
    with pytest.raises(FormulaError) as e:
        sx_frame(LHS + "x + k", d)
    assert str(e.value) == "constant in the data (no information on its effect): k; remove it from the formula"
    with pytest.raises(FormulaError) as e:
        frame("x + I(x * 2) + w")
    assert str(e.value) == ("a linear combination of the other covariates (its effect cannot be separated from theirs): "
                            "I(x * 2); remove it from the formula")


# ---------------------------------------------------------------------------------------------- splines
@pytest.mark.parametrize("df,intercept", [(1, False), (3, False), (4, True), (5, False)])
def test_ns_matches_the_reference_with_quantile_knots(df, intercept):
    x = D["x"].to_numpy()
    tt = terms_formula(parse_formula(f"~ splines::ns(x, df = {df}, intercept = {'TRUE' if intercept else 'FALSE'})"))
    X, names, _, _ = model_matrix(tt, model_frame(tt, D))
    nk = df - 1 - int(intercept)
    knots = quantile7_ref(x, np.arange(1, nk + 1) / (nk + 1)) if nk > 0 else []
    ref = ns_basis_ref(x, knots, x.min(), x.max(), intercept)
    assert np.abs(X[:, 1:] - ref).max() < 1e-12
    base = f"splines::ns(x, df = {df}, intercept = {'TRUE' if intercept else 'FALSE'})"
    assert names[1:] == ([base] if ref.shape[1] == 1 else [f"{base}{i + 1}" for i in range(ref.shape[1])])     # one column: no suffix, as R


def test_core_ns_basis_matches_the_reference_and_refuses_bad_input():
    from survx._lib import lib
    x = np.r_[np.random.default_rng(5).normal(size=50), [-4.0, -2.0, 2.0, 3.5, np.nan]]
    for knots, bl, br in (([], -2.0, 2.0), ([0.0], -2.1, 2.2), ([-0.5, 0.3, 1.0], -2.0, 2.0)):
        for icpt in (0, 1):
            k = np.array(knots, dtype=np.float64)
            out = np.zeros((len(x), len(k) + 1 + icpt))
            assert lib.sc_ns_basis(len(x), x, len(k), k, bl, br, icpt, out) == 0
            ref = ns_basis_ref(np.nan_to_num(x), k, bl, br, bool(icpt))
            assert np.isnan(out[-1]).all() and np.abs(out[:-1] - ref[:-1]).max() < 1e-13
    out = np.zeros((1, 4))
    one = np.zeros(1)
    assert lib.sc_ns_basis(1, one, 1, np.array([5.0]), -1.0, 1.0, 0, out) == -2        # knot outside the boundary
    assert lib.sc_ns_basis(1, one, 0, np.zeros(0), 1.0, 1.0, 0, out) == -2             # empty boundary
    assert lib.sc_ns_basis(1, one, 0, np.zeros(0), -1.0, 1.0, 2, out) == -1            # not an intercept flag
    assert lib.sc_ns_basis(1, one, 2, np.array([0.5, 0.5]), -1.0, 1.0, 0, out) == -2   # repeated knots
    two = np.zeros((1, 3))
    assert lib.sc_ns_basis(1, one, 2, np.array([0.5, -0.2]), 1.0, -1.0, 0, two) == 0   # unsorted knots and boundary: R sorts them
    ref = np.zeros((1, 3))
    assert lib.sc_ns_basis(1, one, 2, np.array([-0.2, 0.5]), -1.0, 1.0, 0, ref) == 0 and np.array_equal(two, ref)


def test_core_ns_knots_and_contr_poly():
    from survx._lib import lib
    rng = np.random.default_rng(11)
    x = np.r_[rng.normal(size=40), [np.nan, 5.0]]
    ok = x[~np.isnan(x)]
    bk, kn = np.zeros(2), np.zeros(3)
    assert lib.sc_ns_knots(len(x), x, 3, 0, bk, kn) == 0
    assert np.array_equal(bk, [ok.min(), ok.max()])
    assert np.allclose(kn, quantile7_ref(ok, [0.25, 0.5, 0.75]), rtol=0, atol=1e-14)
    bk, kn = np.array([2.0, -1.0]), np.zeros(2)                       # given boundary knots, in any order: x beyond them is left out
    assert lib.sc_ns_knots(len(x), x, 2, 1, bk, kn) == 0 and bk.tolist() == [-1.0, 2.0]
    assert np.allclose(kn, quantile7_ref(ok[(ok >= -1) & (ok <= 2)], [1 / 3, 2 / 3]), rtol=0, atol=1e-14)
    z = np.zeros(2)
    assert lib.sc_ns_knots(3, np.array([1.0, 1.0, 1.0]), 1, 0, z, np.zeros(1)) == -2      # constant x
    assert lib.sc_ns_knots(2, np.array([np.nan, np.nan]), 0, 0, z, np.zeros(0)) == -2     # nothing finite
    assert lib.sc_ns_knots(2, np.array([np.inf, 1.0]), 0, 0, z, np.zeros(0)) == -2
    assert lib.sc_ns_knots(0, np.zeros(0), 0, 0, z, np.zeros(0)) == -1
    for n in range(2, 13):
        out = np.zeros((n, n - 1))
        assert lib.sc_contr_poly(n, out) == 0
        assert np.abs(out - contr_poly_ref(n)).max() < 1e-13
    assert lib.sc_contr_poly(1, np.zeros(1)) == -1 and lib.sc_contr_poly(96, np.zeros(96 * 95)) == -1


def test_ns_with_given_knots_and_boundary_extrapolates_linearly():
    x = D["x"].to_numpy()
    fr = frame("splines::ns(x, knots = c(-0.5, 0.5), Boundary.knots = c(-1, 1))")
    assert np.abs(fr.X - ns_basis_ref(x, [-0.5, 0.5], -1, 1)).max() < 1e-12 and (np.abs(x) > 1).any()


def test_ns_on_new_data_uses_the_stored_knots():
    fr = frame("splines::ns(x, 3) + w")
    nd = pd.DataFrame({"x": [-2.5, 0.0, 0.31, 2.5, np.nan], "w": [1.0, 2.0, 3.0, 4.0, 5.0]})
    X, names = sx_new_x(fr, nd)
    st = fr.terms.predvars["splines::ns(x, 3)"]
    ref = ns_basis_ref(nd["x"].to_numpy(), st["knots"], st["boundary"][0], st["boundary"][1])
    assert np.allclose(X[:4, :3], ref[:4], atol=1e-12) and np.isnan(X[4, :3]).all()
    X2, _ = sx_new_x(fr, D)
    assert np.allclose(X2, fr.X, atol=1e-12)
    assert np.allclose(st["knots"], quantile7_ref(D["x"], [1 / 3, 2 / 3]), atol=1e-14)


def test_ns_errors():
    with pytest.raises(FormulaError, match="constant"):
        frame("splines::ns(k, 3)", D.assign(k=1.0))
    with pytest.raises(FormulaError, match="strictly inside"):
        frame("splines::ns(x, knots = c(-5, 0))")
    with pytest.raises(FormulaError, match="no stored basis"):
        model_frame(terms_formula(parse_formula("~ splines::ns(x, 3)")), D, train=False)
    with pytest.raises(FormulaError, match="whole number"):
        frame("splines::ns(x, 2.5)")


def test_ns_with_an_intercept_is_collinear_in_a_survival_model():
    with pytest.raises(FormulaError, match="linear combination"):
        frame("splines::ns(x, df = 4, intercept = TRUE)")


def test_ns_df_too_small_warns():
    with warnings.catch_warnings(record=True) as rec:
        warnings.simplefilter("always")
        fr = frame("splines::ns(x, df = 0) + w")
    assert any("df' was too small; have used 1" in str(w.message) for w in rec) and fr.X.shape[1] == 2


# ---------------------------------------------------------------------------------------------- the SurvX front end
def test_outcome_columns():
    fr = frame("x")
    assert fr.time.dtype == np.float64 and fr.status.dtype == np.int32 and fr.entry is None and fr.time2 is None
    d = D.assign(entry=0.01, st3=(np.arange(24) % 3).astype(float))
    fr = sx_frame("Event(time, st3) ~ x", d)
    assert sorted(set(fr.status.tolist())) == [0, 1, 2]
    fr = sx_frame("Event(time, status == 1, entry) ~ x", d, entry_ok=True)
    assert fr.entry is not None and np.allclose(fr.entry, 0.01)
    with pytest.raises(FormulaError) as e:
        sx_frame("Event(time, status, entry) ~ x", d, what="km()")
    assert str(e.value) == ("km() does not support delayed entry (left truncation) yet; use cox(), csc() or parsurv(), "
                            "or remove 'entry' from Event()")


def test_status_as_factor_and_logical():
    d = D.assign(sf=pd.Categorical(np.where(np.arange(24) % 3 == 0, "cens", "dead"), categories=["cens", "dead"]))
    a = sx_frame("Event(time, sf) ~ x", d)
    b = sx_frame("Event(time, status) ~ x", D)
    assert np.array_equal(a.status, b.status)                            # the first level is censoring
    assert np.array_equal(sx_frame("Event(time, status == 1) ~ x", D).status, b.status)


def test_left_hand_side_errors():
    with pytest.raises(FormulaError) as e:
        sx_frame("~ x", D)
    assert str(e.value) == "the left-hand side of the formula must be Event(time, status)"
    with pytest.raises(FormulaError) as e:
        sx_frame("log(time) ~ x", D, interval_ok=True)
    assert str(e.value) == "the left-hand side of the formula must be Event(time, status) or Interval(left, right)"


def test_interval_outcome_and_uninformative_rows():
    n = 12
    left, right = np.arange(1.0, n + 1), np.arange(2.0, n + 2)
    left[[1, 4]], right[[1, 4]] = 0.0, np.inf
    d = pd.DataFrame({"left": left, "right": right, "x": np.linspace(-1, 1, n) ** 2 + np.arange(n) % 2})
    fr = sx_frame("Interval(left, right) ~ x", d, interval_ok=True)
    assert fr.mf.nrow == n - 2 and fr.time2 is not None and len(fr.time) == n - 2 and np.all(np.isfinite(fr.time))
    with pytest.raises(FormulaError) as e:
        sx_frame("Interval(left, right) ~ x", d)
    assert str(e.value) == ("this function does not support interval-censored outcomes (Interval()); "
                            "use turnbull(), parsurv() or directcif()")
    allbad = d.assign(left=0.0, right=np.inf)
    with pytest.raises(FormulaError, match="no informative rows"):
        sx_frame("Interval(left, right) ~ x", allbad, interval_ok=True)


def test_strata_cluster_frailty_and_their_rules():
    fr = frame("x + strata(g) + cluster(id)", specials_ok=True)
    assert fr.colnames == ["x"] and fr.strata_levels == ["a", "b", "c"] and fr.strata_vars == ["strata(g)"]
    assert fr.strata.tolist() == [0, 1, 2] * 8 and fr.cluster_var == "cluster(id)" and fr.terms.term_labels == ["x"]
    fr = frame("strata(g, h) + x", specials_ok=True)
    assert fr.strata_levels == ["a, p", "b, p", "c, p", "a, q", "b, q", "c, q"]
    fr = frame("strata(g) + strata(h) + x", specials_ok=True)
    assert fr.strata_levels == ["a, p", "b, p", "c, p", "a, q", "b, q", "c, q"] and fr.strata_vars == ["strata(g)", "strata(h)"]
    fr = frame("strata(g)", specials_ok=True)
    assert fr.X.shape == (24, 0) and fr.terms.term_labels == []
    fr = frame("x + frailty(id)", frailty_ok=True)
    assert fr.frailty_var == "frailty(id)" and fr.colnames == ["x"]
    errors = [("x + strata(g)", dict(what="km()"), "strata() and cluster() are available in cox(), parsurv(), csc() and directcif() (cluster() also in cure()), not in km()"),
              ("x + frailty(id)", dict(what="km()"), "frailty() (shared gamma frailty) is available in cox(), fg() and parsurv(), not in km()"),
              ("tt(x)", dict(what="km()"), "tt() (time-varying coefficients) is available in cox(), not in km()"),
              ("frailty(id) + tt(x)", dict(frailty_ok=True, specials_ok=True, tt_ok=True), "frailty() cannot be combined with tt() (time-varying coefficients)"),
              ("strata(g) * h", dict(specials_ok=True), "strata() cannot be part of an interaction"),
              ("strata(g):x", dict(specials_ok=True), "strata() cannot be part of an interaction"),
              ("cluster(id) + cluster(w)", dict(specials_ok=True), "only one cluster() term is allowed"),
              ("tt(x):h", dict(tt_ok=True), "tt() cannot be part of an interaction; write tt(x) on its own"),
              ("tt(g)", dict(tt_ok=True), "tt() needs a numeric covariate; for a factor, create 0/1 indicator variables")]
    for rhs, kw, msg in errors:
        with pytest.raises(FormulaError) as e:
            frame(rhs, **kw)
        assert str(e.value) == msg, rhs


def test_tt_terms_are_found_and_excluded_from_the_collinearity_check():
    fr = frame("tt(x) + w", tt_ok=True)
    assert fr.tt_cols.tolist() == [0] and fr.colnames == ["tt(x)", "w"]
    fr = frame("x + tt(x)", tt_ok=True)                                  # x and tt(x) are the same column: allowed
    assert fr.tt_cols.tolist() == [1]


def test_new_data_levels_and_strata():
    fr = frame("x + g + strata(h)", specials_ok=True)
    nd = pd.DataFrame({"x": [0.1, np.nan], "g": ["c", "a"], "h": ["q", "p"]})
    X, names = sx_new_x(fr, nd)
    assert names == ["x", "gb", "gc"] and X[0].tolist() == [0.1, 0.0, 1.0] and np.isnan(X[1, 0]) and X[1, 1:].tolist() == [0.0, 0.0]
    assert sx_new_strata(fr, nd).tolist() == [1, 0]
    with pytest.raises(FormulaError) as e:
        sx_new_x(fr, nd.assign(g=["c", "z"]))
    assert str(e.value) == "newdata: factor g has new levels z (a level that the model was not fitted to; the levels of the fit are in the 'xlevels' of the model)"        # R's ngettext counts the levels of the new data (c and z), not the new ones
    with pytest.raises(FormulaError) as e:
        sx_new_strata(fr, nd.assign(h=["q", "zz"]))
    assert str(e.value) == "newdata has strata that are not in the data: zz"
    assert sx_new_x(fr, None)[0] is fr.X and sx_new_strata(frame("x"), nd) is None


def test_new_data_factor_calls_and_ordered_contrasts():
    fr = frame("factor(id) + grade")
    nd = pd.DataFrame({"id": [1, 2], "grade": ["mid", "hi"]})
    X, names = sx_new_x(fr, nd)
    assert names == fr.colnames and X.shape == (2, len(names)) and fr.contrasts["grade"] == "contr.poly"
    assert np.allclose(X[:, -2:], contr_poly_ref(3)[[1, 2]], atol=1e-12)


def test_groups():
    g = sx_groups(LHS + "g", D)
    assert g.group.levels == ["a", "b", "c"] and list(g.group.codes[:3]) == [0, 1, 2] and g.entry is None
    assert sx_groups(LHS + "g + h", D).group.levels == ["a, p", "b, p", "c, p", "a, q", "b, q", "c, q"]
    assert sx_groups(LHS + "1", D).group.levels == ["All patients"]
    assert sx_groups(LHS + "factor(id)", D).group.levels == [str(i) for i in range(6)]
    assert sx_groups(LHS + "I(x > 0)", D).group.levels == ["FALSE", "TRUE"]
    with pytest.raises(FormulaError, match="strata\\(\\) belongs to the regression models"):
        sx_groups(LHS + "strata(g)", D)
    with pytest.raises(FormulaError) as e:
        sx_groups("Event(time, status, entry) ~ g", D.assign(entry=0.0), what="logrank_test()")
    assert str(e.value).startswith("logrank_test() does not support delayed entry")
    assert sx_groups("Event(time, status, entry) ~ g", D.assign(entry=0.0), entry_ok=True).entry is not None
    with pytest.raises(FormulaError, match="needs exact or right-censored times"):
        sx_groups("Interval(time, time) ~ g", D)


def test_model_frame_checks():
    with pytest.raises(FormulaError, match="variable lengths differ"):
        frame("I(c(1, 2))")
    with pytest.raises(SurvXError, match="invalid type"):
        sx_frame(LHS + "x", {"time": np.arange(1.0, 5), "status": np.ones(4), "x": np.array([[1, 2], [3, 4]], dtype=object)})


# ---------------------------------------------------------------------------------------------- found by the first R comparison (2026-11-29)
def test_a_one_column_matrix_variable_is_named_by_the_variable_alone():
    assert frame("splines::ns(x, 1)").colnames == ["splines::ns(x, 1)"]
    assert frame("splines::ns(x, 2)").colnames == ["splines::ns(x, 2)1", "splines::ns(x, 2)2"]


def test_model_frame_names_have_no_backticks_but_column_names_do():
    d = D.copy()
    d["my var"], d["my grp"] = d["w"] / 10, d["h"]
    fr = frame("`my var` + x", d)
    assert fr.terms.var_names == ["Event(time, status)", "my var", "x"] and fr.colnames == ["`my var`", "x"]
    fr = frame("`my grp`", d)
    assert fr.colnames == ["`my grp`q"] and list(fr.xlevels) == ["my grp"] and list(fr.contrasts) == ["my grp"]


def test_new_level_message_is_plural_by_the_levels_of_the_new_data():
    fr = frame("g")
    one = D.iloc[:3].copy()
    one["g"] = ["q"] * 3                                              # one level in the new data, and it is new: "level"
    with pytest.raises(FormulaError, match=r"^newdata: factor g has new level q \(a level"):
        sx_new_x(fr, one)
    two = D.iloc[:3].copy()
    two["g"] = ["q", "a", "a"]                                        # R counts the levels of the new data: "levels"
    with pytest.raises(FormulaError, match=r"^newdata: factor g has new levels q \(a level"):
        sx_new_x(fr, two)


# ---------------------------------------------------------------------------------------------- collinearity: the whole model is refused (decision of 2026-11-29)
@pytest.mark.parametrize("rhs, text", [
    ("x + I(2 * x)", "linear combination"), ("w + I(w + 1)", "linear combination"), ("x + w + I(x - w)", "linear combination"),
    ("I(x * 0 + 1)", "constant in the data"), ("splines::ns(x, 3) + x", "linear combination"),
    ("splines::ns(x, df = 3, intercept = TRUE)", "linear combination"), ("0 + g", "linear combination"), ("g + h - 1 + x", "linear combination"),
    ("x + w + I(x + w)", "linear combination"), ("x + I(x + 1e-9 * w)", "linear combination")])
def test_collinear_columns_stop_the_whole_model(rhs, text):
    with pytest.raises(FormulaError, match=text) as e:
        frame(rhs)
    assert "; remove " in str(e.value) and str(e.value).endswith(" from the formula")


@pytest.mark.parametrize("rhs", ["x + I(x + 1e-4 * w)", "g * h", "x + w + I(x * w)", "x + I(x ^ 2)", "splines::ns(x, 3)", "g + x:h"])
def test_columns_that_are_not_collinear_are_accepted(rhs):
    assert frame(rhs).X.shape[1] >= 1                                  # nothing is dropped: every column of the model matrix stays


def test_nothing_is_dropped_silently():
    fr = frame("x + w + g")
    assert fr.colnames[:2] == ["x", "w"] and fr.X.shape[1] == len(fr.colnames)
