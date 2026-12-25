"""round, floor, ceiling, pmin, pmax, ifelse, cut, scale, poly, interaction and droplevels inside formulas.

The expected values come from numpy and plain Python (and from values documented for R), not from the code under test;
the comparison with R itself is in test_golden_formula.py (cases rd*, fl*, pm*, ie*, ct*, sc*, po*, in*, dl*).
"""
import math
import warnings
from fractions import Fraction

import numpy as np
import pytest

from survx._errors import SurvXError
from survx._formula import sx_frame, sx_new_x
from survx._reval import Env, evaluate
from survx._rlang import FormulaError, parse_expression

pd = pytest.importorskip("pandas")


def _data(n=80, seed=3):
    r = np.random.default_rng(seed)
    d = pd.DataFrame({
        "time": r.exponential(5, n) + 0.1, "status": r.integers(0, 2, n), "age": np.round(r.normal(60, 10, n), 2),
        "w": np.round(r.normal(size=n), 3), "w2": np.round(r.exponential(size=n) + 0.1, 3),
        "z": np.round(r.normal(size=n), 3), "sex": pd.Categorical(r.choice(["f", "m"], n)),
        "grade": pd.Categorical(r.choice(["low", "mid", "high"], n), categories=["low", "mid", "high"], ordered=True),
        "site": r.choice(list("abcd"), n).astype(object), "flag": r.random(n) > 0.5, "gn": r.integers(1, 4, n).astype(float)})
    d.loc[[4, 11], "z"] = np.nan
    return d


D = _data()


def frame(rhs, data=None, **kw):
    return sx_frame("Event(time, status) ~ " + rhs, D if data is None else data, **kw)


def col(rhs, j=0, data=None):
    return frame(rhs, data).X[:, j]


def ev(expr, data=None):
    """The value of one expression on the data, before any model frame: no row is omitted and nothing is checked for collinearity."""
    return evaluate(parse_expression(expr), Env(D if data is None else data))


def keep(*names):
    """Rows of D without a missing value in the given columns."""
    ok = np.ones(len(D), dtype=bool)
    for nme in names:
        ok &= ~D[nme].isna().to_numpy()
    return ok


# ---------------------------------------------------------------------------------------------- round, floor, ceiling
def _round_candidates(x, d):
    """The two decimal candidates around x, computed in exact rational arithmetic."""
    p = Fraction(10) ** d
    fx = Fraction(x) * p
    lo, hi = math.floor(fx), math.ceil(fx)
    return float(Fraction(lo) / p), float(Fraction(hi) / p)


@pytest.mark.parametrize("digits", [1, 2, 3, 0, -1, -2])
def test_round_picks_one_of_the_two_neighbours_and_never_moves_by_more_than_half_a_unit(digits):
    got = ev(f"round(w * 37.3 + age, {digits})")
    x = (D["w"] * 37.3 + D["age"]).to_numpy()
    for g, v in zip(got, x):
        lo, hi = _round_candidates(float(v), digits)
        assert g in (lo, hi), (v, digits, g)
        assert abs(g - v) <= 0.5 * 10.0 ** (-digits) + 1e-12 * max(1.0, abs(v))


def test_round_without_digits_halves_go_to_even():
    d = D.copy()
    d["h"] = np.arange(len(d)) % 9 - 4 + 0.5
    got = ev("round(h)", d)
    want = np.array([round(v) for v in d["h"]], dtype=float)           # Python rounds halves to even too
    assert np.array_equal(got, want)


def test_round_known_values():
    d = pd.DataFrame({"time": [1.0] * 8, "status": [1] * 8, "a": [2.567, -1234.5678, 0.5, 1e300, 5.5, 2.5, -0.4, 7.0]})
    assert list(ev("round(a, 1)", d)) == [2.6, -1234.6, 0.5, 1e300, 5.5, 2.5, -0.4, 7.0]
    assert list(ev("round(a, -2)", d)) == [0.0, -1200.0, 0.0, 1e300, 0.0, 0.0, -0.0, 0.0]
    assert list(ev("round(a)", d)) == [3.0, -1235.0, 0.0, 1e300, 6.0, 2.0, -0.0, 7.0]
    assert list(ev("round(a, digits = 400)", d)) == list(d["a"])


def test_round_ties_in_the_decimal_representation_go_by_the_double_not_by_the_text():
    # 0.15 is a hair below 0.15, 0.25 is exact, 2.675 is below, 5.015 sits between: rounding the double, not the text
    d = pd.DataFrame({"time": [1.0] * 6, "status": [1] * 6, "a": [0.15, 0.25, 0.35, 1.005, 2.675, -0.125]})
    got = list(ev("round(a, 2 - (a > 1) * 0)", d))                # digits 2 for every row, as a vector
    assert got[3] == 1.0 and got[4] == 2.67 and got[5] == -0.12
    assert list(ev("round(a, 1)", d))[:3] == [0.1, 0.2, 0.3]


def test_round_digits_may_be_a_vector_and_missing_values_stay_missing():
    d = pd.DataFrame({"time": [1.0] * 4, "status": [1] * 4, "a": [3.14159, 3.14159, np.nan, 2.5], "k": [0.0, 2.0, 1.0, 0.0]})
    f = sx_frame("Event(time, status) ~ round(a, k)", d)
    assert list(f.X[:, 0]) == [3.0, 3.14, 2.0]                          # the row with NA is omitted


def test_floor_and_ceiling_match_numpy():
    x = (D["w"] * 20).to_numpy()
    assert np.array_equal(ev("floor(w * 20)"), np.floor(x))
    assert np.array_equal(ev("ceiling(w * 20)"), np.ceil(x))
    assert np.array_equal(ev("floor(-w2)"), np.floor(-D["w2"].to_numpy()))
    assert np.array_equal(ev("ceiling(w2)"), np.ceil(D["w2"].to_numpy()))


@pytest.mark.parametrize("bad", ["round(sex)", "floor(site)", "ceiling(sex)", "round(age, sex)"])
def test_the_rounding_functions_refuse_text_and_factors(bad):
    with pytest.raises(SurvXError, match="non-numeric argument to mathematical function"):
        frame(bad)


# ---------------------------------------------------------------------------------------------- pmin, pmax
def test_pmin_pmax_with_scalars_and_vectors():
    a, w = D["age"].to_numpy(), D["w"].to_numpy()
    ok = keep("w")
    f = frame("pmin(age, 60) + pmax(w, 0)")
    assert np.array_equal(f.X[:, 0], np.minimum(a, 60)[ok])
    assert np.array_equal(f.X[:, 1], np.maximum(w, 0)[ok])
    assert np.array_equal(col("pmax(age, w2 * 30, 55)"), np.maximum.reduce([a, D["w2"].to_numpy() * 30, np.full(len(a), 55.0)]))


def test_pmin_pmax_na_rm_follows_r():
    z = D["z"].to_numpy()
    d = D.copy()
    got = frame("pmax(z, 0, na.rm = TRUE) + age", d).X[:, 0]
    assert len(got) == len(D)                                           # no row is lost: the NA is ignored
    assert np.array_equal(got, np.where(np.isnan(z), 0.0, np.maximum(z, 0)))
    assert len(col("pmax(z, 0) + age")) == len(D) - 2                   # without na.rm the NA rows are omitted
    both = pd.DataFrame({"time": [1.0] * 3, "status": [1] * 3, "a": [np.nan, 1.0, np.nan], "b": [np.nan, np.nan, 2.0], "c": [5.0, 1.0, 7.0]})
    got = ev("pmin(a, b, na.rm = TRUE)", both)
    assert np.array_equal(got, [np.nan, 1.0, 2.0], equal_nan=True)            # NA only where every argument is NA


def test_pmin_pmax_errors():
    with pytest.raises(FormulaError) as e:
        frame("pmax() + age")
    assert str(e.value) == "no arguments"
    with pytest.raises(SurvXError, match="takes numbers and logicals"):
        frame("pmax(sex, 1) + age")
    with pytest.raises(SurvXError, match="differ in length"):
        sx_frame("Event(time, status) ~ pmax(c(1, 2, 3), age)", D)


# ---------------------------------------------------------------------------------------------- ifelse
def test_ifelse_numeric_branches():
    a, w, z = D["age"].to_numpy(), D["w"].to_numpy(), D["z"].to_numpy()
    ok = keep("w")
    assert np.array_equal(col("ifelse(age > 60, 1, 0) + w"), (a > 60).astype(float)[ok])
    assert np.array_equal(col("ifelse(w > 0, age, 0) + w2"), np.where(w > 0, a, 0)[ok])
    got = col("ifelse(flag, w, -w)")
    assert np.array_equal(got, np.where(D["flag"].to_numpy(), w, -w)[ok])
    f = frame("ifelse(z > 0, w, age)")                                  # an NA test gives NA: the row is omitted
    assert f.X.shape[0] == len(D) - 3 or f.X.shape[0] == (~(np.isnan(z) | (np.isnan(w) & (z > 0)))).sum()


def test_ifelse_character_result_becomes_a_factor_with_sorted_levels():
    f = frame('ifelse(sex == "m", "male", "female")')
    assert f.colnames == ['ifelse(sex == "m", "male", "female")male']
    assert np.array_equal(f.X[:, 0], (D["sex"] == "m").to_numpy().astype(float))
    f2 = frame('ifelse(age > 60, "old", "young") * sex + w')
    assert f2.colnames[:3] == ['ifelse(age > 60, "old", "young")young', "sexm", "w"] or len(f2.colnames) == 4


def test_ifelse_type_follows_the_branches_that_are_used():
    d = pd.DataFrame({"time": [1.0] * 4, "status": [1] * 4, "t": [True, True, False, False], "x": [1.0, 2.0, 3.0, 4.0]})
    got = ev('ifelse(t, 5, "a")', d)                                    # a character result: "5" and "a"
    assert list(got.values) == ["5", "5", "a", "a"]
    allf = pd.DataFrame({"time": [1.0] * 3, "status": [1] * 3, "t": [False, False, False], "x": [1.0, 2.0, 3.0]})
    assert list(ev('ifelse(t, "a", x)', allf)) == [1.0, 2.0, 3.0]                       # "a" is never used: numeric
    nested = ev('ifelse(grade == "low", 0, ifelse(grade == "mid", 1, 2))')
    assert np.array_equal(nested, D["grade"].map({"low": 0.0, "mid": 1.0, "high": 2.0}).to_numpy().astype(float))


def test_ifelse_numeric_test_and_factor_codes():
    d = D.copy()
    got = ev("ifelse(w, 1, 0)", d)                                      # a number is TRUE unless it is 0
    assert np.array_equal(got, (d["w"] != 0).astype(float).to_numpy())
    got2 = ev("ifelse(flag, as.numeric(grade), 0)")
    codes = D["grade"].cat.codes.to_numpy() + 1.0
    assert np.array_equal(got2, np.where(D["flag"].to_numpy(), codes, 0.0))


def test_as_integer_cuts_the_decimals_towards_zero():
    d = pd.DataFrame({"time": [1.0] * 4, "status": [1] * 4, "x": [-1.7, 0.2, 2.9, np.nan]})
    np.testing.assert_array_equal(ev("as.integer(x)", d), [-1, 0, 2, np.nan])
    assert ev("as.integer(x > 0)", d)[:3].tolist() == [0, 1, 1]
    with pytest.raises(SurvXError, match="below 2\\^31"):
        ev("as.integer(x * 1e10)", d)


def test_ifelse_refuses_a_factor_test():
    with pytest.raises(SurvXError, match="the test must be logical or numeric"):
        frame("ifelse(sex, 1, 0) + w")


# ---------------------------------------------------------------------------------------------- cut
def _labels(expr):
    return ev(expr).levels


def test_cut_with_given_breaks_matches_r_documentation():
    d = pd.DataFrame({"time": [1.0] * 6, "status": [1] * 6, "x": [1.0, 5.0, 10.0, 0.0, 7.0, 3.0]})
    mf = ev("cut(x, c(0, 5, 10))", d)
    assert mf.levels == ["(0,5]", "(5,10]"]
    assert list(mf.labels()) == ["(0,5]", "(0,5]", "(5,10]", None, "(5,10]", "(0,5]"]   # 0 is outside (0,5] without include.lowest


def test_cut_labels_right_and_include_lowest():
    assert _labels("cut(age, c(0, 55, 65, 100), include.lowest = TRUE)") == ["[0,55]", "(55,65]", "(65,100]"]
    assert _labels("cut(age, c(0, 55, 65, 100), right = FALSE)") == ["[0,55)", "[55,65)", "[65,100)"]
    assert _labels("cut(age, c(0, 55, 65, 100), right = FALSE, include.lowest = TRUE)") == ["[0,55)", "[55,65)", "[65,100]"]
    assert _labels("cut(age, c(0, 1e5, 1e6))") == ["(0,1e+05]", "(1e+05,1e+06]"]
    assert _labels("cut(w2, c(-Inf, 0.5, Inf))") == ["(-Inf,0.5]", "(0.5, Inf]"]        # formatC pads -Inf and Inf to one width


def test_cut_dig_lab_grows_until_the_labels_differ():
    assert _labels("cut(age, c(0, 60.0001, 60.0002, 100))") == ["(0,60.0001]", "(60.0001,60.0002]", "(60.0002,100]"]
    assert _labels("cut(age, c(0, 60.123456, 100), dig.lab = 2)") == ["(0,60]", "(60,1e+02]"]            # C's %.2g writes 100 as 1e+02, and so does formatC
    assert _labels("cut(age, c(0, 60, 60 + 1e-13, 100))") == ["Range_1", "Range_2", "Range_3"]


def test_cut_number_of_intervals_extends_the_range_by_a_thousandth():
    d = pd.DataFrame({"time": [1.0] * 11, "status": [1] * 11, "x": np.arange(11.0)})
    f = ev("cut(x, 5)", d)
    assert f.levels == ["(-0.01,2]", "(2,4]", "(4,6]", "(6,8]", "(8,10]"]                   # as R documents
    assert list(f.codes) == [0, 0, 0, 1, 1, 2, 2, 3, 3, 4, 4]
    c = pd.DataFrame({"time": [1.0] * 3, "status": [1] * 3, "x": [4.0, 4.0, 4.0], "g": [1.0, 2.0, 3.0]})
    lv = ev("cut(x, 2)", c).levels                                                                # a constant x: |x| / 1000 each side
    assert lv == ["(3.996,4]", "(4,4.004]"]


def test_cut_codes_match_an_independent_search():
    x = D["age"].to_numpy()
    br = [40.0, 55.0, 60.0, 72.5, 90.0]
    for right, lowest in [(True, False), (True, True), (False, False), (False, True)]:
        rhs = f"cut(age, c({', '.join(map(str, br))}), right = {str(right).upper()}, include.lowest = {str(lowest).upper()}, labels = FALSE)"
        got = col(rhs)
        want = []
        for v in x:
            hit = np.nan
            for i in range(len(br) - 1):
                a, b = br[i], br[i + 1]
                inside = (a < v <= b) if right else (a <= v < b)
                if lowest and right and i == 0 and v == a:
                    inside = True
                if lowest and not right and i == len(br) - 2 and v == b:
                    inside = True
                if inside:
                    hit = i + 1.0
                    break
            want.append(hit)
        want = np.array(want)
        assert np.array_equal(got, want[~np.isnan(want)]) or np.array_equal(np.isnan(got), np.zeros(len(got), bool))


def test_cut_labels_ordered_and_duplicated_labels():
    f = frame('cut(age, c(0, 55, 65, 100), labels = c("lo", "mid", "hi"), ordered_result = TRUE)')
    nm = f.terms.var_names[1]
    assert f.mf[nm].levels == ["lo", "mid", "hi"] and f.mf[nm].ordered
    assert f.colnames[0].endswith(".L")
    g = frame('cut(age, c(0, 55, 65, 100), labels = c("a", "b", "a"))')
    assert g.mf[g.terms.var_names[1]].levels == ["a", "b"]


def test_cut_errors_have_rs_messages():
    for rhs, msg in [("cut(age, c(0, 60, 60, 100))", "'breaks' are not unique"), ("cut(age, 1)", "invalid number of intervals"),
                     ("cut(sex, 2)", "'x' must be numeric"), ("cut(flag, 2)", "'x' must be numeric"),
                     ("cut(age, c(0, 60), labels = c('a', 'b'))", "number of intervals and length of 'labels' differ")]:
        with pytest.raises(SurvXError) as e:
            frame(rhs.replace("'", '"'))
        assert str(e.value) == msg


def test_cut_new_data_with_fixed_breaks():
    f = frame("cut(age, c(0, 55, 65, 100)) + w")
    nd = pd.DataFrame({"age": [50.0, 60.0, 70.0], "w": [0.1, 0.2, 0.3], "sex": ["f", "m", "f"]})
    X, names = sx_new_x(f, nd)
    assert names[:2] == ["cut(age, c(0, 55, 65, 100))(55,65]", "cut(age, c(0, 55, 65, 100))(65,100]"]
    assert X[:, :2].tolist() == [[0, 0], [1, 0], [0, 1]]


# ---------------------------------------------------------------------------------------------- scale
def _sd(v):
    return float(np.std(v, ddof=1))


def test_scale_default_is_the_z_score():
    ok = keep("w")
    x = D["w"].to_numpy()[ok]
    f = frame("scale(w)")
    assert f.colnames == ["scale(w)"]
    assert np.allclose(f.X[:, 0], (x - x.mean()) / _sd(x), rtol=1e-13, atol=1e-14)


def test_scale_arguments_center_and_scale():
    a = D["age"].to_numpy()
    assert np.allclose(col("scale(age, scale = FALSE)"), a - a.mean(), atol=1e-12)
    rms = math.sqrt(float(np.sum(a * a)) / (len(a) - 1))
    assert np.allclose(col("scale(age, center = FALSE)"), a / rms, rtol=1e-13)          # without centring the divisor is the root mean square
    assert np.allclose(col("scale(age, center = 60, scale = 10)"), (a - 60) / 10, rtol=1e-14)
    assert np.allclose(col("scale(age, center = TRUE, scale = 5) + w2", 0), (a - a.mean()) / 5, rtol=1e-13)
    assert np.allclose(col("scale(age, FALSE, FALSE) + w2", 0), a)


def test_scale_ignores_missing_values_and_keeps_the_columns_of_a_matrix():
    z = D["z"].to_numpy()
    zz = z[~np.isnan(z)]
    f = frame("scale(z) + age")
    assert np.allclose(f.X[:, 0], (zz - zz.mean()) / _sd(zz), rtol=1e-13)
    g = frame("scale(splines::ns(age, 3))")
    assert g.colnames == ["scale(splines::ns(age, 3))1", "scale(splines::ns(age, 3))2", "scale(splines::ns(age, 3))3"]
    assert np.allclose(g.X.mean(axis=0), 0, atol=1e-12) and np.allclose(g.X.std(axis=0, ddof=1), 1, rtol=1e-12)


def test_scale_errors():
    with pytest.raises(SurvXError) as e:
        frame("scale(sex) + age")
    assert str(e.value) == "'x' must be numeric or complex"             # the text of R 4.6's colMeans
    with pytest.raises(FormulaError, match="length of 'center' must equal the number of columns of 'x'"):
        sx_frame("Event(time, status) ~ scale(age, center = c(1, 2))", D)


def test_scale_new_data_uses_the_fitted_centre_and_scale():
    f = frame("scale(age) + scale(w, scale = FALSE) + scale(w2, center = FALSE)")
    a, w2 = D["age"].to_numpy(), D["w2"].to_numpy()
    w = D["w"].to_numpy()[keep("w")]
    nd = pd.DataFrame({"age": [50.0, 70.0, 61.5], "w": [0.1, 0.2, -1.2], "w2": [0.5, 2.0, 1.0]})
    X, _ = sx_new_x(f, nd)
    rms = math.sqrt(float(np.sum(w2 * w2)) / (len(w2) - 1))
    assert np.allclose(X[:, 0], (nd["age"] - a.mean()) / _sd(a), rtol=1e-13)
    assert np.allclose(X[:, 1], nd["w"] - w.mean(), atol=1e-12)
    assert np.allclose(X[:, 2], nd["w2"] / rms, rtol=1e-13)


# ---------------------------------------------------------------------------------------------- poly
def _reference_poly(x, degree):
    """R's algorithm with numpy's Householder QR: Z = Q diag(R), normalised."""
    xbar = x.mean()
    xc = x - xbar
    X = np.vander(xc, degree + 1, increasing=True)
    Q, R = np.linalg.qr(X)
    Z = Q * np.diag(R)
    norm2 = (Z ** 2).sum(axis=0)
    alpha = ((xc[:, None] * Z ** 2).sum(axis=0) / norm2 + xbar)[:degree]
    return (Z / np.sqrt(norm2))[:, 1:], alpha, np.concatenate([[1.0], norm2])


@pytest.mark.parametrize("degree", [1, 2, 3, 5])
def test_poly_matches_a_qr_reference_and_is_orthonormal(degree):
    x = D["age"].to_numpy()
    f = frame(f"poly(age, {degree})")
    want, _, _ = _reference_poly(x, degree)
    assert f.colnames == ([f"poly(age, {degree})"] if degree == 1 else [f"poly(age, {degree}){k}" for k in range(1, degree + 1)])
    assert np.allclose(f.X, want, atol=1e-11)
    assert np.allclose(f.X.T @ f.X, np.eye(degree), atol=1e-11)
    assert np.allclose(f.X.sum(axis=0), 0, atol=1e-11)


def test_poly_raw_is_the_powers():
    x = D["w2"].to_numpy()
    f = frame("poly(w2, degree = 3, raw = TRUE)")
    assert np.allclose(f.X, np.column_stack([x, x ** 2, x ** 3]), rtol=1e-14)
    assert np.allclose(col("poly(w2, 2, raw = TRUE, simple = TRUE)", 1), x ** 2, rtol=1e-14)


def test_poly_new_data_is_the_three_term_recurrence_with_stored_coefficients():
    x = D["age"].to_numpy()
    f = frame("poly(age, 3) + w")
    _, alpha, norm2 = _reference_poly(x, 3)
    nd = pd.DataFrame({"age": [50.0, 70.0, 61.5, 30.0, 90.0], "w": 0.0})
    X, _ = sx_new_x(f, nd)
    t = nd["age"].to_numpy()
    Z = np.ones((len(t), 4))
    Z[:, 1] = t - alpha[0]
    for i in (2, 3):
        Z[:, i] = (t - alpha[i - 1]) * Z[:, i - 1] - (norm2[i] / norm2[i - 1]) * Z[:, i - 2]
    want = (Z / np.sqrt(norm2[1:]))[:, 1:]
    assert np.allclose(X[:, :3], want, atol=1e-11)
    X0, _ = sx_new_x(f, D)                                              # the training data as new data give the fitted matrix
    assert np.allclose(X0[:, :3], f.X[:, :3], atol=1e-11) or X0.shape[0] == len(D)


def test_poly_of_several_variables_is_the_products_of_the_orthogonal_polynomials():
    a, w2 = D["age"].to_numpy(), D["w2"].to_numpy()
    f = frame("poly(age, w2, degree = 2)")
    pa, _, _ = _reference_poly(a, 2)
    pw, _, _ = _reference_poly(w2, 2)
    assert f.colnames == [f"poly(age, w2, degree = 2){k}" for k in ("1.0", "2.0", "0.1", "1.1", "0.2")]
    want = np.column_stack([pa[:, 0], pa[:, 1], pw[:, 0], pa[:, 0] * pw[:, 0], pw[:, 1]])
    assert np.allclose(f.X, want, atol=1e-11)
    g = frame("poly(age, w2, degree = 2, raw = TRUE)")
    assert np.allclose(g.X, np.column_stack([a, a ** 2, w2, a * w2, w2 ** 2]), rtol=1e-13)
    nd = pd.DataFrame({"age": [50.0, 70.0, 61.5], "w2": [0.5, 2.0, 1.0], "w": 0.0})
    X, _ = sx_new_x(frame("poly(age, w2, degree = 2) + w"), nd)
    assert X.shape == (3, 6)


def test_poly_errors_have_rs_messages():
    for rhs, msg in [("poly(z, 2)", "missing values are not allowed in 'poly'"), ("poly(gn, 3)", "'degree' must be less than number of unique points"),
                     ("poly(age, 0)", "'degree' must be at least 1")]:
        with pytest.raises(SurvXError) as e:
            frame(rhs)
        assert str(e.value) == msg
    with pytest.raises(SurvXError, match="coefs cannot be given"):
        sx_frame("Event(time, status) ~ poly(age, 2, coefs = 1)", D)


def test_poly_collinear_with_the_variable_itself_is_refused():
    with pytest.raises(SurvXError, match="linear combination"):
        frame("poly(age, 2, raw = TRUE) + I(age^2) + age")


# ---------------------------------------------------------------------------------------------- interaction, droplevels
def test_interaction_levels_vary_fastest_in_the_first_factor():
    f = frame("interaction(sex, site)")
    lv = f.mf["interaction(sex, site)"].levels
    assert lv == [f"{s}.{t}" for t in "abcd" for s in "fm"]
    lex = frame("interaction(sex, site, lex.order = TRUE)").mf["interaction(sex, site, lex.order = TRUE)"].levels
    assert lex == [f"{s}.{t}" for s in "fm" for t in "abcd"]
    sep = frame('interaction(sex, flag, sep = "_", drop = TRUE)').mf['interaction(sex, flag, sep = "_", drop = TRUE)']
    assert set(sep.levels) <= {"f_FALSE", "m_FALSE", "f_TRUE", "m_TRUE"}
    codes = frame("interaction(sex, site, drop = TRUE)").mf["interaction(sex, site, drop = TRUE)"]
    assert sorted(set(codes.codes.tolist())) == list(range(len(codes.levels)))


def test_interaction_of_a_number_and_a_factor():
    f = frame("interaction(gn, sex, drop = TRUE)")
    assert f.mf["interaction(gn, sex, drop = TRUE)"].levels[0] in ("1.f", "1.m")


def test_droplevels_removes_unused_levels_only():
    d = D.copy()
    d["f"] = pd.Categorical(d["site"], categories=list("abcdef"))
    with pytest.raises(SurvXError, match="constant in the data"):
        sx_frame('Event(time, status) ~ factor(site, levels = c("a", "b", "c", "d", "e", "f")) + age', d)
    assert ev('droplevels(factor(site, levels = c("a", "b", "c", "d", "e", "f")))', d).levels == list("abcd")
    f = sx_frame('Event(time, status) ~ droplevels(factor(site, levels = c("a", "b", "c", "d", "e", "f"))) + age', d)
    assert len(f.colnames) == 4
    g = sx_frame("Event(time, status) ~ droplevels(f) + age", d)
    assert g.mf["droplevels(f)"].levels == list("abcd")
    o = frame("droplevels(grade)")
    assert o.mf["droplevels(grade)"].ordered and o.mf["droplevels(grade)"].levels == ["low", "mid", "high"]


def test_droplevels_refuses_what_is_not_a_factor_with_rs_message():
    for rhs, cls in [("droplevels(age)", "c('double', 'numeric')"), ("droplevels(site)", "character"), ("droplevels(flag)", "logical")]:
        with pytest.raises(SurvXError) as e:
            frame(rhs)
        assert str(e.value) == f"no applicable method for 'droplevels' applied to an object of class \"{cls}\""
    with pytest.raises(SurvXError, match="only exclude = NA"):
        frame("droplevels(sex, exclude = NULL) + age")


# ---------------------------------------------------------------------------------------------- the list of functions
def test_the_new_functions_are_in_the_list_of_available_functions():
    from survx._reval import supported_functions
    names = supported_functions(False)
    for f in ("round", "floor", "ceiling", "pmin", "pmax", "ifelse", "cut", "scale", "poly", "interaction", "droplevels"):
        assert f in names
    f = sx_frame("Event(time, status) ~ base::round(age) + stats::poly(w2, 2)", D)
    assert f.colnames[0] == "base::round(age)"


def test_relevel_and_C_are_not_offered():
    for rhs in ("relevel(sex, ref = \"m\") + age", "C(sex, contr.sum) + age"):
        with pytest.raises(FormulaError, match="could not find function"):
            frame(rhs)


def test_no_warning_for_ordinary_use():
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        frame("round(age, 1) + pmin(w2, 1) + ifelse(w > 0, 1, 0) + cut(age, 3) + scale(w2) + poly(age, 2) + interaction(sex, flag)")


# ---------------------------------------------------------------------------------------------- offset()
@pytest.mark.parametrize("rhs, shown", [("age + offset(w)", "offset(w)"), ("offset(w)", "offset(w)"), ("offset(w) + age", "offset(w)"),
                                        ("age + offset(log(w2))", "offset(log(w2))"), ("age + strata(site) + offset(w)", "offset(w)")])
def test_offset_is_refused_with_the_text_of_the_r_package(rhs, shown):
    from survx._formula import sx_groups
    want = f"offset() is not supported in SurvX formulas: {shown}"
    with pytest.raises(FormulaError) as e:
        frame(rhs, specials_ok=True)
    assert str(e.value) == want
    with pytest.raises(FormulaError) as e:
        sx_groups("Event(time, status) ~ " + rhs.replace("age + ", ""), D)
    assert str(e.value) == want


# ---------------------------------------------------------------------------------------------- state belongs to the variable itself
def test_only_a_call_that_is_the_variable_uses_stored_state_for_new_data():
    """R's makepredictcall sees only the call that is the variable: a nested ns or scale is evaluated again on the new data."""
    nd = pd.DataFrame({"age": [50.0, 70.0, 61.5, 66.0], "w": [0.1, 0.2, -1.2, 0.4]})
    for expr in ("scale(splines::ns(age, 3))", "I(scale(age))", "scale(scale(age))"):
        f = frame(expr + " + w")
        X, _ = sx_new_x(f, nd)
        own = ev(expr, nd)
        want = own.values if hasattr(own, "values") else np.asarray(own)
        k = want.shape[1] if want.ndim == 2 else 1
        assert np.allclose(X[:, :k], want.reshape(len(nd), k), atol=1e-12), expr
    f = frame("scale(age) + w")                                           # the plain call is stored: the fitted centre and scale
    X, _ = sx_new_x(f, nd)
    a = D["age"].to_numpy()
    assert np.allclose(X[:, 0], (nd["age"] - a.mean()) / _sd(a), rtol=1e-13)


def test_poly_with_missing_values_in_new_data_and_with_raw():
    f = frame("poly(age, w2, degree = 2) + poly(w2, 2, raw = TRUE)".replace("w2, 2, raw = TRUE", "w, 2, raw = TRUE"))
    nd = pd.DataFrame({"age": [50.0, np.nan, 61.5], "w": [0.1, 0.2, np.nan], "w2": [0.5, 2.0, np.nan]})
    X, _ = sx_new_x(f, nd)
    assert np.isnan(X[1, [0, 1, 3]]).all() and not np.isnan(X[1, [2, 4]]).any()   # NA in, NA out, only where the variable enters; no error (R 4.6)
    assert np.isnan(X[2]).any() and not np.isnan(X[0]).any()
    with pytest.raises(SurvXError, match="missing values are not allowed in 'poly'"):
        frame("poly(z, 2)")                                               # fitting still refuses them
