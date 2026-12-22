"""The arithmetic of formulas is computed by the core (``sc_elementwise``, codes 24-41), with R's rules.

Expected values are R's documented results written out by hand (``?Arithmetic``, ``?Logic``, ``?Comparison``), the math
module for the log family and exact rational arithmetic (fractions) for the modulus. R itself is not needed here; the
comparison with R is ``test_golden_formula.py``.
"""
import math
import warnings
from fractions import Fraction

import numpy as np
import pytest

from survx import _ew
from survx._errors import SurvXError
from survx._lib import lib
from survx._reval import Env, evaluate
from survx._rlang import FormulaError, parse_expression
from survx._rvalues import Factor, as_numeric

NAN, INF = float("nan"), float("inf")


def ev(text, **cols):
    return evaluate(parse_expression(text), Env(cols))


def same(a, b):
    a, b = np.atleast_1d(np.asarray(a, dtype=float)), np.atleast_1d(np.asarray(b, dtype=float))
    return a.shape == b.shape and all((math.isnan(p) and math.isnan(q)) or p == q for p, q in zip(a, b))


def logical(v):
    assert isinstance(v, Factor) and v.logical
    return [None if c < 0 else bool(c) for c in v.codes]


# ---------------------------------------------------------------------------------------------- ^ %% %/%
POW = [(2, 10, 1024), (2, -1, 0.5), (-2, 3, -8), (-8, 1 / 3, NAN), (0, 0, 1), (NAN, 0, 1), (1, NAN, 1), (0, -1, INF),
       (0, 2, 0), (0, 0.5, 0), (-INF, 3, -INF), (-INF, 2, INF), (-INF, -3, 0), (INF, -1, 0), (INF, 0.5, INF),
       (2, INF, INF), (0.5, INF, 0), (2, -INF, 0), (0.5, -INF, INF), (1, INF, 1), (-2, INF, NAN), (NAN, 2, NAN), (2, NAN, NAN),
       (-3, 2, 9), (-3, 3, -27), (10, -2, 0.01)]
MOD = [(5, 3, 2), (-5, 3, 1), (5, -3, -1), (-5, -3, -2), (5.5, 2, 1.5), (-5.5, 2, 0.5), (5, 0, NAN), (0, 3, 0),
       (INF, 3, NAN), (5, INF, 5), (-5, INF, INF), (5, -INF, -INF), (NAN, 3, NAN), (3, NAN, NAN), (6, 3, 0), (-6, 3, 0)]
IDIV = [(5, 3, 1), (-5, 3, -2), (5, -3, -2), (-5, -3, 1), (5.5, 2, 2), (-5.5, 2, -3), (5, 0, INF), (-5, 0, -INF),
        (0, 0, NAN), (0, 3, 0), (1, 3, 0), (-1, 3, -1), (6, 3, 2), (-6, 3, -2), (NAN, 3, NAN), (INF, 3, INF), (5, INF, 0), (-5, INF, -1)]


@pytest.mark.parametrize("code, table", [(_ew.POW, POW), (_ew.MOD, MOD), (_ew.IDIV, IDIV)])
def test_power_modulus_and_integer_division_follow_r(code, table):
    x, y, want = (np.array(c, dtype=float) for c in zip(*table))
    got = _ew.ew(code, x, y)
    bad = [(a, b, g, w) for a, b, g, w in zip(x, y, got, want) if not same(g, w)]
    assert not bad, bad


def test_the_operators_of_a_formula_use_the_core():
    x = np.array([5.0, -5.0, 7.5, 2.0])
    assert same(ev("x %% 3", x=x), [2, 1, 1.5, 2]) and same(ev("x %/% 3", x=x), [1, -2, 2, 0])
    assert same(ev("x ^ 2", x=x), x * x) and same(ev("2 ^ x", x=x), [32, 1 / 32, 2 ** 7.5, 4])
    assert same(ev("-x", x=x), -x) and same(ev("+x", x=x), x) and same(ev("x - 1", x=x), x - 1) and same(ev("x / 2", x=x), x / 2)
    assert same(ev("x * x + 1", x=x), x * x + 1)
    assert same(ev("(x + 1) %% 2 ^ 2", x=x), [2, 0, 0.5, 3])                  # ^ binds tighter than %%


def test_modulus_agrees_with_exact_rational_arithmetic():
    rng = np.random.default_rng(7)
    x = np.round(rng.normal(scale=40, size=400), 3)
    y = np.round(rng.uniform(0.3, 9, size=400) * rng.choice([-1, 1], 400), 3)
    mod, idiv = _ew.ew(_ew.MOD, x, y), _ew.ew(_ew.IDIV, x, y)
    for a, b, m, q in zip(x, y, mod, idiv):
        fa, fb = Fraction(float(a)), Fraction(float(b))
        assert abs(m - float(fa % fb)) <= 1e-12 * max(1.0, abs(b)), (a, b, m)
        assert q == float(fa // fb) or abs(m) < 1e-12 or abs(abs(m) - abs(b)) < 1e-12, (a, b, q)   # at an exact multiple the floor may move


def test_integers_in_floating_point_are_exact():
    x = np.arange(-20.0, 21.0)
    assert same(_ew.ew(_ew.MOD, x, 7.0), [float(int(v) % 7) for v in x])
    assert same(_ew.ew(_ew.IDIV, x, 7.0), [float(int(v) // 7) for v in x])
    assert same(_ew.ew(_ew.IDIV, x, -4.0), [float(int(v) // -4) for v in x])


# ---------------------------------------------------------------------------------------------- the log family, abs
def test_log_family_matches_the_math_module():
    x = np.array([1e-300, 1e-8, 0.3, 1.0, 2.0, 10.0, 12345.678, 1e300])
    for code, f in [(_ew.LOG, math.log), (_ew.LOG2, math.log2), (_ew.LOG10, math.log10), (_ew.EXP, None), (_ew.SQRT, math.sqrt)]:
        got = _ew.ew(code, x if code != _ew.EXP else np.minimum(x, 50.0))
        want = [f(v) for v in x] if f else [math.exp(min(v, 50.0)) for v in x]
        assert all(abs(g - w) <= 1e-15 * abs(w) for g, w in zip(got, want)), code
    t = np.array([-0.9, -1e-10, 0.0, 0.5, 3.0, 1e5])
    assert all(abs(g - math.log1p(v)) <= 1e-16 * max(1, abs(g)) for g, v in zip(_ew.ew(_ew.LOG1P, t), t))
    assert same(_ew.ew(_ew.ABS, np.array([-2.5, 0.0, 3.0, -INF, NAN])), [2.5, 0, 3, INF, NAN])


def test_log_of_zero_negative_and_missing_as_r():
    z = np.array([0.0, -1.0, NAN, INF])
    assert same(_ew.ew(_ew.LOG, z), [-INF, NAN, NAN, INF]) and same(_ew.ew(_ew.LOG2, z), [-INF, NAN, NAN, INF])
    assert same(_ew.ew(_ew.LOG10, z), [-INF, NAN, NAN, INF]) and same(_ew.ew(_ew.LOG1P, np.array([-1.0, -2.0])), [-INF, NAN])
    assert same(_ew.ew(_ew.LOGBASE, z, 10.0), [-INF, NAN, NAN, INF]) and same(_ew.ew(_ew.LOGBASE, z, 2.0), [-INF, NAN, NAN, INF])
    assert same(_ew.ew(_ew.LOGBASE, z[:2], 3.0), [-INF, NAN])
    assert same(_ew.ew(_ew.SQRT, np.array([-1.0, 0.0, 4.0])), [NAN, 0, 2])


def test_log_with_a_base():
    x = np.array([0.5, 2.0, 8.0, 100.0])
    assert same(ev("log(x, 2)", x=x), np.log2(x)) and same(ev("log(x, base = 10)", x=x), np.log10(x))
    got, want = ev("log(x, 3)", x=x), np.log(x) / math.log(3)
    assert all(abs(g - w) <= 4e-16 * abs(w) + 1e-300 for g, w in zip(got, want))
    assert same(ev("log(8, base = x)", x=np.array([2.0, 8.0])), [3.0, 1.0])
    with pytest.warns(RuntimeWarning, match="NaNs produced"):
        ev("log(x)", x=np.array([-1.0, 2.0]))
    with pytest.warns(RuntimeWarning, match="NaNs produced"):
        ev("sqrt(x)", x=np.array([-1.0, 2.0]))
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        ev("log(x)", x=np.array([0.0, np.nan, 2.0]))                       # -Inf and a missing value give no warning, as R


# ---------------------------------------------------------------------------------------------- comparisons, logic
def test_comparisons_with_missing_values():
    x = np.array([1.0, 2.0, NAN, 3.0])
    assert logical(ev("x == 2", x=x)) == [False, True, None, False] and logical(ev("x != 2", x=x)) == [True, False, None, True]
    assert logical(ev("x < 2", x=x)) == [True, False, None, False] and logical(ev("x <= 2", x=x)) == [True, True, None, False]
    assert logical(ev("x > 2", x=x)) == [False, False, None, True] and logical(ev("x >= 2", x=x)) == [False, True, None, True]
    assert logical(ev("x == x", x=x)) == [True, True, None, True] and logical(ev("1 < 2")) == [True]
    assert logical(ev("x > Inf", x=np.array([1.0, INF]))) == [False, False] and logical(ev("x == Inf", x=np.array([1.0, INF]))) == [False, True]


def test_logic_follows_r_truth_tables():
    a = np.array([1.0, 1.0, 1.0, 0.0, 0.0, 0.0, NAN, NAN, NAN])
    b = np.array([1.0, 0.0, NAN, 1.0, 0.0, NAN, 1.0, 0.0, NAN])
    assert logical(ev("a & b", a=a, b=b)) == [True, False, None, False, False, False, None, False, None]
    assert logical(ev("a | b", a=a, b=b)) == [True, True, True, True, False, None, True, None, None]
    assert logical(ev("!a", a=a)) == [False, False, False, True, True, True, None, None, None]
    assert logical(ev("a > 0 & b > 0", a=a, b=b)) == [True, False, None, False, False, False, None, False, None]
    assert logical(ev("2 & 3")) == [True] and logical(ev("!5")) == [False] and logical(ev("-1 | 0")) == [True]    # any non-zero is TRUE
    assert logical(evaluate(parse_expression("!f"), Env({"f": np.array([True, False, True])}))) == [False, True, False]
    assert logical(ev("(x > 1) & !(x > 2)", x=np.array([0.0, 1.5, 3.0]))) == [False, True, False]


def test_logical_values_enter_arithmetic_as_0_and_1():
    x = np.array([0.5, 1.5, NAN, 2.5])
    assert same(ev("(x > 1) * 10", x=x), [0, 10, NAN, 10]) and same(ev("(x > 1) + (x > 2)", x=x), [0, 1, NAN, 2])
    assert same(as_numeric(ev("x >= 1", x=x)), [0, 1, NAN, 1])


# ---------------------------------------------------------------------------------------------- layout
def test_operands_are_repeated_and_lengths_checked():
    x = np.array([1.0, 2.0, 3.0])
    assert same(ev("x + 1", x=x), [2, 3, 4]) and same(ev("1 + x", x=x), [2, 3, 4]) and same(ev("2 ^ x", x=x), [2, 4, 8])
    assert ev("2 ^ 3") == 8.0 and isinstance(ev("2 * 3"), float) and ev("7 %% 4") == 3.0
    assert ev("x + x", x=np.empty(0)).shape == (0,) and ev("x * 2", x=np.empty(0)).shape == (0,)
    with pytest.raises(Exception, match="differ in length"):
        ev("x + y", x=x, y=np.array([1.0, 2.0]))


def test_the_core_refuses_an_unknown_code_or_missing_buffers():
    x, out = np.ones(2), np.empty(2)
    for code in (0, 49, 99, -1):
        assert lib.sc_elementwise(code, 2, x, x, out) < 0
    with pytest.raises(SurvXError):
        _ew.ew(99, x, x)


def test_the_codes_that_existed_are_unchanged():
    assert same(_ew.ew(_ew.ROUND, np.array([0.5, 1.5, 2.5, -0.5, 2.4999999, 1e15 + 0.5])), [0, 2, 2, -0.0, 2, 1e15])   # halves to even
    assert same(_ew.ew(_ew.ADD, np.array([1.0, 2.0]), 0.5), [1.5, 2.5]) and same(_ew.ew(_ew.DIV, np.array([1.0, 0.0]), 0.0), [INF, NAN])
    assert same(_ew.ew(_ew.EXP, np.array([0.0, 1.0, -INF])), [1.0, math.e, 0.0])


# ---------------------------------------------------------------------------------------------- in the frame
def test_model_matrix_products_and_status_use_the_core():
    pd = pytest.importorskip("pandas")
    from survx._formula import model_frame, model_matrix, sx_frame, terms_formula
    from survx._rlang import parse_formula
    rng = np.random.default_rng(3)
    n = 18
    d = pd.DataFrame({"time": rng.exponential(2, n) + 0.1, "status": (np.arange(n) % 3 != 0).astype(float),
                      "x": rng.normal(size=n), "z": rng.normal(size=n), "g": np.tile(list("abc"), n // 3), "h": np.tile(list("pq"), n // 2)})
    d.loc[4, "z"] = np.nan
    tt = terms_formula(parse_formula("~ x * z + g:x + g * h"), data_names=list(d.columns))
    X, names, assign, _ = model_matrix(tt, model_frame(tt, d))
    col = {nm: X[:, j] for j, nm in enumerate(names)}
    assert same(col["x:z"], col["x"] * col["z"]) and same(col["x:gb"], col["x"] * col["gb"]) and same(col["gb:hq"], col["gb"] * col["hq"])
    assert X.shape[0] == n - 1                                                 # the row with a missing z is omitted, as na.omit
    pz = _ew.ew(_ew.MUL, np.array([2.0, NAN, 3.0]), np.array([4.0, 5.0, NAN]))
    assert same(pz, [8, NAN, NAN])                                              # a missing value stays missing in a product
    fr = sx_frame("Event(time, status) ~ x + I(z ^ 2 > 1) + I(x %% 2)", d)
    assert fr.status.dtype == np.int32 and set(fr.status.tolist()) <= {0, 1} and fr.status.sum() == int(d.status.drop(4).sum())
    assert fr.X.shape[0] == n - 1


def test_the_core_refuses_bad_input_to_the_functions_of_formulas():
    x, o = np.array([1.0, 2.0, 3.0, 4.0]), np.empty(8)
    codes = np.empty(4, dtype=np.int32)
    assert lib.sc_cut_breaks(4, x, 2, o) < 0                                  # fewer than two intervals
    assert lib.sc_cut_breaks(4, np.array([1.0, 2.0, np.inf, 4.0]), 3, o) == -3
    assert lib.sc_cut_breaks(4, np.full(4, np.nan), 3, o) == -2
    assert lib.sc_bincode(4, x, 3, np.array([0.0, 2.0, 1.0]), 1, 0, codes) < 0     # breaks not increasing
    assert lib.sc_bincode(4, x, 3, np.array([0.0, 2.0, 4.0]), 2, 0, codes) < 0
    assert lib.sc_scale(4, 1, x, 3, x, 0, x, o, o, o) < 0
    assert lib.sc_poly_fit(4, x, 0, o, o, o) < 0
    assert lib.sc_poly_fit(4, x, 4, o, o, o) == -3                            # degree not below the number of distinct values
    assert lib.sc_poly_fit(4, np.array([1.0, np.nan, 3.0, 4.0]), 1, o, o, o) == -2
    assert lib.sc_poly_predict(4, x, 2, np.zeros(2), np.array([1.0, 0.0, 1.0, 1.0]), o) < 0


def test_pminmax_chain_and_round_edges_of_the_core():
    from survx import _ew
    assert _ew.ew(_ew.PMIN, np.array([1.0, np.nan]), np.array([np.nan, 2.0])).tolist()[0] != 1.0
    assert np.isnan(_ew.ew(_ew.PMAX, np.nan, 1.0)) and _ew.ew(_ew.PMAX_NARM, np.nan, 1.0) == 1.0
    assert np.isnan(_ew.ew(_ew.PMIN_NARM, np.nan, np.nan))
    assert np.isinf(_ew.ew(_ew.ROUND_DIGITS, np.inf, 2.0)) and _ew.ew(_ew.ROUND_DIGITS, 1.5, 400.0) == 1.5
    assert _ew.ew(_ew.ROUND_DIGITS, 123456.0, -400.0) == 0.0 and np.isnan(_ew.ew(_ew.ROUND_DIGITS, np.nan, 1.0))
    assert np.isnan(_ew.ew(_ew.FLOOR, np.nan)) and _ew.ew(_ew.CEILING, -0.5) == 0.0
