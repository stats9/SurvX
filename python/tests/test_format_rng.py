import numpy as np
import pytest

import survx
from survx import _format as f
from survx._rng import resolve_seed


@pytest.mark.parametrize("x,expected", [
    ([5, 8, 3, 6], ["5", "8", "3", "6"]),
    ([1.5, 10, 100], ["  1.5", " 10.0", "100.0"]),
    ([1 / 3], ["0.3333333"]),
    ([0.1, 0.25], ["0.10", "0.25"]),
    ([0.001234, 123456], ["1.23400e-03", "1.23456e+05"]),
    ([1e5], ["1e+05"]),
    ([123456], ["123456"]),
    ([5, np.inf], ["  5", "Inf"]),
    ([-1.5, 2], ["-1.5", " 2.0"]),
    ([0.1 + 0.2], ["0.3"]),
    ([1e-20], ["1e-20"]),
])
def test_format_matches_r_format(x, expected):
    assert f.format_real(x) == expected


def test_as_character_of_numbers_matches_r():
    assert [f.as_character_num(v) for v in (2, 0.5, 1e5, 123456, 1 / 3, 0.1)] == ["2", "0.5", "1e+05", "123456", "0.333333333333333", "0.1"]


def test_print_vectors_wrap_at_80_columns():
    out = f.print_strings([str(i) for i in range(1, 41)])
    lines = out.split("\n")
    assert lines[0].startswith(" [1] 1  2  3") and all(len(l) <= 80 for l in lines)
    assert survx.NamedVector([0.15, 0.25, 0.4], ["brier", "brier_null", "ipa"]).__repr__() == \
        "     brier brier_null        ipa \n      0.15       0.25       0.40 "


def test_table_prints_like_a_data_frame():
    t = survx.Table({"group": np.array([1, 2]), "n": np.array([80.0, 80.0]), "predicted": np.array([0.19, 0.336])})
    assert repr(t) == "  group  n predicted\n1     1 80     0.190\n2     2 80     0.336"


@pytest.mark.parametrize("v", [0, 1, 2 ** 31 - 1, 2 ** 31, 2 ** 64 - 1, np.int64(5), np.uint64(2 ** 63)])
def test_seed_range_is_the_whole_unsigned_64_bit_range(v):
    assert resolve_seed(v) == int(v)


@pytest.mark.parametrize("v,exc,text", [
    (-1, survx.InvalidInputError, "must not be negative"),
    (2 ** 64, survx.InvalidInputError, "smaller than 2\\*\\*64"),
    (True, survx.InvalidTypeError, "not a bool"),
    (np.bool_(False), survx.InvalidTypeError, "not a bool"),
    (1.0, survx.InvalidTypeError, "not a float"),
    (None, survx.InvalidTypeError, "required and has no default"),
    (np.random.RandomState(1), survx.InvalidTypeError, "RandomState is not supported"),
    ("7", survx.InvalidTypeError, "whole number or a numpy.random.Generator, not str"),
])
def test_seed_rejections(v, exc, text):
    with pytest.raises(exc, match=text):
        resolve_seed(v)


def test_generator_gives_a_reproducible_64_bit_seed():
    a = resolve_seed(np.random.default_rng(11))
    assert a == resolve_seed(np.random.default_rng(11)) and 0 <= a < 2 ** 64
    g = np.random.default_rng(11)
    assert resolve_seed(g) != resolve_seed(g)          # each call consumes the generator
