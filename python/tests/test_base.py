"""The parts that every function shares: argument checks, results with fixed attributes, the record of settings, references, versions."""
import copy
import doctest
import importlib
import pickle
import pkgutil
import subprocess
import sys

import numpy as np
import pytest

import survx
from survx import _args
from survx._args import AUTO, public
from survx._result import GENERICS, Generics, Result
from survx._settings import Record, short_value, text_value
from survx.results import Table


@public(method=("efron", "breslow", "exact"), kind=("aa", "ab"))
def sample(formula, data=None, level=0.95, B=100, se=False, method="efron", kind="aa", title=AUTO, tau=None, rng=None):
    return method, kind


@pytest.mark.parametrize("args, message", [
    (dict(level="a"), "level must be one number"), (dict(level=[0.9, 0.95]), "level must be one number"), (dict(B=1.5), "B must be a whole number, zero or larger"),
    (dict(B=-1), "B must be a whole number, zero or larger"), (dict(se=1), "se must be True or False"), (dict(se=None), "se must be True or False"),
    (dict(method="x"), "method must be one of \"efron\", \"breslow\", \"exact\", not 'x'"), (dict(method=1), 'method must be one of "efron", "breslow", "exact"'),
    (dict(kind="a"), "kind must be one of \"aa\", \"ab\", not 'a'"), (dict(title=3), "title must be one text, or None to leave it out"),
    (dict(tau=-1), "tau must be positive times (inf: the whole follow-up)"), (dict(data={}), "data has no columns"), (dict(data={"a": []}), "data has no rows"),
    (dict(data=3), "data must be a data frame (pandas or polars) or a dict of columns, not int"), (dict(colour=1), "sample(): got an unexpected keyword argument 'colour'")])
def test_wrong_arguments_stop_with_the_name_of_the_argument(args, message):
    with pytest.raises(survx.SurvXError) as info:
        sample("a", **args)
    assert str(info.value) == message


def test_choices_are_completed_and_defaults_are_not_checked():
    assert sample("a", method="b") == ("breslow", "aa") and sample("a", kind="ab") == ("efron", "ab")
    assert sample("a", title=None, tau=np.inf, B=0, data={"a": [1]}) == ("efron", "aa")
    with pytest.raises(survx.SurvXError, match=r"sample\(\): missing a required argument: 'formula'"):
        sample()
    with pytest.raises(TypeError, match="has no argument"):
        public(nothing=("a",))(lambda x: x)


def test_auto_is_one_object():
    assert pickle.loads(pickle.dumps(AUTO)) is AUTO and copy.deepcopy(AUTO) is AUTO and repr(AUTO) == "<text of the package>"


class Fit(Result):
    _r_class, _slots = "Fit", ("table", "level")

    def summary(self):
        return self.level


def make_fit():
    return Fit(table=Table({"a": [1, 2]}), level=0.9, _record=Record("fit", {"level": 0.9, "x": np.arange(50)}, seed=3, seed_from="user"))


def test_results_do_not_change_and_can_be_copied_and_pickled():
    f = make_fit()
    with pytest.raises(AttributeError, match="cannot be changed"):
        f.level = 0.8
    with pytest.raises(AttributeError, match="cannot be changed"):
        del f.level
    with pytest.raises(TypeError, match="no attribute"):
        Fit(other=1)
    for g in (pickle.loads(pickle.dumps(f)), copy.copy(f), copy.deepcopy(f)):
        assert g.level == 0.9 and list(g.table["a"]) == [1, 2] and g._record.rows() == f._record.rows()


@pytest.mark.parametrize("generic, method", [(g, m) for g, m in GENERICS.items() if m not in ("print", "summary")])
def test_a_generic_without_a_meaning_says_so(generic, method):
    with pytest.raises(survx.UndefinedMethodError) as info:
        getattr(make_fit(), method)(1, a=2)
    assert str(info.value).startswith(f"{generic}() is not defined for an object of class 'Fit'")
    assert isinstance(info.value, (survx.SurvXError, TypeError)) and make_fit().summary() == 0.9


def data(n=120):
    r = np.random.default_rng(4)
    return r.exponential(2, n), r.integers(0, 2, n), r.uniform(0.05, 0.95, n)


def test_results_of_the_functions_can_be_copied_pickled_and_shown():
    time, status, risk = data()
    test = survx.logrank_test(time, status, risk > 0.5)
    cal = survx.calibration(time, status, risk, t=2, band=20, rng=1)
    for x in (test, cal, survx.brier_score(time, status, risk, 2), survx.sx_references("km"), survx.methods_used(cal), survx.Event(time, status)):
        for y in (pickle.loads(pickle.dumps(x)), copy.copy(x), copy.deepcopy(x)):
            assert type(y) is type(x) and repr(y) == repr(x)
    with pytest.raises(survx.UndefinedMethodError, match="is not defined for the result of a test"):
        test.to_frame()
    with pytest.raises(survx.UndefinedMethodError, match=r"^predict\(\) is not defined"):
        test.predict()
    with pytest.raises(survx.UndefinedMethodError, match="has no table of coefficients"):
        survx.estimates(test)


def test_the_recorded_seed_gives_the_same_draws():
    time, status, risk = data()
    a = survx.calibration(time, status, risk, t=2, band=20, rng=np.random.default_rng(8))
    used = survx.methods_used(a).table
    used = dict(zip(used["setting"], used["object"]))
    assert used["seed chosen by"] == "the generator given as rng"
    b = survx.calibration(time, status, risk, t=2, band=20, rng=int(used["seed"]))
    assert all(np.array_equal(a.attrs["band"][k], b.attrs["band"][k], equal_nan=True) for k in a.attrs["band"].names)
    with pytest.raises(survx.SurvXError, match="rng"):
        survx.calibration(time, status, risk, t=2, band=20)


def test_methods_used_of_several_results_marks_the_differences():
    time, status, risk = data()
    x = {"a": survx.calibration(time, status, risk, t=2), "b": survx.calibration(time, status, risk, t=2, groups=5)}
    used = survx.methods_used(x)
    assert used.table.names == ["setting", "a", "b", "differs"] and used.objects == ["a", "b"] and used.recorded == [True, True]
    assert [s for s, d in zip(used.table["setting"], used.table["differs"]) if d] == ["groups"] and "'differs' marks" in repr(used)
    assert list(used.to_frame().columns) == used.table.names
    for wrong, message in (({}, "empty dict"), ({"": x["a"]}, "non-empty names"), ({"a": 3}, "every element"), (3, "not int"), (used, "not SurvXMethodsUsed")):
        with pytest.raises(survx.SurvXError, match=message):
            survx.methods_used(wrong)


def test_values_of_the_record_are_written_as_r_writes_them():
    assert [text_value(short_value(v)) for v in (None, True, 2, 0.1, "a", [1, 2.5], ["a", "b"], {"a": 1, "b": None})] == \
        ["NULL", "TRUE", "2", "0.1", "a", "c(1.0, 2.5)", "c(a, b)", "list(a = 1, b = NULL)"]
    assert short_value(np.arange(50.0)) == "<float64, length 50>" and short_value(np.zeros((2, 3))) == "<float64 array, 2 x 3>"
    assert short_value(np.random.default_rng(1)) == "<numpy.random.Generator>" and short_value(len) == "<function len>"


def test_references():
    everything = survx.sx_references()
    assert len(everything) > 300 and len(set(everything)) == len(everything)
    assert repr(survx.sx_references(3)) == "No references are stored for this object."
    with pytest.raises(survx.InvalidInputError, match="no references stored for 'nothing'; available: "):
        survx.sx_references("nothing")


def test_show_versions(capsys):
    out = survx.show_versions()
    text = capsys.readouterr().out
    assert out["survx"] == survx.__version__ and out["core"] == survx.core_version and all(v in text for v in out.values())


def test_import_loads_neither_pandas_nor_matplotlib():
    code = "import sys, survx; print([m for m in ('pandas', 'matplotlib', 'scipy') if m in sys.modules])"
    assert subprocess.run([sys.executable, "-c", code], capture_output=True, text=True, check=True).stdout.strip() == "[]"


@pytest.mark.parametrize("module", sorted(m.name for m in pkgutil.iter_modules(survx.__path__) if not m.name.startswith(("_", "libsurvcore"))))   # the compiled library is no module
def test_examples_of_the_docstrings(module):
    pytest.importorskip("matplotlib").use("Agg")
    pytest.importorskip("pandas")
    result = doctest.testmod(importlib.import_module(f"survx.{module}"), optionflags=doctest.NORMALIZE_WHITESPACE)
    assert result.failed == 0


def test_every_kind_of_check_names_a_known_argument():
    assert not _args.COUNT & _args.TEXT and issubclass(Result, Generics)
