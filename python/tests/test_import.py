"""Loading of the package: the names are looked up at their first use."""
import ast
import subprocess
import sys
from pathlib import Path

import pytest

import survx


def run(code):
    r = subprocess.run([sys.executable, "-c", code], capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    return r.stdout.strip()


def test_table_of_names_equals_the_list_for_type_checkers():
    tree = ast.parse(Path(survx.__file__).read_text(encoding="utf-8"))
    block = next(n for n in tree.body if isinstance(n, ast.If))
    listed = {a.name: n.module for n in block.body for a in n.names}
    assert listed == survx._WHERE and set(listed) == set(survx.__all__) and set(survx.__all__) <= set(dir(survx))


def test_import_loads_no_model():
    out = run("import sys, survx; print(sum(m.startswith('survx.') for m in sys.modules))")
    assert int(out) == 0


@pytest.mark.parametrize("first", ["import survx.cox", "from survx.csc import CSCFit", "import survx; survx.cox", "from survx import compare_models", "from survx import *"])
def test_functions_with_the_name_of_their_module(first):
    same = sorted(n for n, m in survx._WHERE.items() if n == m)
    assert "cox" in same and "directcif" in same
    code = f"{first}\nimport survx, types\nprint(all(callable(getattr(survx, n)) and not isinstance(getattr(survx, n), types.ModuleType) for n in {same!r}))"
    assert run(code) == "True"


def test_modules_and_unknown_names():
    assert run("import survx, types; print(isinstance(survx.results, types.ModuleType), hasattr(survx, 'no_such_name'), survx.cox is survx.cox)") == "True False True"
    with pytest.raises(AttributeError, match="has no attribute 'coxph'"):
        survx.coxph
    with pytest.raises(ImportError):
        exec("from survx import coxph")


def test_objects_can_be_stored():
    out = run("import pickle, survx; f = survx.km('Event(t, s) ~ 1', {'t': [1., 2., 3.], 's': [1, 0, 1]}); print(type(pickle.loads(pickle.dumps(f))) is survx.KMFit)")
    assert out == "True"
