"""survx.guide(): the notebooks that are part of the package, and the description of the package itself."""
import doctest
import json
import pathlib
import re
import subprocess
import sys

import pytest

import survx
from survx import _guide

DOCS = pathlib.Path(__file__).resolve().parents[1] / "docs"


def book(name):
    return json.loads((_guide.HERE / f"{name}.ipynb").read_text(encoding="utf-8"))


def test_list(capsys):
    out = survx.guide()
    text = capsys.readouterr().out
    assert len(out) == 19 and next(iter(out)) == "overview" and all(k in text and v in text for k, v in out.items())
    assert set(out) == {p.stem for p in _guide.HERE.glob("*.ipynb")}


@pytest.mark.parametrize("name", _guide.GUIDES)
def test_notebook(name, tmp_path):
    cells = book(name)["cells"]
    assert re.fullmatch(rf"# \d+\. {re.escape(_guide.GUIDES[name])}", "".join(cells[0]["source"]).split("\n")[0])
    assert not [o for c in cells for o in c.get("outputs", []) if o["output_type"] == "error"]
    assert any(c.get("outputs") for c in cells)
    path = pathlib.Path(survx.guide(name, folder=tmp_path / "a" / "b"))
    assert path.read_bytes() == (_guide.HERE / f"{name}.ipynb").read_bytes()
    for part in re.findall(r"(?:data|precomputed)/\w+\.csv", path.read_text(encoding="utf-8")):
        assert (path.parent / part).is_file()
    with pytest.raises(survx.InvalidInputError, match="exists already and is not replaced"):
        survx.guide(name, folder=tmp_path / "a" / "b")


def test_browser(monkeypatch):
    seen = []
    monkeypatch.setattr(_guide.webbrowser, "open", seen.append)
    assert survx.guide("overview") == seen[0] and seen[0].endswith("/guides/overview.ipynb")


def test_invalid(tmp_path):
    with pytest.raises(survx.InvalidInputError, match="there is no guide 'nothing'; available: overview, "):
        survx.guide("nothing")
    for bad in (1, True, ["overview"], b"overview"):
        with pytest.raises(survx.InvalidTypeError, match="name must be one text"):
            survx.guide(bad)
    for bad in (1, "", ["x"], True):
        with pytest.raises(survx.InvalidTypeError, match="folder must be the path of a folder"):
            survx.guide("overview", folder=bad)
    with pytest.raises(survx.InvalidInputError, match="folder needs the name of a guide"):
        survx.guide(folder=tmp_path)
    (tmp_path / "file").write_text("x")
    with pytest.raises(survx.InvalidInputError, match="is a file"):
        survx.guide("overview", folder=tmp_path / "file")


@pytest.mark.skipif(not DOCS.is_dir(), reason="the texts of the guides are not part of this copy")
def test_notebooks_belong_to_the_guides():
    run = subprocess.run([sys.executable, str(DOCS / "build_notebooks.py"), "--check"], capture_output=True, text=True)
    assert run.returncode == 0, run.stderr


def test_description_of_the_package():
    assert doctest.testmod(survx, optionflags=doctest.ELLIPSIS).failed == 0
    table = re.search(r"Which function answers.*?\n-+\n(.*?)\n\n", survx.__doc__, flags=re.S)[1]
    names = {n for line in table.split("\n") for n in re.sub(r"\(.*?\)", "", line[50:]).replace(" ", "").split(",")}
    assert len(names) > 35 and all(n == "survx.sklearn" or hasattr(survx, n) for n in names), names
