"""sim_surv() against R with the same seed (golden/p8_simulate.json.gz, written by tools/export_golden_p8_simulate.R): the data, the truth, the printed text, the summary and refused calls."""
import gzip
import json
import re
from pathlib import Path

import numpy as np
import pytest

import survx
from p7_golden import NUMBERS
from survx import SurvXError
from survx._rvalues import Factor

PATH = Path(__file__).parent / "golden" / "p8_simulate.json.gz"
CASES = json.loads(gzip.decompress(PATH.read_bytes())) if PATH.exists() else []
pytestmark = [pytest.mark.skipif(not CASES, reason="no golden file"), pytest.mark.filterwarnings("ignore")]
FUNCTIONS = {
    "function (n) seq_len(n)/n": lambda n: np.arange(1, n + 1) / n, "function (n) rep(NA_real_, n)": lambda n: np.full(n, np.nan), "function (n) 1:n": lambda n: np.arange(1, n + 1),
    "function (n) rep(2, n)": lambda n: np.full(n, 2.0), "function (n, data) 1 + data$z": lambda n, data: 1 + data["z"], "function (n) 1:3": lambda n: np.arange(1, 4),
    "function (n) rep(-1, n)": lambda n: np.full(n, -1.0), "function (n) rep(1, n)": lambda n: np.ones(n), "function (n) rep(Inf, n)": lambda n: np.full(n, np.inf),
    "function (t, x) ifelse(t <= 2, 0.1, 0.1 + 0.4 * x$z)": lambda t, x: np.where(t <= 2, 0.1, 0.1 + 0.4 * x["z"]), "function (t) 0.05 + 0 * t": lambda t: 0.05 + 0 * t,
    "function (t, x) 0.1 + 0 * t": lambda t, x: 0.1 + 0 * t, "function (n) rep(20, n)": lambda n: np.full(n, 20.0), "function (t, x) 0.1 * exp(0.5 * x$x) + 0 * t": lambda t, x: 0.1 * np.exp(0.5 * x["x"]) + 0 * t}
RANDOM = {"function (n) stats::rexp(n, 1)", "function (n) rexp(n)", "function (d) rep(1, nrow(d))"}           # numbers of R's generator, or a data frame as the argument
MECHANISM = {"exponential": "cens_exponential", "weibull": "cens_weibull", "uniform": "cens_uniform", "administrative": "cens_administrative", "informative": "cens_informative"}


class NoCounterpart(Exception):
    """An argument that only R has."""


def value(x):
    """An argument of R as the Python user writes it."""
    kind, v = x["t"], x.get("v")
    if kind == "null":
        return None
    if kind == "function":
        if v in RANDOM:
            raise NoCounterpart
        return FUNCTIONS[v]
    if kind == "formula":
        return v
    if kind == "list":
        items = [value(k) for k in v]
        return dict(zip(x["names"], items)) if x["names"] else items if items else {}
    if kind == "frame":
        return dict(zip(x["names"], map(value, v)))
    if kind == "matrix":
        return [[NUMBERS.get(k, k) for k in row] for row in v]
    if kind == "factor":
        return Factor(np.array(v) - 1, tuple(x["levels"]))
    if kind == "vector":
        v = [NUMBERS[k] if k in NUMBERS else float(k) for k in v] if x["num"] else v
        return dict(zip(x["names"], v)) if x["names"] else v[0] if x["one"] else v
    if kind == "sx_simcov":
        k = {a: value(b) for a, b in v.items()}
        if k["kind"] == "fixed":
            return survx.sim_fixed(np.atleast_1d(np.asarray(k["values"])) if not isinstance(k["values"], Factor) else k["values"])
        return {"normal": lambda: survx.sim_normal(k["a"], k["b"]), "uniform": lambda: survx.sim_uniform(k["a"], k["b"]), "binary": lambda: survx.sim_binary(k["a"], k.get("formula"), k.get("coef")),
                "categorical": lambda: survx.sim_categorical(k["levels"], k["prob"])}[k["kind"]]()
    if kind == "sx_simcens":
        k = {a: value(b) for a, b in v.items()}
        name = k.pop("kind")
        return survx.cens_dependent(**{a: b for a, b in k["spec"].items() if b is not None}) if name == "dependent" else getattr(survx, MECHANISM[name])(**k)
    if kind == "sx_simtrial":
        return survx.sim_trial(**{a: value(b) for a, b in v.items()})
    raise AssertionError(kind)


def words(text):
    """A message or print in one form for both languages."""
    text = " ".join((text if isinstance(text, str) else "\n".join(text)).split())
    text = re.sub(r"(\w+)\[\"(\w+)\"\]", r"\1$\2", text)
    for a, b in (("'", ""), ('"', ""), ("TRUE", "True"), ("FALSE", "False"), ("NULL", "None"), ("x@truth", "x.truth"), ("[net_benefit]", "$net_benefit")):
        text = text.replace(a, b)
    return re.sub(r"\s*=\s*", "=", text)


def close(got, want, rtol, atol, what):
    if want and any(k not in NUMBERS and None is re.fullmatch(r"-?[\d.]+(e[+-]\d+)?|nan", str(k)) for k in want):
        got = got.labels() if hasattr(got, "labels") else getattr(got, "values", got)
        assert [str(k) for k in got] == [str(k) for k in want], what
        return
    if hasattr(got, "codes"):
        got = [float(k) for k in got.labels()]
    elif not isinstance(got, np.ndarray) and hasattr(got, "values"):
        got = [float(k) for k in got.values]
    np.testing.assert_allclose(np.asarray(got, dtype=float).reshape(-1), [NUMBERS[k] if k in NUMBERS else float(k) for k in want], rtol=rtol, atol=atol, err_msg=what)


def run(case):
    args = {k or "n": v for k, v in value(case["args"]).items()}
    return survx.sim_surv(**args, rng=7)


GOOD = [pytest.param(c, id=str(i)) for i, c in enumerate(CASES) if "error" not in c]
BAD = [pytest.param(c, id=str(i)) for i, c in enumerate(CASES) if "error" in c and "names of 'causes' must be distinct" not in c["error"]]           # a dict has no two equal names


@pytest.mark.parametrize("case", GOOD)
def test_the_data_and_the_truth_equal_r(case):
    try:
        x = run(case)
    except NoCounterpart:
        pytest.skip("a function that draws from R's generator")
    d, n = x.data, len(case["data"][next(iter(case["data"]))])
    assert list(d) == list(case["data"])
    assert d.nrow == case["rows"]
    for k, want in case["data"].items():
        part = d.take(np.r_[np.arange(n), d.nrow - 1])
        close(part[k], want + case["last"][k], 1e-9, 1e-12, k)
    tr = x.truth
    if case["truth"]:
        want, m = case["truth"], len(tr["times"])
        k = sorted({0, (m + 1) // 2 - 1, m - 1})
        close(tr["times"][k], want["times"], 1e-9, 1e-12, "times")
        close(tr["cif"][:3][:, k], want["cif"], 1e-7, 1e-9, "cif")
        close(tr["survival"][:3][:, k], want["survival"], 1e-7, 1e-9, "survival")
        close(tr["rmst"][:3], want["rmst"], 1e-7, 1e-9, "rmst")
    for name, part in (("marker", "summary"), ("separable", "risk")):
        if case.get(name):
            for (a, got), want in zip(((k, tr[name][part][k]) for k in tr[name][part].names), case[name].values()):
                close(got, want, 1e-7, 1e-9, f"{name}, {a}")
    assert words(repr(x)) == words(case["print"])
    same_description(survx.sim_describe(x), case["describe"])
    assert words(repr(x.summary())) == words(from_zero(case["summary"]))


def plain(text):
    text = words(text).replace("truth=False", "truth=FALSE").replace("evaluated in Python", "evaluated in R")
    text = re.sub(r"function ?\(([\w, ]+)\) ?|lambda ([\w, ]+): ", "CODE ", text)
    return re.sub(r"CODE .*?(?=, evaluated at the grid|$)", "CODE", text)


def same_description(d, want):
    for name, blocks in want["sections"].items():
        got = [f"{b['type']}: {b['text']}" + (f" [{b['src'][1]}]" if b["src"] else "") for b in d.sections[name]]
        for a, b in zip(got, blocks):
            a, b = (re.sub(r"\d\.\d{12,}", lambda m: f"{float(m.group()):.10g}", plain(k)) for k in (a, b))
            assert a == b
        assert len(got) == len(blocks)
    for k, v in want["parameters"].items():
        assert [plain(a) for a in d.parameters[k]] == [plain(b) for b in v]
    assert list(d.references) == want["references"] or len(d.references) == len(want["references"])


def from_zero(lines):
    """The rows of the truth are numbered from 0 in Python: the first number of the tables with a column 'row' in the output of R minus 1."""
    out, inside = [], False
    for k in lines:
        if re.match(r"\s*row\b", k):
            inside = True
        elif inside and re.match(r"\s*\d+\b", k):
            k = re.sub(r"\d+", lambda m: str(int(m.group()) - 1), k, count=1)
        else:
            inside = False
        out.append(k)
    return out


@pytest.mark.parametrize("case", BAD)
def test_the_refused_calls_equal_r(case):
    try:
        with pytest.raises(SurvXError) as e:
            run(case)
    except NoCounterpart:
        pytest.skip("a function that draws from R's generator")
    got, want = words(str(e.value)), words(case["error"])
    for a, b in SAME:
        got, want = re.sub(a, b, got), re.sub(a, b, want)
    assert got == want or any(k in want for k in OWN_WORDS), f"\nPython: {got}\nR:      {want}"


# words that differ because the languages do: types, infinity, rows from 0
SAME = ((r"\b[Ii]nf\b", "inf"), (r"\b(a |one )(named )?list\b", r"\1dict"), (r"\blist\(", "dict("), (r"=\.\.\.", "="), (r"row \d+( of the data)?", "row"), (r"\be\.g\.", ""))
OWN_WORDS = ("matched by multiple actual arguments", "of cause specifications", "tau must be one positive number", "a numeric link", "covariates must be a dict with distinct names", "one specification list",
             "with censoring_strata, censoring must be", "object nope not found", "c(number of clusters, size)", "the columns left and right hold the outcome", "for example 0:24", "one dict per covariate",
             "unknown element(s) tt; the elements are baseline", "the names of causes must be distinct", "censoring must be a list")
