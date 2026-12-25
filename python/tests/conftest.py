import sys
import numpy as np
import pytest


def make_data(n=300, p=3, seed=1, ties=True, strata=False, entry=False):
    rng = np.random.default_rng(seed)
    X = rng.normal(size=(n, p))
    beta = np.array([0.6, -0.4, 0.2][:p] + [0.0] * max(0, p - 3))
    T = rng.exponential(1.0 / np.exp(X @ beta))
    C = rng.exponential(1.5, n)
    time, event = np.minimum(T, C), (T <= C).astype(np.int32)
    if ties:
        time = np.maximum(np.round(time, 2), 0.01)
    out = {"X": X, "time": time, "event": event}
    if strata:
        out["strata"] = rng.integers(0, 3, n)
    if entry:
        out["entry"] = rng.uniform(0, 0.3, n)
        out["time"] = out["entry"] + out["time"]
    return out


@pytest.fixture
def data():
    return make_data()


def make_cr(n=400, seed=3, ties=False, ncause=2):
    """Competing-risks data: time, status (0 censored, 1..ncause), a covariate x and predicted risks of cause 1 at t = 2."""
    rng = np.random.default_rng(seed)
    x = rng.normal(size=n)
    t1 = rng.exponential(1 / (0.3 * np.exp(0.8 * x)))
    t2 = rng.exponential(1 / 0.2, n)
    cens = rng.uniform(0, 5, n)
    time = np.minimum.reduce([t1, t2, cens])
    status = np.where(time == cens, 0, np.where(t1 < t2, 1, 2))
    if ties:
        time = np.maximum(np.round(time, 1), 0.1)
    risk = 1 - np.exp(-0.3 * np.exp(0.8 * x) * 2)
    return {"time": time, "status": status.astype(int), "x": x, "risk": risk}


# ---- agreement with R: every comparison against a golden file is recorded and summarised after the run
_AGREEMENT = {}


def _metadata_scalar(value):
    """Accept scalar metadata and one-element arrays from JSON/R callers."""
    if isinstance(value, (list, tuple)) and len(value) == 1:
        return value[0]
    return value


def record_agreement(fn, case_id, key, max_abs, max_rel):
    # Normalize metadata defensively: lists are unhashable and cannot be dict keys.
    fn = str(_metadata_scalar(fn))
    case_id = str(_metadata_scalar(case_id))
    row = _AGREEMENT.setdefault(fn, {"cases": set(), "max_abs": 0.0, "max_rel": 0.0, "n": 0, "worst_abs": "", "worst_rel": ""})
    row["cases"].add(case_id); row["n"] += 1
    if max_abs > row["max_abs"]:
        row["max_abs"], row["worst_abs"] = max_abs, f"{case_id}:{key}"
    if max_rel > row["max_rel"]:
        row["max_rel"], row["worst_rel"] = max_rel, f"{case_id}:{key}"


def pytest_terminal_summary(terminalreporter):
    from pathlib import Path
    lines = ["R vs Python agreement (golden files from tools/export_golden.R)"]
    if not _AGREEMENT:
        lines.append("  NOTHING COMPARED WITH R in this run (no golden test ran, or its golden file python/tests/golden/stage1.json / stage2.json is missing, or the test was skipped)")
    else:
        lines.append(f"  {'function':<14}{'cases':>6}{'values':>8}{'max |diff|':>14}{'max rel diff':>14}")
        for fn, r in sorted(_AGREEMENT.items()):
            lines.append(f"  {fn:<14}{len(r['cases']):>6}{r['n']:>8}{r['max_abs']:>14.3e}{r['max_rel']:>14.3e}")
            lines.append(f"    largest |diff| in {r['worst_abs'] or '-'}; largest relative diff in {r['worst_rel'] or '-'}")
    terminalreporter.write_sep("-", lines[0])
    for l in lines[1:]:
        terminalreporter.write_line(l)
    out = Path(__file__).parent / "golden"
    if out.exists():
        (out / "agreement_report.txt").write_text("\n".join(lines) + "\n")


@pytest.fixture(autouse=True)
def no_figure_stays_open():
    """A figure that a test leaves open would be counted by the next test of the same process."""
    yield
    if "matplotlib.pyplot" in sys.modules:
        sys.modules["matplotlib.pyplot"].close("all")
