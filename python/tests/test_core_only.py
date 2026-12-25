"""No statistics outside the core (ADR-010): the sources are searched for numerical functions of numpy, math and scipy.

Counting, indexing, comparing and laying out arrays is the work of the front end; sums, means, powers, logarithms, quantiles, matrix
products and distributions are not. Simple arithmetic between arrays cannot be told from index arithmetic by a search and is left to review.
"""
import ast
from pathlib import Path

import survx

SOURCE = Path(survx.__file__).parent
FUNCTIONS = set("""sum nansum mean nanmean median nanmedian average std nanstd var nanvar cumsum cumprod prod nanprod dot vdot inner outer matmul einsum
    tensordot exp expm1 log log1p log2 log10 power sqrt cbrt square quantile percentile nanquantile nanpercentile interp histogram bincount diff
    gradient trapz trapezoid convolve correlate corrcoef cov polyfit polyval round around rint floor ceil trunc linspace geomspace logspace
    sin cos tan arcsin arccos arctan sinh cosh tanh hypot erf erfc gamma lgamma fsum pow kron cross add subtract multiply divide""".split())
METHODS = {"sum", "mean", "std", "var", "cumsum", "cumprod", "prod", "dot", "round"}
MODULES = {"np", "numpy", "math", "scipy", "special", "stats", "linalg"}
# (file, name) -> reason
ALLOWED = {
    ("_validate.py", "round"): "check that values are whole numbers; the value is not used",
    ("event.py", "round"): "check that status and cause are whole numbers; the value is not used",
    ("event.py", "sqrt"): "the constant sqrt(.Machine$double.eps), the tolerance of timefix given to the core",
    **{("sklearn.py", k): "the interface of scikit-learn: base class, checks of names and shape of X; nothing is computed with it"
       for k in ("BaseEstimator", "Pipeline", "_check_feature_names", "_check_n_features", "check_array", "check_is_fitted")},
}


def findings():
    for path in sorted(SOURCE.rglob("*.py")):
        name = path.relative_to(SOURCE).as_posix()
        for node in ast.walk(ast.parse(path.read_text(encoding="utf-8"))):
            if isinstance(node, ast.BinOp) and isinstance(node.op, ast.MatMult):
                yield name, "@", node.lineno
            elif isinstance(node, (ast.Import, ast.ImportFrom)):
                module = getattr(node, "module", None) or ""
                for a in node.names:
                    if f"{module}.{a.name}".strip(".").startswith(("scipy", "numpy.linalg", "statsmodels", "sklearn")):
                        yield name, a.name, node.lineno
            elif isinstance(node, ast.Call) and isinstance(node.func, ast.Attribute):
                base, attr = node.func.value, node.func.attr
                if isinstance(base, ast.Name) and base.id in MODULES:
                    if attr in FUNCTIONS:
                        yield name, attr, node.lineno
                elif isinstance(base, ast.Attribute) and base.attr == "linalg":
                    yield name, f"linalg.{attr}", node.lineno
                elif attr in METHODS:
                    yield name, attr, node.lineno


def test_no_numerical_work_outside_the_core():
    found = [(f, n, line) for f, n, line in findings() if (f, n) not in ALLOWED]
    assert found == []


def test_the_exceptions_are_still_needed():
    assert set(ALLOWED) <= {(f, n) for f, n, _ in findings()}
