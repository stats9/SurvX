from dataclasses import dataclass
from typing import Optional, Tuple

import numpy as np

FLAG_NAMES = {1: "iteration_limit", 2: "information_not_positive_definite", 4: "nonfinite_loglik",
              8: "possible_monotone_likelihood", 16: "incidence_sum_above_one_in_range",
              32: "incidence_sum_above_one_at_infinity", 64: "constraint_active"}


def decode_flags(flags: int) -> frozenset:
    return frozenset(name for bit, name in FLAG_NAMES.items() if flags & bit)


class Table:
    """Column-oriented result table; `to_frame()` needs pandas."""

    def __init__(self, columns: dict, index: Optional[list] = None):
        self.columns = columns
        self.index = list(index) if index is not None else None

    def to_dict(self):
        return {k: np.asarray(v).copy() for k, v in self.columns.items()}

    def to_frame(self):
        try:
            import pandas as pd
        except ImportError as e:
            raise ImportError("to_frame() needs pandas: pip install survx[pandas]") from e
        return pd.DataFrame(self.columns, index=self.index)

    def __repr__(self):
        keys = list(self.columns)
        rows = [[("" if self.index is None else str(self.index[i]))] +
                [f"{np.asarray(self.columns[k])[i]:.6g}" for k in keys]
                for i in range(len(np.asarray(self.columns[keys[0]])))]
        head = [""] + keys
        width = [max(len(r[j]) for r in [head] + rows) for j in range(len(head))]
        fmt = lambda r: "  ".join(c.rjust(w) for c, w in zip(r, width))
        return "\n".join([fmt(head)] + [fmt(r) for r in rows])


@dataclass(frozen=True)
class TestResult:
    __test__ = False
    statistic: float
    df: int
    p_value: float
    score: Optional[np.ndarray] = None
    variance: Optional[np.ndarray] = None
    observed: Optional[np.ndarray] = None
    expected: Optional[np.ndarray] = None
    references: Tuple[str, ...] = ()
    core_version: str = ""


@dataclass(frozen=True)
class RMSTResult:
    mean: float
    se: float
    tau: float
    references: Tuple[str, ...] = ()
    core_version: str = ""
