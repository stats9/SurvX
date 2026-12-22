"""survx: survival, competing-risks and cure models on a dependency-free C++ core (the Python front end of SurvX).

Port of the R package, function by function and complete (see docs/PROGRESS.md for what is ported)."""
from ._errors import (ConvergenceError, InternalError, InvalidInputError, InvalidTypeError, NoEventsError,
                      NonFiniteError, SurvXError)
from ._lib import core_version
from .event import Event, Interval
from .metrics import auc_t, brier_score, calibration
from .nonparametric import gray_test, logrank_test, rmst
from .references import references, short
from .results import NamedVector, RList, Table

__all__ = ["Event", "Interval", "logrank_test", "gray_test", "rmst", "brier_score", "auc_t", "calibration",
           "NamedVector", "RList", "Table", "references", "short", "core_version",
           "SurvXError", "InvalidInputError", "InvalidTypeError", "NonFiniteError", "NoEventsError",
           "ConvergenceError", "InternalError"]
__version__ = "0.1.0"
