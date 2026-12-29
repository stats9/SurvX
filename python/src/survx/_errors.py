import os
import warnings

from ._lib import lib


class SurvXError(Exception):
    """Base class of every error raised by survx."""


class InvalidInputError(SurvXError, ValueError):
    """Bad dimensions, lengths, values or levels in an argument."""


class InvalidTypeError(SurvXError, TypeError):
    """An argument of the wrong type (a string for a number, a float for a whole number, ...)."""


class NonFiniteError(SurvXError, ValueError):
    """NaN, infinite or negative input where it is not allowed."""


class NoEventsError(SurvXError, ValueError):
    """No events, or too few for the method."""


class ConvergenceError(SurvXError, RuntimeError):
    """The optimiser or the information matrix failed."""


class InternalError(SurvXError, RuntimeError):
    """An exception was caught inside the core."""


_BY_CODE = {-1: InvalidInputError, -2: NonFiniteError, -3: NoEventsError,
            -4: ConvergenceError, -6: InvalidInputError, -9: InternalError}

# the texts of .sx_rc() in the R package (r/R/aab-utils.R): the same condition gives the same message
_R_TEXT = {
    -1: "invalid dimensions or a missing input",
    -2: "times must be finite and non-negative (strictly positive for baselines defined on log time); covariates, offsets and weights must be finite",
    -3: "no events of the requested type",
    -6: "every entry (start) time must be smaller than its time (stop)",
}


def check(rc, what):
    """Raise the exception of a core return code; the message is that of R's .sx_rc(rc, what)."""
    if rc == 0:
        return
    cls = _BY_CODE.get(rc, InternalError)
    text = _R_TEXT.get(rc) or f"internal error code {rc}: {lib.sc_error_message(rc).decode()}"
    raise cls(f"{what}: {text}")


def warn(text, kind=UserWarning):
    """A warning that points at the line of the user, not at a line of the package."""
    warnings.warn(text, kind, skip_file_prefixes=(os.path.dirname(__file__),))
