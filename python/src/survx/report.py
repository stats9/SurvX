"""report(): a complete report of a result as one HTML file (the methods of report() in r/R)."""
import os
import sys
import tempfile
import webbrowser

import numpy as np

from ._args import public
from ._errors import InvalidInputError, InvalidTypeError
from ._result import UndefinedMethodError
from ._validate import scalar
from .methods import class_name


_folder = None                                 # the temporary folder of this session, made by the first report without a file name


def _temporary():
    """The name of a new report in a temporary folder that is deleted when Python ends: without a name nothing is written anywhere else."""
    global _folder
    if _folder is None or not os.path.isdir(_folder.name):
        _folder = tempfile.TemporaryDirectory(prefix="SurvX-report-", ignore_cleanup_errors=True)
    handle, name = tempfile.mkstemp(suffix=".html", prefix="report-", dir=_folder.name)
    os.close(handle)
    return name


def _show(name):
    """Opens the temporary report in the browser, in an interactive session only."""
    print(f"report written to {name}\nThis file is temporary and is deleted when Python ends; give file=\"report.html\" to keep a report.")
    if hasattr(sys, "ps1") or sys.flags.interactive:
        try:
            webbrowser.open("file:///" + name.replace(os.sep, "/").lstrip("/"))
        except webbrowser.Error:
            pass


@public()
def report(x, file=None, width=None, height=None):
    """A complete report of a result as one HTML file.

    The file holds the tables, the figures (as pictures inside the file), the methods in words and the references, and needs no other file. For :func:`assess`,
    :func:`compare_models` and :func:`model_guide` it also states the settings and the call.

    Parameters
    ----------
    x : RiskAssessment, ModelComparison, SurvXModelGuide, ModelScan, TimeEffects, AdjustedRisk, SurvXSeparable or SurvXSim
        The result of :func:`assess`, :func:`compare_models`, :func:`model_guide`, :func:`model_scan`, :func:`time_effects`, :func:`adjusted_risk`, :func:`separable_effects` or :func:`sim_surv`.
    file : str, path or None
        The file to write, for example "report.html"; an existing file of this name is replaced. None: the report is written to a temporary
        file, which an interactive session opens in the browser and which is deleted when Python ends. Nothing is ever written to the
        working directory unless it is named here.
    width, height : float or None
        Size of the figures in inches, at most 200; None: 7 x 5, for :func:`adjusted_risk` and :func:`compare_models` 8 x 4.5, for :func:`separable_effects` 9 x 4.5.

    Returns
    -------
    str
        The name of the file.

    See Also
    --------
    assess, compare_models, model_guide, model_scan, time_effects, adjusted_risk, separable_effects, sim_surv

    Examples
    --------
    >>> import survx
    >>> survx.report(scan)                                                  # doctest: +SKIP
    >>> survx.report(scan, "report.html")                                   # doctest: +SKIP
    """
    if not hasattr(x, "_report_page"):
        raise UndefinedMethodError(f"report() takes the result of assess(), compare_models(), model_guide(), model_scan(), time_effects(), adjusted_risk(), separable_effects() or sim_surv(); an object of class '{class_name(x)}' has no report (use summary() and plot())")
    own = file is None
    try:
        name = "report.html" if own else os.fspath(file)
    except TypeError:
        raise InvalidTypeError('file must be the name of one file, for example "report.html"') from None
    if not isinstance(name, str) or not name:
        raise InvalidInputError('file must be the name of one file, for example "report.html"')
    folder = os.path.dirname(name) or "."
    if not os.path.isdir(folder):
        raise InvalidInputError(f"file: the folder {folder} does not exist")
    if os.path.isdir(name):
        raise InvalidInputError(f"file: {name} is a folder")
    size = [d if v is None else scalar(v, k) for k, v, d in zip(("width", "height"), (width, height), getattr(x, "_report_size", (7.0, 5.0)))]
    for k, v in zip(("width", "height"), size):
        if not 0 < v <= 200:
            raise InvalidInputError(f"{k} must be a positive number of inches, 200 or smaller")
    page = x._report_page(*size)
    if own:
        name = _temporary()
    with open(name, "w", encoding="utf-8", newline="\n") as f:
        f.write(page)
    if own:
        _show(name)
    return name
