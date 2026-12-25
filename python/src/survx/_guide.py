"""guide(): the guides of the package, Jupyter notebooks that are part of the installation (the counterpart of the vignettes of R)."""
import os
import re
import shutil
import webbrowser
from pathlib import Path

from ._errors import InvalidInputError, InvalidTypeError

HERE = Path(__file__).resolve().parent / "guides"
ONLINE = "https://github.com/stats9/SurvX/blob/main/python/src/survx/guides/"
GUIDES = {
    "overview": "What does SurvX do, and why?",
    "group-effect": "Does a group or treatment change survival?",
    "absolute-risk": "Absolute risk when events compete",
    "directcif": "A parametric model of the incidence of every cause",
    "adjusted-effect": "The adjusted effect of a treatment",
    "prediction": "How good is the prediction for a new patient?",
    "marker-accuracy": "How accurate is a marker?",
    "incomplete-data": "Incomplete data: delayed entry, intervals, clusters",
    "beyond-follow-up": "Beyond the follow-up: parametric and cure models",
    "many-covariates": "Many covariates and non-linear effects",
    "trial-design": "Designing a trial",
    "known-truth": "Data with known truth",
    "simulation-studies": "Evaluating a method by simulation",
    "model-choice": "Which model should I use, and what does each variable add?",
    "changing-effect": "When an effect changes over time",
    "monitoring": "Monitoring a trial and changing it on the way",
    "other-packages": "Coming from lifelines, scikit-survival or R",
    "scikit-learn": "Survival models in scikit-learn pipelines",
    "validation": "How was the package validated?",
}


def guide(name=None, folder=None):
    """Guides to survx: 19 Jupyter notebooks, each of which starts from a question.

    They are part of the installed package, with their data and results, and correspond to the vignettes of the R package. Start with
    ``survx.guide("overview")``.

    Parameters
    ----------
    name : str, optional
        Name of a guide, for example ``"absolute-risk"``. Without it the names and titles of all guides are printed.
    folder : str or path, optional
        Folder into which the notebook is copied together with the data it reads; it is created if necessary. A notebook of the same name in it is
        not replaced: the call stops. Without ``folder`` nothing is written and the guide is opened in the web browser (needs a connection).

    Returns
    -------
    dict or str
        Without ``name`` a dict from the names to the titles; otherwise the path of the copied notebook or the address that was opened.

    Examples
    --------
    >>> import survx
    >>> survx.guide()                                        # the list                  # doctest: +SKIP
    >>> survx.guide("absolute-risk")                         # read it in the browser    # doctest: +SKIP
    >>> survx.guide("absolute-risk", folder="survx-guides")  # a copy to run and change  # doctest: +SKIP
    """
    if name is None:
        if folder is not None:
            raise InvalidInputError("guide(): folder needs the name of a guide; survx.guide() lists the names")
        width = max(map(len, GUIDES))
        print("\n".join([f"{k:<{width}}  {v}" for k, v in GUIDES.items()] + ["", 'Read one: survx.guide("overview"); copy it as a notebook: survx.guide("overview", folder="survx-guides")']))
        return dict(GUIDES)
    if not isinstance(name, str):
        raise InvalidTypeError(f"guide(): name must be one text, the name of a guide, not {type(name).__name__}")
    if name not in GUIDES:
        raise InvalidInputError(f"guide(): there is no guide {name!r}; available: {', '.join(GUIDES)}")
    if folder is None:
        webbrowser.open(f"{ONLINE}{name}.ipynb")
        return f"{ONLINE}{name}.ipynb"
    if not isinstance(folder, (str, os.PathLike)) or not os.fspath(folder):
        raise InvalidTypeError("guide(): folder must be the path of a folder")
    folder, source = Path(folder), HERE / f"{name}.ipynb"
    if folder.exists() and not folder.is_dir():
        raise InvalidInputError(f"guide(): folder must be the path of a folder, but {str(folder)!r} is a file")
    if (folder / source.name).exists():
        raise InvalidInputError(f"guide(): {str(folder / source.name)!r} exists already and is not replaced; give another folder")
    for part in sorted(set(re.findall(r"\b((?:data|precomputed)/\w+\.csv)", source.read_text(encoding="utf-8")))):
        (folder / part).parent.mkdir(parents=True, exist_ok=True)
        if not (folder / part).exists():
            shutil.copyfile(HERE / part, folder / part)
    folder.mkdir(parents=True, exist_ok=True)
    shutil.copyfile(source, folder / source.name)
    return str(folder / source.name)
