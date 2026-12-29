"""sx_references(): the sources of the methods behind a function or a result (r/R/references.R)."""
import textwrap
import unicodedata

from ._args import public
from ._errors import InvalidInputError
from ._references import BIB, TOPICS
from ._result import Generics


def references(keys):
    """Full references for the given keys."""
    return [BIB[k][1] for k in keys]


def _order(text):
    """Alphabetical order without regard to case, accents and punctuation."""
    plain = unicodedata.normalize("NFKD", text)
    return "".join(c for c in plain if c.isalnum() or c == " ").casefold(), text


class SurvXReferences(Generics, tuple):
    """Full references (texts) in alphabetical order, printed as a list."""
    _r_class = "SurvXReferences"
    what = None

    def __new__(cls, refs, what=None):
        self = super().__new__(cls, refs)
        self.what = what
        return self

    def __getnewargs__(self):
        return (tuple(self), self.what)

    def __repr__(self):
        if not len(self):
            return "No references are stored for this object."
        by = f" by {self.what}()" if isinstance(self.what, str) else ""
        lines = [f"References of the methods used{by}:", ""]
        for r in self:
            lines += textwrap.wrap(r, width=99, subsequent_indent="  ", break_long_words=False, break_on_hyphens=False) + [""]
        return "\n".join(lines[:-1])


@public()
def sx_references(x=None):
    """References of the methods behind a result.

    Returns the full references of the methods used by a function or behind a fitted object, so that they can be cited.

    Parameters
    ----------
    x : object, str or None
        A fit or result of survx, the name of a function as text (for example ``"km"``), or None for every reference of the package.

    Returns
    -------
    SurvXReferences
        The full references as texts, in alphabetical order, printed as a list. It is empty for an object without stored references.

    Notes
    -----
    For a fitted object the list depends on the options that were used: for example the Efron or Breslow method for ties of a Cox model,
    the estimation method and baselines of a direct model, or delayed entry and the distribution of a parametric model.

    Examples
    --------
    >>> import survx
    >>> print(survx.sx_references("gray_test"))
    References of the methods used by gray_test():
    <BLANKLINE>
    Gray RJ (1988). A class of K-sample tests for comparing the cumulative incidence of a competing risk.
      Annals of Statistics 16:1141-1154.
    """
    if x is None:
        keys = list(BIB)
    elif isinstance(x, str):
        if x not in TOPICS:
            raise InvalidInputError(f"no references stored for '{x}'; available: {', '.join(TOPICS)}")
        keys = TOPICS[x]
    elif isinstance(x, (list, tuple)) and x and all(isinstance(k, str) for k in x):
        raise InvalidInputError("x must be one name of a function, or a fitted object")
    else:
        own = getattr(x, "_method_keys", None)
        keys = own() if callable(own) else []
    return SurvXReferences(sorted((BIB[k][1] for k in dict.fromkeys(keys)), key=_order), what=x if isinstance(x, str) else None)
