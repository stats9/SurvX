"""The base of every fit and result: the generics of R as methods, and one place for the message of a generic without a meaning.

A method that a class does not define stops with the name of the generic, the kind of the object and what to use instead (project rule 13),
never with an AttributeError or an internal error. R's names are kept with the dot replaced: model.matrix() is model_matrix();
as.data.frame() is to_frame(), which returns a pandas data frame.
"""
import html

from ._errors import SurvXError


class UndefinedMethodError(SurvXError, TypeError, NotImplementedError):
    """The method has no meaning for this kind of result; the message says what to use instead."""


# the generics of R and the name of the method
GENERICS = {"print": "print", "summary": "summary", "plot": "plot", "as.data.frame": "to_frame", "coef": "coef", "vcov": "vcov", "confint": "confint",
            "logLik": "logLik", "AIC": "AIC", "BIC": "BIC", "nobs": "nobs", "predict": "predict", "residuals": "residuals", "formula": "formula",
            "update": "update", "model.matrix": "model_matrix", "anova": "anova", "simulate": "simulate"}


def _no(generic, method):
    def undefined(self, *args, **kwargs):
        raise UndefinedMethodError(self._undefined_text(generic))
    undefined.__name__ = undefined.__qualname__ = method
    undefined.__doc__ = f"{generic}() is not defined for this kind of result: stops with what to use instead."
    undefined.__survx_undefined__ = True
    return undefined


class Generics:
    """Every generic as a method that stops with a message; a class defines those that have a meaning for it."""
    _r_class = None          # name of the class in R
    _record = None           # _settings.Record, or None where nothing was recorded

    def _undefined_text(self, generic):
        return (f"{generic}() is not defined for an object of class '{self._r_class}', which is a table of results and not a regression model; "
                "use print() and the elements of the object")

    def _method_keys(self):
        """The keys of the references behind the object, for sx_references()."""
        return []

    def print(self):
        """Prints the object and returns it."""
        print(self)
        return self


for _g, _m in GENERICS.items():
    if _m != "print":
        setattr(Generics, _m, _no(_g, _m))


class Result(Generics):
    """A fit or result with fixed attributes: it cannot be changed after it was made, and can be copied and pickled."""
    _slots = ()

    def __init__(self, **values):
        record = values.pop("_record", None)
        unknown = set(values) - set(self._slots)
        if unknown:
            raise TypeError(f"{type(self).__name__} has no attribute {sorted(unknown)}")
        self.__dict__.update({k: values.get(k) for k in self._slots})
        self.__dict__["_record"] = record

    def __setattr__(self, name, value):
        raise AttributeError(f"{type(self).__name__} cannot be changed: it states what was computed (attribute {name!r})")

    __delattr__ = lambda self, name: self.__setattr__(name, None)

    def _repr_html_(self):
        return f"<pre>{html.escape(repr(self))}</pre>"
