"""The figures of a causal forest (r/R/zzh-forest-rcausal.R, .rf_causal_figure), described for draw() of _forests.py."""
import warnings

import numpy as np

from .. import _core
from .._errors import InvalidInputError
from ._curves import percent_text
from ._figure import PALETTE
from ._forests import ACCENT, Figure, Layer, _score_groups, importance_figure

ORANGE = PALETTE[1]


def _rows(x, level):
    """The effects of the rows with their limits, and a sentence when some have none."""
    with warnings.catch_warnings(record=True) as told:
        warnings.simplefilter("always")
        p = x.predict(se_fit=True, level=level)
    return p, " Some points have no interval: too few trees for a standard error there." if any("standard errors are not available" in str(w.message) for w in told) else ""


def causal_figure(x, what, variable, groups, level):
    from ..causal_forest import average_effect
    from ..forest_tools import importance
    f, word, ylab = x.forest, x._word(), "estimated effect"
    if variable is not None and (not isinstance(variable, str) or variable not in f.covariates):
        raise InvalidInputError(f"variable must be one of: {', '.join(f.covariates)}")
    mean = float(average_effect(x, level=level)["estimate"][0])
    if what == "importance":
        return importance_figure(importance(x))
    if what == "overlap":
        names, parts = [f"{x.treatment} = {k}" for k in x.levels], []
        for w in (0, 1):
            e = np.sort(x.e[x.W == w])
            parts.append((e, np.arange(1.0, len(e) + 1), np.array([names[w]] * len(e), dtype=object)))
        a, b, panel = (np.concatenate(v) for v in zip(*parts))
        return Figure([Layer("point", colour=ACCENT, size=0.7, x=a, y=b, panel=panel)], "Overlap of the treatment groups",
                      "estimated probability of treatment of every row, by the treatment received", "probability of treatment", "rows (ordered)",
                      "Both groups should cover the same range. Probabilities near 0 or 1 mean that some rows have no comparable rows in the other group, and their effects rest on extrapolation.",
                      panels=names, common=True)
    if what == "groups":
        rows = np.flatnonzero(~np.isnan(x.tau))
        g = _score_groups(x.tau[rows], groups)
        k = np.unique(g)
        a = [average_effect(x, subset=rows[g == i], level=level) for i in k]
        y, low, high = (np.array([float(v[c][0]) for v in a]) for c in ("estimate", "lower", "upper"))
        own = np.array([_core.reduce(_core.MEAN, x.tau[rows[g == i]]) for i in k])
        names = ("doubly robust average effect", "mean of the forest estimates")
        at, group = k.astype(float), [np.array([v] * len(k), dtype=object) for v in names]
        return Figure([Layer("hline", "average", line="--", y=np.array([mean])), Layer("vbar", "interval", size=1.3, x=at, lower=low, upper=high, group=group[0]),
                       Layer("point", size=1.6, x=at, y=y, group=group[0]), Layer("point", "forest", size=1.4, x=at, y=own, group=group[1])],
                      "Do the estimated differences hold up?", f"{word}; rows grouped by their estimated effect", "group of estimated effect (1 = smallest)", ylab,
                      "If the forest finds real differences, the doubly robust averages rise from the first to the last group and their intervals separate. Flat averages: no evidence of different effects. "
                      "The groups come from the same data, so the check is descriptive, not a test.", groups=names, xat=(at, [str(i) for i in k]))
    p, note = _rows(x, level)
    y, low, high = (np.asarray(p[k]) for k in ("fit", "lower", "upper"))
    if what == "effects":
        o = np.argsort(y, kind="stable")
        o = o[~np.isnan(y[o])]
        at = np.arange(1.0, len(o) + 1)
        return Figure([Layer("ribbon", "band", colour=ACCENT, x=at, lower=low[o], upper=high[o]), Layer("hline", "reference", line=":", y=np.array([0.0])),
                       Layer("hline", "average", line="--", colour=ORANGE, y=np.array([mean])), Layer("line", colour=ACCENT, x=at, y=y[o])],
                      "Estimated effect of every row", word, "row (ordered by estimated effect)", ylab,
                      f"Out-of-bag estimates with pointwise {percent_text(level)} intervals; dashed: average effect. A sorted curve always slopes: judge heterogeneity by plot(\"groups\").{note}")
    if variable is None:
        i = importance(x)
        variable = str(i["variable"][np.argsort(-i["importance"], kind="stable")[0]])
    known, j = f.xlevels.get(variable), f.covariates.index(variable)
    at = f.X[:, j] + 1 if known else f.X[:, j]
    ok = np.isfinite(low) & np.isfinite(high)
    return Figure([Layer("vbar", "interval", colour=ACCENT, alpha=0.15, x=at[ok], lower=low[ok], upper=high[ok]), Layer("hline", "average", line="--", colour=ORANGE, y=np.array([mean])),
                   Layer("point", colour=ACCENT, size=0.75, alpha=0.7, x=at, y=y)],
                  f"Estimated effect against {variable}", word, variable, ylab,
                  f"Every point is one row (out of bag) with its {percent_text(level)} interval; dashed: average effect. Other covariates also differ between the points.{note}",
                  xat=(np.arange(1, len(known["levels"]) + 1), known["levels"]) if known else None)
