"""assess(): the evaluation of predicted risks (r/R/zzc-assess.R). The sources and their predictions are in _sources.py, the numbers in _evaluate.py, the validation
by refitting in _refit.py and the printed report in _assess_report.py."""
import math
import warnings

import numpy as np

from . import _assess_binary, _assess_report, _core, _ew, _evaluate, _refit, _render
from ._args import public
from ._errors import InvalidInputError, InvalidTypeError, warn
from ._evaluate import shown, text
from ._plot._figure import figure
from ._result import Result
from ._risk import MODELS, one_type, one_type_text, refuse_entry, reversed_text
from ._rng import resolve_seed
from ._settings import Record, call_text
from ._sources import all_causes, by_source, call_named, is_supermodel, risk_of, rows_of, score_of, sources, subjects
from ._validate import numeric_vector, scalar, whole
from .binjoint import BinRegJointFit
from .binreg import BinRegFit
from .finegray import FineGrayFit
from .methods import upper_quantile
from .metrics import _design, _level, calibration
from .performance import cindex, decision_curve, risk_thresholds
from .pseudo import PseudoGLMFit
from .results import Curves, FitSummary, Table
from .risk_input import SurvXRisk

MEASURES = ("brier", "ibs", "auc", "calibration", "slope", "decision", "roc", "cindex", "d", "threshold")
AUTOMATIC = ("brier", "ibs", "auc", "calibration", "decision", "roc", "cindex")
PER_TIME = {"brier": ("brier", "brier_se", "brier_lower", "brier_upper", "brier_null", "ipa"), "auc": ("auc", "auc_se", "auc_lower", "auc_upper"),
            "calibration": ("oe", "oe_lower", "oe_upper", "ici", "e50", "e90", "calib_error")}
DIFFERENCES = {"brier": ("brier_diff", "brier_diff_se", "brier_diff_p"), "auc": ("auc_diff", "auc_diff_se", "auc_diff_p")}
FIGURES = ("calibration", "brier", "auc", "roc", "risk", "decision")
BLOCKS = {"table": None, "calibration": "calibration was not computed", "decision": "the decision curve was not computed (it needs one time)",
          "concordance": 'the concordance index was not computed (measures = "cindex")',
          "integrated": 'the integrated Brier score was not computed (measures = "ibs", two or more times)', "roc": 'the ROC curve was not computed (measures = "roc", one time)',
          "slope": 'the calibration slope was not computed (measures = "slope")', "d": 'D and R2_D were not computed (measures = "d")',
          "threshold": 'the values at the cutoffs were not computed (measures = "threshold", cutoffs = )',
          "validation": 'no validation was made (validation = "cv" or "bootstrap")',
          "validation_threshold": 'no validated values at cutoffs (measures = "threshold", cutoffs = , with validation = )',
          "differences": 'there are no differences: give two or more sources and measures = "brier", "auc" or "ibs"'}


class RiskAssessment(Result):
    """The result of :func:`assess`. Attributes: ``table`` (one row for each source and time), ``calibration``, ``decision``, ``concordance``, ``integrated``,
    ``roc``, ``slope``, ``dstat``, ``threshold`` and ``validation`` (None where not computed), ``measures``, ``skipped`` (with the reasons), ``notes``, ``labels``,
    ``times``, ``cause``, ``n``, ``events``, ``level``, ``groups``, ``censoring``, ``landmark``, ``by``, ``outcome`` (a binary outcome: its name, case and control),
    ``risks``, ``settings`` and ``model_call``."""
    _r_class = "RiskAssessment"
    _slots = ("settings", "model_call", "table", "calibration", "decision", "concordance", "measures", "skipped", "notes", "labels", "times", "cause", "n", "events", "level",
              "groups", "censoring", "landmark", "integrated", "cindex_info", "roc", "slope", "threshold", "dstat", "risks", "validation", "pairs_data", "by", "outcome")
    outcome = None                                             # a binary outcome: dict(name, case, control)

    def _method_keys(self):
        if self.outcome is not None:
            has, v = set(self.measures), self.validation
            return ["gerds_kattan2021", *(["delong1988"] if "auc" in has else []), *(["austin2020"] if "calibration" in has else []), *(["agresti2013"] if {"calibration", "slope"} & has else []),
                    *(["steyerberg2004"] if "slope" in has else []), *(["vickers2006"] if "decision" in has else []), *(["efron1993"] if "threshold" in has else []),
                    *([] if v is None else ["hastie2009", *(["efron1983", "harrell1996"] if v["method"] == "bootstrap" else [])])]
        return ["graf1999", "gerds2006", "blanche2013", "gerds2014", "gerds_kattan2021", *(("vickers2006", "vickers2008") if "decision" in self.measures else ()),
                *(("blanche2019",) if "cindex" in self.measures else ())]

    def __repr__(self):
        return "\n".join(_assess_report.lines(self))

    def summary(self):
        """The report with the predicted and observed risk of every calibration group."""
        return FitSummary(model_call=self.model_call, coefficients=self._block(), tables={"table": self.table}, text=_assess_report.lines(self, True))

    def _report_page(self, width, height):
        from . import _report
        return _report.assessment(self, width, height)

    def _block(self, what=None):
        """One block of the results as a Table."""
        if what is None:                                       # the first block with numbers when the table has none
            have = [k for k in ("integrated", "concordance", "decision", "roc") if getattr(self, k) is not None]
            what = have[0] if len(self.table.names) <= (2 if self.outcome is None else 1) and have else "table"
        if not isinstance(what, str) or what not in BLOCKS:
            raise (InvalidInputError if isinstance(what, str) else InvalidTypeError)("what must be one of " + ", ".join(f'"{k}"' for k in BLOCKS))
        if what == "differences":
            p = self.pairs_data
            out = None if p is None else _assess_binary.pair_differences(self.labels, p["status"], list(self.risks.values()), self.measures, p["weights"], p["cluster"], self.level) \
                if self.outcome is not None else _evaluate.pair_differences(self.labels, p["time"], p["status"], self.times, self.cause, list(self.risks.values()), self.measures, p["W"],
                                                                    p["weights"], p["cluster"], p["cens"])
        elif what == "validation_threshold":
            out = self.validation and self.validation["threshold"]
        else:
            out = getattr(self, "dstat" if what == "d" else what)
        if out is None:
            raise InvalidInputError(BLOCKS[what] if self.outcome is None else BLOCKS[what].replace('"brier", "auc" or "ibs"', '"brier" or "auc"').replace(" (it needs one time)", ""))
        if what == "calibration":
            keys = ("group", "n", "predicted", "observed")
            each = [(k, t, cc) for k, v in out.items() for t, cc in zip(self.times, v)]
            size = [len(cc) for *_, cc in each]
            return Table({"source": np.repeat(np.array([k for k, *_ in each], dtype=object), size), **({} if self.outcome else {"time": np.repeat([t for _, t, _ in each], size)}),
                          **{c: np.concatenate([cc[c] for *_, cc in each]) for c in keys}})
        if what == "roc":
            each = [(k, r) for k, r in out.items() if r is not None]
            if not each:
                raise InvalidInputError("no source has a ROC curve: there is no case or no control at the time")
            size = [len(r) for _, r in each]
            return Table({"source": np.repeat(np.array([k for k, _ in each], dtype=object), size), **({} if self.outcome else {"time": np.repeat(out.attrs["time"], sum(size))}),
                          **{c: np.concatenate([r[c] for _, r in each]) for c in each[0][1].names}})
        return out.table if what == "decision" else out["table"] if what == "validation" else out

    def to_frame(self, what=None):
        """One block of the results as a pandas data frame.

        Parameters
        ----------
        what : {"table", "calibration", "decision", "concordance", "integrated", "roc", "slope", "d", "threshold", "validation", "validation_threshold", "differences"}
            None: the table with one row for each source and time, or, when only measures outside it were asked for, the first block that was computed.
            "differences" compares every pair of sources, with p-values adjusted by the method of Holm within a measure and time.
        """
        return self._block(what).to_frame()

    @figure(omit=("shade",))
    def plot(self, d, what=None, time=None, points=True, smooth=True, grid=False):
        """One of six figures of the assessment.

        Parameters
        ----------
        what : {"calibration", "brier", "auc", "roc", "risk", "decision"}
            Observed against predicted risk, the Brier score or the AUC over time, the ROC curve, the distribution of the predicted risks, or the decision curve.
            None: the first of them that the computed measures allow.
        time : float, optional
            One of the evaluated times, for "calibration" and "risk"; None: the last one.
        points, smooth : bool
            In the calibration figure, the risk groups and the smooth curve.
        interval : bool
            The confidence intervals at each time, and the band of the calibration curve (made with ``calibration_band``).
        reference : bool
            The diagonal, the null model, the chance level, or the two default strategies of the decision curve.
        grid : bool
            Light grid lines.
        title, subtitle, xlab, ylab, caption, xlim, ylim, xticks, yticks, xscale, yscale, legend, col, lty, lwd, marker, alpha, ax, figsize, style
            As for the figure of :func:`km`. The caption says how to read the figure.

        Returns
        -------
        FigureResult
            With ``fig``, ``ax``, ``lines``, ``bands``, ``legend``, ``texts``, ``plot_data()`` and ``save(file)``.
        """
        if what is None:
            what = next(k for k in ("calibration", "brier", "auc", "roc", "decision", "risk") if k == "risk" or k in self.measures)
        elif not isinstance(what, str) or what not in FIGURES:
            raise (InvalidInputError if isinstance(what, str) else InvalidTypeError)("what must be one of " + ", ".join(f'"{k}"' for k in FIGURES))
        if what != "risk" and what not in self.measures:
            name = {"decision": "the decision curve", "calibration": "calibration", "brier": "the Brier score", "auc": "the AUC", "roc": "the ROC curve"}[what]
            raise InvalidInputError(f'{name} was not computed: use measures = "{what}"' + (" with one time" if what in ("decision", "roc") else ""))
        j = len(self.times) - 1
        if time is not None and self.outcome is not None:
            raise InvalidInputError("a binary outcome has no time: leave time = out")
        if time is not None:
            at = [i for i, t in enumerate(self.times) if np.isscalar(time) and not isinstance(time, (bool, str)) and t == time]
            if not at:
                raise InvalidInputError(f"time must be one of: {shown(self.times)}")
            j = at[0]
        if what == "decision":
            return self.decision._draw(d, grid)
        d.series(self.labels)
        ax = d.panels()[0]
        if grid:
            ax.grid(color="#E6E6E6", linewidth=0.6)
            ax.set_axisbelow(True)
        return {"calibration": self._calibration, "roc": self._roc, "risk": self._risk}.get(what, self._over_time if self.outcome is None else self._by_source)(d, ax, *((j,) if what in ("calibration", "risk") else (what,) if what != "roc" else ()),
                                                                                                                      **({"points": points, "smooth": smooth} if what == "calibration" else {}))

    def _calibration(self, d, ax, j, points, smooth):
        if not (points or smooth):
            raise InvalidInputError("points = False and smooth = False leave nothing to draw in the calibration figure")
        parts, t, bands = [], text(self.times[j]), False
        mark = [d.marker[i] or ("o", "s", "^", "D", "v", "P")[i % 6] for i in range(len(self.labels))]
        for i, k in enumerate(self.labels):
            cc = self.calibration[k][j]
            curve, band = cc.attrs["smooth"], cc.attrs["band"]
            d.marker[i] = None
            if smooth and band is not None:
                bands = d.band(ax, i, band["predicted"], band["lower"], band["upper"]) is not None or bands
            if smooth and curve is not None:
                d.line(ax, i, curve["predicted"], curve["observed"])
                parts.append((k, "smooth", curve["predicted"], curve["observed"]))
            if points:
                d.marker[i] = mark[i]
                d.lty[i] = d.lty[i] if smooth else "none"                                              # the legend shows what is drawn
                d.lines.setdefault(d.names[i], []).append(d.points(ax, i, cc["predicted"], cc["observed"], marker=mark[i], size=4.5))
                parts.append((k, "group", cc["predicted"], cc["observed"]))
        d.reference_line(ax)
        groups = np.concatenate([np.r_[cc["predicted"], cc["observed"]] for cc in (self.calibration[k][j] for k in self.labels)])
        top = float(_core.reduce(_core.MAX, groups[np.isfinite(groups)])) or 1.0
        for axis in "xy":
            if d.scale[axis] != "log":
                getattr(ax, f"set_{axis}lim")(-0.03 * top, 1.04 * top)
        ax.set_box_aspect(1)
        drawn = " and ".join([*(["points (risk groups)"] if points else []), *(["lines (smooth curve)"] if smooth else [])])
        where = "on the dashed diagonal" if d.on("reference") else "with equal predicted and observed risk"
        last = "" if not smooth else (" The shaded band is the pointwise bootstrap interval of the smooth curve." if bands else
                                      " No confidence band is drawn (calibration_band = 200 adds one)." if d.on("interval") else "")
        plain = self.outcome is not None
        d.texts(title="Calibration" if plain else f"Calibration at time {t}", xlab="Predicted probability" if plain else "Predicted risk", ylab="Observed proportion" if plain else "Observed risk", caption=f"How to read: {drawn} {where} mean that the predicted risks match the observed ones; "
                f"above it the risk is under-predicted, below it over-predicted.{last}")
        size = [len(p[2]) for p in parts]
        return Table({"source": np.repeat(np.array([p[0] for p in parts], dtype=object), size), "part": np.repeat(np.array([p[1] for p in parts], dtype=object), size),
                      "predicted": np.concatenate([p[2] for p in parts]), "observed": np.concatenate([p[3] for p in parts])})

    def _over_time(self, d, ax, what):
        tb, nt, line = self.table, len(self.times), d.on("reference")
        for i in range(len(self.labels)):
            at = slice(i * nt, (i + 1) * nt)
            d.intervals(ax, i, tb["time"][at], tb[what][at], tb[f"{what}_lower"][at], tb[f"{what}_upper"][at])
        bars = " Vertical bars are the confidence intervals at each time." if d.on("interval") else ""
        if what == "brier":
            if line and nt > 1:
                d.entries["null model"], = ax.plot(self.times, tb["brier_null"][:nt], color="#595959", linewidth=1.0, linestyle=(0, (4, 3)), zorder=1.5)
            d.texts(title="Brier score over time", xlab="Time", ylab="Brier score", caption="How to read: lower is better" +
                    ("; the dashed line is the model without covariates, a source above it predicts worse than no model." if line else ".") + bars)
        else:
            d.reference_line(ax, y=0.5)
            d.texts(title="Time-dependent AUC over time", xlab="Time", ylab="Time-dependent AUC",
                    caption="How to read: higher is better; " + ("the dashed line at 0.5" if line else "0.5") + " is no better than chance." + bars)
        if nt == 1:                                            # one place on the axis, not a range of times
            t = float(self.times[0])
            ax.set_xlim(0.8 * t, 1.2 * t)
            ax.set_xticks([t], [text(t)])
            if what == "brier" and line:
                d.entries["null model"] = d.reference_line(ax, y=float(tb["brier_null"][0]))
        if self.landmark is not None:
            d.texts(xlab="Time since the landmark")
        keep = ["source", "time", what, f"{what}_lower", f"{what}_upper", *(["brier_null"] if what == "brier" else [])]
        return Table({k: tb[k] for k in keep})

    def _by_source(self, d, ax, what):
        """The Brier score or the AUC of a binary outcome: one line for each source, the value with its interval."""
        tb, M, line = self.table, len(self.labels), d.on("reference")
        for i in range(M):
            if d.on("interval"):
                d.bands.setdefault(d.names[i], []).append(ax.hlines(M - i, tb[f"{what}_lower"][i], tb[f"{what}_upper"][i], color=d.col[i], linewidth=d.lwd[i], zorder=2))
            d.lines[d.names[i]] = d.points(ax, i, [tb[what][i]], [M - i], marker=d.marker[i] or ("o", "s", "^", "D", "v", "P")[i % 6], size=6)
        d.listed = []
        ax.set_ylim(0.4, M + 0.6)
        ax.set_yticks(range(M, 0, -1), self.labels)
        bars = " Horizontal bars are the confidence intervals." if d.on("interval") else ""
        if what == "brier":
            d.reference_line(ax, x=float(tb["brier_null"][0]))
            d.texts(title="Brier score", xlab="Brier score", caption="How to read: lower is better" +
                    ("; the dashed line is the model without covariates, a source to the right of it predicts worse than no model." if line else ".") + bars)
        else:
            d.reference_line(ax, x=0.5)
            d.texts(title="Area under the ROC curve", xlab="AUC", caption="How to read: higher is better; " + ("the dashed line at 0.5" if line else "0.5") + " is no better than chance." + bars)
        return Table({k: tb[k] for k in ["source", what, f"{what}_lower", f"{what}_upper", *(["brier_null"] if what == "brier" else [])]})

    def _roc(self, d, ax):
        for i, k in enumerate(self.labels):
            r = self.roc[k]
            if r is not None:
                d.line(ax, i, _ew.ew(_ew.COMPLEMENT, r["specificity"]), r["sensitivity"])              # straight between the points: the area is the AUC also with ties
        d.reference_line(ax)
        for axis in "xy":
            getattr(ax, f"set_{axis}lim")(-0.02, 1.02)
        ax.set_box_aspect(1)
        d.texts(title="ROC curve" if self.outcome else f"ROC curve at time {text(self.roc.attrs['time'])}", xlab="1 - specificity", ylab="Sensitivity",
                caption="How to read: the closer a curve is to the top-left corner the better" + ("; the diagonal is chance" if d.on("reference") else "") +
                ("." if self.outcome else ". Cases are those with the event of interest by this time, controls everyone else (competing events included), with censoring weights."))
        return self._block("roc")

    def _risk(self, d, ax, j):
        rows, M = [], len(self.labels)
        for i, k in enumerate(self.labels):
            v = np.sort(self.risks[k][:, j])
            q = _core.quantile(v, [0.25, 0.5, 0.75])
            reach = _ew.ew(_ew.MUL, 1.5, _ew.ew(_ew.SUB, q[2], q[0]))                      # Tukey's rule for the whiskers
            inside = (v >= _ew.ew(_ew.SUB, q[0], reach)) & (v <= _ew.ew(_ew.ADD, q[2], reach))
            low, high = v[inside][0], v[inside][-1]
            b = ax.bxp([{"med": q[1], "q1": q[0], "q3": q[2], "whislo": low, "whishi": high, "fliers": v[~inside]}], positions=[M - i], widths=0.5, orientation="horizontal",
                       patch_artist=True, manage_ticks=False, boxprops={"facecolor": (*d._rgb(d.col[i]), 0.55), "edgecolor": d.col[i]}, medianprops={"color": "#1A1A1A", "linewidth": 1.4},
                       whiskerprops={"color": d.col[i]}, capprops={"color": d.col[i]}, flierprops={"marker": "o", "markersize": 2, "markerfacecolor": d.col[i], "markeredgecolor": "none", "alpha": 0.5})
            d.lines[d.names[i]] = b["medians"]
            rows.append((k, low, *q, high, np.count_nonzero(~inside)))
        d.listed = []
        ax.set_ylim(0.4, M + 0.6)
        ax.set_yticks(range(M, 0, -1), self.labels)
        d.texts(title="Distribution of the predicted probabilities" if self.outcome else "Distribution of the predicted risks",
                xlab="Predicted probability" if self.outcome else f"Predicted risk at time {text(self.times[j])}",
                caption="How to read: boxes show the middle half of the predicted risks of each source, the line in it the median. Narrow boxes close together mean the model hardly separates "
                "subjects; a wide spread with good calibration and a high AUC is what a useful model shows.")
        return Table(dict(zip(("source", "lower", "q1", "median", "q3", "upper", "outside"), (np.array(c, dtype=object if i == 0 else float) for i, c in enumerate(zip(*rows))))))


# ---------------------------------------------------------------------------------------------- the choices of the call
def _check_measures(v):
    if isinstance(v, str) and v == "auto":
        return None
    names = ", ".join(f'"{k}"' for k in MEASURES)
    v = [v] if isinstance(v, str) else v
    if not isinstance(v, (list, tuple, np.ndarray)) or not len(v) or not all(isinstance(k, str) for k in v):
        raise InvalidTypeError(f'measures: "auto" or any of {names}')
    for k in v:
        if k not in MEASURES:
            low, part = k.lower(), {"ipa": "brier", **dict.fromkeys(("oe", "ici", "e50", "e90", "calib_error"), "calibration")}
            hint = ('"auto" is used alone: to add a measure, list every one that is wanted' if k == "auto" else f'names are in lower case: "{low}"' if low in MEASURES else
                    f'it is reported with measures = "{part[low]}"' if low in part else None)
            raise InvalidInputError(f'"{k}" is not a measure here{"; " + hint if hint else ""}. measures: "auto" or any of {names}')
    return list(dict.fromkeys(str(k) for k in v))


def _checked_sizes(groups, calibration_band, folds, B):
    if groups < 2:
        raise InvalidInputError("groups must be a whole number >= 2")
    if isinstance(calibration_band, (bool, np.bool_)) or calibration_band != 0 and calibration_band < 20:
        raise InvalidInputError("calibration_band must be 0 (no band) or a whole number >= 20, the number of bootstrap replicates")
    return int(calibration_band), int(folds), int(B)


def _check_by(by, chosen):
    have = [k for k in ("brier", "ibs", "auc") if k in chosen]
    if by is None:
        return have[0] if have else None
    if not isinstance(by, str) or by not in _assess_report.BY:
        raise (InvalidInputError if isinstance(by, str) else InvalidTypeError)(
            'assess(): by must be one of "brier", "auc", "ibs" (calibration has no test of a difference between models, so it cannot name the reference)')
    if by not in have:
        raise InvalidInputError(f'assess(): by = "{by}" names the best model by a measure that is not computed{" (the integrated Brier score needs two or more times)" if by == "ibs" else ""}'
                                ": add it to measures =")
    return by


def _check_cutoffs(cutoffs, asked, B):
    if not asked:
        if cutoffs is not None:
            raise InvalidInputError('cutoffs = is used only with measures = "threshold"')
        return None
    if cutoffs is None:
        raise InvalidInputError('measures = "threshold" needs cutoffs =, the predicted-risk values at which to read sensitivity, specificity, PPV and NPV (for example cutoffs = [0.1, 0.2])')
    q = numeric_vector(np.atleast_1d(cutoffs) if np.isscalar(cutoffs) and not isinstance(cutoffs, (str, bool)) else cutoffs, "cutoffs")
    if not len(q) or not ((q >= 0) & (q <= 1)).all():
        raise InvalidInputError("cutoffs must be numbers between 0 and 1")
    if B < 20:
        raise InvalidInputError('measures = "threshold": B, the number of bootstrap replicates of the intervals, must be a whole number >= 20')
    return np.unique(q)


def _default_times(inputs, time, c, cause):
    """The common times of the risk_input() objects; the times of models that were fitted at given times; else the quartiles of the event times."""
    given = [set(x.times.tolist()) for x in inputs if isinstance(x, SurvXRisk)]
    if given and len(given) == len(inputs):
        common = sorted(set.intersection(*given))
        if not common:
            raise InvalidInputError("the risk_input objects have no time in common; give times =")
        return common
    fixed = [x.horizon if isinstance(x, BinRegFit) or is_supermodel(x) else x.times for x in inputs
             if isinstance(x, BinRegFit) or is_supermodel(x) and x.horizon is not None or isinstance(x, BinRegJointFit)
             or isinstance(x, PseudoGLMFit) and x.type in ("cuminc", "survival")]
    if fixed:
        return np.concatenate([np.atleast_1d(v) for v in fixed])
    return _ew.ew(_ew.SIGNIF, _core.quantile(time[c == cause], [0.25, 0.5, 0.75], 1), 2)


def _within(s, tm, c, d, entry, w, cl, fn):
    """The subjects event-free and under observation at the landmark, the time counted from it (van Houwelingen 2007, sec. 2): their rows, then every argument for them."""
    at_risk = tm > s if entry is None else (tm > s) & (entry <= s)
    keep = np.flatnonzero(at_risk)
    if len(keep) < 20:
        raise InvalidInputError(f"landmark = {text(s)}: only {len(keep)} of {len(tm)} subjects are still at risk at that time (at least 20 are needed)")
    if w is not None:
        w = w[keep]
        if not (w > 0).any():
            raise InvalidInputError(f"{fn}(): every weight is zero in the evaluated subjects")
    if cl is not None:
        left, cl = np.unique(cl[keep], return_inverse=True)
        cl = cl.reshape(-1).astype(np.int32)
        if len(left) < 2:
            raise InvalidInputError(f"{fn}(): fewer than two clusters remain in the evaluated subjects")
    return keep, np.ascontiguousarray(_ew.ew(_ew.SUB, tm[keep], s)), c[keep], rows_of(d, keep), w, cl


def _design_notes(weights, cluster):
    out = []
    if weights is not None:
        total, squares = _core.reduce(_core.SUM, weights), _core.reduce(_core.SUM, np.asarray(_ew.ew(_ew.MUL, weights, weights)))
        size = _ew.ew(_ew.ROUND_DIGITS, _ew.ew(_ew.DIV, _ew.ew(_ew.MUL, total, total), squares), 1)
        out.append("case weights: every measure is the one of the data set in which subject i is repeated weight i times (exact for whole-number weights): counts become sums of weights, "
                   "also in the Kaplan-Meier estimate of the censoring distribution and the Aalen-Johansen estimate; the standard errors treat the weights as part of each subject's data (an "
                   "extension of the cited estimators, validated against repeated rows). The grouped calibration table forms the risk groups of about equal total weight (a subject goes to "
                   "the group of the midpoint of its cumulative weight) and weights the quantities within them; the Cox calibration model uses Efron ties as survival::coxph(weights = ) does "
                   "(the Fine-Gray calibration model uses Breslow ties, with and without weights). Weights that are very unequal make the estimates unstable: the effective sample size is "
                   f"{text(size)} of {len(weights)} subjects")
    if cluster is not None:
        G = len(np.unique(cluster))
        out.append(f"clusters: {G} clusters; standard errors, intervals and p-values use influence functions summed within clusters (Liang and Zeger 1986; Lin and Wei 1989)" +
                   ("; with fewer than 20 clusters these standard errors are too small (anti-conservative) and the intervals too narrow" if G < 20 else ""))
    return out


def _table(labels, times, A, ref, chosen):
    """One row for each source and time (.assess_build_table): a dict of columns."""
    M, nt = len(labels), len(times)
    cols = [c for k in chosen if k in PER_TIME for c in PER_TIME[k]] + [c for k in chosen if k in DIFFERENCES and M > 1 for c in DIFFERENCES[k]]
    out = {"source": np.repeat(np.array(labels, dtype=object), nt), "time": np.tile(times, M), **{c: A[:, :, _evaluate.COL[c]].reshape(-1).copy() for c in cols}}
    if M > 1 and A is not None:
        out["reference"] = np.array([None if r < 0 else labels[r] for r in ref.tolist()] * M, dtype=object)
    return out


class _Notes(list):
    def tell(self, *texts):
        self.extend(t for t in texts if t)


SE_NOTES = {None: "standard errors: the censoring weights were supplied by the user, so their estimation cannot be included; they are taken as known (conservative)",
            "conservative": 'standard errors take the censoring weights as known (se = "conservative"): conservative, larger than those that re-estimate the weights'}


@public(cindex_method=("harrell", "uno"), cindex_tied_censoring=("control", "exclude"), validation=("none", "cv", "bootstrap"), beyond=("warn", "drop"), se=("estimated", "conservative"))
def assess(x, time=None, status=None, data=None, times=None, cause=None, measures="auto", groups=10, level=0.95, thresholds=None, predict=None, score=None, censoring=None,
           check_censoring=True, landmark=None, cindex_method="harrell", cindex_tied_censoring="control", tau=math.inf, fit=None, validation="none", folds=5, B=200, rng=None,
           cluster=None, beyond="warn", weights=None, calibration_band=0, se="estimated", by=None, cutoffs=None, outcome=None):
    """How well do predicted risks work.

    One call evaluates one or several sources of predicted absolute risks on the same subjects, with right censoring and competing risks, by chosen times: the
    Brier score with the index of prediction accuracy, the time-dependent AUC, calibration, net benefit for decisions and the concordance index. The sources are
    models fitted by this package or predictions from anywhere (:func:`risk_input`); with several, the differences from the best source are tested. With
    ``measures="auto"`` the function chooses the measures that suit the data and the input and says which it skipped and why.

    Use it when the report asks how well risk predictions work at the horizons that matter, for one event type or one cause with competing risks. With delayed
    entry give a landmark time.

    Use something else when a single number is needed (:func:`brier_score`, :func:`auc_t`, :func:`cindex`).

    Parameters
    ----------
    x : fitted model, risk_input object, or a list or dict of them
        The names of a dict name the sources; a source without a name is named by its class. A model can also be one of lifelines or scikit-survival, or of a class
        written by the user (see Notes). With ``outcome`` also a vector of predicted probabilities, or a table with one source in each column.
    time, status : array-like, column name or None
        Follow-up time and status (0 = censored, 1..K = cause; also a boolean or a categorical whose first level is censored). None: taken from the formula of the
        first model.
    data : data frame, dict of columns or None
        The evaluation sample. None: the data of the fit, an apparent and therefore optimistic evaluation. When the outcome is taken from a model, the subjects with
        a missing value in a variable of any of the models are left out for every source; a note gives their number.
    times : float, array-like or None
        The horizons. None: the common times of the ``risk_input`` objects, otherwise the quartiles of the event times of the cause.
    cause : int or None
        The cause of interest; None: that of the first source.
    measures : str or list of str
        "auto" or any of "brier", "ibs" (integrated Brier score, two or more times), "auc", "calibration", "slope", "decision", "roc" (one time), "cindex", "d" and
        "threshold". Only the measures asked for are computed and printed.
    groups : int
        Number of risk groups of the calibration table.
    level : float
        Confidence level.
    thresholds : float, array-like or None
        Risk thresholds of the decision curve in [0, 1); None: 0, 0.01, ..., 0.5.
    predict : callable, dict of callables or None
        The predicted risks of a source that is not known here: ``predict(object, newdata, times, cause)`` returns one row per subject and one column per time, the
        probability that the event has occurred by that time; it may name fewer arguments. A dict is named like the sources. None: see Notes.
    score : array-like, callable, dict or None
        The risk score of the concordance index when it cannot be found: one number per subject (larger = higher risk) or ``score(object, newdata)``. Found
        automatically for :func:`cox`, :func:`fg` and :func:`csc` (the linear predictor).
    censoring : str, array, callable or None
        How the inverse probability of censoring weights of the Brier score and the AUC are made. None or "km": the Kaplan-Meier estimate of the censoring
        distribution, valid when censoring does not depend on covariates. ``"~ age + strata(centre)"``: a Cox model for the censoring time on those columns of
        ``data`` (Gerds and Schumacher 2006); ``"~ strata(centre)"``: the Kaplan-Meier estimate within strata. ``cluster()``, ``frailty()``, ``tt()``, ``offset()``
        and ``.`` are refused there. An array with one row per subject and one column per time, or a function ``(data, times, time, status)`` that returns it: your
        own weights, taken as known.
    check_censoring : bool
        With the Kaplan-Meier weights and ``data``, test whether censoring depends on the columns of ``data`` (at most 30) and say so in a note when it does. Columns
        that are the outcome or the status under another coding, or that number the subjects, are not used.
    landmark : float or None
        One time s: evaluate the risk in the window after s of the subjects still event-free and under observation at s. ``times`` are counted from s.
    cindex_method : {"harrell", "uno"}
        Harrell's concordance index, or Uno's censoring-weighted version.
    cindex_tied_censoring : {"control", "exclude"}
        Whether a subject censored at the time of a case is compared with it (``tied_censoring`` of :func:`cindex`).
    tau : float
        Concordance index: only pairs whose first time is at most tau are used.
    fit : callable, dict of callables or None
        Validation: ``fit(data)`` fits the model to a training set and returns it. None: a model of this package is refitted from its stored call, which must
        give back the predictions of the model on ``data``. A selection of covariates made before the model was fitted is not repeated; to validate it, give
        ``fit`` with the selection inside. No effect with ``validation="none"``.
    validation : {"none", "cv", "bootstrap"}
        "cv": K-fold cross-validation with pooled out-of-fold risks. "bootstrap": the apparent value minus the mean bootstrap optimism, over the replicates in
        which the value is defined (missing when fewer than half are). Both refit the model.
    folds, B : int
        Number of folds (stratified by the status; whole clusters are kept together) and of bootstrap replicates. ``folds`` has no effect without
        ``validation="cv"``, ``B`` none without ``validation="bootstrap"`` or ``cutoffs``.
    rng : int or numpy.random.Generator
        Required where random numbers are used: ``validation``, ``cutoffs`` and ``calibration_band``. A whole number gives the results of R with
        ``rng = "core"`` and that seed.
    cluster : str, array-like or None
        Dependent subjects: a column of ``data`` or one value per subject. The influence functions are summed within clusters, and whole clusters are resampled.
    beyond : {"warn", "drop"}
        Times beyond the last observed time, where the measures cannot be interpreted: compute them with a warning, or leave them out with a note.
    weights : str, array-like or None
        Case weights: every measure is that of the data in which subject i is repeated ``weights[i]`` times.
    calibration_band : int
        Number of bootstrap replicates of a pointwise band for the smooth calibration curve; 0: no band, otherwise at least 20.
    se : {"estimated", "conservative"}
        "estimated" includes the estimation of the censoring weights in the standard errors (Blanche et al. 2013); "conservative" takes them as known.
    by : {"brier", "auc", "ibs"} or None
        The measure that names the reference of the differences between sources, at every time; None: the first of the Brier score, the integrated Brier score
        and the AUC that is computed.
    cutoffs : float, array-like or None
        Risk values in [0, 1] for "threshold" (required there, refused otherwise): sensitivity, specificity and predictive values of calling a subject positive
        when the predicted risk is at least the cutoff, with percentile bootstrap intervals.
    outcome : array-like, column name or None
        A binary outcome in place of ``time`` and ``status``: 0/1, boolean or a categorical with two levels (the second level is the case), without missing values.

    Returns
    -------
    RiskAssessment
        ``table`` (one row for each source and time) and the other blocks, ``skipped`` with the reasons and ``notes``; methods ``summary()``, ``to_frame(what)``
        and ``plot(what)`` (calibration, Brier score, AUC, ROC curve, distribution of the risks, decision curve). :func:`report` writes the whole
        result to one HTML file.

    Notes
    -----
    What "auto" chooses. The Brier score, the AUC and calibration always, the integrated Brier score with two or more times, the decision curve with a single one.
    The concordance index needs a score that does not depend on time, so it is chosen only when every source has one: a predicted risk at a time is another
    quantity, and the concordance index of it is not proper (Blanche et al. 2019). ``measures="cindex"`` then uses the risk at the first time, with a note.

    Reading the measures. Lower is better for the Brier score (compare it with the null model, which gives everyone the same risk) and for the calibration errors
    ICI, E50 and E90. Higher is better for the index of prediction accuracy (IPA; 0: no better than the null model), the AUC, the concordance index (0.5 is chance)
    and the net benefit. The observed/expected ratio should be close to 1: below 1 the risks are predicted too high. A calibration slope of 1 is the right scale.

    Sensitivity, specificity and predictive values. A case has the event of interest by the time t; with competing events a subject with another cause by t is a
    non-case. The predictive values depend on how frequent the event is, sensitivity and specificity do not. A predictive value is missing when nobody is on its
    side of the cutoff.

    D and R2_D (Royston and Sauerbrei; Collett 2015, sec. 3.12.1) are defined for one type of event, without weights and clusters, and do not depend on ``times``.

    Models that are not of this package. :func:`assess`, :func:`compare_models` and :func:`model_scan` read their risk in the same way, by the first of these that
    exists: the function in ``predict`` (:func:`assess` only) or the one registered for the class (:func:`assess_register`); ``predict_survival_function()`` of
    lifelines and scikit-survival; a method ``predict(newdata, times, cause)`` that returns the risk, one row per subject and one column per time: the way for a
    class written by the user. A class whose ``predict()`` has no argument ``times`` (a classifier, a survival SVM, xgboost) is refused. For a model that gives
    only a linear predictor or a score, put the score in a column ``lp`` of the training and of the evaluation data, fit ``cox("Event(time, status) ~ lp", data)``
    to the training data and assess that fit; for the ranking alone use :func:`cindex` or :func:`roc_curve`.

    Three mistakes are named by a warning and a note: an AUC whose whole interval is below 0.5 or predictions that fall with time (survival probabilities given as
    risks), a ``status`` that has only the values 1 and 2 (1 = censored, 2 = event in some programs), and a model fitted with one type of event that is evaluated
    on an outcome with competing events, whose risk is too high as a cumulative incidence (Austin et al. 2016).

    Evaluation from a later time. With delayed entry, measures from time 0 cannot be computed and the function stops; give ``landmark``. A model of the whole
    follow-up then gives (F(s+t) - F(s))/(1 - F(s)); with competing events every cause is needed: :func:`csc` or a joint :func:`directcif`. For :func:`fg` the
    other causes are fitted with the same formula and made coherent (:func:`cif_coherent`), an extension that a note names: what is scored is this set of models.
    The supermodels of :func:`landmark` give the risk in their own window and need ``time`` and ``status``. The use with delayed entry is an extension of van
    Houwelingen (2007), checked by simulation. Validation by refitting is not available with ``landmark``.

    A binary outcome. With ``outcome`` the sources predict the probability of the case and there is no time and no censoring: the Brier score with IPA, the AUC with
    its variance and paired tests (DeLong et al. 1988), calibration, the calibration slope with the calibration in the large, the decision curve and the ROC curve
    ("auto": all of these), and "threshold" with ``cutoffs``. Calibration uses logistic models of the outcome: a restricted cubic spline (3 knots) of the logit of the
    predicted probability for the smooth curve, ICI, E50 and E90 (Austin et al. 2020); the calibration slope is the coefficient of that logit (below 1 the predictions
    are too extreme), the calibration in the large the intercept when the slope is 1 (below 0 the probabilities are too high on average; Steyerberg et al. 2004). Do
    not use a constant time with ``time`` and ``status`` instead: the calibration curve is then that of a proportional hazards model, which does not fit a binary
    outcome well. A source is a vector of probabilities, a :func:`risk_input` object with one time, or a model with ``data``: a classifier with ``predict_proba()``
    fitted to a data frame (scikit-learn), a logistic, probit or binomial model of statsmodels, a class registered with :func:`assess_register`, and any other with
    ``predict=lambda object, newdata: ...``. The arguments of a time to an event (``time``, ``status``, ``times``, ``cause``, ``score``, ``censoring``,
    ``check_censoring``, ``landmark``, ``cindex_method``, ``cindex_tied_censoring``, ``tau``, ``beyond``, ``se``) and the measures "ibs", "cindex" (it is the AUC) and
    "d" are refused; ``validation`` needs ``fit``. The tables have no column ``time``; ``slope`` holds the calibration in the large.

    Evaluate on new data. Flexible models evaluated on the data they were fitted to look much better than they are.

    References
    ----------
    Graf E, Schmoor C, Sauerbrei W, Schumacher M (1999) Assessment and comparison of prognostic classification schemes for survival data. Statistics in
    Medicine 18:2529-2545.

    Austin PC, Lee DS, Fine JP (2016) Introduction to the analysis of survival data in the presence of competing risks. Circulation 133:601-609.

    Blanche P, Kattan MW, Gerds TA (2019) The c-index is not proper for the evaluation of t-year predicted risks. Biostatistics 20:347-357.

    Austin PC, Harrell FE, van Klaveren D (2020) Graphical calibration curves and the integrated calibration index (ICI) for survival models. Statistics in
    Medicine 39:2714-2742.

    Steyerberg EW, Borsboom GJJM, van Houwelingen HC, Eijkemans MJC, Habbema JDF (2004) Validation and updating of predictive logistic regression models: a study
    on sample size and shrinkage. Statistics in Medicine 23:2567-2586.

    All references: ``sx_references("assess")``.

    See Also
    --------
    risk_input, brier_score, auc_t, calibration, decision_curve, cindex

    Examples
    --------
    >>> import numpy as np, survx
    >>> g = np.random.default_rng(2)
    >>> x = g.normal(size=400)
    >>> t1, t2, c = g.exponential(1 / (0.3 * np.exp(0.8 * x))), g.exponential(5, 400), g.uniform(0, 5, 400)
    >>> time = np.minimum(np.minimum(t1, t2), c)
    >>> data = {"time": time, "status": np.where(time == c, 0, np.where(t1 < t2, 1, 2)), "x": x}
    >>> fit = survx.fg("Event(time, status) ~ x", data)
    >>> a = survx.assess(fit, data=data, times=[1, 2])
    >>> a.measures
    ['brier', 'ibs', 'auc', 'calibration', 'cindex']
    >>> risk = fit.predict(data, times=2)[:, 0]                          # risks from elsewhere
    >>> b = survx.assess(survx.risk_input(risk, times=2, label="external"), time=data["time"], status=data["status"], measures="brier")
    >>> bool(np.isclose(b.table["brier"][0], a.table["brier"][1]))
    True
    >>> y = (g.uniform(size=400) < 1 / (1 + np.exp(0.5 - x))).astype(int)                   # a binary outcome, without time
    >>> survx.assess(1 / (1 + np.exp(0.4 - 0.8 * x)), outcome=y).measures
    ['brier', 'auc', 'calibration', 'slope', 'decision', 'roc']
    """
    typed = dict(locals())
    if outcome is not None:
        _assess_binary.no_time([k for k, v in (("time", time), ("status", status), ("times", times), ("cause", cause), ("score", score), ("censoring", censoring), ("landmark", landmark))
                                if v is not None] + [k for k, v, usual in (("check_censoring", check_censoring, True), ("cindex_method", cindex_method, "harrell"),
                                                                           ("cindex_tied_censoring", cindex_tied_censoring, "control"), ("tau", scalar(tau, "tau"), math.inf),
                                                                           ("beyond", beyond, "warn"), ("se", se, "estimated")) if v != usual])
        asked, g = _check_measures(measures), whole(groups, "groups")
        bands, folds, B = _checked_sizes(g, calibration_band, folds, B)
        q = _check_cutoffs(cutoffs, asked is not None and "threshold" in asked, B)
        return RiskAssessment(model_call=call_text(assess, typed), **_assess_binary.evaluate(x, outcome, data, asked, g, _level(level), risk_thresholds(thresholds, "assess"), predict, fit, validation, folds, B, rng, cluster, weights,
                                                        bands, by, cutoffs, q, {"by": _check_by, "table": _table, "notes": _design_notes}))
    s = None if landmark is None else scalar(landmark, "landmark")
    if s is not None and not (math.isfinite(s) and s >= 0):
        raise InvalidInputError("landmark must be one finite, non-negative time")
    named = sources(x, s)
    labels, inputs = list(named), list(named.values())
    M = len(inputs)
    own = by_source(predict, labels, "predict", callable)
    scores = by_source(score, labels, "score", lambda v: callable(v) or v is not None and np.ndim(v) == 1 and not isinstance(v, (str, dict)) and np.asarray(v).dtype.kind in "iuf")
    fits = by_source(fit, labels, "fit", callable) if fit is not None else None
    validated = validation != "none"
    if validated and fits is None and not any(getattr(m, "_call", None) for m in inputs):
        raise InvalidInputError(f'validation = "{validation}" needs fit = function(data), which fits the model to a training set and returns a model (or a dict of such functions with the '
                                "names of the sources)")
    if not validated and fits is not None:
        raise InvalidInputError('fit = is used only with validation = "cv" or "bootstrap"')
    if validated and s is not None:
        raise InvalidInputError("validation by refitting is not available with landmark =: the models of the whole follow-up are refused there and a landmark supermodel is fitted on "
                                "stacked data; validate it with fit = on the whole data instead")
    limit = scalar(tau, "tau")
    if not limit > 0:
        raise InvalidInputError("tau must be one positive time (inf: the whole follow-up)")
    asked, lv, asked_groups = _check_measures(measures), _level(level), whole(groups, "groups")
    bands, folds, B = _checked_sizes(asked_groups, calibration_band, folds, B)
    q = _check_cutoffs(cutoffs, asked is not None and "threshold" in asked, B)
    grid = risk_thresholds(thresholds, "assess")

    # the cause and the outcome
    stated = sorted({m.cause for m in inputs if isinstance(m, SurvXRisk)})
    if len(stated) > 1:
        raise InvalidInputError(f"the risk_input objects refer to different causes ({', '.join(map(str, stated))})")
    cause = whole(cause, "cause", 1) if cause is not None else stated[0] if stated else 1
    if stated and stated[0] != cause:
        raise InvalidInputError(f"cause = {cause} but the risk_input objects are for cause {stated[0]}")
    if s is not None and ((time is None) != (status is None) or time is None and any(is_supermodel(m) or isinstance(m, SurvXRisk) for m in inputs)):
        raise InvalidInputError("with landmark = give time and status (the outcome of the whole follow-up, counted from the origin of the data): the evaluation keeps the subjects still at "
                                "risk at the landmark and counts the time from it")
    tm, c, d, left_out, entry = subjects(named, time, status, data, drop=True)
    if s is None:
        refuse_entry("assess", entry)
    K, n_all = int(c.max()), len(tm)
    others = {}                                                # an fg() model is of one cause: for the risk after the landmark the other causes are fitted too
    if s is not None and K > 1:
        for k, m in named.items():
            if isinstance(m, FineGrayFit) and not is_supermodel(m) and own[k] is None:
                others[k] = all_causes(m, K, (m._data, data), k)
    w, cl = _design(weights, cluster, n_all, "assess", d)
    keep, notes = None, _Notes()
    if s is not None:
        keep, tm, c, d, w, cl = _within(s, tm, c, d, entry, w, cl, "assess")
    n = len(tm)
    if not (c == cause).any():
        raise InvalidInputError(f"no subject has the cause {cause} in the data")
    for k, v in scores.items():                                # a score is checked also when no measure asked for reads it
        if v is not None and not callable(v) and (len(v) != n or not np.isfinite(np.asarray(v, dtype=np.float64)).all()):
            raise InvalidInputError("score" + (f" for '{k}'" if len(scores) > 1 else "") + f" must have one value for each of the {n} subjects, all finite")
    competing = bool(((c > 0) & (c != cause)).any())

    # the times
    ts = _default_times(inputs, tm, c, cause) if times is None else numeric_vector(np.atleast_1d(times) if np.isscalar(times) else times, "times")
    ts = np.unique(np.asarray(ts, dtype=np.float64))
    if not len(ts) or not np.isfinite(ts).all() or (ts <= 0).any():
        raise InvalidInputError("times must be positive numbers")
    last = _core.reduce(_core.MAX, tm)
    late, since = ts > last, "" if s is None else ", counted from the landmark"
    if left_out:
        notes.append(f"{left_out} subject{'s' if left_out > 1 else ''} with a missing value in a variable of the models left out")
    if late.any() and beyond == "drop":
        if late.all():
            raise InvalidInputError(f"every time is beyond the last observed time ({text(last)}): there is nothing to evaluate; give times up to {text(last)} or use beyond = \"warn\" to "
                                    "compute them with a warning")
        many = np.count_nonzero(late) > 1
        notes.append(f'beyond = "drop": the time{"s" if many else ""} {shown(ts[late])} lie{"" if many else "s"} beyond the last observed time ({text(last)}{since}) and were left out, '
                     "because no subject is under observation there")
        ts = ts[~late]
        late = np.zeros(len(ts), dtype=bool)
    elif late.any():                                           # computed as asked and flagged: no censoring weight can be estimated there (Gerds and Schumacher 2006)
        told = (f"UNRELIABLE VALUES at time {shown(ts[late])}: it is beyond the last observed time ({text(last)}{since}). No subject is under observation there, so the data carry no "
                f"information on that period and the censoring weights cannot be estimated; the numbers shown for {'these times' if np.count_nonzero(late) > 1 else 'this time'} (Brier score, "
                f"IPA, AUC, calibration) depend on how the weights are extended and should not be interpreted. The values at the times up to {text(last)} are not affected (beyond = \"drop\" "
                "leaves such times out)")
        notes.append(told)
        warn(f"assess(): {told}")
    nt = len(ts)
    if s is not None:
        notes.append(f"landmark {text(s)}: {n} of {n_all} subjects are event-free and under observation at that time; times are counted from the landmark and risks are those of the window "
                     "after it")

    # the predicted risks
    risks = {k: np.ascontiguousarray(risk_of(m, d, ts, cause, n, k, own[k], s, keep, n_all, K, others.get(k))) for k, m in named.items()}
    each = list(risks.values())
    if others:
        notes.append(f"{', '.join(others)}: the risk after the landmark needs every cause; the other causes were fitted by fg() with the same formula on the data of the model and the "
                     "incidences made coherent (cif_coherent(); an extension)")
    for k, r in risks.items():
        for j in range(nt):
            if (r[:, j] == r[0, j]).all():
                notes.append(f"{k} at time {text(ts[j])}: every subject has the same predicted risk, so the model does not discriminate (AUC 0.5 by convention, with no spread to estimate; the "
                             "calibration groups cannot be formed, so ICI, E50 and E90 are missing)")
    used = np.ones(n, bool) if w is None else np.asarray(w) > 0                      # a subject with weight 0 is not in the data set that the weights describe
    events = np.array([np.count_nonzero(used & (c == cause) & (tm <= t)) for t in ts], dtype=float)
    if (events < 5).any():
        notes.append(f"fewer than 5 subjects have the cause by time {shown(ts[events < 5])}: the estimates at those times are unstable")
    if competing:
        for k, m in named.items():
            if own[k] is None and not isinstance(m, SurvXRisk) and one_type(m):
                notes.append(one_type_text(k))
                warn(f"assess(): {one_type_text(k)}")
        notes.append("competing events present: risks are cumulative incidences of the cause; the measures are those for competing risks (Blanche et al. 2013; Gerds et al. 2014)")
    g = asked_groups
    if np.count_nonzero(used) // 20 < g:
        g = max(np.count_nonzero(used) // 20, 2)
        notes.append(f"groups reduced from {asked_groups} to {np.count_nonzero(used) // 20} (at least 20 subjects per calibration group)")

    # the choice of the measures
    chosen, skipped, found, auto = [], [], {}, asked is None

    def score_for(k):
        if k not in found:
            found[k] = score_of(named[k], scores[k], d, cause, n)
        return found[k]
    for m in AUTOMATIC if auto else asked:
        why = None
        if m == "roc" and nt > 1:
            why = "a ROC curve is drawn at one time; call assess() with one time"
            told = f"ROC curve at the last time, {text(ts[-1])} (a ROC curve has one time)"
        elif m == "decision" and nt > 1:
            why = "a decision curve needs one horizon; call assess() with one time, or decision_curve()"
            told = f"decision curve at the last time, {text(ts[-1])} (a decision curve has one horizon)"
        elif m == "ibs" and nt < 2:
            why = "the integrated Brier score averages the Brier score over several times: give two or more times"
            if not auto:
                raise InvalidInputError('measures = "ibs" needs two or more times (the integrated Brier score averages the Brier score over the times)')
        elif m == "cindex" and auto:
            none = [k for k in labels if score_for(k)[0] is None]
            if none:
                why = ("the concordance index ranks by a score that does not depend on the time (a linear predictor) over the whole follow-up; none was found for "
                       f"{', '.join(none)} and a risk at one time is not proper for it (Blanche et al. 2019). Give the score with score = (a vector or a function(object, newdata) per "
                       'source), or ask for measures = "cindex" to use the risk at the first time')
        if why is not None and auto:
            skipped.append((m, why))
            continue
        if why is not None:
            notes.append(told)
        chosen.append(m)
    refitted = [k for k in chosen if k in ("brier", "auc", "calibration", *_refit.EXTRA)]
    if validated and not refitted:
        raise InvalidInputError(f'validation = "{validation}" refits for the Brier score (with IPA), the AUC, calibration (O/E, ICI), the calibration slope, D, the concordance index and the '
                                f"values at cutoffs; measures = {', '.join(f'{chr(34)}{k}{chr(34)}' for k in chosen)} asks none of them: add one, or leave validation out")
    if "d" in chosen:                                          # no published definition exists for competing risks, nor with weights or clusters
        if competing or cause != 1:
            raise InvalidInputError('measures = "d": D and R2_D are defined for one type of event (Royston and Sauerbrei 2004; Collett 2015, sec. 3.12.1) and no published definition exists '
                                    'for competing risks; use measures = "auc", "brier" or "cindex" with competing events')
        if w is not None or cl is not None:
            raise InvalidInputError('measures = "d": D and R2_D are not defined with weights = or cluster = (no published form); drop them for this measure')
    if validated and d is None:
        raise InvalidInputError("validation by refitting needs data (data = ): the training sets are rows of it")
    by = _check_by(by, chosen)

    # censoring weights and the measures at each time
    made = _evaluate.censoring_weights(censoring, tm, c, d, ts, check_censoring, w, call_named)
    W, cens = made["W"], made["cens"] if se == "estimated" else None
    notes.tell(*made["notes"], *_design_notes(w, cl))
    if {"brier", "auc", "ibs"} & set(chosen):
        notes.append(SE_NOTES[None if se == "estimated" else se] if cens is None else
                     "standard errors of the Brier score, AUC and integrated Brier score include the estimation of the censoring distribution ("
                     f"{('marginal Kaplan-Meier', 'Kaplan-Meier within strata', 'Cox model')[cens['type'] - 1]}; Blanche et al. 2013, influence function of the censoring model"
                     f"{'' if w is None and cl is None else '; with case weights or clusters an extension of that result, project rule 10(c)'}); se = \"conservative\" takes the weights as "
                     "known and gives larger values")
    A = ref = ibs = None
    if {"brier", "auc", "calibration"} & set(chosen):          # with several sources the Brier score is also made for the AUC, as it names the reference
        mask = ("brier" in chosen or "ibs" in chosen or M > 1 and "auc" in chosen) + 2 * ("auc" in chosen) + 4 * ("calibration" in chosen)
        A, ref = _evaluate.measures(tm, c, each, ts, cause, g, lv, W, mask, w, cl, cens)
    if "ibs" in chosen:
        if late.any():
            notes.append("the integrated Brier score averages over all the times given, including those beyond the last observed time: it is contaminated by their unreliable values; use times "
                         "up to the last observed time for it")
        a, r = _evaluate.integrated(tm, c, each, ts, cause, lv, W, w, cl, cens)
        ibs = Table({"source": np.array(labels, dtype=object), **dict(zip(_evaluate.IBS_COLS, a.T.copy()))},
                    attrs={"reference": labels[r] if M > 1 and r >= 0 else None, "range": np.array([ts[0], ts[-1]])})
        notes.append(f"integrated Brier score: the trapezoid average of the Brier score over the {nt} times given ({text(ts[0])} to {text(ts[-1])}); its standard error is the average of the "
                     "influence functions of the Brier scores (an extension of Graf et al. 1999, as for the Brier score at one time; see the note on the standard errors for the treatment of "
                     "the censoring weights); use a fine grid of times for an accurate integral")
    table = _table(labels, ts, A, ref, chosen)
    if "auc" in chosen:
        for i, k in enumerate(labels):
            at = slice(i * nt, (i + 1) * nt)
            told = reversed_text(k, ts, table["auc"][at], table["auc_upper"][at])
            if told:
                notes.append(told)
                warn(f"assess(): {told}")
    if M > 1 and A is not None and by not in (None, "brier"):
        _evaluate.rebase(table, _evaluate.best(by, table["auc"] if by == "auc" else ibs["ibs"], M, nt), tm, c, ts, cause, each, W, w, cl, cens)

    # one seed for every random step of the call
    random = validated or q is not None or bands > 0 and "calibration" in chosen
    seed = resolve_seed(rng) if random else None
    cal = dec = roc = slope = conc = threshold = dstat = val = None
    if "calibration" in chosen:
        if bands:
            notes.append(f"calibration band: pointwise {_render.pct(lv)} percentile bootstrap interval of the smooth calibration curve ({bands} replicates, resampling "
                         f"{'subjects' if cl is None else 'whole clusters'}; Efron and Tibshirani 1993 applied to the curve of Austin et al. 2020). No published study validates its coverage "
                         "for censored or competing-risks data; read it as an indication of the uncertainty of the curve")
        with warnings.catch_warnings():                        # a time beyond the follow-up was told above
            warnings.filterwarnings("ignore", message=r"calibration\(\): t = ")
            cal = {k: [calibration(tm, c, r[:, j], ts[j], cause, g, lv, weights=w, cluster=cl, band=bands, rng=seed if bands else None) for j in range(nt)] for k, r in risks.items()}
    if "decision" in chosen:
        with warnings.catch_warnings():
            if late[-1]:
                warnings.filterwarnings("ignore", message=r"decision_curve\(\): t = ")
            dec = decision_curve({k: r[:, -1] for k, r in risks.items()}, tm, c, t=ts[-1], cause=cause, thresholds=grid, weights=w)
    if "roc" in chosen:
        curves = {k: _evaluate.roc(tm, c, r[:, -1], ts[-1], cause, None if W is None else np.ascontiguousarray(W[:, -1]), w) for k, r in risks.items()}
        roc = Curves({k: None if v is None else Table(dict(zip(("threshold", "sensitivity", "specificity"), v))) for k, v in curves.items()}, {"time": float(ts[-1])})
    zq = upper_quantile(lv)
    if "slope" in chosen:
        v = np.array([[_evaluate.slope(tm, c, np.ascontiguousarray(r[:, j]), cause, zq, w, cl) for j in range(nt)] for r in each]).reshape(-1, 4)
        slope = Table({"source": table["source"], "time": table["time"], **dict(zip(("slope", "se", "lower", "upper"), v.T.copy()))})
        notes.append("calibration slope: competing events are present, and no accepted published definition of a calibration slope exists for a cumulative incidence; it is the coefficient of "
                     "the complementary log-log of the predicted risk in a Fine-Gray model for the cause (the model on which the smooth calibration curve of Austin et al. 2020 is built), "
                     "offered without established literature: read it as a descriptive summary of how stretched the risks are, 1 = right scale" if competing else
                     "calibration slope: the coefficient of the complementary log-log of the predicted risk in a Cox model for the event (the model of the smooth calibration curve, Austin et "
                     "al. 2020); 1 = right scale; it is an application of that model, not a published measure with its own inference, and its interval is the Wald interval of the model")
        if np.isnan(v[:, 0]).any():
            notes.append("calibration slope: missing where the predicted risks are constant or the model could not be fitted")
        table.update(slope=slope["slope"], slope_se=slope["se"], slope_lower=slope["lower"], slope_upper=slope["upper"])
    if validated:
        if fits is None:
            fits = {k: _refit.refitting(m, k, risks[k], d, ts, cause, own[k]) if getattr(m, "_call", None) else None for k, m in named.items()}
        val = _refit.validate(fits, named, risks, own, scores, d, tm, c, ts, cause, validation, folds, B, seed, g, lv, w, cl, refitted,
                              {"cutoffs": q, "zq": zq, "level": lv, "method": cindex_method, "tau": limit, "tied": cindex_tied_censoring})
        notes += val.pop("notes")

    def ranked(k, how_much, instead):
        """The score of a source with a note on where it came from; the risk at the first time when there is none."""
        v, how = score_for(k)
        if v is None:
            notes.append(f"{k}: {instead}")
            return np.ascontiguousarray(risks[k][:, 0])
        notes.append(f"{k}: {how_much} of {how}")
        return v
    at_first = text(ts[0])
    if "cindex" in chosen:
        rows = []
        for k in labels:
            v = cindex(ranked(k, "concordance index", f"no time-free score found, the concordance index uses the risk at time {at_first} as the score (not proper for risks at a time, "
                                                      "Blanche et al. 2019); give score = to use a linear predictor"),
                       tm, c, cause=cause, method=cindex_method, tau=limit, level=lv, weights=w, cluster=cl, tied_censoring=cindex_tied_censoring)
            rows.append((v.concordance, v.se, v.lower, v.upper, v.counts["pairs"]))
        conc = Table({"source": np.array(labels, dtype=object), **dict(zip(("concordance", "se", "lower", "upper", "pairs"), np.array(rows, dtype=float).T.copy()))})
    if q is not None:
        threshold, told = _evaluate.thresholds(each, labels, ts, tm, c, cause, q, W, w, cl, lv, B, seed)
        notes.append(told)
    if "d" in chosen:
        rows = [_evaluate.dstat(tm, c, ranked(k, "D", f"no linear predictor found, D uses the risk at time {at_first} as the prognostic index; give score = to use a linear predictor"), lv)
                for k in labels]
        dstat = Table({"source": np.array(labels, dtype=object), **dict(zip(("D", "se", "lower", "upper", "r2", "r2_lower", "r2_upper"), np.array(rows).T.copy()))})
        notes.append("D and R2_D: Royston and Sauerbrei (2004) as described by Collett (2015, sec. 3.12.1): D is sqrt(8/pi) times the coefficient of the normal scores of the prognostic "
                     "index in a Cox model; the interval is the Wald interval of that coefficient, and that of R2_D follows from it; no published test compares two values of D")
    used = None if seed is None else "generator" if isinstance(rng, np.random.Generator) else "user"
    record = Record("assess", {"times": ts, "cause": cause, "measures": chosen, "groups": g, "level": lv, "censoring": censoring, "check_censoring": check_censoring, "landmark": s,
                               "cindex_method": cindex_method, "cindex_tied_censoring": cindex_tied_censoring, "tau": limit, "validation": validation, "folds": folds, "B": B, "rng": None,
                               "cluster": cluster, "beyond": beyond, "weights": weights, "calibration_band": bands, "se": se, "by": by, "cutoffs": q}, removed=left_out, seed=seed, seed_from=used)
    return RiskAssessment(
        settings=record, _record=record, model_call=call_text(assess, typed), table=Table(table), calibration=cal, decision=dec,
        concordance=conc, measures=chosen, skipped=Table({"measure": np.array([m for m, _ in skipped], dtype=object), "reason": np.array([r for _, r in skipped], dtype=object)}),
        notes=list(dict.fromkeys(notes)), labels=labels, times=ts, cause=cause, n=n, events=events, level=lv, groups=g, censoring=made["info"], landmark=s, integrated=ibs, by=by,
        pairs_data={"time": tm, "status": c, "W": W, "weights": w, "cluster": cl, "cens": cens} if M > 1 else None,
        cindex_info={"method": cindex_method, "tau": limit, "tied_censoring": cindex_tied_censoring} if "cindex" in chosen else None, roc=roc, slope=slope, threshold=threshold, dstat=dstat,
        risks=risks, validation=val)
