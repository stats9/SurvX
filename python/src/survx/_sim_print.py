"""The printed description of simulated data and the tables of its summary: target, truth against the sample, population (r/R/simulate.R, .sim_lines and the methods)."""
import math

import numpy as np

from . import _core, _ew
from . import _format as fmt
from ._sim_more import marker_line, marker_table, trial_lines
from ._sim_spec import cell, ew, f7, listed, matched, show_times, sig, signif
from ._sim_time import separable_lines, separable_table, subjects_of
from .results import Columns, Table


def percent(k, n):
    """Counts as percentages of n, with the same number of decimals."""
    return [f"{a} ({b}%)" for a, b in zip(k, trimmed(ew(_ew.MUL, ew(_ew.DIV, np.asarray(k, dtype=np.float64), n), 100), 3))]


def counts(d, K):
    return np.array([np.count_nonzero(d["status"] == k) for k in range(K + 1)])


def censoring_text(m):
    if m.kind in ("exponential", "informative"):
        return f"{m.kind}, rate {sig(m.rate)}"
    if m.kind == "weibull":
        return f"Weibull, shape {sig(m.shape)}, scale {sig(m.scale)}"
    if m.kind == "uniform":
        return f"uniform on ({sig(m.min)}, {sig(m.max)})"
    sp = m.spec
    return "covariate-dependent, " + (f"location {sig(sp['theta'][0])}" if sp.get("theta") is not None else f"rate {sig(sp['rate'] if sp.get('rate') is not None else sp['rates'][0])}")


def trimmed(v, digits=4):
    return fmt.format_real(np.atleast_1d(signif(v, digits)), trim=True)


def target_line(tg):
    if tg is None:
        return []
    parts = []
    if tg["censored"] is not None:
        parts.append(f"censored {f7(ew(_ew.MUL, tg['censored'], 100))}% (solved censoring: {censoring_text(tg['censoring'])})")
    if tg["events"] is not None:
        parts.append(f"shares {':'.join(fmt.format_real(tg['events'], trim=True))} (hazard multipliers: "
                     + ", ".join(f"{a} {v}" for a, v in zip(tg["multipliers"].names, trimmed(tg["multipliers"].values))) + ")")
    return ["Target: " + "; ".join(parts)]


def target_table(x):
    """The target against the population value of the solution and the sample."""
    s = x.settings
    tg, tb = s["target"], counts(x.data, s["K"]).astype(np.float64)
    pct, samp, pop = lambda v: np.atleast_1d(signif(ew(_ew.MUL, np.atleast_1d(np.asarray(v, dtype=np.float64)), 100))), ew(_ew.DIV, tb, float(x.data.nrow)), np.asarray(tg["population"])
    out = {"quantity": ["censored (%)"], "target": [pct(math.nan if tg["censored"] is None else tg["censored"])], "population": [pct(pop[0])], "sample": [pct(samp[0])]}
    if tg["events"] is not None:
        share = lambda v: pct(ew(_ew.DIV, v, _core.reduce(_core.SUM, v)))
        out["quantity"] += [f"share of '{a}' among events (%)" for a in s["causes"]]
        for k, v in (("target", tg["events"]), ("population", pop[1:]), ("sample", samp[1:])):
            out[k].append(share(v))
    return Table({"quantity": np.array(out["quantity"], dtype=object), **{k: np.concatenate(out[k]) for k in ("target", "population", "sample")}})


def interval_lines(iv, K):
    v = iv["visits"]
    m = len(v)
    return [f"Interval censoring: {m} scheduled examination(s)" + (f" at {sig(v[0])} (current status)" if m == 1 else f" from {sig(v[0])} to {sig(v[-1])}")
            + f", missed with probability {sig(iv['miss'])}, jitter (sd) {sig(iv['jitter'])}; {sig(iv['examinations'])} attended on average",
            f"Observed: {iv['between']} between two examinations, {iv['left_censored']} before the first one attended, {iv['right_censored']} right-censored"
            + (f" ({iv['uninformative']} without any examination: no information, dropped by the model functions)" if iv["uninformative"] else "") + "; outcome Interval(left, right"
            + (", cause = status" if K > 1 else "") + ")"]


def lines(x):
    s, tr = x.settings, x.truth
    d, K, lab, kinds, fr = subjects_of(x), s["K"], s["causes"], s.get("mechanisms"), s.get("frailty")
    tb, n, informative = counts(d, K), s["n"], any("informative" in k for k in kinds or ())
    random = [k for k in kinds or () if not k.startswith("administrative")]
    cens = (f"{'censoring' if any('informative' in k for k in random) else 'independent censoring'} ({', '.join(random)})" if random
            else "independent censoring" if kinds is None and s["censoring"] else "no random censoring")
    out = [f"Simulated survival data: {n} subjects, {K} cause{'' if K == 1 else 's'} ({listed(lab)}), {cens}" + (f", administrative censoring at {f7(s['tau'])}" if math.isfinite(s["tau"]) else ""),
           f"Baselines: {listed(s['baselines'])}" + (f"; model of the cumulative incidence ({s['cif_model']})" if s.get("cif_model") else
                                                     f"; proportional subdistribution hazard for '{lab[0]}' (plateau of the baseline {f7(s['plateau'])})" if s["subdistribution"] else "")]
    if s.get("entry") is not None:
        out.append(f"Delayed entry (left truncation, {s['entry']}): {n} observed subjects, {s['discarded']} discarded and redrawn ({s['generated']} drawn up to the last one observed)")
    if s.get("clusters") is not None:
        c = s["clusters"]
        out.append(f"Clusters: {c['n']} (size {c['size_min']}" + ("" if c["size_min"] == c["size_max"] else f" to {c['size_max']}") + ")")
    if s.get("tt"):
        out.append(f"Time-varying effects{'' if s.get('cif_model') else ' on the hazard'}: {listed(s['tt'])}")
    if s.get("cure") is not None:
        out.append(f"Cure model ({s['cure']['type']}): {s['cure']['cured']} subject(s) are cured (never fail); the stored truth is the survival function of the population, with the cured fraction in "
                   "truth[\"cure\"]")
    out += s.get("origin") or []
    out += trial_lines(s.get("trial"))
    if fr is not None and fr["type"] == "marginal":
        out.append(f"Clustered outcomes: gamma cluster effect of variance {f7(fr['variance'])} on the cumulative incidence of cause '{lab[0]}'; the marginal model is kept, so the stored truth is "
                   "marginal")
    elif fr is not None:
        out.append(f"Frailty: {fr['dist']} with mean 1 and variance {f7(fr['variance'])}, one per {fr['level']}"
                   + ("" if len(lab) == 1 else ", shared by the causes" if fr["shared"] else ", one per cause") + "; the stored truth is conditional on a frailty of one")
    if informative:
        out.append("Warning: informative censoring (it depends on the frailty of the event): estimators that assume independent censoring are biased on these data")
    if s.get("interval") is not None:
        out += interval_lines(s["interval"], K)
    if s.get("discrete") is not None:
        br = s["discrete"]["breaks"]
        out.append(f"Discrete time: {len(br) - 1} intervals up to {f7(br[-1])}; within an interval the competing event '{lab[1]}' precedes '{lab[0]}'; event times are the ends of the intervals")
    if s.get("time_covariates") is not None:
        out.append(f"Time-varying covariates: {listed(s['time_covariates'])}; one row per subject and interval ({x.data.nrow} rows), response Event(stop, status, entry = start)")
    out += separable_lines(tr.get("separable"))
    if s.get("covariates"):
        out.append(f"Covariates drawn: {listed(s['covariates'])}" + ("; times rounded (ties)" if s.get("ties") else ""))
    out.append(("Events: " if s.get("interval") is None else "Detected events: ") + ", ".join(f"{a} {k}" for a, k in zip(lab, percent(tb[1:], n))) + f"; censored {percent(tb[:1], n)[0]}")
    out += target_line(s.get("target")) + marker_line(s.get("marker"))
    if tr.get("cif") is not None:
        out.append("Truth stored: cumulative incidence" + (" and survival at " if tr.get("rmst") is None else ", survival and restricted mean at ") + f"{len(tr['survival'])} covariate row(s), "
                   f"{len(tr['times'])} times" + (f"; by Monte Carlo over covariate histories (largest standard error {sig(tr['mcse'], 2)})" if tr.get("mcse") is not None else ""))
    return out


# ---------------------------------------------------------------------------------------------- the truth against the sample
def sample_curves(d, at, K):
    """The Aalen-Johansen estimate at some times (nan after the last follow-up time), one column per cause."""
    from .nonparametric import aj
    fit = aj("Event(time, status, entry=entry) ~ 1" if "entry" in d else "Event(time, status) ~ 1", Columns({k: d[k] for k in ("time", "status", "entry") if k in d}))
    p = fit.predict(times=at)
    out = np.full((len(at), K), np.nan)
    for k in range(K):
        if f"cif.{k + 1}" in p:
            out[:, k] = signif(p[f"cif.{k + 1}"])
    out[at > d["time"].max()] = np.nan
    return out


def incidence_table(x):
    """The true cumulative incidence at three times against the estimate from the subjects with the same covariate values."""
    tr, s = x.truth, x.settings
    if tr.get("cif") is None:
        return None
    d, K, idx = subjects_of(x), s["K"], show_times(len(tr["times"]))
    t, plain, out = tr["times"][idx], s.get("interval") is None, []
    for i in range(min(3, len(tr["survival"]))):
        keep = matched(d, tr["at"], i)
        many = int(np.count_nonzero(keep))
        est = sample_curves(d.take(keep), t, K) if plain and many >= 30 else np.full((len(t), K), np.nan)
        for k in range(K):
            row = {"row": np.full(len(t), i), "cause": np.full(len(t), s["causes"][k], dtype=object), "time": signif(t), "truth": signif(tr["cif"][i, idx, k])}
            out.append({**row, **({"sample": est[:, k], "n": np.full(len(t), many)} if plain else {})})
    return Table({k: np.concatenate([np.atleast_1d(r[k]) for r in out]) for k in out[0]})


def population_table(x):
    """The true cumulative incidence of the whole population against the estimate from all subjects."""
    pop, s = x.truth.get("population"), x.settings
    if pop is None:
        return None
    F, t, plain, out = pop.cif(), pop.times, s.get("interval") is None, []
    est = sample_curves(x.data, t, pop.K) if plain else None
    for k in range(pop.K):
        out.append({"cause": np.full(len(t), s["causes"][k], dtype=object), "time": signif(t), "truth": signif(F[:, k]), **({"sample": est[:, k]} if plain else {})})
    return Table({k: np.concatenate([np.atleast_1d(r[k]) for r in out]) for k in out[0]})


def shown(t):
    return fmt.print_frame(t.names, [t[k] for k in t.names], [""] * len(t))


def summary(x):
    """The lines of summary() and its tables."""
    s, tr, d = x.settings, x.truth, subjects_of(x)
    out, tables, plain = lines(x), {}, s.get("interval") is None
    if "time" in d:
        t = d["time"][d["status"] > 0]
        if len(t):
            out.append(f"Observed event times: median {sig(_core.quantile(t, [0.5])[0])}, range {sig(t.min())} to {sig(t.max())}")
    if s.get("target") is not None:
        tables["target"] = target_table(x)
        out += ["", "Target against the solved population value and this sample:", shown(tables["target"])]
    ct = incidence_table(x)
    if ct is not None:
        tables["cif"] = ct
        out += ["", "Cumulative incidence: truth at the covariate row, and Aalen-Johansen estimate of the n subjects with those covariate values (NA: fewer than 30, or after their follow-up):" if plain
                else "True cumulative incidence at the covariate row (no sample estimate here for interval-censored times; fit turnbull(), parsurv() or directcif()):"]
        at = tr["at"]
        if at:
            r = np.arange(int(ct["row"].max()) + 1)
            some = at.take(r)
            out.append(fmt.print_frame(["row", *some], [r, *(v if isinstance(v, np.ndarray) else np.array([cell(v, i) for i in r], dtype=object) for v in some.values())], [""] * len(r)))
        out.append(shown(ct))
    pt = population_table(x)
    if pt is not None:
        tables["population"] = pt
        fr = s.get("frailty")
        out += ["", f"Cumulative incidence of the whole population: truth averaged over {tr['population'].rows} covariate rows"
                + (" and their frailties" if fr is not None and fr["type"] == "conditional" else "")
                + (f", and Aalen-Johansen estimate of all {x.data.nrow} subjects (consistent when censoring and entry do not depend on the covariates or the frailty):" if plain else ":"), shown(pt)]
    sp = tr.get("separable")
    if sp is not None:
        tables["separable"] = separable_table(sp)
        out += ["", f"Separable effects (truth): cumulative incidence of '{sp['cause']}' under (a_Y, a_D), total effect, direct effect (a_D = 0) and indirect effect (a_Y = 1):", shown(tables["separable"])]
    tm = tr.get("marker")
    if tm is not None:
        tables["marker"] = marker_table(x)
        out += ["", f"Marker(s) at time {f7(tm['time'])} (cause '{tm['cause']}'): true values over {tm['rows']} covariate rows{' drawn from the specifications' if tm['rows_drawn'] else ' of the data'}"
                + ("; *_sample: auc_t() and brier_score() of these subjects (censoring assumed independent of the covariates)" if plain else "") + ":", shown(tables["marker"]),
                "Calibration curve and net benefit: x.truth[\"marker\"][\"calibration\"] and [\"net_benefit\"]"]
    return out, tables

