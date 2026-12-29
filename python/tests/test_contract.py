"""The interface against the one of R (contract/api.json, written by tools/export_api.R): names, order, defaults and choices of the
arguments, the generics of every class, and the list of public names. A function of R that is not ported yet is counted as debt."""
import inspect
import json
import keyword
from pathlib import Path

import pytest

import survx
from survx._args import AUTO
from survx._references import TOPICS
from survx._result import GENERICS

API = json.loads((Path(__file__).parent / "contract" / "api.json").read_text(encoding="utf-8"))

# public names without a function of R behind them: classes of results and errors, and the report of versions of a Python installation
OWN = {"SurvXSim", "SurvXSimDescription", "SurvXSimStudy", "SurvXTree", "SurvXRepTree", "SurvXCausalForest", "SurvXForest", "SurvXImportance", "SurvXDepth", "SurvXPartial", "SurvXModelGuide", "SurvXTermValue", "SurvXSeparable", "TimeEffects", "AdjustedRisk", "SurvXPredictiveBound", "SurvXROC", "SurvXMultiROC", "SurvXROCReg", "SurvXPower", "SurvXGSDesign", "SurvXAdaptiveDesign", "SurvXAdaptiveAnalysis", "ModelComparison", "ModelScan", "SXModel", "LandmarkFit", "LandmarkSuperFit", "LandmarkSuperCSCFit", "LandmarkSuperBinFit", "RiskAssessment", "NamedVector", "RList", "Table", "SurvXTest", "KMFit", "AJFit", "RMTLFit", "TurnbullFit", "CoxFit", "FrailtyFit", "FineGrayFit", "ParSurvFit", "CSCFit", "ParCSCFit", "DirectCIFFit", "CureFit", "BinRegFit", "BinRegJointFit", "PseudoGLMFit", "SurvXCoherentCIF", "SurvXConcordance", "DecisionCurve", "SurvXRisk", "SurvXFGPath", "HazardFit", "PHTest", "LinkTest", "CumResidTest", "NamedMatrix", "FitSummary", "SurvXReferences", "SurvXMethodsUsed", "core_version", "show_versions", "guide", "SurvXError",
       "InvalidInputError", "InvalidTypeError", "NonFiniteError", "NoEventsError", "ConvergenceError", "InternalError", "UndefinedMethodError"}
# accepted differences of single arguments: (function, argument) -> reason. Other differences must follow a rule of expected().
EXCEPTIONS = {("cens_uniform", "max"): "required in R after an optional argument; None stops with the reason", ("sim_surv", "causes"): "required in R after an optional argument; None stops with the reason",
              ("expand_scenarios", "fixed"): "an empty list in R; None states the same",
              ("sample_size_surv", "hr"): "required in R after an optional argument; None stops with the reason", ("power_surv", "hr"): "required in R after an optional argument; None stops with the reason",
              ("gs_design", "hr"): "missing() in R: only a design with `equivalence` is planned without it",
              ("importance", "type"): "None stands for the choice that the kind of forest has: \"permute\", and \"split\" for a causal forest",
              ("rforest", "quantiles"): "(0.1, 0.5, 0.9), as in R",
              ("model_guide", "depth"): "None means not given: depth is refused without scan=True, and the scan then uses \"standard\"",
              ("model_guide", "families"): "as depth: the scan uses \"auto\"",
              ("model_guide", "goal"): "never chosen for the user: a call without it stops with the reason, as in R",
              ("model_guide", "estimand"): "as goal: needed with competing events",
              ("separable_effects", "time_terms"): "a formula is a text in Python: \"~ poly(k, 3)\"",
              ("time_effects", "forms"): "several may be chosen: the default is all four, as in R",
              ("predictive_bound", "beta"): "0, 0.005, ..., 1 when it is None",
              ("report", "file"): "required: R stops without it",
              ("compare_models", "times"): "required in R after an optional argument; None stops with the reason",
              ("assess", "thresholds"): "as for decision_curve",
              ("landmark", "variance"): "R tests missing(variance): the default object states the same and means greenwood",
              ("landmark", "cause"): "R tests missing(cause): the default object states the same and means cause 1",
              ("decision_curve", "thresholds"): "R writes the grid 0, 0.01, ..., 0.5 in the signature; None gives the same grid",
              ("Event", "status"): "R tests missing(status): without a status every subject has the event; None states the same",
              ("cif_plot", "conf_int"): "R takes the random numbers of a bootstrap from the session; Python has no hidden seed (ADR-008), so None draws the intervals that need none"}

# arguments of the methods of a generic of R, which R takes by '...'
OF_METHODS = {("report", "width"), ("report", "height")}

# generics of R that wait for another part of the port: (class, generic) -> reason; the generic is refused with a message meanwhile
DEFERRED = {}


def public_functions():
    out = {}
    for name in survx.__all__:
        f = getattr(survx, name)
        r = getattr(f, "__survx_r_name__", None)
        if r is not None:
            out[r] = f
    return out


PORTED = public_functions()


def python_name(a):
    a = a.replace(".", "_")
    return a + "_" if keyword.iskeyword(a) else a


def expected(args):
    """The arguments that Python must have: dots are replaced in the names, '...' disappears, and seed and rng of R (a seed and the
    generator that uses it) are the one argument rng (ADR-008). A reserved word of Python has an underscore at its end."""
    out = {}
    for a, d in args.items():
        if a == "...":
            continue
        if a == "seed":
            out["rng"] = {"kind": "null"}
        elif a != "rng" or "seed" not in args:
            out[python_name(a)] = d
    return out


def signature(f):
    if inspect.isclass(f):
        f = f.__init__
    return {k: p for k, p in inspect.signature(f).parameters.items() if k != "self" and p.kind is not p.VAR_POSITIONAL}


def test_every_public_name_is_in_r_or_accounted_for():
    extra = [n for n in survx.__all__ if n not in OWN and getattr(getattr(survx, n), "__survx_r_name__", None) not in API["functions"]]
    assert extra == []
    assert len(set(survx.__all__)) == len(survx.__all__) and all(hasattr(survx, n) for n in survx.__all__)


def test_progress_of_the_port(capsys):
    debt = sorted(set(API["functions"]) - set(PORTED))
    with capsys.disabled():
        print(f"\nport of R {API['version']}: {len(PORTED)} of {len(API['functions'])} functions, {len(debt)} to do")
    assert len(PORTED) >= 70                       # never fewer than at the last count


@pytest.mark.parametrize("name", sorted(PORTED))
def test_signature_equals_that_of_r(name):
    f, want = PORTED[name], expected(API["functions"][name]["args"])
    have = signature(f)
    choices = getattr(f, "__survx_choices__", {})
    common = getattr(f, "__survx_figure__", None)
    if common is not None:                         # a function that only draws: the common arguments of the figures of matplotlib take the place of those of R
        want = {a: d for a, d in want.items() if a not in {*common, "main", "cex", "engine"}}
        assert [a for a in have if a not in {*common, *({"grid", "labels", "cause_names"} - set(want))}] == list(want), "names and order of the arguments"
    else:
        more = API["functions"][name]["args"].get("...") is not None              # the arguments passed on to the model
        assert [a for a, p in have.items() if not (more and (p.kind is p.VAR_KEYWORD or (name, a) in OF_METHODS))] == list(want), "names and order of the arguments"
    for a, d in want.items():
        if (name, a) in EXCEPTIONS:
            continue
        p, kind = have[a], d["kind"]
        if kind == "required":
            assert p.default is inspect.Parameter.empty, a
            continue
        assert p.default is not inspect.Parameter.empty, a
        if kind == "null":
            assert p.default is None, a
        elif kind == "auto":
            assert p.default is AUTO, a
        elif kind == "choice":
            words = tuple(d["value"])
            assert tuple(choices.get(a, ())) == words and p.default == words[0], a
        elif kind in ("logical", "number", "text"):
            assert p.default == (float("inf") if d["value"] == "Inf" and kind == "number" else d["value"]) and isinstance(p.default, bool) == (kind == "logical"), a
        else:
            pytest.fail(f"{name}({a}): the default {d} needs an entry in EXCEPTIONS")


def test_exceptions_are_still_needed():
    assert all(f in PORTED and a in expected(API["functions"][f]["args"]) for f, a in EXCEPTIONS)


CLASSES = {c._r_class: c for c in vars(survx).values() if inspect.isclass(c) and getattr(c, "_r_class", None) in API["classes"]}


@pytest.mark.parametrize("name", sorted(CLASSES))
def test_generics_are_defined_or_refused_as_in_r(name):
    cls, api = CLASSES[name], API["classes"][name]
    defined = {g for g, m in GENERICS.items() if not getattr(getattr(cls, m, None), "__survx_undefined__", getattr(cls, m, None) is None)}
    assert set(api["defined"]) & set(GENERICS) - {g for c, g in DEFERRED if c == name} <= defined, "a generic of R is missing"
    assert not defined & set(api["refused"]) - {"as.data.frame"}, "a generic that R refuses returns something"


@pytest.mark.parametrize("name", sorted(CLASSES))
def test_properties_of_r_are_attributes(name):
    renamed = {("SurvXSeparable", "formula"): "model_formula", ("SurvXSimStudy", "summary"): "measures"}                  # formula() is a method of every result, refused here
    assert {renamed.get((name, k), python_name(k)) for k in API["classes"][name]["properties"]} <= set(getattr(CLASSES[name], "_slots", ())) | {
        k for k in dir(CLASSES[name]) if isinstance(getattr(CLASSES[name], k), property)}                                      # or computed on demand, as in R


def test_topics_of_the_references_are_those_of_r():
    assert sorted(TOPICS) == sorted(API["topics"])
