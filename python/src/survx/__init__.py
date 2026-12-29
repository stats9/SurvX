"""survx: survival analysis, competing risks, prediction and trial design on one C++ core (the Python front end of SurvX).

Time-to-event data raise questions: does a treatment change survival, how likely is each kind of event for this patient, how good is a prediction, how large
must a trial be. survx answers them with one response, one way to write a model and one set of methods for the results. It is the complete port of the R
package SurvX: the 105 functions have the same names, arguments, defaults, results and printed output.

A first analysis
----------------
>>> import survx
>>> d = {"time": [5, 8, 3, 6, 9, 2, 7, 4], "status": [1, 0, 2, 1, 1, 2, 0, 1], "age": [61, 54, 70, 58, 66, 73, 49, 64]}
>>> fit = survx.aj("Event(time, status) ~ 1", d)      # status: 0 censored, 1, 2, ... the kinds of event
>>> table = fit.summary(times=[3, 6])                 # also print(fit), fit.plot(), fit.predict(), fit.to_frame()

Which function answers which question
-------------------------------------
Survival, or the risk of each event, by group     km, aj, logrank_test, gray_test, rmst, rmtl
Effects of covariates                             cox, csc, fg, directcif, parsurv, cure
Are the assumptions met, does an effect change    ph_test, time_effects, cum_resid_test, dist_plot
Adjusted effect of a treatment                    adjusted_risk, separable_effects, causal_forest
Risk of a patient, quality of a prediction        cif_data, assess, compare_models, decision_curve, roc_curve
Many covariates                                   fg_path, rforest, survx.sklearn (pipelines of scikit-learn)
Which model                                       model_guide, model_scan, term_value
Size, monitoring and adaptation of a trial        sample_size_surv, gs_design, gs_monitor, adaptive_design
Data with known truth                             sim_surv, sim_study
What was computed, and from which publication     methods_used, sx_references, report

Guides
------
survx.guide() lists 19 notebooks that are part of the package, survx.guide("overview") opens the first one, and survx.guide("overview", folder="...")
copies it with its data. Every function has its own help: help(survx.fg), or survx.fg? in Jupyter.
"""
__version__ = "1.3.0"

import sys as _sys
import types as _types
from typing import TYPE_CHECKING as _TYPE_CHECKING

# The functions and classes are loaded when they are used for the first time, so that `import survx` takes little time. The block after TYPE_CHECKING is never
# executed: it is the list of names for editors and type checkers, and _WHERE below is made from the same names (test_import.py compares them).
if _TYPE_CHECKING:
    from ._errors import (ConvergenceError, InternalError, InvalidInputError, InvalidTypeError, NoEventsError,
                          NonFiniteError, SurvXError)
    from ._lib import core_version
    from ._result import UndefinedMethodError
    from ._guide import guide
    from ._versions import show_versions
    from .risk_input import SurvXRisk, assess_register, assess_registered, assess_unregister, risk_input
    from .assess import RiskAssessment, assess
    from .binjoint import BinRegJointFit
    from .binreg import BinRegFit, cifreg_binom
    from .compare import ModelComparison, SXModel, compare_models, sx_model
    from .coherent import SurvXCoherentCIF, cif_coherent
    from .fg_path import SurvXFGPath, fg_path
    from .pseudo import PseudoGLMFit, pseudo_glm
    from .cif import cif_data
    from .cif_plot import cif_plot
    from .cif_tests import area_test, fixed_time_test, pepe_mori_test
    from .cox import CoxFit, cox, tt_effect
    from .cure import CureFit, cure
    from .directcif import DirectCIFFit, directcif
    from .event import Event, Interval
    from .finegray import FineGrayFit, fg
    from .landmark import LandmarkFit, LandmarkSuperBinFit, LandmarkSuperCSCFit, LandmarkSuperFit, landmark
    from .frailty import FrailtyFit
    from .hazard import HazardFit, hazard_np
    from .hazard_plot import hazard_plot
    from .dist_plot import dist_plot
    from .ph_test import PHTest, ph_test
    from .link_test import LinkTest, link_test
    from .cum_resid import CumResidTest, cum_resid_test
    from .methods import SurvXMethodsUsed, estimates, methods_used
    from .metrics import auc_t, brier_score, calibration
    from .nonparametric import AJFit, KMFit, aj, gray_test, km, logrank_test, rmst
    from .performance import DecisionCurve, SurvXConcordance, cindex, decision_curve
    from .csc import CSCFit, ParCSCFit, csc
    from .parametric import ParSurvFit, parsurv
    from .references import SurvXReferences, sx_references
    from .results import FitSummary, NamedMatrix, NamedVector, RList, SurvXTest, Table
    from .roc import SurvXROC, roc_curve
    from .rocx import SurvXMultiROC, roc_compare, roc_multiclass
    from .rocreg import SurvXROCReg, roc_reg
    from .gs_adaptive import SurvXAdaptiveAnalysis, SurvXAdaptiveDesign, adaptive_analysis, adaptive_crp, adaptive_design, adaptive_inference, adaptive_logrank, adaptive_plot, cond_error, cp_futility
    from .gs_design import SurvXGSDesign, gs_design
    from .gs_monitor import cond_power, curtail_bounds, gs_derived, gs_monitor, gs_rci, monitor_plot
    from .power import SurvXPower, power_surv, roc_power, sample_size_surv
    from .sim_describe import SurvXSimDescription, sim_describe
    from .sim_study import SurvXSimStudy, expand_scenarios, sim_study
    from .simulate import (SurvXSim, cens_administrative, cens_dependent, cens_exponential, cens_informative, cens_uniform, cens_weibull, sim_binary, sim_categorical, sim_fixed, sim_look,
                           sim_normal, sim_surv, sim_trial, sim_uniform)
    from .predictive_bound import SurvXPredictiveBound, predictive_bound
    from .rmtl import RMTLFit, rmtl, rmtl_test
    from .report import report
    from .scan import ModelScan, model_scan
    from .time_effects import TimeEffects, time_effects
    from .adjusted_risk import AdjustedRisk, adjusted_risk
    from .separable_effects import SurvXSeparable, separable_effects
    from .term_value import SurvXTermValue, term_value
    from .model_guide import SurvXModelGuide, model_guide
    from .rforest import SurvXForest, rforest
    from .forest_tools import SurvXDepth, SurvXImportance, SurvXPartial, importance, min_depth, partial_dependence, proximity
    from .forest_tree import SurvXRepTree, SurvXTree, forest_tree, representative_tree
    from .causal_forest import SurvXCausalForest, average_effect, causal_forest
    from .turnbull import TurnbullFit, turnbull

_WHERE = {name: module for module, names in {
    "_errors": "ConvergenceError InternalError InvalidInputError InvalidTypeError NoEventsError NonFiniteError SurvXError",
    "_lib": "core_version",
    "_result": "UndefinedMethodError",
    "_guide": "guide",
    "_versions": "show_versions",
    "risk_input": "SurvXRisk assess_register assess_registered assess_unregister risk_input",
    "assess": "RiskAssessment assess",
    "binjoint": "BinRegJointFit",
    "binreg": "BinRegFit cifreg_binom",
    "compare": "ModelComparison SXModel compare_models sx_model",
    "coherent": "SurvXCoherentCIF cif_coherent",
    "fg_path": "SurvXFGPath fg_path",
    "pseudo": "PseudoGLMFit pseudo_glm",
    "cif": "cif_data",
    "cif_plot": "cif_plot",
    "cif_tests": "area_test fixed_time_test pepe_mori_test",
    "cox": "CoxFit cox tt_effect",
    "cure": "CureFit cure",
    "directcif": "DirectCIFFit directcif",
    "event": "Event Interval",
    "finegray": "FineGrayFit fg",
    "landmark": "LandmarkFit LandmarkSuperBinFit LandmarkSuperCSCFit LandmarkSuperFit landmark",
    "frailty": "FrailtyFit",
    "hazard": "HazardFit hazard_np",
    "hazard_plot": "hazard_plot",
    "dist_plot": "dist_plot",
    "ph_test": "PHTest ph_test",
    "link_test": "LinkTest link_test",
    "cum_resid": "CumResidTest cum_resid_test",
    "methods": "SurvXMethodsUsed estimates methods_used",
    "metrics": "auc_t brier_score calibration",
    "nonparametric": "AJFit KMFit aj gray_test km logrank_test rmst",
    "performance": "DecisionCurve SurvXConcordance cindex decision_curve",
    "csc": "CSCFit ParCSCFit csc",
    "parametric": "ParSurvFit parsurv",
    "references": "SurvXReferences sx_references",
    "results": "FitSummary NamedMatrix NamedVector RList SurvXTest Table",
    "roc": "SurvXROC roc_curve",
    "rocx": "SurvXMultiROC roc_compare roc_multiclass",
    "rocreg": "SurvXROCReg roc_reg",
    "gs_adaptive": "SurvXAdaptiveAnalysis SurvXAdaptiveDesign adaptive_analysis adaptive_crp adaptive_design adaptive_inference adaptive_logrank adaptive_plot cond_error cp_futility",
    "gs_design": "SurvXGSDesign gs_design",
    "gs_monitor": "cond_power curtail_bounds gs_derived gs_monitor gs_rci monitor_plot",
    "power": "SurvXPower power_surv roc_power sample_size_surv",
    "sim_describe": "SurvXSimDescription sim_describe",
    "sim_study": "SurvXSimStudy expand_scenarios sim_study",
    "simulate": "SurvXSim cens_administrative cens_dependent cens_exponential cens_informative cens_uniform cens_weibull sim_binary sim_categorical sim_fixed sim_look sim_normal sim_surv sim_trial sim_uniform",
    "predictive_bound": "SurvXPredictiveBound predictive_bound",
    "rmtl": "RMTLFit rmtl rmtl_test",
    "report": "report",
    "scan": "ModelScan model_scan",
    "time_effects": "TimeEffects time_effects",
    "adjusted_risk": "AdjustedRisk adjusted_risk",
    "separable_effects": "SurvXSeparable separable_effects",
    "term_value": "SurvXTermValue term_value",
    "model_guide": "SurvXModelGuide model_guide",
    "rforest": "SurvXForest rforest",
    "forest_tools": "SurvXDepth SurvXImportance SurvXPartial importance min_depth partial_dependence proximity",
    "forest_tree": "SurvXRepTree SurvXTree forest_tree representative_tree",
    "causal_forest": "SurvXCausalForest average_effect causal_forest",
    "turnbull": "TurnbullFit turnbull",
}.items() for name in names.split()}

__all__ = ["forest_tree", "representative_tree", "causal_forest", "average_effect", "SurvXTree", "SurvXRepTree", "SurvXCausalForest", "rforest", "importance", "min_depth", "partial_dependence", "proximity", "SurvXForest", "SurvXImportance", "SurvXDepth", "SurvXPartial", "Event", "Interval", "km", "aj", "area_test", "pepe_mori_test", "fixed_time_test", "logrank_test", "gray_test", "rmst", "rmtl", "rmtl_test", "turnbull", "cox", "tt_effect", "fg", "parsurv", "csc", "directcif", "cure", "hazard_np", "hazard_plot", "dist_plot", "ph_test", "link_test", "cum_resid_test", "cif_data", "cif_plot", "cifreg_binom", "pseudo_glm", "cif_coherent", "fg_path", "landmark",
            "brier_score", "auc_t", "calibration", "cindex", "decision_curve", "assess", "compare_models", "sx_model", "ModelComparison", "SXModel", "model_scan", "ModelScan", "report", "time_effects", "TimeEffects", "adjusted_risk", "separable_effects", "SurvXSeparable", "term_value", "SurvXTermValue", "model_guide", "SurvXModelGuide", "AdjustedRisk", "roc_curve", "roc_compare", "roc_multiclass", "roc_reg", "roc_power", "sample_size_surv", "power_surv", "gs_design", "cond_power", "curtail_bounds", "gs_derived", "gs_monitor", "gs_rci", "monitor_plot", "adaptive_analysis", "adaptive_crp", "adaptive_design", "adaptive_inference", "adaptive_logrank", "adaptive_plot", "cond_error", "cp_futility", "predictive_bound", "risk_input", "SurvXSim", "SurvXSimDescription", "SurvXSimStudy", "expand_scenarios", "sim_describe", "sim_study", "cens_administrative", "cens_dependent", "cens_exponential", "cens_informative", "cens_uniform", "cens_weibull", "sim_binary", "sim_categorical", "sim_fixed", "sim_look", "sim_normal", "sim_surv", "sim_trial", "sim_uniform", "assess_register", "assess_registered", "assess_unregister", "estimates", "methods_used", "sx_references",
           "NamedVector", "NamedMatrix", "RList", "Table", "SurvXTest", "KMFit", "AJFit", "RMTLFit", "TurnbullFit", "CoxFit", "FrailtyFit", "FineGrayFit", "ParSurvFit", "CSCFit", "ParCSCFit", "DirectCIFFit", "CureFit", "BinRegFit", "BinRegJointFit", "PseudoGLMFit", "SurvXCoherentCIF", "SurvXFGPath", "HazardFit", "LandmarkFit", "LandmarkSuperFit", "LandmarkSuperCSCFit", "LandmarkSuperBinFit", "PHTest", "LinkTest", "CumResidTest", "SurvXConcordance", "DecisionCurve", "SurvXROC", "SurvXMultiROC", "SurvXROCReg", "SurvXPower", "SurvXGSDesign", "SurvXAdaptiveDesign", "SurvXAdaptiveAnalysis", "SurvXPredictiveBound", "SurvXRisk", "RiskAssessment", "FitSummary", "SurvXReferences", "SurvXMethodsUsed", "core_version", "show_versions", "guide",
           "SurvXError", "InvalidInputError", "InvalidTypeError", "NonFiniteError", "NoEventsError", "ConvergenceError", "InternalError",
           "UndefinedMethodError"]


class _Package(_types.ModuleType):
    """The package: a public name is looked up in its module at the first use. A function with the name of its module (cox, csc, fg_path, ...) replaces the module as
    attribute of the package, whichever of the two is loaded first."""

    def __getattr__(self, name):
        from importlib import import_module
        from importlib.util import find_spec
        where = _WHERE.get(name)
        if where is None:
            if not name.startswith("__") and find_spec(f"{__name__}.{name}") is not None:      # a module of the package, for example survx.results
                return import_module("." + name, __name__)
            raise AttributeError(f"module 'survx' has no attribute {name!r}", name=name, obj=self)
        value = getattr(import_module("." + where, __name__), name)
        self.__dict__[name] = value
        return value

    def __setattr__(self, name, value):
        if isinstance(value, _types.ModuleType) and _WHERE.get(name) == name:      # the import system sets a loaded module as attribute of the package
            value = getattr(value, name)
        super().__setattr__(name, value)

    def __dir__(self):
        return sorted(set(self.__dict__) | set(_WHERE))


_sys.modules[__name__].__class__ = _Package
