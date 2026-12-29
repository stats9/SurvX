# Result objects that are estimators or tables, not regression fits: the regression generics stop with a precise message
# instead of an internal error. (Collated last.)
.undefined_generics <- list(
  coef = c("stats", "coef", "object"), vcov = c("stats", "vcov", "object"), confint = c("stats", "confint", "object"),
  logLik = c("stats", "logLik", "object"), nobs = c("stats", "nobs", "object"), residuals = c("stats", "residuals", "object"),
  formula = c("stats", "formula", "x"), update = c("stats", "update", "object"), model.matrix = c("stats", "model.matrix", "object"),
  anova = c("stats", "anova", "object"), weights = c("stats", "weights", "object"))
.undef_generic <- function(v) S7::new_external_generic(v[1L], v[2L], v[3L])
# confint() of an ROC analysis returns the intervals of the AUC (roc_curve(), collated before this file)
S7::`method<-`(.undef_generic(c("stats", "confint", "object")), SurvXROC, value = .roc_confint)
# weights() of a fitted model: the case weights given to it, NULL without (as for lm()); the default method reads object$weights, which S7 objects refuse
for (.w in list(SurvXFit, CSCFit, ParCSCFit, SurvXFGPath, SurvXForest, SurvXCausalForest))
  S7::`method<-`(.undef_generic(c("stats", "weights", "object")), .w, value = function(object, ...) if ("weights" %in% S7::prop_names(object)) object@weights)

.undefined_what <- list(
  KMFit = list(KMFit, "km()", "summary(), as.data.frame() and plot()"),
  AJFit = list(AJFit, "aj()", "summary(), as.data.frame() and plot()"),
  LandmarkFit = list(LandmarkFit, "landmark()", "summary(), predict(), as.data.frame() and plot()"),
  RMTLFit = list(RMTLFit, "rmtl()", "summary(), as.data.frame() and plot()"),
  SurvXRisk = list(SurvXRisk, "risk_input()", "assess(), summary(), as.data.frame() and plot()"),
  RiskAssessment = list(RiskAssessment, "assess()", "summary(), as.data.frame() and plot()"),
  AdjustedRisk = list(AdjustedRisk, "adjusted_risk()", "summary(), as.data.frame(), plot() and report()"),
  TurnbullFit = list(TurnbullFit, "turnbull()", "summary(), predict(), as.data.frame() and plot()"),
  HazardFit = list(HazardFit, "hazard_np()", "summary(), as.data.frame() and plot()"),
  PHTest = list(PHTest, "ph_test()", "as.data.frame() and plot()"),
  LinkTest = list(LinkTest, "link_test()", "print() and as.data.frame()"),
  CumResidTest = list(CumResidTest, "cum_resid_test()", "print(), plot() and as.data.frame()"),
  TimeEffects = list(TimeEffects, "time_effects()", "summary(), predict(), as.data.frame() and plot()"),
  ModelComparison = list(ModelComparison, "compare_models()", "summary(), as.data.frame() and plot()"),
  ModelScan = list(ModelScan, "model_scan()", "summary(), as.data.frame() and plot()"),
  SurvXPower = list(SurvXPower, "sample_size_surv(), power_surv() or roc_power()", "summary(), as.data.frame() and plot()"),
  SurvXGSDesign = list(SurvXGSDesign, "gs_design()", "summary(), as.data.frame() and plot()"),
  SurvXAdaptiveDesign = list(SurvXAdaptiveDesign, "adaptive_design()", "summary(), as.data.frame() and plot()"),
  SurvXAdaptiveAnalysis = list(SurvXAdaptiveAnalysis, "adaptive_analysis()", "summary(), as.data.frame() and plot()"),
  SurvXSeparable = list(SurvXSeparable, "separable_effects()", "summary(), as.data.frame() and plot()"),
  SurvXSim = list(SurvXSim, "sim_surv()", "summary(), as.data.frame(), sim_describe(), report() and the truth in x@truth"),
  SurvXSimDescription = list(SurvXSimDescription, "sim_describe()", "print(), summary(), as.character() and as.data.frame()"),
  SurvXSimStudy = list(SurvXSimStudy, "sim_study()", "summary(), as.data.frame() and plot()"),
  SurvXROC = list(SurvXROC, "roc_curve()", "summary(), as.data.frame(), confint() and plot()"),
  SurvXMultiROC = list(SurvXMultiROC, "roc_multiclass()", "summary(), as.data.frame() and plot()"),
  SurvXROCReg = list(SurvXROCReg, "roc_reg()", "summary(), coef(), confint(), predict(), as.data.frame() and plot()"))

for (.w in .undefined_what) for (.g in names(.undefined_generics)) if (!((identical(.w[[2L]], "rmtl()") && .g == "vcov") || (identical(.w[[2L]], "roc_curve()") && .g == "confint") || (identical(.w[[2L]], "adjusted_risk()") && .g == "weights") ||
                                                            (identical(.w[[2L]], "roc_reg()") && .g %in% c("coef", "confint")))) local({
  g <- .g; lab <- .w[[2L]]; use <- .w[[3L]]
  fn <- function(object, ...) stop(g, "() is not defined for the result of ", lab, ", which is an estimator or a table and not a regression model; use ", use, call. = FALSE)
  S7::`method<-`(.undef_generic(.undefined_generics[[g]]), .w[[1L]], value = fn)
})
# predict() is not defined for the same results (TimeEffects and TurnbullFit have their own methods)
for (.w in .undefined_what[c("RMTLFit", "SurvXRisk", "RiskAssessment", "AdjustedRisk", "HazardFit", "PHTest", "LinkTest", "CumResidTest", "ModelComparison", "ModelScan", "SurvXPower", "SurvXGSDesign", "SurvXAdaptiveDesign", "SurvXAdaptiveAnalysis", "SurvXSeparable", "SurvXSim", "SurvXSimDescription", "SurvXSimStudy", "SurvXROC", "SurvXMultiROC")]) local({
  lab <- .w[[2L]]; use <- .w[[3L]]
  S7::`method<-`(.undef_generic(c("stats", "predict", "object")), .w[[1L]], value = function(object, ...)
    stop("predict() is not defined for the result of ", lab, "; use ", use, call. = FALSE))
})
rm(.w, .g)

# estimates() exists for the regression models; any other object stops with the reason (project rule 13)
S7::method(estimates, S7::class_any) <- function(object, level = 0.95, ...)
  stop("estimates() takes a regression model (cox(), csc(), fg(), directcif(), parsurv(), cure(), cifreg_binom(), pseudo_glm(), ",
       "or a model with frailty()); an object of class '", class(object)[1L], "' has no table of coefficients (use summary() ",
       "and as.data.frame())", call. = FALSE)

# report() exists for assess(), compare_models(), model_guide(), model_scan(), time_effects(), adjusted_risk(), separable_effects() and sim_surv() results; any other object stops with the reason
S7::method(report, S7::class_any) <- function(x, file = NULL, ...)
  stop("report() takes the result of assess(), compare_models(), model_guide(), model_scan(), time_effects(), adjusted_risk(), separable_effects() or sim_surv(); an object of class '", class(x)[1L],
       "' has no report (use summary() and plot())", call. = FALSE)

# the functions of a random forest: any other object stops with the reason
local({
  forest_only <- function(name, use) {                  # with the arguments of the generic, as S7 requires of a method
    force(name); force(use)
    fn <- function(object, ...) stop(name, "() takes a random forest (", use, "); an object of class '",
                                     sub("^SurvX::", "", class(object)[1L]), "' is not one", call. = FALSE)
    formals(fn) <- formals(get(name, mode = "function"))
    fn
  }
  S7::method(importance, S7::class_any) <- forest_only("importance", "rforest(); for one term of a regression model use term_value()")
  S7::method(min_depth, S7::class_any) <- forest_only("min_depth", "rforest()")
  S7::method(partial_dependence, S7::class_any) <- forest_only("partial_dependence", "rforest(); for the adjusted risk of a regression model use adjusted_risk()")
  S7::method(proximity, S7::class_any) <- forest_only("proximity", "rforest()")
  S7::method(forest_tree, S7::class_any) <- forest_only("forest_tree", "rforest()")
  S7::method(representative_tree, S7::class_any) <- forest_only("representative_tree", "rforest()")
  S7::method(average_effect, S7::class_any) <- forest_only("average_effect", "causal_forest()")
})

# simulate() is defined for models that specify a distribution; the results that are not models stop with the reason
for (.w in c(.undefined_what[setdiff(names(.undefined_what), c("KMFit", "AJFit", "TurnbullFit", "SurvXROC"))],
             list(list(SurvXCoherentCIF, "cif_coherent()"), list(SurvXPredictiveBound, "predictive_bound()"),
                  list(SurvXModelGuide, "model_guide()"), list(SurvXMethodsUsed, "methods_used()")))) local({
  lab <- .w[[2L]]
  S7::`method<-`(.undef_generic(c("stats", "simulate", "object")), .w[[1L]], value = function(object, nsim = 1, seed = NULL, ...)
    stop("simulate() is not defined for the result of ", lab, ", which is not a model of the event times; use simulate() of a fitted ",
         "model or sim_surv()", call. = FALSE))
})
rm(.w)

# results that are not model classes: anova(), and predict() of a term_value() table
for (.w in list(list(SurvXTermValue, "term_value()"), list(SurvXModelGuide, "model_guide()"), list(SurvXCausalForest, "causal_forest()"))) local({
  lab <- .w[[2L]]
  S7::`method<-`(.undef_generic(c("stats", "anova", "object")), .w[[1L]], value = function(object, ...)
    stop("anova() is not defined for the result of ", lab, "; it compares nested regression models", call. = FALSE))
})
S7::`method<-`(.undef_generic(c("stats", "simulate", "object")), SurvXTermValue, value = function(object, nsim = 1, seed = NULL, ...)
  stop("simulate() is not defined for the result of term_value(), a table of changes; use simulate() of the model itself", call. = FALSE))
S7::`method<-`(.undef_generic(c("stats", "predict", "object")), SurvXTermValue, value = function(object, ...)
  stop("predict() is not defined for the result of term_value(), a table of changes; use predict() of the model itself", call. = FALSE))
rm(.w)

# the same for the results of class S3 (tests, tables of a forest, decision curves); registered in NAMESPACE
.sx_no_model <- function(generic) {
  force(generic)
  function(object, ...) stop(generic, "() is not defined for an object of class '", class(object)[1L], "', which is a table of ",
                             "results and not a regression model; use print() and the elements of the object", call. = FALSE)
}
.no_vcov <- .sx_no_model("vcov")
.no_confint <- .sx_no_model("confint")
.no_logLik <- .sx_no_model("logLik")
.no_predict <- .sx_no_model("predict")
.no_simulate <- .sx_no_model("simulate")
.no_anova <- .sx_no_model("anova")
.no_coef <- .sx_no_model("coef")
.no_residuals <- .sx_no_model("residuals")
.no_nobs <- .sx_no_model("nobs")
.no_plot <- function(x, ...) stop("plot() is not defined for an object of class '", class(x)[1L], "', which is one number with its interval; use print(), or plot() of roc_curve() for ",
                                  "the discrimination at a time", call. = FALSE)
.no_as_data_frame <- function(x, ...) stop("as.data.frame() is not defined for the result of a test; take its elements, e.g. $statistic and $p.value",
                                           call. = FALSE)
