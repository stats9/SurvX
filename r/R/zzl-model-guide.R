# model_guide() (design note docs/R9_MODEL_GUIDE_DESIGN.md, sections 1-5): the question (goal, estimand) is asked, never read from
# the data; the result is a route (non-parametric, semiparametric, parametric, flexible parametric) with the rule and the evidence,
# a table of every model of the package for that question with the calls to run, the family step of a parametric model, and the checks
# that were run. Orchestration only: every fit and every number comes from a public function (project rule 1).
# Sources: Latimer (2011, 2013) = NICE DSU TSD 14; Rutherford et al. (2020) = NICE DSU TSD 21; Austin, Lee and Fine (2016), Table 3;
# Austin and Fine (2017); Latouche et al. (2013); Andersen et al. (2012); Cox et al. (2007); Burnham and Anderson (2004); Berk et al. (2013).

SurvXModelGuide <- S7::new_class("SurvXModelGuide", package = "SurvX",
  properties = list(
    settings = S7::class_any,         # what was run: resolved arguments, versions, seed (methods_used()), or NULL
    model_call = S7::class_any,
    call_formula = S7::class_any,      # the formula and the data (complete cases of the variables used) the figures are drawn from
    call_data = S7::class_any,
    goal = S7::class_character,
    estimand = S7::class_character,    # "rate", "risk" or "both" (competing events), or "none" (one event type)
    cause = S7::class_integer,
    K = S7::class_integer,             # number of event types
    n = S7::class_integer,
    alpha = S7::class_numeric,         # level the user gave to the test of proportional hazards (no source fixes it)
    profile = S7::class_any,           # data.frame(item, value): what the data contain
    route = S7::class_any,             # data.frame: route, verdict, rule, because
    models = S7::class_any,            # data.frame: model, role, why, source, check, call
    families = S7::class_any,          # parametric families fitted (family step), or NULL
    nested = S7::class_any,            # likelihood-ratio tests of nested families, or NULL
    checks = S7::class_any,            # tests of proportional hazards of the fits that were made, or NULL
    scan = S7::class_any,              # the ModelScan of scan = TRUE, or NULL
    comparison = S7::class_any,        # the ModelComparison of compare = TRUE, or NULL
    direct = S7::class_any,            # the directcif step (competing events, estimand "risk" or "both"), or NULL
    fits = S7::class_list,             # the parametric fits of the family step (for hazard_plot())
    horizon = S7::class_numeric,
    times = S7::class_numeric,
    advice = S7::class_character,      # how to report the result (Latouche et al. 2013; Austin and Fine 2017; TSD 14)
    notes = S7::class_character,
    seed = S7::class_integer,
    rng = S7::class_character
  ))

# shape of the hazard of each family (TSD 14, sec. 3, p. 19; Cox et al. 2007 for the generalized gamma; Royston and Parmar 2002)
.mg_shape <- c(exponential = "constant", weibull = "monotone", gompertz = "monotone", lognormal = "non-monotone, long tail",
               loglogistic = "non-monotone, long tail", gengamma = "monotone, bathtub or arc-shaped",
               rp2 = "flexible (spline)", rp3 = "flexible (spline)", rp4 = "flexible (spline)")
.mg_specs <- list(exponential = list("exponential", NULL), weibull = list("weibull", NULL), gompertz = list("gompertz", NULL),
                  lognormal = list("lognormal", NULL), loglogistic = list("loglogistic", NULL), gengamma = list("gengamma", NULL),
                  rp2 = list("rp", 2L), rp3 = list("rp", 3L), rp4 = list("rp", 4L))

# What each function accepts, found by fitting it with every feature of the formula (test-model-guide.R repeats the probe, so the
# table cannot drift from the functions). km(), aj(), turnbull(), rmtl(), hazard_np() and landmark() with one event type get the formula of .mg_group_formula(), without these terms; rmst() gets
# the times and the status. A feature absent from a row is not applicable and never excludes the function.
.mg_caps <- list(
  single = list(
    km = c(entry = FALSE, interval = FALSE),
    hazard_np = c(entry = TRUE, cluster = TRUE, strata = TRUE, offset = TRUE, frailty = TRUE, interval = FALSE),
    cox = c(entry = TRUE, cluster = TRUE, strata = TRUE, offset = TRUE, frailty = TRUE, interval = FALSE),
    parsurv = c(entry = TRUE, cluster = TRUE, strata = TRUE, offset = TRUE, frailty = TRUE, interval = TRUE),
    cure = c(entry = TRUE, cluster = TRUE, strata = FALSE, offset = FALSE, frailty = FALSE, interval = FALSE),
    rmst = c(entry = FALSE, interval = FALSE),
    landmark = c(entry = TRUE, interval = FALSE),
    causal_forest = c(entry = FALSE, cluster = FALSE, strata = FALSE, offset = FALSE, frailty = FALSE, interval = FALSE),
    turnbull = c(entry = FALSE, interval = TRUE),
    rforest = c(entry = TRUE, cluster = FALSE, strata = FALSE, offset = FALSE, frailty = FALSE, interval = FALSE),
    pseudo_glm = c(entry = FALSE, cluster = TRUE, strata = FALSE, offset = TRUE, frailty = FALSE, interval = FALSE)),
  competing = list(
    aj = c(entry = TRUE, cluster = TRUE, strata = TRUE, offset = TRUE, frailty = TRUE),
    csc = c(entry = TRUE, cluster = TRUE, strata = TRUE, offset = TRUE, frailty = FALSE),
    fg = c(entry = TRUE, cluster = TRUE, strata = TRUE, offset = TRUE, frailty = TRUE),
    directcif = c(entry = TRUE, cluster = TRUE, strata = TRUE, offset = TRUE, frailty = FALSE),
    cifreg_binom = c(entry = FALSE, cluster = TRUE, strata = FALSE, offset = TRUE, frailty = FALSE),
    pseudo_glm = c(entry = FALSE, cluster = TRUE, strata = FALSE, offset = TRUE, frailty = FALSE),
    rmtl = c(entry = TRUE, cluster = TRUE, strata = TRUE, offset = TRUE, frailty = TRUE),
    landmark = c(entry = TRUE, cluster = FALSE, strata = TRUE, offset = TRUE, frailty = FALSE),
    fg_path = c(entry = TRUE, cluster = TRUE, strata = TRUE, offset = TRUE, frailty = FALSE),
    rforest = c(entry = TRUE, cluster = FALSE, strata = FALSE, offset = FALSE, frailty = FALSE),
    hazard_np = c(entry = TRUE, cluster = TRUE, strata = TRUE, offset = TRUE, frailty = TRUE)))

# the table of models: roles for the four goals (effect, prediction, extrapolation, description): R recommended, A alternative,
# N not for this question. `type`: "rate" or "risk" (the estimand a competing-events model answers), or "" (one event type).
.mg_row <- function(model, roles, why, source, check = "", type = "") {
  list(model = model, roles = stats::setNames(strsplit(roles, "")[[1L]], c("effect", "prediction", "extrapolation", "description")),
       why = why, source = source, check = check, type = type)
}

.mg_registry <- function(K) {
  tsd14 <- "TSD 14 (Latimer 2011)"; tsd21 <- "TSD 21 (Rutherford et al. 2020)"; aus <- "Austin et al. (2016), Table 3"
  if (K == 1L) list(
    .mg_row("km", "ANNR", "observed survival curve, no model; stops at the last follow-up, so it cannot extrapolate", paste0(tsd14, ", sec. 3.5")),
    .mg_row("hazard_np", "NNAR", "smoothed observed hazard: the shape every parametric family has to follow; plot hazards, observed and fitted", paste0(tsd21, ", sec. 7 (I)")),
    .mg_row("cox", "RRNA", "proportional hazards regression; with several arms use it only if the log-cumulative-hazard plot supports proportionality", paste0(tsd14, ", sec. 5 item 5"), "ph_test(), link_test(), cum_resid_test()"),
    .mg_row("parsurv", "AARR", "parametric families compared by AIC and BIC; the model to extrapolate with and to describe smooth curves", paste0(tsd14, ", sec. 5 item 3"), "AIC of the families (goal = \"extrapolation\" or \"description\" compares them), hazard_plot()"),
    .mg_row("cure", "NNAN", "only if cure is plausible: the gain comes from background mortality, not from the cure structure, and the cure fraction is very uncertain", paste0(tsd21, ", sec. 7 (XI)"), "plateau of the Kaplan-Meier curve"),
    .mg_row("turnbull", "NNNN", "event times known only to lie in intervals (recommended when the data are interval-censored)", "scope of the function"),
    .mg_row("rmst", "ANNA", "restricted mean survival time: no proportional hazards needed; parametric models are preferred to restricted means for extrapolation unless the data are almost complete", paste0(tsd14, ", sec. 5 item 2")),
    .mg_row("pseudo_glm", "AANN", "regression for the survival probability or restricted mean at fixed times, no proportional hazards", "sx_references(\"pseudo_glm\")"),
    .mg_row("landmark", "NANN", "dynamic prediction at landmark times; justify the landmarks and show the sensitivity to them", paste0(tsd21, ", sec. 7 (IX)")),
    .mg_row("rforest", "NANN", "no model form: prediction with many or interacting covariates", "sx_references(\"rforest\")"),
    .mg_row("causal_forest", "ANNN", "heterogeneity of the effect of a two-valued treatment", "sx_references(\"causal_forest\")"),
    .mg_row("aj", "NNNN", "competing events only", "scope of the function"), .mg_row("csc", "NNNN", "competing events only", "scope of the function"),
    .mg_row("fg", "NNNN", "competing events only", "scope of the function"), .mg_row("directcif", "NNNN", "competing events only", "scope of the function"),
    .mg_row("cifreg_binom", "NNNN", "competing events only", "scope of the function"), .mg_row("rmtl", "NNNN", "competing events only", "scope of the function"),
    .mg_row("fg_path", "NNNN", "competing events only", "scope of the function"))
  else list(
    .mg_row("aj", "AANR", "cumulative incidence of every cause without a model; never one minus Kaplan-Meier, which overestimates the incidence", aus, "", "risk"),
    .mg_row("csc", "RRRA", "cause-specific hazards, one model per cause (semiparametric, or with a parametric baseline for extrapolation): the question about rates and aetiology", aus, "ph_test() for every cause", "rate"),
    .mg_row("fg", "RRAN", "subdistribution hazard model: the question about incidence and prognosis", aus, "ph_test() (subdistribution proportional hazards)", "risk"),
    .mg_row("directcif", "AARA", "parametric cumulative incidence of every cause, smooth and extrapolating", "Jeong and Fine (2006, 2007)", "sum of the cumulative incidences at the horizon", "risk"),
    .mg_row("cifreg_binom", "AANN", "effects on the cumulative incidence itself at chosen times, no proportional hazards; with exposure = a categorical variable, risk ratios for all causes together, whose risks add up to less than 1",
            "Scheike et al. (2008); Tanaka and Scheike (2026)", "effects equal at several times: the Wald tests printed with exposure = , constant = FALSE", "risk"),
    .mg_row("pseudo_glm", "AANA", "regression for the cumulative incidence or restricted mean time lost at fixed times", "sx_references(\"pseudo_glm\")", "", "risk"),
    .mg_row("rmtl", "ANNA", "restricted mean time lost to one cause, no proportional hazards", "sx_references(\"rmtl\")", "", "risk"),
    .mg_row("landmark", "NANN", "dynamic prediction at landmark times; justify the landmarks and show the sensitivity to them", paste0(tsd21, ", sec. 7 (IX)"), "", "risk"),
    .mg_row("fg_path", "AANN", "many candidate covariates: the penalty chooses the terms", "sx_references(\"fg_path\")", "", "risk"),
    .mg_row("rforest", "NANN", "competing-risks forest: no model form", "sx_references(\"rforest\")", "", "risk"),
    .mg_row("hazard_np", "NNAA", "smoothed cause-specific hazards: the shape a parametric model has to follow", paste0(tsd21, ", sec. 7 (I)"), "", "rate"),
    .mg_row("km", "NNNN", "one minus the Kaplan-Meier curve overestimates the incidence when events compete", aus),
    .mg_row("cox", "NNNN", "use csc(): one model per cause (other events are not ignorable censoring for the incidence)", aus),
    .mg_row("parsurv", "NNNN", "use csc(baseline = ), which fits every cause", "scope of the function"),
    .mg_row("cure", "NNNN", "one event type only", "scope of the function"), .mg_row("turnbull", "NNNN", "one event type only", "scope of the function"),
    .mg_row("rmst", "NNNN", "one event type only: use rmtl()", "scope of the function"), .mg_row("causal_forest", "NNNN", "one event type only", "scope of the function"))
}

.mg_feature_words <- c(entry = "delayed entry", interval = "interval-censored times", cluster = "cluster()", strata = "strata()", offset = "offset()", frailty = "frailty()")
# the features of the formula that a model must accept
.mg_features <- function(f) {
  has <- function(v) !is.null(v) && length(v) > 0L
  c(entry = has(f$entry), interval = has(f$time2), cluster = has(f$cluster), strata = has(f$strata),
    offset = has(f$offset) && any(f$offset != 0), frailty = has(f$frailty))
}

# what to do about the covariates whose effect is not proportional (rows of the checks with an adjusted p-value below alpha): numeric
# covariates can have an effect that changes with time (tt(), or a covariate in the shape of the parametric model), categorical ones can
# be strata; terms that are not a column of the data (interactions, transformations) are left to the user
.mg_relax <- function(formula, data, checks, alpha) {
  bad <- unique(checks$term[!is.na(checks$p_holm) & .sx_cmp("lt", checks$p_holm, alpha)])
  lab <- attr(stats::terms(formula), "term.labels")
  one <- lab[lab %in% names(data)]
  one <- one[!vapply(one, function(v) any(vapply(setdiff(lab, v), function(l) v %in% all.vars(str2lang(l)), logical(1))), logical(1))]
  number <- vapply(one, function(v) is.numeric(data[[v]]), logical(1))
  num <- one[number & one %in% bad]
  fac <- one[!number & vapply(one, function(v) any(paste0(v, if (is.logical(data[[v]])) "TRUE" else levels(factor(data[[v]]))) %in% bad), logical(1))]
  if (!length(setdiff(lab[!grepl("^(strata|cluster|frailty)[(]", lab)], fac))) fac <- character()     # nothing would be left to estimate
  # a categorical variable (or a number with two values) of which cifreg_binom(exposure = ) can estimate the effect at chosen times
  two <- one[!number | vapply(one, function(v) length(unique(data[[v]][!is.na(data[[v]])])) == 2L, logical(1))]
  hit <- vapply(two, function(v) any((if (is.numeric(data[[v]])) v else paste0(v, if (is.logical(data[[v]])) "TRUE" else levels(factor(data[[v]])))) %in% bad), logical(1))
  list(terms = bad, num = num, fac = fac, exposure = if (any(hit)) two[hit][1L])
}
# the formula without the covariate v (a term of its own)
.mg_without <- function(formula, v) {
  walk <- function(e) {
    if (is.name(e) && identical(as.character(e), v)) return(NULL)
    if (is.call(e) && identical(e[[1L]], as.name("+")) && length(e) == 3L) {
      a <- walk(e[[2L]]); b <- walk(e[[3L]])
      return(if (is.null(a)) b else if (is.null(b)) a else call("+", a, b))
    }
    e
  }
  r <- walk(formula[[3L]])
  formula[[3L]] <- if (is.null(r)) 1 else r
  formula
}
# rule G3 with competing events and the risk asked: subdistribution hazards that are not proportional have no single ratio to report, so
# the model of the incidence at chosen times comes first, unless the formula has what it cannot take
.mg_binom_first <- function(K, goal, features, relax)
  K > 1L && goal == "effect" && !is.null(relax$fg) && !any(features[c("entry", "strata", "frailty")])
# the formula with the covariates `fac` as strata()
.mg_stratified <- function(formula, fac) {
  walk <- function(e) {
    if (is.name(e) && as.character(e) %in% fac) return(call("strata", e))
    if (is.call(e) && identical(e[[1L]], as.name("+"))) for (i in seq_along(e)[-1L]) e[[i]] <- walk(e[[i]])
    e
  }
  formula[[3L]] <- walk(formula[[3L]])
  formula
}
# the same in words, for one model
.mg_relax_text <- function(model, relax, ph, goal, tt_ok) {
  v <- function(x) paste(x, collapse = ", ")
  what <- c(if (length(relax$fac)) paste0("the call below is stratified by ", v(relax$fac), " (no hazard ratio of its own then", if (goal == "effect") paste0("; if its effect is the question, use ", if (model == "cox") "rmst()" else "cifreg_binom()", " or pseudo_glm()"), ")"),
            if (length(relax$num)) {
              if (model != "cox") paste0("the hazard ratio of ", v(relax$num), " is an average over the follow-up; cifreg_binom() and pseudo_glm() give effects at chosen times without this assumption")
              else if (goal == "effect" && tt_ok) paste0("the call below lets the effect of ", v(relax$num), " change with time; tt_effect(fit, times = ) then gives the hazard ratio at chosen times")
              else paste0("in the parsurv() call the effect of ", v(relax$num), " changes with time", if (tt_ok) " (predict() is not available with tt() in cox())")
            },
            if (!length(relax$fac) && !length(relax$num)) paste0("stratify", if (model == "cox") ", add a time-varying effect (tt())", ", or use a measure that needs no proportionality"))
  paste0(" [proportional hazards not supported for ", v(relax$terms), " at alpha = ", format(ph$alpha), " (smallest Holm-adjusted p = ", format(signif(ph$p, 3L)), "): ", paste(what, collapse = "; "), "]")
}

# rule G3 with one event type and the prediction asked: cox() with tt() has no predict(), so the model whose effects change with time and
# that predicts, the flexible parametric one, comes first (TSD 21, sec. 3.2; Royston and Parmar 2002), unless it does not take the data
.mg_flex_first <- function(K, goal, features, relax) {
  cp <- .mg_caps$single$parsurv; need <- names(features)[features]
  K == 1L && goal == "prediction" && length(relax$cox$num) > 0L && all(vapply(need, function(ft) !ft %in% names(cp) || cp[[ft]], logical(1)))
}
# the baseline and the shape parameter of parsurv() on which covariates act: families without one, and no family chosen, take the spline
.mg_bent_family <- function(fam) if (is.null(fam) || fam %in% c("exponential", "pwexp")) "rp3" else fam
.mg_bent_par <- function(fam) if (startsWith(fam, "rp")) "gamma1" else if (fam %in% c("weibull", "gompertz")) "shape" else "scale"

.mg_models <- function(K, goal, estimand, p, plateau, features, ph_fail = NULL, relax = list()) {
  rows <- .mg_registry(K)
  caps <- .mg_caps[[if (K == 1L) "single" else "competing"]]
  binom <- .mg_binom_first(K, goal, features, relax)
  flex <- .mg_flex_first(K, goal, features, relax)
  out <- lapply(rows, function(r) {
    role <- c(R = "recommended", A = "alternative", N = "not for this question")[[unname(r$roles[goal])]]
    why <- r$why
    if (binom && r$model == "cifreg_binom") {
      role <- "recommended"
      why <- paste0(why, " [subdistribution hazards are not proportional for ", paste(relax$fg$terms, collapse = ", "), ", so one subdistribution hazard ratio does not describe the effect on the incidence]")
    }
    if (binom && r$model == "fg") role <- "alternative"
    if (flex && r$model == "parsurv") role <- "recommended"
    if (flex && r$model == "cox") role <- "alternative"
    if (r$model == "cox" && K == 1L && goal == "extrapolation") why <- "a semiparametric model has no baseline beyond the last event: it cannot extrapolate"
    if (r$model == "cure" && K == 1L && isTRUE(plateau) && role == "not for this question") role <- "alternative"     # as the route (rule G6)
    # interval-censored times: parsurv() is the regression model for them, turnbull() the curve, which stops at the last interval
    if (K == 1L && isTRUE(features[["interval"]]) && (r$model == "parsurv" || r$model == "turnbull" && goal != "extrapolation")) role <- "recommended"
    if (K == 1L && isTRUE(features[["interval"]]) && r$model == "turnbull") why <- "survival curve by group from event times known only to lie in intervals; no effect of a covariate"
    if (r$model == "cure" && K == 1L && goal == "extrapolation" && !isTRUE(plateau)) {
      role <- "not for this question"; why <- "the Kaplan-Meier curve does not level off (no plateau in the last fifth of the follow-up with at least 10% event-free), so there is nothing for a cure fraction to describe"
    }
    if (K > 1L && nzchar(r$type) && estimand != "both" && r$type != estimand && role == "recommended") {
      role <- "alternative"; why <- paste0(why, " (answers the other question: the estimand asked is the ", estimand, ")")
    }
    if (K > 1L && r$model == "fg_path" && p == 0L) role <- "not for this question"
    if (role != "not for this question") {
      cp <- caps[[r$model]]
      need <- names(features)[features]
      bad <- need[vapply(need, function(ft) ft %in% names(cp) && !cp[[ft]], logical(1))]
      if (length(bad)) {
        role <- "not for this data"
        why <- paste0("does not accept ", paste(.mg_feature_words[bad], collapse = ", "), ", which your formula has; ", why)
      } else if (p == 0L && r$model %in% c(if (!isTRUE(features[["offset"]])) c("cox", "csc", "fg"), "rforest")) {
        role <- "not for this data"; why <- paste0("needs at least one covariate, and your formula has none; ", why)
      }
    }
    if (role %in% c("recommended", "alternative") && !is.null(relax[[r$model]]))
      why <- paste0(why, .mg_relax_text(r$model, relax[[r$model]], ph_fail, goal, !isTRUE(features[["frailty"]])))
    if (role %in% c("recommended", "alternative") && r$model == "parsurv" && length(relax$cox$num))
      why <- paste0(why, " [in the call below the effect of ", paste(relax$cox$num, collapse = ", "), " changes with time: it acts on the shape of the hazard too]")
    data.frame(model = r$model, role = role, why = why, source = r$source, check = r$check, stringsAsFactors = FALSE)
  })
  tab <- do.call(rbind, out)
  tab[order(match(tab$role, c("recommended", "alternative", "not for this data", "not for this question"))), , drop = FALSE]
}

# typical covariate values (numeric: mean; factor or text: first level, as in the model matrix; logical: FALSE) for the predicted curves of the family step
.mg_typical <- function(formula, data) {
  v <- setdiff(all.vars(formula[[3L]]), c(".", "Event"))
  v <- intersect(v, names(data))
  nd <- lapply(v, function(nm) {
    x <- data[[nm]]
    if (is.numeric(x)) .sx_colmeans(matrix(x, ncol = 1L)) else if (is.factor(x)) factor(levels(x)[1L], levels = levels(x)) else if (is.logical(x)) FALSE else levels(factor(x))[1L]
  })
  if (!length(v)) return(data.frame(row = 1))              # no covariates: every subject is the typical one
  names(nd) <- v
  as.data.frame(nd, stringsAsFactors = FALSE)
}

# the formula with the response made 0/1 for one cause (competing events), the other events being censored: the status as Event() reads it
# (numbers, a factor, TRUE/FALSE, arguments in any order) goes into the column .mg_s of the data
.mg_cause_formula <- function(formula) {
  lhs <- match.call(Event, formula[[2L]]); lhs$status <- as.name(".mg_s")
  formula[[2L]] <- lhs
  formula
}

.mg_family_step <- function(formula, data, K, cause, times_all, events, status) {
  f1 <- formula
  if (K > 1L) { f1 <- .mg_cause_formula(formula); data$.mg_s <- as.integer(status == cause) }
  nd <- tryCatch(.mg_typical(f1, data), error = function(e) NULL)
  fits <- list(); rows <- list()
  for (b in names(.mg_specs)) {
    sp <- .mg_specs[[b]]
    m <- tryCatch(suppressWarnings(if (is.null(sp[[2L]])) parsurv(f1, data, baseline = sp[[1L]]) else parsurv(f1, data, baseline = sp[[1L]], df = sp[[2L]])),
                  error = function(e) e)
    if (inherits(m, "error")) {
      rows[[b]] <- data.frame(family = b, hazard = .mg_shape[[b]], npar = NA_integer_, loglik = NA_real_, aic = NA_real_, bic = NA_real_,
                              converged = NA, note = conditionMessage(m), stringsAsFactors = FALSE)
      next
    }
    fits[[b]] <- m
    k <- as.integer(attr(stats::logLik(m), "df"))                 # with frailty(): its variance is a parameter too
    ic <- .sx_ic(m@loglik, k, events)
    rows[[b]] <- data.frame(family = b, hazard = .mg_shape[[b]], npar = k, loglik = m@loglik, aic = ic$aic, bic = ic$bic,
                            converged = as.logical(m@converged), note = "", stringsAsFactors = FALSE)
  }
  tab <- do.call(rbind, rows); rownames(tab) <- NULL
  ok <- !is.na(tab$aic)
  tab$d_aic <- NA_real_
  if (any(ok)) tab$d_aic[ok] <- .sx_ew("sub", tab$aic[ok], min(tab$aic[ok]))
  # a difference of AIC of 2 or less: both models have substantial support (Burnham and Anderson 2004)
  # and about 4-7 considerably less support, above 10 essentially none (Burnham and Anderson 2004, Table 1 and p. 271)
  tab$support <- ifelse(ok, ifelse(.sx_cmp("le", tab$d_aic, 2), "substantial", ifelse(.sx_cmp("le", tab$d_aic, 10), "less", "essentially none")), NA_character_)
  S <- matrix(NA_real_, nrow(tab), length(times_all), dimnames = list(tab$family, paste0("S(", vapply(times_all, format, ""), ")")))
  for (b in names(fits)) {
    s <- tryCatch(suppressWarnings(as.matrix(predict(fits[[b]], newdata = nd, times = times_all, type = "survival"))[1L, ]), error = function(e) NULL)
    if (!is.null(s) && length(s) == length(times_all)) S[b, ] <- s
  }
  list(table = cbind(tab, as.data.frame(S, check.names = FALSE)), fits = fits)
}

# The directcif step (estimand "risk" or "both"): the parametric cumulative incidence of every cause, joint likelihood of all causes
# (Jeong and Fine 2006, 2007), with the baselines of directcif() and the links PH and PO; AIC and BIC as for the families (the BIC counts
# the events of all causes, since the likelihood is that of all causes). The incidences of all causes of a typical subject must add up to
# at most 1 at the horizon: a sum above 1 means that the model is not a possible distribution there.
# the constrained estimation gives the other causes a conditional distribution of the time (cond): the modified logistic cannot follow a timing close to exponential, its steepness runs to minus infinity and the fit does not converge; the
# Weibull can, so both are fitted (the cause of interest keeps the baseline)
.mg_direct_specs <- unlist(lapply(list(c("joint", ""), c("constrained", "logistic"), c("constrained", "weibull")), function(e) lapply(
  list(c("gompertz", "PH"), c("gompertz", "PO"), c("gompertz3", "PH"), c("gompertz3", "PO"), c("weibull", "PH"), c("weibull", "PO"),
       c("mix_weibull", "PH"), c("mix_weibull", "PO"), c("logistic3", "PH"), c("logistic3", "PO"), c("spline", "PH"), c("spline", "PO")),
  function(b) c(b, e))), recursive = FALSE)
.mg_direct_step <- function(formula, data, K, cause, times_all, events) {
  nd <- tryCatch(.mg_typical(formula, data), error = function(e) NULL)
  hz <- max(times_all)
  rows <- lapply(.mg_direct_specs, function(sp) {
    m <- tryCatch(suppressWarnings(if (nzchar(sp[4L])) directcif(formula, data, baseline = sp[1L], link = sp[2L], estimation = sp[3L], cond = sp[4L], cause = cause)
                                   else directcif(formula, data, baseline = sp[1L], link = sp[2L], estimation = sp[3L], cause = cause)), error = function(e) e)
    r <- data.frame(baseline = sp[1L], link = sp[2L], estimation = sp[3L], cond = sp[4L], npar = NA_integer_, loglik = NA_real_, aic = NA_real_, bic = NA_real_, converged = NA,
                    cif_horizon = NA_real_, sum_horizon = NA_real_, note = "", stringsAsFactors = FALSE)
    if (inherits(m, "error")) { r$note <- conditionMessage(m); return(r) }
    ic <- .sx_ic(m@loglik, length(m@coefficients), events)
    r$npar <- length(m@coefficients); r$loglik <- m@loglik; r$aic <- ic$aic; r$bic <- ic$bic; r$converged <- as.logical(m@converged)
    cf <- vapply(seq_len(K), function(k) tryCatch(as.numeric(suppressWarnings(predict(m, newdata = nd, times = hz, cause = k))[1L, 1L]), error = function(e) NA_real_), numeric(1))
    r$cif_horizon <- cf[cause]; r$sum_horizon <- if (anyNA(cf)) NA_real_ else .sx_reduce("sum", cf)
    r
  })
  tab <- do.call(rbind, rows)
  # the difference of AIC is taken inside each estimation and form of the other causes: the constrained likelihood has a restricted parameter space
  tab$d_aic <- NA_real_
  grp <- paste(tab$estimation, tab$cond)
  for (e in unique(grp)) {
    i <- grp == e & !is.na(tab$aic)
    if (any(i)) tab$d_aic[i] <- .sx_ew("sub", tab$aic[i], min(tab$aic[i]))
  }
  ok <- !is.na(tab$aic)
  tab$support <- ifelse(ok, ifelse(.sx_cmp("le", tab$d_aic, 2), "substantial", ifelse(.sx_cmp("le", tab$d_aic, 10), "less", "essentially none")), NA_character_)
  tab$valid <- ifelse(is.na(tab$sum_horizon), NA, .sx_cmp("le", tab$sum_horizon, 1 + 1e-8))
  rownames(tab) <- NULL
  tab
}

# nested pairs only (Burnham-Anderson and TSD 14, sec. 3.3: the likelihood-ratio test is not for different distributions): inside the
# generalized gamma the Weibull is Q = 1, the log-normal Q = 0 (an interior point) and the exponential Q = 1 with scale 1 (Cox et al.
# 2007, sec. 2; Prentice 1974); the exponential is the Weibull with shape 1.
.mg_nested <- function(tab) {
  tab <- tab[tab$family %in% c("exponential", "weibull", "gompertz", "lognormal", "loglogistic", "gengamma"), , drop = FALSE]
  ll <- stats::setNames(tab$loglik, tab$family)
  ok <- stats::setNames(!is.na(tab$loglik) & tab$converged %in% TRUE, tab$family)
  pairs <- list(c("gengamma", "weibull", 1), c("gengamma", "lognormal", 1), c("gengamma", "exponential", 2), c("weibull", "exponential", 1))
  rows <- lapply(pairs, function(pp) {
    big <- pp[1L]; small <- pp[2L]; df <- as.numeric(pp[3L])
    r <- data.frame(larger = big, smaller = small, df = df, statistic = NA_real_, p = NA_real_, note = "", stringsAsFactors = FALSE)
    if (!(ok[[big]] && ok[[small]])) { r$note <- "a model did not converge"; return(r) }
    if (.sx_cmp("lt", ll[[big]], .sx_ew("sub", ll[[small]], 1e-6))) { r$note <- "the larger model has the smaller likelihood (not converged to the maximum)"; return(r) }
    t <- .sx_lr(ll[[big]], ll[[small]], df)
    r$statistic <- t$stat; r$p <- t$p
    r
  })
  do.call(rbind, rows)
}

# tests of proportional hazards of the models that answer the question (E3: check it for both models; Latouche et al. 2013)
.mg_checks <- function(formula, data, K, estimand, cause) {
  out <- list(); notes <- character(); fg_fit <- NULL
  one <- function(label, expr) {
    ph <- tryCatch(ph_test(expr), error = function(e) e)
    if (inherits(ph, "error")) { notes <<- c(notes, paste0("proportional hazards of ", label, " not tested: ", conditionMessage(ph))); return(NULL) }
    t <- as.data.frame(ph)
    t <- t[t$term != "GLOBAL", , drop = FALSE]
    data.frame(model = label, cause = if (label == "fg()") cause else t$cause, term = t$term, chisq = t$chisq, df = t$df, p = t$p, stringsAsFactors = FALSE)
  }
  fit_try <- function(label, call) {
    m <- tryCatch(suppressWarnings(call), error = function(e) e)
    if (inherits(m, "error")) { notes <<- c(notes, paste0(label, " not fitted for the check: ", conditionMessage(m))); return(NULL) }
    m
  }
  if (K == 1L) {
    m <- fit_try("cox()", cox(formula, data)); if (!is.null(m)) out$cox <- one("cox()", m)
  } else {
    if (estimand %in% c("rate", "both")) { m <- fit_try("csc()", csc(formula, data)); if (!is.null(m)) out$csc <- one("csc()", m) }
    if (estimand %in% c("risk", "both")) { m <- fit_try("fg()", fg(formula, data, cause = cause)); if (!is.null(m)) out$fg <- one("fg()", m); fg_fit <- m }
  }
  r <- if (length(out)) do.call(rbind, out)
  # several tests are read together, so the verdict uses the p-values adjusted by the method of Holm (1979) over all of them
  if (!is.null(r)) { rownames(r) <- NULL; r$p_holm <- NA_real_; ok <- !is.na(r$p); if (any(ok)) r$p_holm[ok] <- .sx_p_holm(r$p[ok]) }
  list(table = r, notes = notes, fg = fg_fit)
}

# separate Fine-Gray models of all causes put no bound on the sum of their incidences (Austin et al. 2022): the share of the subjects for whom
# they add up to more than 1 at the horizon, as a sentence; NULL when there is none or a model cannot be fitted
.mg_fg_sum <- function(fit, formula, data, K, cause, horizon) {
  if (is.null(fit)) return(NULL)
  risk <- lapply(seq_len(K), function(k) tryCatch(suppressWarnings({
    m <- if (k == cause) fit else fg(formula, data, cause = k)
    as.double(stats::predict(m, times = horizon))
  }), error = function(e) NULL))
  if (any(vapply(risk, is.null, NA))) return(NULL)
  s <- risk[[1L]]
  for (r in risk[-1L]) s <- .sx_ew("add", s, r)
  s <- s[is.finite(s)]
  over <- .sx_cmp("gt", s, 1 + 1e-8)
  if (!any(over)) return(NULL)
  paste0("Separate fg() models of all causes give incidences that add up to more than 1 at time ", format(signif(horizon, 4L)), " for ", .mg_fmt(.sx_pct(.sx_ew("div", sum(over), length(s))), 3L),
         "% of the subjects (largest sum ", .mg_fmt(.sx_reduce("max", s), 3L), "), which is impossible (Austin et al. 2022): do not report absolute risks of several causes from them; ",
         "cifreg_binom(exposure = ) and directcif(estimation = \"constrained\") keep the sum below 1, and cif_coherent() repairs it.")
}

# the formula for the non-regression estimators: the first factor, text or logical covariate gives the groups, otherwise one group
.mg_group_formula <- function(formula, data) {
  v <- intersect(all.vars(formula[[3L]]), names(data))
  g <- v[vapply(v, function(nm) is.factor(data[[nm]]) || is.character(data[[nm]]) || is.logical(data[[nm]]), logical(1))]
  formula[[3L]] <- if (length(g)) as.name(g[1L]) else 1
  formula
}

# the call to run for each model, with the formula, the data name, the cause and the horizon of the user; <...> marks a value only the
# user knows
.mg_calls <- function(models, formula, data, data_name, K, cause, horizon, best_family, estimand, best_direct = NULL, extrapolate = FALSE, relax = list(), tt = FALSE, offset = FALSE) {
  fam_of <- function(b) b %||% "weibull"
  dp <- function(fm) paste(deparse(fm, width.cutoff = 500L), collapse = " ")
  ft <- dp(formula); gform <- dp(.mg_group_formula(formula, data))
  h <- format(signif(horizon, 4L)); cs <- if (K > 1L) paste0(", cause = ", cause) else ""
  D <- data_name
  loose <- function(m) dp(.mg_stratified(formula, relax[[m]]$fac))
  bent <- relax$cox$num
  # beyond the last event only a parametric baseline can be used
  par_csc <- if (extrapolate) paste0(", ", if (startsWith(fam_of(best_family), "rp")) paste0("baseline = \"rp\", df = ", substring(best_family, 3L)) else paste0("baseline = \"", fam_of(best_family), "\"")) else ""
  fam <- if (length(bent)) .mg_bent_family(best_family) else if (!is.null(best_family)) best_family else "weibull"
  bp <- if (startsWith(fam, "rp")) paste0("baseline = \"rp\", df = ", substring(fam, 3L)) else paste0("baseline = \"", fam, "\"")
  lhs <- formula[[2L]]
  lhs <- if (is.call(lhs) && identical(lhs[[1L]], as.name("Event"))) match.call(Event, lhs) else list(time = quote(time), status = quote(status))
  tm <- dp(lhs$time); st <- if (is.null(lhs$status)) paste0("rep(1, length(", tm, "))") else dp(lhs$status)
  call_of <- function(m) switch(m,
    km = paste0("km(", gform, ", data = ", D, ")"),
    hazard_np = paste0("hazard_np(", gform, ", data = ", D, ")"),
    aj = paste0("aj(", gform, ", data = ", D, ")"),
    cox = if (tt && length(bent)) paste0("cox(", loose("cox"), paste0(" + tt(", bent, ")", collapse = ""), ", data = ", D, ", tt = function(t) log(t))") else paste0("cox(", loose("cox"), ", data = ", D, ")"),
    csc = paste0("csc(", loose("csc"), ", data = ", D, par_csc, ")"),
    fg = paste0("fg(", loose("fg"), ", data = ", D, cs, ")"),
    parsurv = paste0("parsurv(", ft, ", data = ", D, ", ", bp, if (length(bent)) paste0(", anc = list(", .mg_bent_par(fam), " = ~ ", paste(bent, collapse = " + "), ")"), ")"),
    cure = paste0("cure(", ft, ", data = ", D, ")"),
    turnbull = paste0("turnbull(", gform, ", data = ", D, ")"),
    rmst = paste0("with(", D, ", rmst(", tm, ", ", st, ", tau = ", h, "))"),
    rmtl = paste0("rmtl(", gform, ", data = ", D, ", tau = ", h, cs, ")"),
    pseudo_glm = paste0("pseudo_glm(", ft, ", data = ", D, ", times = ", h, cs, ", type = \"", if (K > 1L) "cuminc" else "survival", "\")"),
    cifreg_binom = if (!is.null(relax$fg$exposure) && !offset) paste0("cifreg_binom(", dp(.mg_without(formula, relax$fg$exposure)), ", data = ", D, ", time = ", h, ", exposure = \"", relax$fg$exposure, "\")")
                   else paste0("cifreg_binom(", ft, ", data = ", D, ", time = ", h, cs, ")"),
    directcif = paste0("directcif(", ft, ", data = ", D, cs, if (!is.null(best_direct)) paste0(", baseline = \"", best_direct[1L], "\", link = \"", best_direct[2L], "\"", if (best_direct[3L] != "joint") paste0(", estimation = \"", best_direct[3L], "\", cond = \"", best_direct[4L], "\"") else "") else "", ")"),
    landmark = paste0("landmark(", if (K > 1L) ft else gform, ", data = ", D, ", landmarks = <landmark times>, horizon = ", h, ", model = \"", if (K > 1L) "fg" else "aj", "\"", cs, ")"),
    fg_path = paste0("fg_path(", ft, ", data = ", D, cs, ")"),
    rforest = paste0("rforest(", ft, ", data = ", D, ")"),
    causal_forest = paste0("causal_forest(", ft, ", data = ", D, ", treatment = <treatment column>, horizon = ", h, ")"),
    "")
  vapply(models, call_of, character(1))
}

# the route (design note section 5, rules G0-G7): one row per route with the verdict, the rule and the reason
.mg_route <- function(K, goal, estimand, extrap, interval, plateau, ph, alpha, fam, flex_first = FALSE) {
  rows <- list()
  add <- function(route, verdict, rule, because) rows[[length(rows) + 1L]] <<- data.frame(route = route, verdict = verdict, rule = rule, because = because, stringsAsFactors = FALSE)
  flex <- NA
  if (!is.null(fam)) {
    aw <- fam$aic[fam$family == "weibull"]
    ar <- fam$aic[startsWith(fam$family, "rp") & !is.na(fam$aic)]
    if (length(aw) == 1L && !is.na(aw) && length(ar)) flex <- .sx_cmp("gt", .sx_ew("sub", aw, min(ar)), 2)
  }
  failed <- !is.null(ph) && .sx_cmp("lt", ph$p, alpha)
  ph_txt <- if (is.null(ph)) "not tested" else paste0("smallest Holm-adjusted p = ", format(signif(ph$p, 3L)),
            if (failed) paste0(" < alpha = ", alpha) else paste0(" >= alpha = ", alpha))
  ph_say <- if (is.null(ph)) "proportional hazards not tested" else paste0("no evidence against proportional hazards (", ph_txt, ")")
  if (isTRUE(interval))
    add("parametric or non-parametric for interval-censored times", "recommended", "G6", "event times lie only in intervals: parsurv() (a parametric regression model) and turnbull() (a survival curve by group); cox(), km() and the other estimators need exact or right-censored times")
  if (isTRUE(interval) && goal %in% c("effect", "prediction") && !isTRUE(extrap)) {
    # no semiparametric model for such times in the package: the row above is the whole route
  } else if (goal == "extrapolation" || isTRUE(extrap)) {
    if (K > 1L && estimand == "risk")
      add("parametric", "recommended", "G1", "a cumulative incidence beyond the follow-up needs a parametric model: directcif(), or csc() with a parametric baseline")
    else
      add(if (isTRUE(flex)) "flexible parametric" else "parametric (standard family)", "recommended", if (isTRUE(flex)) "G1, G4" else "G1",
          paste0(if (isTRUE(extrap)) "the horizon is beyond the follow-up and a semiparametric model has no baseline beyond the last event"
                 else "the aim is extrapolation and a semiparametric model has no baseline beyond the last event",
                 if (isTRUE(flex)) "; a Royston-Parmar fit has an AIC more than 2 below the Weibull, so a standard family may not describe the observed hazard"
                 else if (isFALSE(flex)) "; the Weibull is within 2 of the best Royston-Parmar fit, so a standard family is not rejected by the data" else ""))
    add("semiparametric", "not for this question", "G1", "no baseline beyond the last event: it cannot extrapolate (TSD 14 sec. 5 items 2-3; TSD 21 sec. 7)")
    add("non-parametric", "not for this question", "G1", "the Kaplan-Meier and Aalen-Johansen curves stop at the last follow-up (TSD 14 sec. 3.5)")
  } else if (goal == "description") {
    add("non-parametric", "recommended", "G0", "observed curves and smoothed hazards with no model assumed (TSD 14 sec. 3.2; TSD 21 sec. 7 I)")
    add("parametric", "alternative", "G4", "smooth curves and a hazard function: compare the families (family step)")
  } else {
    if (failed && flex_first) {
      add("flexible parametric, with effects that change over time", "recommended", "G3", paste0("proportional hazards are not supported (", ph_txt, ") and the risk of new subjects is asked: a spline model whose covariate effects change with time gives it (TSD 21 sec. 3.2); cox() with tt() has no predict()"))
      add("semiparametric, with the proportionality relaxed", "alternative", "G3", "stratify, or use a measure at the horizon that needs no proportionality (pseudo_glm); a Cox model with constant effects can still predict well: compare it (compare = TRUE)")
    } else if (failed) {
      add("semiparametric, with the proportionality relaxed", "recommended", "G3", paste0("proportional hazards are not supported (", ph_txt, "): stratify, add a time-varying effect, or use a measure that needs no proportionality (", if (K == 1L) "rmst, pseudo_glm" else "cifreg_binom, rmtl, pseudo_glm", ")"))
      add("parametric or flexible parametric", "alternative", "G3", "a parametric model with the effect allowed to change over time (TSD 21 sec. 3.2)")
    } else if (goal == "effect") {
      add("semiparametric", "recommended", "G2", paste0("the effect of covariates within the follow-up is asked; ", ph_say, " (TSD 14 sec. 5 item 5)"))
      add("parametric", "alternative", "G4", "gives the baseline too, and smooth curves; compare the families")
    } else {
      add("semiparametric or parametric", "recommended", "G7", paste0("prediction within the follow-up: neither route is required by the aim, the data decide by cross-validation (compare = TRUE; TSD 14 sec. 3.4); ", ph_say))
    }
  }
  if (isTRUE(plateau) && K == 1L)
    add("cure model", "alternative", "G6", "the Kaplan-Meier curve levels off; use only if cure is plausible, and look at the cautions of TSD 21 sec. 7 (XI)")
  if (K > 1L) add(switch(estimand, rate = "cause-specific hazards", risk = "cumulative incidence (subdistribution or direct)", both = "both: cause-specific hazards and cumulative incidence"),
                  "recommended", "G5", paste0("the estimand asked is: ", estimand, " (Austin et al. 2016, Table 3; Austin and Fine 2017)"))
  r <- do.call(rbind, rows)
  r[order(match(r$verdict, c("recommended", "alternative", "not for this question"))), , drop = FALSE]
}

.mg_advice <- function(K, estimand, goal, extrap) {
  a <- character()
  if (K > 1L && estimand %in% c("risk", "both"))
    a <- c(a, "Say 'incidence' or 'probability' for the cumulative incidence and 'rate' for a hazard; a subdistribution hazard ratio gives the direction of the effect on the incidence, its size only approximately (Austin and Fine 2017).")
  if (K > 1L && estimand == "both")
    a <- c(a, "Report all cause-specific hazard ratios, the subdistribution hazard ratios of the event and of the competing event, check proportional hazards of both models, give the cumulative incidences of every cause by group, and read them together (Latouche et al. 2013).")
  if (K > 1L) a <- c(a, "Estimate the incidence with the cumulative incidence, never with one minus the Kaplan-Meier curve (Austin et al. 2016, Table 3).")
  if (goal == "extrapolation" || isTRUE(extrap))
    a <- c(a, "Show the Kaplan-Meier curve with the numbers at risk, the fitted and extrapolated survival and hazard of every plausible family, and present the alternatives as scenarios (TSD 14 sec. 5 items 4 and 11; TSD 21 sec. 7 I).")
  a
}

#' Guide to the choice of a model for a survival question
#'
#' @description
#' For a stated question (the aim and, with competing events, the estimand), \code{model_guide()} gives the \emph{route}
#' (non-parametric, semiparametric, parametric, flexible parametric) with the rule and the evidence, lists every model of the package
#' as recommended, alternative or not for that question and for the features of the data, each with its reason, its source and the call
#' to run; for a parametric model it fits the standard and the Royston-Parmar families and compares them; it runs the tests of
#' proportional hazards of the models that answer the question. It assists and does not decide: the aim and the estimand are asked
#' and never read from the data, and the result is a table of reasons, not a single best model.
#'
#' \strong{Use it when} it is not clear which function answers the question, whether the question calls for a semiparametric or a
#' parametric model, or before a parametric model is chosen for an extrapolation. \strong{Use something else when} candidate models
#' are to be ranked by prediction (\code{\link{model_scan}}), when given models are to be compared (\code{\link{compare_models}}), or
#' when one term of a model is to be judged (\code{\link{term_value}}).
#'
#' @param formula \code{Event(time, status) ~ covariates} (use \code{~ 1} for no covariates), or \code{Interval(left, right) ~ covariates}
#'   for interval-censored times. With competing events the status is 0 for censored and 1, 2, ... for the causes.
#' @param data the data frame.
#' @param goal the aim, always given: \code{"effect"} (the effect of a covariate or treatment), \code{"prediction"} (risk of new
#'   subjects), \code{"extrapolation"} (survival beyond the follow-up) or \code{"description"} (curves of the data).
#' @param estimand needed with competing events and ignored with one event type: \code{"rate"} (the cause-specific hazard: aetiology),
#'   \code{"risk"} (the cumulative incidence: incidence and prognosis) or \code{"both"}. The data cannot decide it (Austin et al.
#'   2016, Table 3; Andersen et al. 2012).
#' @param cause the cause of interest with competing events (default 1).
#' @param times the time points (positive, finite) at which the fitted families are compared (default: the quartiles of the event times).
#' @param horizon the time to which the model is to be used (default: the 90th percentile of the event times). A horizon beyond
#'   the follow-up is an extrapolation whatever the \code{goal}: the route, the models and the calls are then those of an extrapolation.
#' @param alpha the level at which the test of proportional hazards counts as evidence against proportionality (default 0.05).
#'   No source fixes it: it is your choice, and the p-value is always shown.
#' @param compare \code{TRUE} also compares, by cross-validation with \code{\link{compare_models}}, the semiparametric model, the best
#'   standard family and the best Royston-Parmar fit (the data decide for prediction inside the follow-up); default \code{FALSE}.
#' @param scan \code{TRUE} also runs \code{\link{model_scan}} (cross-validated ranking of many candidate models); default \code{FALSE}.
#' @param folds,seed,rng for \code{compare = TRUE} and \code{scan = TRUE}, as in \code{\link{compare_models}} and \code{\link{model_scan}} (\code{folds = 0}:
#'   \code{compare} without cross-validation; the scan needs at least 2).
#' @param depth,families for \code{scan = TRUE} only: how many and which models the scan tries, as in \code{\link{model_scan}}
#'   (\code{depth = "full"}: every form of model that can be ranked).
#'
#' @details
#' \strong{Route.} The rules, each with its source: G1, a horizon beyond the follow-up or smooth absolute curves need a parametric
#' model (a semiparametric model has no baseline beyond the last event); G2, inside the follow-up with the effect of covariates
#' the aim and proportional hazards supported, a semiparametric model; G3, proportional hazards not supported (the Holm-adjusted test at level
#' \code{alpha}): stratify, allow a time-varying effect, or use a measure without proportionality; with competing events, the risk
#' asked and the effect the aim, \code{\link{cifreg_binom}} then comes before \code{\link{fg}}, with the variable whose effect is not proportional as
#' its \code{exposure} when it is categorical; G4, a Royston-Parmar fit
#' clearly better than the Weibull (AIC more than 2 lower) means that a standard family may not describe the observed hazard; G5,
#' competing events: the estimand decides; G6, interval-censored data and a plateau; G7, prediction inside the follow-up: the
#' data decide, by cross-validation. See Latimer (2011, sec. 5-6), Rutherford et al. (2020, sec. 7), Austin et al. (2016) and Austin
#' and Fine (2017).
#'
#' \strong{Features of the data.} A model that does not accept a feature of the formula (delayed entry, interval censoring,
#' \code{cluster()}, \code{strata()}, \code{offset()}, \code{frailty()}) is listed as \dQuote{not for this data} with the reason, as are
#' the regression models when the formula has no covariates. For interval-censored times \code{\link{parsurv}} is the regression model and
#' \code{\link{turnbull}} gives curves by group. What
#' each function accepts was found by fitting it with each feature, and the test of the package repeats it.
#'
#' \strong{Data profile.} Subjects, events of every cause, censoring, number of coefficients, events per coefficient, follow-up,
#' delayed entry, interval censoring, clusters and ties. No threshold is applied to them: none is given in the sources.
#'
#' \strong{Family step} (\code{goal = "extrapolation"} or \code{"description"}, or a horizon beyond the follow-up). The exponential,
#' Weibull, Gompertz, log-normal, log-logistic and generalized gamma families and the Royston-Parmar family with 2, 3 and 4
#' degrees of freedom are fitted with \code{\link{parsurv}} (Latimer 2011, sec. 5 item 3; with competing events the cause of interest,
#' the other events being censored, which is the cause-specific hazard). AIC and BIC compare all of them (the BIC uses the number of
#' events); a difference of AIC of 2 or less means that both models have substantial support (Burnham and Anderson 2004), and the
#' AIC is a guide, never the only basis for an extrapolation (Rutherford et al. 2020, sec. 3.2.3). The likelihood-ratio test is given
#' only inside the generalized gamma: Weibull (Q = 1), log-normal (Q = 0, an interior point) and exponential (Q = 1 and scale 1), and
#' for the exponential in the Weibull (Cox et al. 2007; Latimer 2011, sec. 3.3: it is not a test between different distributions).
#' The table also gives the survival at the \code{times} of a typical subject, so that the divergence of the extrapolations is seen.
#' Piecewise models are not fitted automatically: their cut points are arbitrary (Rutherford et al. 2020, sec. 3.5.3).
#'
#' \strong{directcif step} (competing events, \code{estimand = "risk"} or \code{"both"}, and \code{goal = "extrapolation"} or
#' \code{"description"} or a horizon beyond the follow-up). \code{\link{directcif}} is fitted with the baselines \code{"gompertz"},
#' \code{"gompertz3"}, \code{"weibull"}, \code{"mix_weibull"}, \code{"logistic3"} and \code{"spline"} and the links \code{"PH"} and
#' \code{"PO"}, by the joint likelihood of all causes and by the constrained estimation, which keeps the incidences of all causes
#' adding up to at most 1 (Jeong and Fine 2006, 2007; Shi, Cheng and Jeong 2013). With the constrained estimation the other causes take a modified logistic
#' or a Weibull time distribution (the default of \code{directcif}): the logistic cannot follow a timing close to exponential and then does not converge.
#' The difference of AIC is taken inside each estimation and form. AIC and BIC (the BIC counts the events of all
#' causes) compare them as for the families, with the same reading of the difference of AIC. The table gives the cumulative incidence
#' of the cause of interest at the horizon for a typical subject and the sum of the incidences of all causes there: a sum above 1
#' means that the fit is not a possible distribution at that horizon, and the guide says so. Baselines with a plateau and those
#' without one agree inside the follow-up and part beyond it: the data cannot choose between them.
#'
#' \strong{Checks.} The test of proportional hazards of the model that answers the question: \code{\link{cox}} (one event type),
#' \code{\link{csc}} for the rate, \code{\link{fg}} for the risk, both for \code{"both"} (Latouche et al. 2013). The table has the
#' p-value of every covariate and the one adjusted by the method of Holm (1979) over all of them; the route uses the smallest
#' adjusted p-value, so that many covariates do not make the verdict doubtful by chance alone. Where proportionality is not
#' supported for a covariate, the calls to run take it into account: \code{cox()} with \code{tt(x)} and the logarithm of time for a numeric
#' covariate (\code{goal = "effect"}), \code{strata()} for a categorical one, and \code{\link{parsurv}} with the covariate in the shape of the
#' hazard (\code{anc = }; a Royston-Parmar spline unless a family was chosen). With one event type and \code{goal = "prediction"} that spline model is the
#' recommended one, because a Cox model with \code{tt()} has no \code{predict()}; the Cox model with constant effects becomes an alternative. Interactions and transformed covariates are left as they are, and the text says what can be done.
#'
#' \strong{What the guide does not do.} The fit to the observed data (internal validity) says nothing about the plausibility of the
#' extrapolated part; with much censoring that plausibility, judged from external data, expert opinion and background mortality,
#' matters more than the fit (Latimer 2011, sec. 3.5-3.6). The package has no background mortality and no external data: the result
#' states them as assumptions to be settled outside, and does not compute them. Choosing a model on the same data makes later
#' intervals too narrow: inference after selection has none of the guarantees of a model chosen in advance, and correcting it needs
#' simultaneous inference over the submodels (Berk et al. 2013, for linear regression; not offered here).
#'
#' @section Editing the figure and drawing it yourself:
#' The texts of the figure are arguments (\code{title}, \code{subtitle}, \code{xlab}, \code{ylab}, \code{caption}; a string
#' replaces the text of the package, \code{NULL} removes it). The ggplot2 figure (\code{ggplot2::autoplot()}, or
#' \code{engine = "ggplot2"} where offered) is an ordinary \code{ggplot} object that is changed with \code{+}, and the
#' numbers drawn are in \code{p$data} and \code{p$layers[[i]]$data}. Every base figure accepts
#' \code{xlim} and \code{ylim}. See \code{\link{SurvX-figures}}, also for what cannot be changed in a base figure.
#' @return An object of class \code{SurvXModelGuide}. \code{print} (the answer in short, the kind of model with the evidence, and the models to use with their calls), \code{summary} (every row with
#'   its reason), \code{plot} and \code{ggplot2::autoplot} (the figures below),
#'   \code{as.data.frame(x, what = )} with \code{"models"}, \code{"route"}, \code{"profile"}, \code{"families"}, \code{"nested"}, \code{"checks"} or
#'   \code{"directcif"}, \code{\link{report}(x, file)} (one HTML file with the summary, the figures, the tables, the methods in words, the settings,
#'   the call and the references). \code{coef}, \code{vcov}, \code{predict} and the like stop with a message.
#'
#' @section Figures:
#' \code{plot(x, what = )} (base graphics) and \code{ggplot2::autoplot(x, what = )} (an ordinary \code{ggplot}) draw the same figure.
#' One event type: \code{what = "loglog"}, the log of the cumulative hazard against log time of the Kaplan-Meier estimate by group
#' (\code{\link{km}}), with the Weibull fit as a straight line: straight lines mean a Weibull (slope 1 exponential), parallel lines
#' proportional hazards, lines that bend that a standard family does not fit (Latimer 2011, sec. 3.2 and 6, step 1); \code{"hazard"},
#' the kernel-smoothed hazard of all subjects (\code{\link{hazard_np}}) with the fitted hazards of a typical subject; \code{"survival"},
#' the Kaplan-Meier curve with the fitted survival to the horizon, the end of follow-up marked and the numbers at risk under the curves.
#' Competing events: \code{"incidence"}, the cumulative incidence of every cause by group (\code{\link{aj}}); \code{"ratios"}, the
#' cause-specific hazard ratios (\code{\link{csc}}) and the subdistribution hazard ratios (\code{\link{fg}}) of every cause for every term, on a
#' log axis. \code{what = "auto"} (default) draws \code{"survival"} when the family step was run, \code{"loglog"} otherwise, and \code{"incidence"}
#' with competing events. A figure of the other kind of question, delayed entry for the Kaplan-Meier figures, interval-censored times and a formula
#' without covariates for \code{"ratios"} stop with a message.
#'
#' Arguments of both: \code{title}, \code{subtitle}, \code{xlab}, \code{ylab} and \code{caption} (the note under the figure): not given, the
#' text of the package; a string replaces it; \code{NULL} removes it. \code{band} (confidence bands and intervals), \code{fitted} (the fitted
#' curves and the Weibull line), \code{followup} (the end of follow-up and the horizon), \code{atrisk} (the numbers at risk) and
#' \code{reference} (the line at 1) switch a layer off, \code{legend} the legend; \code{families} names the fitted families to draw
#' (default those within 2 of the smallest AIC, \code{"all"} for all); \code{col}, \code{lty} and \code{lwd} give colours, line types and
#' the line width. The default palette is colour-blind safe and lines also differ by type. The hazard and survival of the fitted curves are
#' those of a typical subject (mean of numeric covariates, first level of factors and text, \code{FALSE}); the Kaplan-Meier and observed hazard curves are of all subjects, so the
#' two agree when the covariates have little effect.
#'
#' @section Interpreting the result:
#' \dQuote{recommended} means that the function answers the question asked, not that it fits best. Read the family table together
#' with \code{plot(x, what = "hazard")}, which draws them against the observed hazard:
#' families within 2 of the smallest AIC are not separated by the data and must be separated by what is known outside it. With
#' competing events and \code{estimand = "both"}, report both sets of results side by side (Latouche et al. 2013).
#'
#' @references All references: \code{sx_references("model_guide")}.
#' @seealso \code{\link{model_scan}}, \code{\link{report}}, \code{\link{compare_models}}, \code{\link{term_value}}, \code{\link{parsurv}}, \code{\link{ph_test}}
#' @examples
#' set.seed(1)
#' d <- data.frame(x = rnorm(200), time = rexp(200, 0.2), status = rbinom(200, 1, 0.8))
#' g <- model_guide(Event(time, status) ~ x, d, goal = "extrapolation", horizon = 15)
#' g
#' as.data.frame(g, what = "families")
#' plot(g, what = "survival")
#' plot(g, what = "loglog")
#' @export
model_guide <- function(formula, data, goal = c("effect", "prediction", "extrapolation", "description"),
                        estimand = c("rate", "risk", "both"), cause = 1L, times = NULL, horizon = NULL, alpha = 0.05,
                        compare = FALSE, scan = FALSE, folds = 5L, seed = NULL, rng = c("R", "core"),
                        depth = c("standard", "quick", "full"), families = "auto") {
  .sx_check_args()
  if (!missing(data)) data <- .sx_data(data)
  cl <- match.call()
  .sx_need_formula(formula, "model_guide()")
  if (missing(data) || is.null(data)) stop("data must be given", call. = FALSE)
  if (missing(goal)) stop("model_guide(): say what the model is for, goal = \"effect\", \"prediction\", \"extrapolation\" or \"description\"; ",
                          "the aim is a question, not a property of the data, so it is never chosen for you", call. = FALSE)
  goal <- match.arg(goal)
  rng <- match.arg(rng)
  if (!is.logical(scan) || length(scan) != 1L || is.na(scan)) stop("scan must be TRUE or FALSE", call. = FALSE)
  if (!is.logical(compare) || length(compare) != 1L || is.na(compare)) stop("compare must be TRUE or FALSE", call. = FALSE)
  if (!is.numeric(alpha) || length(alpha) != 1L || is.na(alpha) || alpha <= 0 || alpha >= 1) stop("alpha must be a number between 0 and 1", call. = FALSE)
  if (folds == 1) stop("folds must be 0 (no cross-validation) or a whole number of at least 2", call. = FALSE)
  if (!scan && (!missing(depth) || !missing(families))) stop("depth = and families = choose the models of the scan: they are used only with scan = TRUE", call. = FALSE)
  chosen <- !missing(depth) || !missing(families)            # the user asked for particular models: a failure of the scan stops
  depth <- match.arg(depth)
  if (!is.character(families) || !length(families) || anyNA(families)) stop("families must be \"auto\", \"none\" or names of model families (see ?model_scan)", call. = FALSE)
  seed <- .resolve_seed(seed, rng, need = scan || compare)
  data_name <- if (is.name(cl$data)) as.character(cl$data) else if (is.call(cl$data)) deparse(cl$data) else "data"
  if (length(data_name) > 1L || nchar(data_name[1L]) > 60L) data_name <- "data"            # the data frame itself (do.call()) or a long expression
  if ("." %in% all.vars(formula)) formula <- .sx_undot(formula, data)
  vars <- intersect(all.vars(formula), names(data))
  data <- data[stats::complete.cases(data[, vars, drop = FALSE]), , drop = FALSE]
  f <- .sx_frame(formula, data, what = "model_guide()", frailty_ok = TRUE, specials_ok = TRUE, offset_ok = TRUE, entry_ok = TRUE, interval_ok = TRUE)
  n <- length(f$time); K <- max(f$status); p <- ncol(f$X)
  if (K < 1L) stop("no events", call. = FALSE)
  if (K > 1L && missing(estimand))
    stop("model_guide(): with competing events say whether the question is about the rate (estimand = \"rate\", the cause-specific hazard: ",
         "aetiology), the risk (\"risk\", the cumulative incidence: incidence and prognosis) or both; the data cannot decide it ",
         "(Austin et al. 2016, Table 3)", call. = FALSE)
  estimand <- match.arg(estimand)
  if (!is.null(times) && !(is.numeric(times) && length(times) && all(is.finite(times) & times > 0))) stop("times must be positive, finite numbers (or NULL: the quartiles of the event times)", call. = FALSE)
  if (K == 1L) estimand <- "none"
  cause <- as.integer(cause)
  if (K == 1L && cause != 1L) stop("with one event type, cause must be 1", call. = FALSE)
  if (cause < 1L || cause > K || !any(f$status == cause)) stop("no events of cause ", cause, call. = FALSE)
  # an interval-censored event has happened by its right limit; the left limit can be 0, which is no time to compare the families at
  seen <- if (is.null(f$time2)) f$time else ifelse(f$status > 0L, f$time2, f$time)
  tc <- seen[f$status == cause]
  maxt <- max(seen)
  if (is.null(times)) times <- .sx_signif(.sx_quantile(tc, c(0.25, 0.5, 0.75)), 3L)
  if (!is.numeric(times) || anyNA(times) || any(times <= 0)) stop("times must be positive, finite numbers (or NULL: the quartiles of the event times)", call. = FALSE)
  times <- sort(unique(as.double(times)))
  if (is.null(horizon)) horizon <- min(.sx_quantile(tc, 0.9), .sx_quantile(seen, 0.9))
  if (!is.numeric(horizon) || length(horizon) != 1L || is.na(horizon) || horizon <= 0) stop("horizon must be one positive number", call. = FALSE)
  events <- sum(f$status > 0L)
  features <- .mg_features(f)
  interval <- features[["interval"]]
  plateau <- K == 1L && !interval && .scan_plateau(f$time, f$status)

  cnt <- tabulate(f$status + 1L, K + 1L)
  nc <- cnt[1L]
  prof <- data.frame(item = c("subjects", "censored", "share censored", paste0("events of cause ", seq_len(K)), "coefficients",
                              "events of the cause of interest per coefficient", "longest follow-up", "horizon",
                              "delayed entry", "interval censoring", "clusters or frailty", "tied event times"),
                     value = c(n, nc, .sx_ew("div", nc, n), cnt[-1L], p,
                               if (p > 0L) .sx_ew("div", cnt[cause + 1L], p) else NA_real_, maxt, horizon,
                               features[["entry"]], interval, features[["cluster"]] || features[["frailty"]],
                               sum(duplicated(f$time[f$status > 0L]))), stringsAsFactors = FALSE)
  prof$value <- as.numeric(prof$value)
  notes <- character()
  extrap <- .sx_cmp("gt", horizon, maxt)
  if (extrap) notes <- c(notes, paste0("The horizon ", format(signif(horizon, 4L)), " is beyond the longest follow-up ", format(signif(maxt, 4L)),
                                      " (", format(signif(.sx_ew("mul", 100, .sx_ew("div", .sx_ew("sub", horizon, maxt), maxt)), 2L)), "% beyond it): the model must extrapolate. The fit to the observed data says nothing about the extrapolated part; its plausibility ",
                                      "(external data, expert opinion, background mortality) counts more than the fit when censoring is heavy ",
                                      "(Latimer 2011, sec. 3.5-3.6). The package has none of these: settle them outside."))
  if (goal == "extrapolation" && !extrap)
    notes <- c(notes, "goal = \"extrapolation\" but the horizon is within the follow-up: give horizon = beyond the follow-up to see the extrapolation.")
  if (K > 1L) notes <- c(notes, "A cause-specific analysis needs no independence assumption between the causes (Andersen et al. 2012).")

  # family step and checks
  fam <- nest <- NULL; fits <- list()
  want_family <- (goal %in% c("extrapolation", "description") || extrap) && !(K > 1L && estimand == "risk")
  if (want_family) {
    st <- .mg_family_step(formula, data, K, cause, sort(unique(c(times, horizon))), events = sum(f$status == cause), status = f$status)
    fam <- st$table; fits <- st$fits
    nest <- if (sum(!is.na(fam$loglik)) >= 2L) .mg_nested(fam) else NULL
    if (any(fam$converged %in% FALSE)) notes <- c(notes, "A family did not converge: its row is not to be trusted.")
    notes <- c(notes, "Families within 2 of the smallest AIC have substantial support (Burnham and Anderson 2004); the AIC is a guide, never the only basis for an extrapolation (TSD 21 sec. 3.2.3): choose among them by what is known outside the data.")
  } else if (goal %in% c("extrapolation", "description") && K > 1L && estimand == "risk")
    notes <- c(notes, "estimand = \"risk\": the parametric families of the cause-specific hazard are a family step for estimand = \"rate\" or \"both\"; the cumulative incidence is compared in the directcif step.")
  dstep <- NULL; best_direct <- NULL
  if (K > 1L && estimand %in% c("risk", "both") && (goal %in% c("extrapolation", "description") || extrap)) {
    dstep <- .mg_direct_step(formula, data, K, cause, sort(unique(c(times, horizon))), events = events)
    # the call to run: the best fit that converged and is a possible distribution at the horizon (the sum of the incidences at most 1); none: not narrowed
    okd <- !is.na(dstep$aic) & dstep$converged %in% TRUE
    okd <- okd & dstep$valid %in% TRUE
    if (any(okd)) { i <- which(okd)[which.min(dstep$aic[okd])]; best_direct <- c(dstep$baseline[i], dstep$link[i], dstep$estimation[i], dstep$cond[i]) }
    else notes <- c(notes, "directcif step: no fit both converged and is a possible distribution at the horizon: the call to run for directcif() is not narrowed to a baseline.")
    nf <- unique(dstep$note[nzchar(dstep$note)])
    for (m in nf) notes <- c(notes, paste0("directcif step, not fitted: ", m, "."))
    if (any(dstep$converged %in% FALSE)) notes <- c(notes, paste0("directcif step: ", sum(dstep$converged %in% FALSE), " fits did not converge (conv = NO): their standard errors and incidences are not to be used; see directcif() for the reason."))
    if (any(dstep$valid %in% FALSE))
      notes <- c(notes, paste0("directcif step: ", sum(dstep$valid %in% FALSE), " of ", nrow(dstep), " fits give incidences of all causes that add up to more than 1 at the horizon for a typical subject: they are not possible distributions there; do not use them for that horizon (estimation = \"constrained\" keeps the sum at most 1; est. c-logi = constrained with the modified logistic for the other causes, c-weib = with the Weibull)."))
    notes <- c(notes, "directcif step: the baselines with a plateau (gompertz, the mixtures, logistic3) and those without (weibull, spline) extrapolate differently; the data inside the follow-up cannot tell them apart, so choose with what is known outside it (Jeong and Fine 2006, 2007).")
  }
  chk <- NULL; ph <- NULL
  if (p > 0L && !interval && goal != "description") {
    ck <- .mg_checks(formula, data, K, estimand, cause)
    chk <- ck$table; notes <- c(notes, ck$notes, if (!extrap) .mg_fg_sum(ck$fg, formula, data, K, cause, horizon))
    if (!is.null(chk) && any(!is.na(chk$p))) ph <- list(p = min(chk$p_holm, na.rm = TRUE), alpha = alpha)
  }
  best_family <- NULL
  if (!is.null(fam)) {
    stdf <- fam[!is.na(fam$aic), , drop = FALSE]
    if (nrow(stdf)) best_family <- stdf$family[which.min(stdf$aic)]
  }
  failed <- !is.null(ph) && .sx_cmp("lt", ph$p, alpha)
  # a horizon beyond the follow-up is an extrapolation whatever the aim: route and models say the same
  aim <- if (extrap) "extrapolation" else goal
  # the covariates whose effect is not proportional, for each model that was tested; an extrapolation has its own route
  relax <- if (failed && aim != "extrapolation") lapply(Filter(function(t) any(!is.na(t$p_holm) & .sx_cmp("lt", t$p_holm, alpha)), split(chk, sub("()", "", chk$model, fixed = TRUE))),
                                                        function(t) .mg_relax(formula, data, t, alpha)) else list()
  route <- .mg_route(K, goal, estimand, extrap, interval, plateau, ph, alpha, fam, .mg_flex_first(K, aim, features, relax))
  models <- .mg_models(K, aim, estimand, p, plateau, features, ph_fail = if (failed) ph else NULL, relax = relax)
  models$call <- .mg_calls(models$model, formula, data, data_name, K, cause, horizon, best_family, estimand, best_direct, extrapolate = extrap || goal == "extrapolation",
                           relax = relax, tt = aim == "effect" && !features[["frailty"]], offset = features[["offset"]])
  models$call[models$role %in% c("not for this question", "not for this data")] <- ""

  cmp <- NULL
  if (isTRUE(compare)) {
    ft <- if (!is.null(fam)) fam else .mg_family_step(formula, data, K, cause, sort(unique(c(times, horizon))), events = sum(f$status == cause), status = f$status)$table
    pick <- function(rp) {
      i <- which(!is.na(ft$aic) & (startsWith(ft$family, "rp") == rp))
      if (length(i)) ft$family[i[which.min(ft$aic[i])]] else character()
    }
    sb <- pick(FALSE); rb <- pick(TRUE)
    spec <- function(b) { sp <- .mg_specs[[b]]; if (is.null(sp[[2L]])) list(baseline = sp[[1L]]) else list(baseline = sp[[1L]], df = sp[[2L]]) }
    mods <- list()
    if (K == 1L) {
      mods[[length(mods) + 1L]] <- sx_model("cox", name = "semiparametric (cox)")
      if (length(sb)) mods[[length(mods) + 1L]] <- do.call(sx_model, c(list("parsurv"), spec(sb), list(name = paste0("parametric (", sb, ")"))))
      if (length(rb)) mods[[length(mods) + 1L]] <- do.call(sx_model, c(list("parsurv"), spec(rb), list(name = paste0("flexible (", rb, ")"))))
      if (.mg_flex_first(K, aim, features, relax)) {       # the recommended model: the call of the table
        bf <- .mg_bent_family(best_family)
        mods[[length(mods) + 1L]] <- do.call(sx_model, c(list("parsurv"), spec(bf), list(name = paste0("effects changing with time (", bf, ")"),
          anc = stats::setNames(list(stats::reformulate(relax$cox$num)), .mg_bent_par(bf)))))
      }
    } else if (estimand == "rate") {
      mods[[length(mods) + 1L]] <- sx_model("csc", name = "semiparametric (csc)")
      if (length(sb)) mods[[length(mods) + 1L]] <- do.call(sx_model, c(list("csc"), spec(sb), list(name = paste0("parametric (csc, ", sb, ")"))))
    } else {
      mods[[length(mods) + 1L]] <- sx_model("fg", name = "semiparametric (fg)")
      mods[[length(mods) + 1L]] <- sx_model("directcif", name = "parametric (directcif)")
      if (.mg_binom_first(K, aim, features, relax) && !is.null(relax$fg$exposure) && !features[["offset"]]) {
        mods <- c(mods, list(sx_model("cifreg_binom", exposure = relax$fg$exposure, name = "at chosen times (cifreg_binom)")))
      }
    }
    told <- character()
    cmp <- tryCatch(withCallingHandlers(compare_models(formula, data, models = mods, times = times, cause = cause, folds = folds, seed = seed, rng = rng),
                                        warning = function(w) { told <<- c(told, conditionMessage(w)); invokeRestart("muffleWarning") }), error = function(e) e)
    if (length(told)) notes <- c(notes, paste0("comparison: ", unique(told)))
    if (inherits(cmp, "error")) { notes <- c(notes, paste0("compare = TRUE did not run: ", conditionMessage(cmp))); cmp <- NULL }
  }
  sc <- NULL
  if (isTRUE(scan)) {
    sc <- tryCatch(model_scan(formula, data, cause = cause, goal = if (goal == "effect") "effect" else "prediction", times = times,
                              horizon = horizon, folds = folds, seed = seed, rng = rng, depth = depth, families = families),
                   error = function(e) e)
    if (inherits(sc, "error")) {
      if (chosen) stop(conditionMessage(sc), call. = FALSE)
      notes <- c(notes, paste0("scan = TRUE did not run: ", conditionMessage(sc))); sc <- NULL   # the guide itself stands, as with compare
    }
  }
  notes <- c(notes, "Choosing a model on the same data makes later confidence intervals too narrow: inference after selection has none of the guarantees of a model chosen in advance (Berk et al. 2013).")
  SurvXModelGuide(model_call = cl, settings = .sx_settings(), call_formula = formula, call_data = data[, vars, drop = FALSE], goal = goal, estimand = estimand, cause = cause, K = as.integer(K), n = as.integer(n), alpha = alpha,
                  profile = prof, route = route, models = models, families = fam, nested = nest, checks = chk, scan = sc, comparison = cmp, direct = dstep, fits = fits,
                  horizon = as.double(horizon), times = times, advice = .mg_advice(K, estimand, goal, extrap), notes = notes,
                  seed = as.integer(seed), rng = rng)
}

# the cross-validated Brier score and AUC at each time (the rest of the table is in as.data.frame(x@comparison))
.mg_cmp_table <- function(cmp) {
  tb <- as.data.frame(cmp)
  keep <- intersect(c("model", "time", "brier_cv", "ipa_cv", "auc_cv"), names(tb))
  r <- tb[, keep, drop = FALSE]
  num <- function(v, d) if (v %in% keep) .num(r[[v]], d)
  out <- list(model = r$model, time = r$time, Brier = num("brier_cv", 4L), `IPA %` = if ("ipa_cv" %in% keep) .num(.sx_ew("mul", 100, r$ipa_cv), 1L), AUC = num("auc_cv", 3L))
  as.data.frame(out[!vapply(out, is.null, logical(1))], check.names = FALSE, stringsAsFactors = FALSE)
}
# which model has the smallest cross-validated Brier score at each time
.mg_cmp_read <- function(cmp) {
  tb <- as.data.frame(cmp); tb <- tb[is.finite(tb$brier_cv), , drop = FALSE]
  if (!nrow(tb)) return(NULL)
  best <- vapply(split(tb, tb$time), function(d) d$model[which.min(d$brier_cv)], "")
  at <- sort(unique(tb$time))
  said <- vapply(unique(best), function(m) paste0(m, if (length(unique(best)) > 1L) paste0(" at t = ", paste(vapply(at[best == m], format, ""), collapse = ", "))), "")
  .mg_wrap(paste0("Smallest prediction error (Brier score): ", paste(said, collapse = "; "), ". Whether the difference is more than chance: as.data.frame(x@comparison, what = \"differences\")."), 2L, 4L)
}

# what each function gives, in a few words
.mg_title <- c(km = "Kaplan-Meier curve", hazard_np = "smoothed hazard", cox = "Cox proportional hazards regression", parsurv = "parametric survival model", cure = "cure model",
  turnbull = "survival curve from interval-censored times", rmst = "restricted mean survival time", pseudo_glm = "regression at fixed times", landmark = "dynamic prediction",
  rforest = "random forest", causal_forest = "differences in the effect of a treatment", aj = "cumulative incidence curves", csc = "cause-specific hazards, the rate of each event",
  fg = "Fine-Gray model of the cumulative incidence", directcif = "parametric model of the cumulative incidence", cifreg_binom = "effects on the cumulative incidence at chosen times",
  rmtl = "restricted mean time lost", fg_path = "penalised Fine-Gray model")
.mg_goal <- c(effect = "the effect of a covariate or treatment", prediction = "the risk of new subjects", extrapolation = "beyond the follow-up", description = "describe the data")

# the answer first: what to fit, whether proportional hazards hold, which family, how far the data reach
.mg_short <- function(x) {
  m <- x@models; rec <- m$model[m$role == "recommended"]; ck <- x@checks; fm <- x@families
  out <- if (length(rec)) paste0("Recommended: ", paste0(rec, "() (", .mg_title[rec], ")", collapse = "; "), ".")
         else "No function of the package is recommended for this question with these data; see the alternatives and the reasons below."
  if (!is.null(ck) && any(!is.na(ck$p_holm))) {
    bad <- ck[!is.na(ck$p_holm) & .sx_cmp("lt", ck$p_holm, x@alpha), , drop = FALSE]
    said <- vapply(unique(bad$model), function(v) paste(paste(unique(bad$term[bad$model == v]), collapse = ", "), "in", v), "")
    out <- c(out, if (nrow(bad)) paste0("Proportional hazards are not supported for ", paste(said, collapse = "; "), ": one hazard ratio does not describe the whole follow-up.",
                                          if (any(grepl("the call below", m$why, fixed = TRUE))) " The calls below take this into account.")
                  else "No evidence against proportional hazards (no evidence is not proof, above all with few events).")
  }
  if (!is.null(fm) && any(!is.na(fm$d_aic))) {
    b <- fm$family[order(fm$d_aic)]; two <- setdiff(fm$family[fm$support %in% "substantial"], b[1L])
    out <- c(out, paste0("Parametric family with the smallest AIC: ", b[1L], if (length(two)) paste0("; as well supported by the data: ", paste(two, collapse = ", ")), "."))
  }
  if (.sx_cmp("gt", x@horizon, x@profile$value[x@profile$item == "longest follow-up"]))
    out <- c(out, paste0("The horizon ", .mg_fmt(x@horizon), " is beyond the follow-up: the answer rests on the extrapolation, which the data cannot check."))
  if ("cure model" %in% x@route$route) out <- c(out, "The Kaplan-Meier curve levels off: consider cure() if cure is plausible.")
  .mg_wrap(paste0("- ", out), 2L, 4L)
}

.mg_wrap <- function(txt, indent = 2L, exdent = 6L) unlist(lapply(txt, strwrap, width = 110L, indent = indent, exdent = exdent))

# print() of a table without breaking its lines at the width of the console
.mg_print <- function(d) { op <- options(width = 200L); on.exit(options(op)); utils::capture.output(print(d, row.names = FALSE)) }

.mg_fmt <- function(x, digits = 4L) vapply(x, function(v) if (is.na(v)) "-" else format(signif(v, digits)), "", USE.NAMES = FALSE)

.mg_lines <- function(x, detail = FALSE) {
  pr <- stats::setNames(x@profile$value, x@profile$item)
  what <- if (x@K == 1L) "one event type" else paste0("competing risks, ", x@K, " causes, cause of interest ", x@cause)
  out <- c(paste0("Model guide: ", what),
           paste0("  Question asked: goal = ", x@goal, " (", .mg_goal[[x@goal]], ")", if (x@estimand != "none") paste0(", estimand = ", x@estimand) else ""),
           paste0("  Subjects: ", pr[["subjects"]], "   censored: ", pr[["censored"]], " (", .mg_fmt(.sx_ew("mul", 100, pr[["share censored"]]), 3L), "%)   ",
                  paste0("cause ", seq_len(x@K), ": ", pr[paste0("events of cause ", seq_len(x@K))], collapse = "   ")),
           paste0("  Coefficients: ", pr[["coefficients"]], if (!is.na(pr[["events of the cause of interest per coefficient"]]))
                    paste0("   events per coefficient: ", .mg_fmt(pr[["events of the cause of interest per coefficient"]], 3L)) else "",
                  "   longest follow-up: ", .mg_fmt(pr[["longest follow-up"]]), "   horizon: ", .mg_fmt(x@horizon)),
           paste0("  Delayed entry: ", if (pr[["delayed entry"]] > 0) "yes" else "no", "   interval censoring: ", if (pr[["interval censoring"]] > 0) "yes" else "no",
                  "   clusters or frailty: ", if (pr[["clusters or frailty"]] > 0) "yes" else "no", "   tied event times: ", pr[["tied event times"]]), "",
           "In short:", .mg_short(x), "")
  rt <- x@route
  out <- c(out, "Kind of model:")
  for (i in seq_len(nrow(rt))) {
    if (detail || rt$verdict[i] != "not for this question")
      out <- c(out, .mg_wrap(paste0(rt$verdict[i], ": ", rt$route[i], ": ", rt$because[i])))
  }
  out <- c(out, "")
  m <- x@models
  for (role in c("recommended", "alternative")) {
    r <- m[m$role == role, , drop = FALSE]
    more <- NULL
    if (!detail && role == "alternative" && nrow(r) > 3L) { more <- r[-(1:3), , drop = FALSE]; r <- r[1:3, , drop = FALSE] }
    if (!nrow(r)) next
    out <- c(out, paste0(toupper(substr(role, 1L, 1L)), substring(role, 2L), ":"))
    for (i in seq_len(nrow(r))) {
      out <- c(out, .mg_wrap(paste0(r$model[i], "(): ", r$why[i], "  (", r$source[i], ")")),
               if (nzchar(r$check[i])) paste0("      check: ", r$check[i]), if (nzchar(r$call[i])) paste0("      run:   ", r$call[i]))
    }
    if (!is.null(more)) out <- c(out, paste0("  and ", nrow(more), " more: ", paste0(more$model, "()", collapse = ", "), "   (summary() lists them with their calls)"))
    out <- c(out, "")
  }
  nd <- m[m$role == "not for this data", , drop = FALSE]
  if (nrow(nd)) out <- c(out, "Not for this data (the function cannot be used with your formula):", .mg_wrap(paste0(nd$model, "(): ", nd$why)), "")
  nn <- m[m$role == "not for this question", , drop = FALSE]
  if (nrow(nn)) {
    if (detail) out <- c(out, "Not for this question:", .mg_wrap(paste0(nn$model, "(): ", nn$why, " (", nn$source, ")")), "")
    else out <- c(out, .mg_wrap(paste0("Not for this question: ", paste0(nn$model, "()", collapse = ", "), " (summary() gives the reasons)"), 0L, 4L), "")
  }
  if (!is.null(x@families)) {
    fm <- x@families
    show <- data.frame(family = fm$family, npar = fm$npar, AIC = .mg_fmt(fm$aic, 6L), dAIC = .mg_fmt(fm$d_aic, 3L),
                       BIC = .mg_fmt(fm$bic, 6L), support = ifelse(is.na(fm$support), "not fitted", fm$support), stringsAsFactors = FALSE)
    if (detail) show$hazard <- fm$hazard
    scn <- grep("^S\\(", names(fm), value = TRUE)
    if (length(scn) && !detail) show[[utils::tail(scn, 1L)]] <- .mg_fmt(fm[[utils::tail(scn, 1L)]], 3L)
    out <- c(out, "Family step: parametric families fitted to these data (BIC counts events):", .mg_print(show),
             .mg_wrap("support: substantial = AIC within 2 of the smallest; less = within 10; essentially none = above 10 (Burnham and Anderson 2004). Weak support from the data alone is not proof that a family is wrong: judge the extrapolation with what is known outside the data.", 2L, 4L),
             if (any(nzchar(fm$note))) .mg_wrap(paste0("not fitted: ", vapply(unique(fm$note[nzchar(fm$note)]), function(v) paste0(paste(fm$family[fm$note == v], collapse = ", "), ": ", v), "")), 2L, 4L),
             if (!detail) "  (summary() adds the survival at every time, the shape of each hazard and the likelihood-ratio tests)", "")
    sc <- grep("^S\\(", names(fm), value = TRUE)
    if (detail && length(sc)) {
      sv <- data.frame(family = fm$family, stringsAsFactors = FALSE)
      for (s in sc) sv[[s]] <- .mg_fmt(fm[[s]], 3L)
      out <- c(out, "Survival of a typical subject (the divergence of the extrapolations):", .mg_print(sv), "")
    }
    if (detail && !is.null(x@nested)) {
      nt <- x@nested
      out <- c(out, "Likelihood-ratio tests of nested families (never between different distributions):",
               .mg_print(data.frame(larger = nt$larger, smaller = nt$smaller, df = nt$df, statistic = .mg_fmt(nt$statistic, 4L),
                                                      p = .mg_fmt(nt$p, 3L), note = nt$note)), "")
    }
  }
  if (!is.null(x@direct)) {
    dt <- x@direct
    show <- data.frame(baseline = dt$baseline, link = dt$link, estimation = ifelse(dt$estimation == "joint", "joint", paste0("c-", substr(dt$cond, 1L, 4L))), npar = dt$npar, AIC = .mg_fmt(dt$aic, 6L), dAIC = .mg_fmt(dt$d_aic, 3L),
                       support = ifelse(is.na(dt$support), "not fitted", dt$support), conv = ifelse(is.na(dt$converged), "-", ifelse(dt$converged, "yes", "NO")),
                       cif = .mg_fmt(dt$cif_horizon, 3L), all_causes = .mg_fmt(dt$sum_horizon, 3L), stringsAsFactors = FALSE)
    out <- c(out, .mg_wrap(paste0("directcif step (cumulative incidence of every cause, joint likelihood; at the horizon ", .mg_fmt(x@horizon), " for a typical subject: cif = cause ", x@cause,
                         ", all_causes = sum over causes, which must not exceed 1):"), 0L, 4L),
             .mg_print(if (detail) show else show[!is.na(dt$aic), , drop = FALSE]),
             if (!detail && any(is.na(dt$aic))) paste0("  (", sum(is.na(dt$aic)), " combinations not fitted: see the notes; summary() lists them)"), "")
  }
  if (!is.null(x@checks)) {
    ck <- x@checks
    out <- c(out, "Tests of proportional hazards of the models that answer the question:",
             .mg_print(data.frame(model = ck$model, cause = ck$cause, term = ck$term, chisq = .mg_fmt(ck$chisq, 4L), df = ck$df,
                                                    p = .mg_fmt(ck$p, 3L), p_holm = .mg_fmt(ck$p_holm, 3L))[if (x@K == 1L) -2L else TRUE]),
             .mg_wrap(paste0("A small p-value speaks against proportional hazards; p_holm is adjusted for the number of tests and compared with alpha = ", format(x@alpha), "."), 2L, 4L), "")
  }
  if (!is.null(x@comparison)) out <- c(out, "Cross-validated comparison (compare_models(), x@comparison):", .mg_print(.mg_cmp_table(x@comparison)), .mg_cmp_read(x@comparison), "")
  if (!is.null(x@scan)) out <- c(out, "Cross-validated ranking of candidate models (model_scan(), x@scan):", .scan_lines(x@scan), "")
  if (length(x@advice)) out <- c(out, "How to report:", .mg_wrap(paste0("- ", x@advice), 2L, 4L), "")
  for (nt in x@notes) out <- c(out, .mg_wrap(paste0("Note: ", nt), 0L, 6L))
  out <- c(out, "Tables: as.data.frame(x, what = \"route\", \"models\", \"profile\", \"families\", \"nested\", \"checks\", \"directcif\"); figures: plot(x, what = ), ggplot2::autoplot(x, what = ).")
  out
}

S7::method(print, SurvXModelGuide) <- function(x, ...) { cat(.mg_lines(x, detail = FALSE), sep = "\n"); invisible(x) }
S7::method(summary, SurvXModelGuide) <- function(object, ...) { cat(.mg_lines(object, detail = TRUE), sep = "\n"); invisible(object) }
S7::method(as.data.frame, SurvXModelGuide) <- function(x, what = c("models", "route", "profile", "families", "nested", "checks", "directcif"), ...) {
  what <- match.arg(what)
  r <- switch(what, models = x@models, route = x@route, profile = x@profile, families = x@families, nested = x@nested, checks = x@checks, directcif = x@direct)
  if (is.null(r)) stop("there is no '", what, "' table: ", switch(what,
    families = "the family step runs for goal = \"extrapolation\" or \"description\", or a horizon beyond the follow-up (and, with competing events, estimand = \"rate\" or \"both\")",
    nested = "the family step did not fit two families",
    directcif = "the directcif step runs with competing events, estimand = \"risk\" or \"both\", and goal = \"extrapolation\" or \"description\" or a horizon beyond the follow-up",
    checks = "the tests of proportional hazards run with at least one covariate, exact event times, and goal other than \"description\"",
    stop("internal")), call. = FALSE)
  r
}
S7::method(nobs, SurvXModelGuide) <- function(object, ...) object@n

.mg_no <- function(what, why) { force(what); force(why); function(object, ...) stop(what, "() is not defined for the result of model_guide(): ", why, call. = FALSE) }
S7::method(coef, SurvXModelGuide) <- .mg_no("coef", "it is a guide, not a model; use coef() of the model it recommends")
S7::method(vcov, SurvXModelGuide) <- .mg_no("vcov", "it is a guide, not a model; use vcov() of the model it recommends")
S7::method(confint, SurvXModelGuide) <- .mg_no("confint", "it is a guide, not a model; use confint() of the model it recommends")
S7::method(logLik, SurvXModelGuide) <- .mg_no("logLik", "the log-likelihoods of the families are in as.data.frame(x, what = \"families\")")
S7::method(residuals, SurvXModelGuide) <- .mg_no("residuals", "it is a guide, not a model")
S7::method(update, SurvXModelGuide) <- .mg_no("update", "call model_guide() again")
S7::method(formula, SurvXModelGuide) <- .mg_no("formula", "the formula is in the call, x@model_call")
local({
  g <- S7::new_external_generic("stats", "model.matrix", "object")
  S7::method(g, SurvXModelGuide) <- .mg_no("model.matrix", "it is a guide, not a model")
  g <- S7::new_external_generic("stats", "predict", "object")
  S7::method(g, SurvXModelGuide) <- .mg_no("predict", "it is a guide, not a model; fit the model it recommends and use its predict()")
})
