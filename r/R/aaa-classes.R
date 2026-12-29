# S7 classes of SurvX. Properties are read with `@`.

#' @noRd
SurvXFit <- S7::new_class("SurvXFit", package = "SurvX", abstract = TRUE,
  properties = list(
    settings = S7::class_any,         # what was run: resolved arguments, versions, seed (methods_used()), or NULL
    model_call = S7::class_any,
    terms = S7::class_any,
    xlevels = S7::class_any,
    contrasts = S7::class_any,
    coefficients = S7::class_numeric,
    vcov = S7::class_any,
    loglik = S7::class_numeric,
    n = S7::class_integer,
    nevent = S7::class_integer,
    iterations = S7::class_integer,
    converged = S7::class_logical,
    flags = S7::class_integer,
    time = S7::class_numeric,
    status = S7::class_integer,
    X = S7::class_any
  ))

CoxFit <- S7::new_class("CoxFit", parent = SurvXFit, package = "SurvX",
  properties = list(
    ties = S7::class_character,
    weights = S7::class_any,
    offset = S7::class_any,           # sum of the offset() terms, one value per row used (ADR-011), or NULL
    offset_terms = S7::class_any,     # text of the offset() terms, to evaluate them on new data, or NULL
    loglik_null = S7::class_numeric,
    entry = S7::class_any,            # start of the (entry, time] interval, or NULL
    strata = S7::class_any,           # 0-based stratum codes, or NULL
    strata_levels = S7::class_any,
    strata_vars = S7::class_any,
    cluster = S7::class_any,          # cluster identifiers, or NULL
    robust = S7::class_logical,       # vcov is the robust (sandwich) variance
    vcov_model = S7::class_any,       # inverse information
    tt = S7::class_any                # time-varying coefficients: list(fun, cols), or NULL
  ))

FineGrayFit <- S7::new_class("FineGrayFit", parent = SurvXFit, package = "SurvX",
  properties = list(
    cause = S7::class_integer,
    variance = S7::class_character,
    vcov_model = S7::class_any,
    vcov_robust = S7::class_any,
    loglik_null = S7::class_numeric,
    entry = S7::class_any,            # delayed entry (Geskus 2011), or NULL
    expanded = S7::class_any,         # (unused since R4; kept so that old objects load)
    vcov_boot = S7::class_any,        # bootstrap variance (variance = "bootstrap"), or NULL
    vcov_analytic = S7::class_any,    # analytic variance with the estimated weights (variance = "analytic"), or NULL
    weights = S7::class_any,          # case weights, or NULL
    offset = S7::class_any,           # sum of the offset() terms, or NULL
    offset_terms = S7::class_any,     # text of the offset() terms (to evaluate them on new data)
    strata = S7::class_any,           # model strata (0-based codes), or NULL
    strata_levels = S7::class_any,
    strata_vars = S7::class_any,
    cluster = S7::class_any,          # cluster identifiers, or NULL
    cens_group = S7::class_any,       # censoring groups of G and H (0-based codes), or NULL (pooled)
    cens_levels = S7::class_any,
    cens_text = S7::class_any,        # text of censoring_strata, or NULL
    entry_weights = S7::class_any,    # "zhang" or "geskus" (with delayed entry), or NULL
    scan = S7::class_logical,         # TRUE: fitted by the forward-backward scan (no entry, no modifier)
    cens_z = S7::class_any,           # covariates of the Cox model for the censoring time (n x pc), or NULL (Kaplan-Meier), ADR-013
    cens_formula = S7::class_any,     # text of the censoring formula, or NULL
    cens_coefficients = S7::class_any,
    cens_vcov = S7::class_any,
    trunc_z = S7::class_any,          # covariates of the Cox model (reversed time) for the entry time (n x pt), or NULL
    trunc_formula = S7::class_any,    # text of the truncation formula, or NULL
    trunc_coefficients = S7::class_any,
    trunc_vcov = S7::class_any,
    trunc_weight = S7::class_any      # case weights 1 / H(Y_i | z_i) of the covariate-dependent entry law, or NULL
  ))

# joint direct regression of all causes at one or several times (cifreg_binom(exposure = ), ADR-044)
BinRegJointFit <- S7::new_class("BinRegJointFit", parent = SurvXFit, package = "SurvX",
  properties = list(
    times = S7::class_numeric,        # the times at which the cumulative incidences are modelled
    constant = S7::class_logical,     # effects common to the times
    K = S7::class_integer,            # number of causes
    effect = S7::class_character,     # "RR", "OR" or "SHR" for every cause
    exposure = S7::class_character,
    exposure_levels = S7::class_character,
    exposure_codes = S7::class_integer,
    E = S7::class_any,                # design of the effect: intercept and modifiers
    modifiers = S7::class_any,
    modifier_terms = S7::class_any,
    modifier_xlevels = S7::class_any,
    modifier_contrasts = S7::class_any,
    index = S7::class_any,            # role, cause, level, modifier and time of every coefficient
    events = S7::class_any,           # events of each cause up to each time
    constancy = S7::class_any,        # Wald tests of equal effects at all times (constant = FALSE), or NULL
    variance = S7::class_character,
    vcov_robust = S7::class_any,
    vcov_analytic = S7::class_any,
    weights = S7::class_any,
    cluster = S7::class_any,
    cens_group = S7::class_any,
    cens_levels = S7::class_any,
    cens_text = S7::class_any,
    cens_z = S7::class_any,
    cens_formula = S7::class_any,
    cens_coefficients = S7::class_any,
    cens_vcov = S7::class_any,
    ipcw = S7::class_any,             # n x number of times
    threads = S7::class_any
  ))

BinRegFit <- S7::new_class("BinRegFit", parent = SurvXFit, package = "SurvX",
  properties = list(
    cause = S7::class_integer,
    horizon = S7::class_numeric,      # the time at which the cumulative incidence is modelled
    link = S7::class_character,       # "logit", "cloglog" or "log"
    variance = S7::class_character,   # "analytic" or "robust"
    vcov_robust = S7::class_any,      # sandwich with the censoring weights taken as known
    vcov_analytic = S7::class_any,    # includes the estimation of the censoring model
    weights = S7::class_any,          # case weights, or NULL
    offset = S7::class_any,           # sum of the offset() terms, or NULL
    offset_terms = S7::class_any,
    cluster = S7::class_any,          # cluster identifiers, or NULL
    cens_group = S7::class_any,       # censoring groups (0-based codes), or NULL
    cens_levels = S7::class_any,
    cens_text = S7::class_any,
    cens_z = S7::class_any,           # covariates of the Cox model for the censoring time (n x pc), or NULL (no covariates)
    cens_formula = S7::class_any,
    cens_coefficients = S7::class_any,
    cens_vcov = S7::class_any,
    ipcw = S7::class_any              # the weights K_i / G_i(min(X_i, horizon)-)
  ))

PseudoGLMFit <- S7::new_class("PseudoGLMFit", parent = SurvXFit, package = "SurvX",
  properties = list(
    cause = S7::class_integer,
    type = S7::class_character,       # "cuminc", "survival", "rmst" or "rmtl"
    link = S7::class_character,       # "identity", "log", "cloglog" or "logit"
    times = S7::class_numeric,        # the time points; one intercept per time point
    variance = S7::class_character,   # "robust"
    vcov_robust = S7::class_any,
    vcov_corrected = S7::class_any,   # corrected plug-in variance, or NULL when not requested
    vcov_model = S7::class_any,       # glm variance (dispersion-scaled), for reference only
    theta = S7::class_any,            # the pseudo-observations, n x length(times)
    estimate = S7::class_any,         # the full-sample estimates at the times
    weights = S7::class_any,
    offset = S7::class_any,
    offset_terms = S7::class_any,
    cluster = S7::class_any,
    covariates = S7::class_any        # the covariate matrix, n x p (X is the stacked design)
  ))

DirectCIFFit <- S7::new_class("DirectCIFFit", parent = SurvXFit, package = "SurvX",
  properties = list(
    K = S7::class_integer,
    baseline = S7::class_character,
    link = S7::class_character,
    base_code = S7::class_integer,
    alpha_free = S7::class_integer,
    alpha_value = S7::class_numeric,
    n_knots = S7::class_integer,
    knots = S7::class_list,
    constraint = S7::class_logical,
    diagnostics = S7::class_list,
    index = S7::class_any,
    estimation = S7::class_character,
    interest = S7::class_integer,
    cond = S7::class_character,
    vcov_model = S7::class_any,
    interval = S7::class_any,         # interval-censored data: list(left, right, type), or NULL
    cond_cov = S7::class_any,         # constrained model: list(wuse, vuse), the covariates of the G_k, or NULL
    entry = S7::class_any,            # joint model: entry times (delayed entry, ADR-027), or NULL
    weights = S7::class_any,          # case weights of the rows used, or NULL
    offset = S7::class_any,           # shared offset (offset() in the formula), or NULL
    offset_terms = S7::class_any,
    cause_offset = S7::class_any,     # list of K cause-specific offsets (NULL where a cause has none), or NULL
    cause_offset_formulas = S7::class_any,
    cluster = S7::class_any,          # cluster identifiers, or NULL
    robust = S7::class_any,           # TRUE: vcov is the robust (sandwich) variance
    strata = S7::class_any,           # stratum codes 0.. of the rows, or NULL
    strata_levels = S7::class_any,
    strata_vars = S7::class_any,
    tvc = S7::class_any,              # time-varying effects of the spline baseline: list(spec, cols, causes), or NULL
    # weighted estimator (ADR-028): censoring groups, Cox models for the censoring and entry times, kind of entry weights
    cens_group = S7::class_any,       # 0-based codes of the groups of the censoring (and entry) distribution, or NULL
    cens_levels = S7::class_any,
    cens_text = S7::class_any,        # text of censoring_strata, or NULL (the model strata, or one group)
    cens_z = S7::class_any,           # covariates of the Cox model for the censoring time (censoring = ~ ...), or NULL
    cens_formula = S7::class_any,
    trunc_z = S7::class_any,          # covariates of the Cox model for the entry time (truncation = ~ ...), or NULL
    trunc_formula = S7::class_any,
    entry_weights = S7::class_any,    # "zhang" or "geskus" with delayed entry and Kaplan-Meier weights, or NULL
    cens_coefficients = S7::class_any,
    cens_vcov = S7::class_any,
    trunc_coefficients = S7::class_any,
    trunc_vcov = S7::class_any
  ))

CSCFit <- S7::new_class("CSCFit", package = "SurvX",
  properties = list(
    settings = S7::class_any,         # what was run: resolved arguments, versions, seed (methods_used()), or NULL
    model_call = S7::class_any,
    terms = S7::class_any,
    xlevels = S7::class_any,
    contrasts = S7::class_any,
    models = S7::class_list,
    K = S7::class_integer,
    ties = S7::class_character,
    product_limit = S7::class_logical,
    n = S7::class_integer,
    time = S7::class_numeric,
    status = S7::class_integer,
    X = S7::class_any,
    entry = S7::class_any,
    strata = S7::class_any,
    strata_levels = S7::class_any,
    strata_vars = S7::class_any,
    cluster = S7::class_any,
    robust = S7::class_logical,
    offset = S7::class_any,                 # shared offset() sum, one value per row used (ADR-011), or NULL
    offset_terms = S7::class_any,           # text of the offset() terms, or NULL
    cause_offset = S7::class_any,           # list of K vectors (per-cause offsets, NULL where none), or NULL
    cause_offset_formulas = S7::class_any   # list of K one-sided formulas (NULL where none), or NULL
  ))

KMFit <- S7::new_class("KMFit", package = "SurvX",
  properties = list(
    settings = S7::class_any,         # what was run: resolved arguments, versions, seed (methods_used()), or NULL
    model_call = S7::class_any,
    curves = S7::class_list,
    counts = S7::class_any,
    test = S7::class_any,
    level = S7::class_numeric,
    time = S7::class_numeric,
    status = S7::class_integer,
    group = S7::class_any
  ))

AJFit <- S7::new_class("AJFit", package = "SurvX",
  properties = list(
    settings = S7::class_any,         # what was run: resolved arguments, versions, seed (methods_used()), or NULL
    model_call = S7::class_any,
    curves = S7::class_list,
    K = S7::class_integer,
    counts = S7::class_any,
    tests = S7::class_any,
    level = S7::class_numeric,
    time = S7::class_numeric,
    status = S7::class_integer,
    group = S7::class_any,
    entry = S7::class_any,
    variance = S7::class_character
  ))

LandmarkFit <- S7::new_class("LandmarkFit", package = "SurvX",
  properties = list(
    settings = S7::class_any,         # what was run: resolved arguments, versions, seed (methods_used()), or NULL
    model_call = S7::class_any,
    landmarks = S7::class_numeric,
    horizon = S7::class_any,
    fits = S7::class_list,
    K = S7::class_integer,
    level = S7::class_numeric
  ))

RMTLFit <- S7::new_class("RMTLFit", package = "SurvX",
  properties = list(
    settings = S7::class_any,         # what was run: resolved arguments, versions, seed (methods_used()), or NULL
    model_call = S7::class_any,
    estimates = S7::class_any,
    contrasts = S7::class_any,
    tau = S7::class_numeric,
    cause = S7::class_integer,
    K = S7::class_integer,
    level = S7::class_numeric,
    variance = S7::class_character,
    counts = S7::class_any,
    covariance = S7::class_list,
    band = S7::class_character,
    critical = S7::class_numeric
  ))

# what summary() returns: a table that can be used in further computations and the text shown by print()
FitSummary <- S7::new_class("FitSummary", package = "SurvX",
  properties = list(
    model_call = S7::class_any,
    coefficients = S7::class_any,
    tables = S7::class_list,
    text = S7::class_character
  ))

ModelComparison <- S7::new_class("ModelComparison", package = "SurvX",
  properties = list(
    settings = S7::class_any,         # what was run: resolved arguments, versions, seed (methods_used()), or NULL
    model_call = S7::class_any,
    table = S7::class_any,
    fit = S7::class_any,
    folds = S7::class_integer,
    cause = S7::class_integer,
    measures = S7::class_character,
    integrated = S7::class_any,
    se = S7::class_character,
    pairs_data = S7::class_any,      # outcome and predictions, for as.data.frame(x, what = "differences")
    lr = S7::class_any,              # likelihood-ratio tests of the nested pairs, or NULL
    threshold = S7::class_any,       # sensitivity, specificity, PPV, NPV and share of positives at risk cutoffs (apparent and _cv), or NULL
    by = S7::class_character,        # the measure that names the best model
    landmark = S7::class_any         # NULL, or the landmark time and the number of subjects evaluated
  ))

# result of model_scan(): one row per candidate model in `table`
ModelScan <- S7::new_class("ModelScan", package = "SurvX",
  properties = list(
    settings = S7::class_any,         # what was run: resolved arguments, versions, seed (methods_used()), or NULL
    model_call = S7::class_any,
    type = S7::class_character,
    K = S7::class_integer,
    cause = S7::class_integer,
    goal = S7::class_character,
    depth = S7::class_character,
    times = S7::class_numeric,
    grid = S7::class_numeric,
    folds = S7::class_integer,
    seed = S7::class_integer,
    rng = S7::class_character,
    n = S7::class_integer,
    counts = S7::class_integer,
    plateau = S7::class_logical,
    table = S7::class_any,
    per_time = S7::class_any,
    measures = S7::class_character,   # the measures asked for
    threshold = S7::class_any,        # sensitivity, specificity, PPV, NPV at risk cutoffs (cross-validated), or NULL
    brier = S7::class_any,
    effects = S7::class_any,
    fits = S7::class_list,
    nonparametric = S7::class_any,
    data = S7::class_any,
    time = S7::class_numeric,
    status = S7::class_integer,
    cluster_var = S7::class_any        # frailty(): the cluster variable (folds of whole clusters), or NULL
  ))

# parametric survival regression: coefficients = (Intercept), covariates, shape parameter
ParSurvFit <- S7::new_class("ParSurvFit", parent = SurvXFit, package = "SurvX",
  properties = list(
    dist = S7::class_character,
    scale = S7::class_character,
    dist_code = S7::class_integer,
    aft = S7::class_integer,
    entry = S7::class_any,
    loglik_null = S7::class_numeric,
    event_label = S7::class_character,
    knots = S7::class_numeric,
    interval = S7::class_any,         # interval-censored data: list(left, right, type), or NULL
    weights = S7::class_any,          # case weights, or NULL
    offset = S7::class_any,           # offset of every row, or NULL
    offset_terms = S7::class_any,     # text of the offset() terms (evaluated again on new data), or NULL
    cluster = S7::class_any,          # cluster() values, or NULL
    robust = S7::class_any,           # TRUE: vcov is the sandwich over clusters (NULL or FALSE: model-based)
    vcov_model = S7::class_any,       # inverse observed information (also when vcov is the sandwich), or NULL
    strata = S7::class_any,           # stratum codes 0.. of the rows, or NULL
    strata_levels = S7::class_any,
    strata_vars = S7::class_any,
    anc = S7::class_any               # covariates of the shape parameters: see .par_anc() in parametric.R, or NULL
  ))

# parametric cause-specific hazards: one ParSurvFit per cause
ParCSCFit <- S7::new_class("ParCSCFit", package = "SurvX",
  properties = list(
    settings = S7::class_any,         # what was run: resolved arguments, versions, seed (methods_used()), or NULL
    model_call = S7::class_any,
    terms = S7::class_any,
    xlevels = S7::class_any,
    contrasts = S7::class_any,
    models = S7::class_list,
    K = S7::class_integer,
    dist = S7::class_character,
    scale = S7::class_character,
    n = S7::class_integer,
    time = S7::class_numeric,
    status = S7::class_integer,
    entry = S7::class_any,
    X = S7::class_any,
    offset = S7::class_any,           # shared offset of the rows (offset() in the formula), or NULL
    offset_terms = S7::class_any,
    cause_offset = S7::class_any,     # list of K cause-specific offsets (NULL where a cause has none), or NULL
    cause_offset_formulas = S7::class_any,
    strata = S7::class_any,           # stratum codes 0.. of the rows, or NULL
    strata_levels = S7::class_any,
    strata_vars = S7::class_any,
    cluster = S7::class_any,
    robust = S7::class_logical
  ))

# non-parametric hazard: Nelson-Aalen cumulative hazard and kernel-smoothed hazard by group and cause
HazardFit <- S7::new_class("HazardFit", package = "SurvX",
  properties = list(
    settings = S7::class_any,         # what was run: resolved arguments, versions, seed (methods_used()), or NULL
    model_call = S7::class_any,
    cumhaz = S7::class_list,
    hazard = S7::class_list,
    bandwidth = S7::class_any,
    K = S7::class_integer,
    level = S7::class_numeric,
    time = S7::class_numeric,
    status = S7::class_integer,
    group = S7::class_any,
    entry = S7::class_any             # entry times, or NULL
  ))

# result of adjusted_risk(): risks by treatment value and their contrasts, by method
# shared gamma frailty models: cox(... + frailty(id)) and parsurv(... + frailty(id))
FrailtyFit <- S7::new_class("FrailtyFit", parent = SurvXFit, package = "SurvX",
  properties = list(
    kind = S7::class_character,          # "cox" or "parametric"
    base = S7::class_any,                # parametric: a ParSurvFit with the baseline parameters
    theta = S7::class_numeric,
    theta_se = S7::class_numeric,
    vcov_full = S7::class_any,           # coefficients and log(theta)
    boundary = S7::class_logical,
    loglik0 = S7::class_numeric,         # without frailty
    lrt = S7::class_any,
    cluster = S7::class_any,             # cluster labels
    cluster_index = S7::class_integer,   # 1-based cluster of every row
    cluster_var = S7::class_character,
    shape = S7::class_numeric,
    rate = S7::class_numeric,
    basehaz = S7::class_any,             # cox: data.frame(time, hazard) of the Breslow jumps
    loglik_null = S7::class_numeric,
    offset = S7::class_any,              # cox: sum of the offset() terms, one value per row (ADR-011), or NULL
    offset_terms = S7::class_any,        # text of the offset() terms, or NULL
    fg_cause = S7::class_any,            # Fine-Gray with frailty: the cause of the subdistribution hazard; NULL otherwise
    weights = S7::class_any,             # case weights, one value per row, or NULL
    vcov_boot = S7::class_any,           # Fine-Gray with frailty and variance = "bootstrap": covariance of the coefficients over the resampled clusters; NULL otherwise
    strata = S7::class_any,              # strata() of the formula: 0-based stratum of every row, or NULL (a separate baseline hazard for each stratum)
    strata_levels = S7::class_any,
    strata_vars = S7::class_any
  ))

TurnbullFit <- S7::new_class("TurnbullFit", package = "SurvX",
  properties = list(
    settings = S7::class_any,         # what was run: resolved arguments, versions, seed (methods_used()), or NULL
    model_call = S7::class_any,
    groups = S7::class_character,     # group labels ("all" without groups)
    variable = S7::class_character,   # name of the grouping variable ("" without groups)
    fits = S7::class_list,            # per group: innermost intervals, masses, algorithm summary, data
    times = S7::class_numeric,        # time grid of the bootstrap bands
    boot = S7::class_any,             # per group: B x length(times) matrix of survival, or NULL
    B = S7::class_integer,
    level = S7::class_numeric,
    test = S7::class_any,             # logrank-type test with Finkelstein scores, or NULL
    n = S7::class_integer,
    print_times = S7::class_numeric
  ))

# predicted risks of any source (another package, a machine-learning model, Python), validated and labelled by risk_input()
SurvXRisk <- S7::new_class("SurvXRisk", package = "SurvX",
  properties = list(
    risk = S7::class_any,             # n x nt matrix of predicted risks by the times (cumulative incidence of the cause)
    times = S7::class_numeric,
    cause = S7::class_integer,
    label = S7::class_character,
    n = S7::class_integer
  ))

# result of assess(): measures of the predicted risks of one or several sources
RiskAssessment <- S7::new_class("RiskAssessment", package = "SurvX",
  properties = list(
    settings = S7::class_any,         # what was run: resolved arguments, versions, seed (methods_used()), or NULL
    model_call = S7::class_any,
    table = S7::class_any,            # one row per source and time
    calibration = S7::class_any,      # list (source) of lists (time) of calibration() results, or NULL
    decision = S7::class_any,         # DecisionCurve, or NULL
    concordance = S7::class_any,      # data frame of C indices, or NULL
    measures = S7::class_character,   # measures computed
    skipped = S7::class_any,          # data frame: measure, reason
    notes = S7::class_character,
    labels = S7::class_character,
    times = S7::class_numeric,
    cause = S7::class_integer,
    n = S7::class_integer,
    events = S7::class_numeric,       # subjects with the cause by each time
    level = S7::class_numeric,
    groups = S7::class_integer,
    censoring = S7::class_any,        # how the censoring weights were made: list(label, max_weight, check)
    landmark = S7::class_any,         # the landmark time when the assessment is conditional on being at risk at it, or NULL
    integrated = S7::class_any,       # integrated Brier score (data frame, one row per source), or NULL
    cindex_info = S7::class_any,      # list(method, tau) of the concordance index, or NULL
    roc = S7::class_any,              # list (source) of ROC curves at one time, or NULL
    slope = S7::class_any,            # calibration slope (data frame, one row per source and time), or NULL
    threshold = S7::class_any,        # sensitivity, specificity, PPV, NPV at risk cutoffs with bootstrap intervals, or NULL
    dstat = S7::class_any,            # Royston-Sauerbrei D and R2_D (data frame, one row per source), or NULL
    outcome = S7::class_any,          # a binary outcome: list(name, case, control), or NULL for a time to an event
    risks = S7::class_any,            # list (source) of n x times matrices of the predicted risks that were evaluated
    validation = S7::class_any,       # list(table, method, info) of the validation by refitting, or NULL
    pairs_data = S7::class_any,       # outcome and censoring weights, for the differences of every pair of sources
    by = S7::class_character          # the measure that names the reference of the differences
  ))

AdjustedRisk <- S7::new_class("AdjustedRisk", package = "SurvX",
  properties = list(
    settings = S7::class_any,         # what was run: resolved arguments, versions, seed (methods_used()), or NULL
    model_call = S7::class_any,
    fit = S7::class_any,
    treatment = S7::class_character,
    levels = S7::class_character,
    times = S7::class_numeric,
    cause = S7::class_integer,
    kind = S7::class_character,
    method = S7::class_character,
    risk = S7::class_any,
    contrast = S7::class_any,
    curve = S7::class_any,
    ps = S7::class_any,
    B = S7::class_integer,
    ok = S7::class_integer,
    level = S7::class_numeric,
    n = S7::class_integer,
    estimand = S7::class_character,   # target population: ATE, ATT, ATC, overlap or matching
    focal = S7::class_any,            # the treatment group of ATT and ATC, or NULL
    ps_formula = S7::class_any
  ))

# result of time_effects(): one element of `units` per analysis (the Cox model, each cause of a
# cause-specific model, or the Fine-Gray model)
TimeEffects <- S7::new_class("TimeEffects", package = "SurvX",
  properties = list(
    model_call = S7::class_any,
    fit = S7::class_any,
    kind = S7::class_character,
    units = S7::class_list,
    settings = S7::class_list,
    forms = S7::class_character,
    bootstrap = S7::class_any,
    level = S7::class_numeric
  ))

# result of ph_test(): one element of `tests` per cause (one for a Cox model)
PHTest <- S7::new_class("PHTest", package = "SurvX",
  properties = list(
    tests = S7::class_list,
    transform = S7::class_character,
    table = S7::class_any
  ))

# result of link_test(): one row of `table` per tested cause (and one for all of them together)
LinkTest <- S7::new_class("LinkTest", package = "SurvX",
  properties = list(
    table = S7::class_data.frame,
    null = S7::class_character,
    estimation = S7::class_character,
    variance = S7::class_character,
    notes = S7::class_character
  ))

# result of cum_resid_test(): table of the supremum tests, the observed and simulated score processes (ADR-030)
CumResidTest <- S7::new_class("CumResidTest", package = "SurvX",
  properties = list(
    settings = S7::class_any,         # what was run: resolved arguments, versions, seed (methods_used()), or NULL
    table = S7::class_data.frame,
    type = S7::class_character,
    estimation = S7::class_character,
    B = S7::class_integer,
    grid = S7::class_numeric,
    observed = S7::class_any,
    simulated = S7::class_any,
    sd = S7::class_numeric,
    index = S7::class_data.frame
  ))

# parametric cure model: latency coefficients first (as ParSurvFit), then the logistic model of the
# cured fraction
CureFit <- S7::new_class("CureFit", parent = SurvXFit, package = "SurvX",
  properties = list(
    dist = S7::class_character,
    scale = S7::class_character,
    dist_code = S7::class_integer,
    aft = S7::class_integer,
    entry = S7::class_any,
    knots = S7::class_numeric,
    mixture = S7::class_logical,
    Xc = S7::class_any,
    cure_terms = S7::class_any,
    cure_xlevels = S7::class_any,
    cure_contrasts = S7::class_any,
    n_latency = S7::class_integer,
    weights = S7::class_any,          # case weights, or NULL
    cluster = S7::class_any,          # cluster() values, or NULL
    robust = S7::class_any,           # TRUE: vcov is the sandwich over clusters (NULL or FALSE: model-based)
    vcov_model = S7::class_any        # inverse observed information (also when vcov is the sandwich), or NULL
  ))

# landmark supermodel on stacked landmark data fitted with fg() (ADR-016): a Fine-Gray fit plus the landmark design
LandmarkSuperFit <- S7::new_class("LandmarkSuperFit", parent = FineGrayFit, package = "SurvX",
  properties = list(
    landmarks = S7::class_numeric,
    horizon = S7::class_any,            # length of the prediction window, or NULL
    effect_text = S7::class_any,        # text of landmark_effect (a function of s), or NULL
    n_subjects = S7::class_integer,     # distinct subjects in the stacked data
    n_stacked = S7::class_integer,      # rows of the stacked data
    stacked_per_landmark = S7::class_integer
  ))

# landmark supermodel with direct binomial regression of the risk in the window (ADR-016, item 6b)
LandmarkSuperBinFit <- S7::new_class("LandmarkSuperBinFit", parent = BinRegFit, package = "SurvX",
  properties = list(
    landmarks = S7::class_numeric,
    effect_text = S7::class_any,
    n_subjects = S7::class_integer,
    n_stacked = S7::class_integer,
    stacked_per_landmark = S7::class_integer
  ))

# landmark supermodel with cause-specific Cox models (ADR-016)
LandmarkSuperCSCFit <- S7::new_class("LandmarkSuperCSCFit", parent = CSCFit, package = "SurvX",
  properties = list(
    landmarks = S7::class_numeric,
    horizon = S7::class_any,
    effect_text = S7::class_any,
    n_subjects = S7::class_integer,
    n_stacked = S7::class_integer,
    stacked_per_landmark = S7::class_integer,
    cause_interest = S7::class_integer  # cause predicted by default
  ))

# result of sample_size_surv() and power_surv(): one row per value of power or n in `result`
SurvXPower <- S7::new_class("SurvXPower", package = "SurvX",
  properties = list(
    model_call = S7::class_any,
    kind = S7::class_character,
    settings = S7::class_list,
    result = S7::class_any,
    details = S7::class_any
  ))

# result of gs_design(), and of sample_size_surv(design = ) / power_surv(design = ): a group-sequential design
SurvXGSDesign <- S7::new_class("SurvXGSDesign", package = "SurvX",
  properties = list(
    model_call = S7::class_any,
    kind = S7::class_character,
    settings = S7::class_list,
    table = S7::class_any,
    result = S7::class_list,
    bounds = S7::class_list,
    info = S7::class_numeric
  ))

# result of adaptive_design(): a two-stage adaptive design (combination test or conditional error function)
SurvXAdaptiveDesign <- S7::new_class("SurvXAdaptiveDesign", package = "SurvX",
  properties = list(
    model_call = S7::class_any,
    kind = S7::class_character,
    settings = S7::class_list,
    result = S7::class_list
  ))

# result of adaptive_analysis(): the interim analysis of a two-stage adaptive design
SurvXAdaptiveAnalysis <- S7::new_class("SurvXAdaptiveAnalysis", package = "SurvX",
  properties = list(
    model_call = S7::class_any,
    design = S7::class_any,
    settings = S7::class_list,
    result = S7::class_list
  ))

# result of separable_effects(): cumulative incidence under the four combinations of the treatment components and the effects
SurvXSeparable <- S7::new_class("SurvXSeparable", package = "SurvX",
  properties = list(
    settings = S7::class_any,         # what was run: resolved arguments, versions, seed (methods_used()), or NULL
    model_call = S7::class_any,
    formula = S7::class_any,
    treatment = S7::class_character,
    levels = S7::class_character,
    cause = S7::class_integer,
    method = S7::class_character,
    randomized = S7::class_logical,
    breaks = S7::class_double,
    times = S7::class_double,
    estimates = S7::class_any,
    effects = S7::class_any,
    coefficients = S7::class_list,
    diagnostics = S7::class_list,
    B = S7::class_integer,
    ok = S7::class_integer,
    level = S7::class_double,
    n = S7::class_integer
  ))

# result of sim_surv(): simulated survival or competing-risks data with the truth of the generating model
SurvXSim <- S7::new_class("SurvXSim", package = "SurvX",
  properties = list(
    model_call = S7::class_any,
    data = S7::class_data.frame,
    truth = S7::class_list,
    settings = S7::class_list
  ))

# result of a simulation study (sim_study()): one row per replicate, method and term, and the performance measures
SurvXSimStudy <- S7::new_class("SurvXSimStudy", package = "SurvX",
  properties = list(
    model_call = S7::class_any,
    results = S7::class_data.frame,
    summary = S7::class_data.frame,
    settings = S7::class_list
  ))

# written description of the algorithm that generated a SurvXSim object (sim_describe())
SurvXSimDescription <- S7::new_class("SurvXSimDescription", package = "SurvX",
  properties = list(
    model_call = S7::class_any,
    format = S7::class_character,
    sections = S7::class_list,
    parameters = S7::class_data.frame,
    references = S7::class_character
  ))
