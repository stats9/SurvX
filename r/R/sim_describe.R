# Written description of the data-generating mechanism of a sim_surv() result (docs/SIMULATE_DESIGN.md section 12). Text only: no number of
# the description is computed here, except the seeds of the random streams, which .seed_plus() obtains from the core. The text is built from
# the evaluated arguments stored in x@settings$spec; a component for which no sentence exists stops the builder, so that no option is left
# out silently. Elements reported: Morris, White & Crowther (2019), Stat Med 38:2074-2102, sec. 3.2 (data-generating mechanisms) and sec. 4.1
# (seeds and states of the random-number generator).

.sd_stop <- function(what) stop("sim_describe(): no description exists for ", what, "; please report this as a defect (nothing is left out silently)", call. = FALSE)

# a number as written in the call, to 15 significant digits
.sd_num <- function(v) paste(sprintf("%.15g", as.double(v)), collapse = ", ")
.sd_val <- function(v) {
  if (is.matrix(v)) return(paste0("matrix with rows (", paste(vapply(seq_len(nrow(v)), function(i) .sd_val(v[i, ]), ""), collapse = "), ("), ")"))
  if (is.numeric(v)) { s <- sprintf("%.15g", as.double(v)); if (!is.null(names(v))) s <- paste(names(v), s, sep = " = "); return(paste(s, collapse = ", ")) }
  if (inherits(v, "formula")) return(paste(trimws(deparse(v)), collapse = " "))
  if (is.function(v)) return(paste(trimws(deparse(v)), collapse = " "))      # a user function is listed as its code
  paste(as.character(v), collapse = ", ")
}
.sd_cite <- function(key, where = NULL, extension = FALSE) {
  if (is.null(.bib[[key]])) .sd_stop(paste0("the reference '", key, "'"))
  list(key = key, text = paste0(.bib[[key]][1L], if (!is.null(where)) paste0(", ", where), if (extension) "; extension of the source, checked by simulation"))
}

# ---- blocks of a section: paragraph, numbered step, formula (plain and LaTeX form) ----
.sd_p <- function(..., src = NULL) list(type = "p", text = paste0(...), src = src)
.sd_step <- function(..., src = NULL) list(type = "step", text = paste0(...), src = src)
.sd_math <- function(plain, latex) list(type = "math", text = plain, latex = latex)

# collector of the parameter table
.sd_params <- function() {
  rows <- list()
  list(add = function(component, element, name, value) rows[[length(rows) + 1L]] <<- c(component, element, name, value),
       get = function() { m <- do.call(rbind, rows); data.frame(component = m[, 1L], element = m[, 2L], parameter = m[, 3L], value = m[, 4L], stringsAsFactors = FALSE) })
}

# design columns of a one-sided formula in the generated data, with the coefficients in that order
.sd_coef <- function(fm, coef, data, extra = NULL) {
  if (is.null(fm)) return(NULL)
  mm <- tryCatch(stats::model.matrix(fm, data), error = function(e) NULL)
  if (is.null(mm)) return(paste0("coefficients ", .sd_val(coef), " of the columns of the design matrix of ", .sd_val(fm), " without its intercept"))
  cn <- colnames(mm)[colnames(mm) != "(Intercept)"]
  if (is.matrix(coef)) return(paste0("columns ", paste(cn, collapse = ", "), "; coefficients ", .sd_val(coef)))
  if (!is.null(names(coef))) coef <- coef[cn]
  paste(cn, sprintf("%.15g", as.double(coef)), sep = ": ", collapse = ", ")
}

# with 'theta' the coefficients of 'formula' are the values after the location (as sim_surv() reads them)
.sd_theta_coef <- function(sp, data) {
  if (is.null(sp[["theta"]]) || is.null(sp[["formula"]]) || identical(sp[["scale"]], "cif")) return(sp)
  p <- ncol(stats::model.matrix(sp[["formula"]], data)) - 1L
  sp[["coef"]] <- sp[["theta"]][1L + seq_len(p)]
  sp
}

# the restricted cubic spline of rp baselines and of spline models of the cumulative incidence
.sd_rcs <- function() list(.sd_p("The spline s with knots k_min < k_1 < ... < k_m < k_max (first and last value: boundary knots) and coefficients gamma_0, ..., gamma_(m+1) is",
                                 src = .sd_cite("royston_parmar2002")),
  .sd_math("s(y) = gamma_0 + gamma_1 y + sum_j gamma_(j+1) v_j(y), v_j(y) = (y - k_j)+^3 - w_j (y - k_min)+^3 - (1 - w_j) (y - k_max)+^3, w_j = (k_max - k_j) / (k_max - k_min), (a)+ = max(a, 0)",
           "s(y) = \\gamma_0 + \\gamma_1 y + \\sum_j \\gamma_{j+1} v_j(y), \\quad v_j(y) = (y - k_j)_+^3 - w_j (y - k_{min})_+^3 - (1 - w_j)(y - k_{max})_+^3, \\quad w_j = \\frac{k_{max} - k_j}{k_{max} - k_{min}}"))
.sd_rp <- function(sp) c(.sd_rcs(), list(.sd_p("In the parameter vector the first value is gamma_0, the next values are the coefficients beta of the covariates (if any) and the remaining ones are gamma_1, ...")))

# offset and covariates on the shape parameters of one event type: what they change in the formulas of its family
.sd_offset_anc <- function(cz, label, data) {
  out <- list()
  b <- if (is.null(cz[["baseline"]])) "weibull" else cz[["baseline"]]
  sc <- if (is.null(cz[["scale"]])) .sim_default_scale[[b]] else cz[["scale"]]
  if (!is.null(cz[["offset"]])) {
    o <- .sd_val(cz[["offset"]][[2L]])
    out <- c(out, list(.sd_p("Event type ", label, " has an offset, a known term with coefficient one: in the formulas of this event type beta'x is replaced by eta(x) = beta'x + o(x), with o(x) = ", o, "."),
                       .sd_math(paste0("eta(x) = beta'x + o(x), o(x) = ", o), "\\eta(x) = \\beta^\\top x + o(x)")))
  }
  if (!is.null(cz[["anc"]])) {
    out <- c(out, list(.sd_p("Event type ", label, " has covariates on its shape parameter(s): for a subject with covariates z the parameter is replaced as follows (the replacement is additive on the estimation scale of parsurv()).")))
    for (a in names(cz[["anc"]])) {
      el <- cz[["anc"]][[a]]
      cf <- .sd_coef(el[["formula"]], el[["coef"]], data)
      f <- if (b == "pwexp") { j <- sub("interval", "", a); list(paste0("rate_", j, "(z) = rate_", j, " exp(gamma'z)"), paste0("r_{", j, "}(z) = r_{", j, "} e^{\\gamma^\\top z}")) }
           else if (b == "rp") { j <- sub("gamma", "", a); list(paste0("gamma_", j, "(z) = gamma_", j, " + gamma'z"), paste0("\\gamma_{", j, "}(z) = \\gamma_{", j, "} + \\delta^\\top z")) }
           else if (a == "Q") list("Q(z) = Q + gamma'z", "Q(z) = Q + \\gamma^\\top z")
           else if (b == "gompertz" && sc != "AFT") list("shape(z) = shape + gamma'z", "\\mathrm{shape}(z) = \\mathrm{shape} + \\gamma^\\top z")
           else if (sc == "AFT") list("sigma(z) = sigma exp(gamma'z), sigma the scale of log T (formula above)", "\\sigma(z) = \\sigma e^{\\gamma^\\top z}")
           else list("shape(z) = shape exp(gamma'z)", "\\mathrm{shape}(z) = \\mathrm{shape}\\, e^{\\gamma^\\top z}")
      out <- c(out, list(.sd_p("Parameter '", a, "': covariates and coefficients gamma are ", cf, "."), .sd_math(f[[1L]], f[[2L]])))
    }
  }
  out
}

# ---- parametric families of a cause or of a censoring model ----
.sd_family <- function(sp, what) {
  b <- if (is.null(sp[["baseline"]])) "weibull" else sp[["baseline"]]
  sc <- if (is.null(sp[["scale"]]) || identical(sp[["scale"]], "subdistribution")) .sim_default_scale[[b]] else sp[["scale"]]
  aft <- identical(sc, "AFT")
  W <- switch(b, lognormal = "standard normal", loglogistic = "standard logistic", "standard minimum extreme value")
  form <- if (sc %in% c("PO", "additive")) {
    h0 <- switch(b, exponential = "H0(t) = rate t", weibull = "H0(t) = rate t^shape", gompertz = "H0(t) = rate (exp(shape t) - 1) / shape",
                 pwexp = "h0(t) = rate_j for t in the j-th interval between the cuts", rp = "log H0(t) = s(log t), s a restricted cubic spline with the knots on the log-time scale")
    if (sc == "PO") .sd_math(paste0("(1 - S(t | x)) / S(t | x) = exp(beta'x) (exp(H0(t)) - 1), S = exp(-H), H the cumulative hazard of this event type; ", h0),
                             "\\{1 - S(t \\mid x)\\}/S(t \\mid x) = e^{\\beta^\\top x} (e^{H_0(t)} - 1)")
    else .sd_math(paste0("h(t | x) = h0(t) + beta'x, h0 = dH0/dt; ", h0), "h(t \\mid x) = h_0(t) + \\beta^\\top x")
  } else if (b == "gengamma") .sd_math("log T = mu + sigma W, mu = location + beta'x; with Q != 0, Q^-2 exp(Q W) has a gamma distribution with shape Q^-2 (Q = 0: log-normal)",
                                      "\\log T = \\mu + \\sigma W,\\quad \\mu = \\mathrm{location} + \\beta^\\top x,\\quad Q^{-2} e^{QW} \\sim \\mathrm{Gamma}(Q^{-2}) \\ (Q = 0: W \\sim N(0,1))")
  else if (b == "rp") .sd_math("log H(t | x) = s(log t) + beta'x, s a restricted cubic spline with the knots on the log-time scale", "\\log H(t \\mid x) = s(\\log t) + \\beta^\\top x")
  else if (b == "pwexp") .sd_math("h(t | x) = rate_j exp(beta'x) for t in the j-th interval between the cuts", "h(t \\mid x) = r_j \\exp(\\beta^\\top x), \\quad t \\in (c_{j-1}, c_j]")
  else if (aft) .sd_math(paste0("log T = mu + sigma W, mu = location + beta'x, W ", W, if (b == "weibull") ", sigma = 1 / shape" else if (b == "exponential") ", sigma = 1" else ", sigma = shape"),
                         paste0("\\log T = \\mu + \\sigma W, \\quad \\mu = \\mathrm{location} + \\beta^\\top x, \\quad W \\text{ ", W, "}", if (b == "weibull") ", \\ \\sigma = 1/\\mathrm{shape}" else if (b == "exponential") ", \\ \\sigma = 1" else ", \\ \\sigma = \\mathrm{shape}"))
  else switch(b,
    exponential = .sd_math("H(t | x) = rate exp(beta'x) t", "H(t \\mid x) = \\mathrm{rate}\\, e^{\\beta^\\top x}\\, t"),
    weibull = .sd_math("H(t | x) = rate exp(beta'x) t^shape", "H(t \\mid x) = \\mathrm{rate}\\, e^{\\beta^\\top x}\\, t^{\\mathrm{shape}}"),
    gompertz = .sd_math("H(t | x) = rate exp(beta'x) (exp(shape t) - 1) / shape (shape = 0: rate exp(beta'x) t)", "H(t \\mid x) = \\mathrm{rate}\\, e^{\\beta^\\top x}\\, (e^{\\mathrm{shape}\\, t} - 1)/\\mathrm{shape}"),
    .sd_stop(paste0(what, " with baseline '", b, "'")))
  list(baseline = b, scale = sc, formula = form)
}

.sd_known <- c(baseline = "baseline family", scale = "scale", formula = "covariates", coef = "coefficients", rate = "rate", shape = "shape", location = "location",
               Q = "Q", theta = "parameter vector on the estimation scale of parsurv() (location, coefficients, shape parameters)", knots = "knots (log time)",
               cuts = "cut points", rates = "rates of the intervals", tt = "time-varying effects", plateau = "plateau of the baseline subdistribution", link = "link",
               rho = "rho", tau = "tau of the baseline", zeta = "zeta", lambda = "lambda", kappa = "kappa", p = "plateau p of the baseline", mu = "mu", sigma = "sigma",
               b = "b", c = "c", tvc = "time-varying effects of the spline", cond = "conditional time distribution", centre = "centre",
               offset = "offset (known term of the linear predictor)", anc = "covariates on the shape parameters",
               timing_formula = "covariates of the timing", timing_coef = "coefficients of the timing", shape_formula = "covariates of the shape", shape_coef = "coefficients of the shape")

# every element of a specification goes to the parameter table; an element without a name here stops
.sd_record <- function(P, component, element, sp, data) {
  bad <- setdiff(names(sp), names(.sd_known))
  if (length(bad)) .sd_stop(paste0("the element(s) ", paste(bad, collapse = ", "), " of ", component, " ", element))
  for (nm in names(sp)) {
    v <- sp[[nm]]
    if (is.null(v) || nm %in% c("tt", "tvc")) next
    if (nm == "anc") v <- paste(vapply(names(v), function(a) paste0(a, ", covariates ", .sd_val(v[[a]][["formula"]]), ": ", .sd_coef(v[[a]][["formula"]], v[[a]][["coef"]], data)), ""), collapse = "; ")
    if (nm %in% c("coef", "timing_coef", "shape_coef")) { fm <- sp[[switch(nm, coef = "formula", timing_coef = "timing_formula", "shape_formula")]]; v <- .sd_coef(fm, v, data) }
    P$add(component, element, if (nm == "theta" && identical(sp[["scale"]], "cif")) "spline coefficients gamma" else .sd_known[[nm]], .sd_val(v))
  }
}

.sd_tt_sentences <- function(P, label, tt, data, coef_of) {
  if (!is.null(tt[["formula"]]) || !is.null(tt[["g"]]) || !is.null(tt[["coef"]])) tt <- list(tt)
  out <- list()
  for (el in tt) {
    g <- el[["g"]]
    if (is.function(g)) {
      grid <- as.double(el[["grid"]])
      gt <- paste0("g(t) a function supplied by the user, ", .sd_val(g), ", evaluated at the grid times ", .sd_val(grid), "; it is taken linear between them and constant before the first and after the last")
      cf <- .sd_coef(el[["formula"]], el[["coef"]], data)
      P$add(coef_of, label, "time-varying effect, g = user function", cf)
    } else if (identical(g, "step")) {
      cuts <- as.double(el[["cuts"]]); to <- c(cuts[-1L], Inf)
      cm <- if (is.matrix(el[["coef"]])) el[["coef"]] else matrix(el[["coef"]], ncol = length(cuts))
      gt <- paste0("g(t) = I(c_j < t <= c_(j+1)), one indicator for every interval after a cut (cuts ", .sd_val(cuts), "; the last interval has no upper end), each coefficient being the departure of its interval from the value before the first cut")
      cf <- character(length(cuts))
      for (j in seq_along(cuts)) {
        v <- .sd_coef(el[["formula"]], cm[, j], data)
        iv <- paste0("(", .sd_num(cuts[j]), ", ", .sd_num(to[j]), "]")
        P$add(coef_of, label, paste0("time-varying effect, g = step, interval ", iv), v)
        cf[j] <- paste0(iv, " ", v)
      }
      cf <- paste(cf, collapse = "; ")
    } else {
      gt <- switch(g, linear = "g(t) = t", log = "g(t) = log t", .sd_stop(paste0("the form g = '", g, "' of a time-varying effect")))
      cf <- .sd_coef(el[["formula"]], el[["coef"]], data)
      P$add(coef_of, label, paste0("time-varying effect, g = ", g), cf)
    }
    out[[length(out) + 1L]] <- .sd_p("Time-varying effect of ", .sd_val(el[["formula"]]), " with ", gt, ": ", cf, ".", src = .sd_cite("therneau2000", "sec. 6.2"))
  }
  out
}

.sd_cif_form <- function(b) switch(b,
  gompertz = .sd_math("u(t) = tau (exp(rho t) - 1) / rho", "u(t) = \\tau (e^{\\rho t} - 1)/\\rho"),
  gompertz3 = .sd_math("u(t) = tau / (rho zeta) (exp(zeta exp(rho t)) - exp(zeta))", "u(t) = \\frac{\\tau}{\\rho\\zeta} (e^{\\zeta e^{\\rho t}} - e^{\\zeta})"),
  weibull = .sd_math("u(t) = (lambda t)^kappa", "u(t) = (\\lambda t)^{\\kappa}"),
  spline = .sd_math("log u(t) = s(log t; gamma), a restricted cubic spline", "\\log u(t) = s(\\log t; \\gamma)"),
  logistic3 = .sd_math("F0(t) = p (exp(b (t - c)) - exp(-b c)) / (1 + exp(b (t - c)))", "F_0(t) = p\\, \\frac{e^{b(t-c)} - e^{-bc}}{1 + e^{b(t-c)}}"),
  mix_weibull = .sd_math("F0(t) = p (1 - exp(-(lambda t)^kappa))", "F_0(t) = p\\, (1 - e^{-(\\lambda t)^{\\kappa}})"),
  mix_loglogistic = .sd_math("F0(t) = p (lambda t)^kappa / (1 + (lambda t)^kappa)", "F_0(t) = p\\, \\frac{(\\lambda t)^{\\kappa}}{1 + (\\lambda t)^{\\kappa}}"),
  mix_lognormal = .sd_math("F0(t) = p Phi((log t - mu) / sigma)", "F_0(t) = p\\, \\Phi\\{(\\log t - \\mu)/\\sigma\\}"),
  .sd_stop(paste0("the baseline '", b, "' of a model of the cumulative incidence")))

.sd_mechanism <- function(P, m, label, data) {
  if (is.function(m)) {
    P$add("censoring", label, "user function", paste(trimws(deparse(m)), collapse = " "))
    return(paste0(label, ": times returned by a function supplied by the user, whose code is listed in the table of parameters; the package cannot describe what it does."))
  }
  k <- m$kind
  txt <- switch(k,
    administrative = paste0("every subject censored at ", .sd_num(m$time), " (administrative)"),
    exponential = paste0("exponential with rate ", .sd_num(m$rate), ", C = -log(1 - U) / rate"),
    weibull = paste0("Weibull with S(t) = exp(-(t / scale)^shape), shape ", .sd_num(m$shape), ", scale ", .sd_num(m$scale)),
    uniform = paste0("uniform on (", .sd_num(m$min), ", ", .sd_num(m$max), "), C = min + (max - min) U"),
    informative = paste0("informative: hazard rate * shape * t^(shape - 1) * z^strength with rate ", .sd_num(m$rate), ", shape ", .sd_num(m$shape), ", strength ", .sd_num(m$strength), ", z the frailty of the subject"),
    dependent = , model = {
      m$spec <- .sd_theta_coef(m$spec, data)
      fam <- .sd_family(m$spec, "the censoring model")
      .sd_record(P, "censoring", label, m$spec, data)
      paste0(fam$baseline, " model on the ", fam$scale, " scale, ", fam$formula$text, if (!is.null(m$spec[["formula"]])) paste0(", covariates ", .sd_val(m$spec[["formula"]])), " (parameters in the table)")
    },
    .sd_stop(paste0("the censoring mechanism '", k, "'")))
  if (!k %in% c("dependent", "model")) for (nm in setdiff(names(m), "kind")) P$add("censoring", label, nm, .sd_val(m[[nm]]))
  paste0(label, ": ", txt, ".")
}

# the mechanisms of the argument 'censoring' (a mechanism, a function, a list of them or one parametric specification)
.sd_mechanisms <- function(censoring) {
  m <- .sim_cens_parse(censoring)
  if (is.null(m) && !is.null(censoring)) m <- list(.sim_cens("model", spec = censoring))
  m
}

.sim_description <- function(x) {
  s <- x@settings; spec <- s$spec
  if (is.null(spec)) stop("this object does not store the evaluated arguments (it was made by an earlier version of the package); create it again with sim_surv()", call. = FALSE)
  hx <- isTRUE(spec$hazard_function)
  known <- c("n", "causes", "data", "covariates", "cor", "censoring", "censoring_strata", "entry", "interval", "cluster", "frailty", "cure", "target", "tau", "round", "separable", "truth",
             "times", "tmax", "truth_at", "time_covariates", "truth_paths", "seed", "rng", "rng_kind", "versions", "marker", "weights", "measure_times", "trial", "hazard_function")
  if (length(bad <- setdiff(names(spec), known))) .sd_stop(paste0("the argument(s) ", paste(bad, collapse = ", ")))
  P <- .sd_params(); d <- x@data; K <- s$K; lab <- s$causes; seed <- s$seed
  causes <- spec$causes
  if (!is.null(causes$baseline) || !is.null(causes$rate) || !is.null(causes$formula) || !is.null(causes$theta) || !is.null(causes$by)) causes <- list(causes)
  # a baseline by stratum: the steps below describe the first stratum, and a further step states what every stratum replaces
  strat <- list()
  for (k in seq_along(causes)) {
    cz <- causes[[k]]
    if (is.null(cz[["by"]])) next
    lev <- names(cz[["by"]])
    strat[[length(strat) + 1L]] <- list(cause = k, formula = cz[["strata"]], by = cz[["by"]])
    first <- cz[["by"]][[1L]]
    cz <- cz[setdiff(names(cz), c("strata", "by"))]
    cz[names(first)] <- first
    causes[[k]] <- cz
    for (l in lev) for (nm in names(strat[[length(strat)]]$by[[l]])) P$add("event", lab[k], paste0("stratum ", l, ": ", nm), .sd_val(strat[[length(strat)]]$by[[l]][[nm]]))
  }
  tg <- s$target
  censoring <- spec$censoring
  if (!is.null(tg)) {                      # the solved values are the ones that generated the data
    causes <- tg$causes
    if (!is.null(tg$censoring)) censoring <- c(Filter(function(m) !is.function(m) && m$kind == "administrative", .sd_mechanisms(censoring)), list(tg$censoring))
  }
  data <- d
  # censoring in discrete time and covariates that change over follow-up have their own paragraphs and streams
  censd <- NULL
  if (.sim_tv_censoring(censoring)) { censd <- censoring; censoring <- NULL }
  continuous_tv <- !is.null(spec$measure_times)
  ctvn <- if (continuous_tv) names(spec$time_covariates)
  tvn <- if (continuous_tv) NULL else names(spec$time_covariates)
  tvm <- length(tvn) > 0L || !is.null(censd)
  if (tvm) { if (length(tvn)) data[paste0(tvn, "_lag")] <- data[tvn]; data$k <- 1 }
  if (continuous_tv) { data[paste0(ctvn, "_lag")] <- data[ctvn]; data$k <- 1 }
  tl <- spec$trial
  switching <- !is.null(tl) && (tl$noncompliance > 0 || tl$dropin > 0)
  planned <- if (is.null(tl)) s$n else s$trial$planned      # the number of subjects generated
  causes <- lapply(causes, .sd_theta_coef, data = data)
  scales <- vapply(causes, function(cz) if (is.null(cz[["scale"]])) "" else as.character(cz[["scale"]]), "")
  cif <- any(scales == "cif"); sub <- any(scales == "subdistribution"); disc <- any(scales == "discrete")
  has_tt <- any(vapply(causes, function(cz) !is.null(cz[["tt"]]), NA))
  off <- function(k) format(as.integer(.seed_plus(seed, k)))

  # ---- 1. overview ----
  over <- list(.sd_p("A data set of ", planned, " subjects with ", K, if (K == 1L) " event type (" else " event types (", paste(lab, collapse = ", "),
                     ") was simulated with sim_surv() of the R package SurvX (version ", spec$versions[["SurvX"]], ", R ", spec$versions[["R"]], "). ",
                     "The observed variables are ", if (length(tvn) || continuous_tv) "the follow-up intervals" else if (is.null(spec$interval)) "the time" else "the limits left and right of the interval that holds the event time", ", the status (0 censored, otherwise the number of the event type)", if (!is.null(spec$entry)) ", the entry time",
                     if (!is.null(spec$cluster)) ", the cluster", if (!is.null(tl)) ", the calendar time of entry (accrual)", if (switching) ", the time of the change of arm (switch_time)", " and the covariates.",
                     if (!is.null(tl)) paste0(" ", planned, " subjects were generated; the data hold the ", s$n, " who had entered at the last analysis."),
                     if (length(tvn) || continuous_tv) " Because covariates change over follow-up, the data have one row per subject and interval: id, start, stop, status (0 on every row but possibly the last) and the covariate values in force on (start, stop].", src = .sd_cite("morris2019", "sec. 3.2")))

  # ---- 2. covariates ----
  cov <- list()
  if (!is.null(spec$covariates)) {
    drawn <- character(0)
    for (nm in names(spec$covariates)) {
      cv <- spec$covariates[[nm]]
      txt <- if (is.function(cv)) {
        P$add("covariate", nm, "user function", paste(trimws(deparse(cv)), collapse = " "))
        "values returned by a function supplied by the user (code in the table of parameters); the package cannot describe the distribution"
      } else switch(cv$kind,
        normal = paste0("normal with mean ", .sd_num(cv$a), " and standard deviation ", .sd_num(cv$b)),
        binary = if (is.null(cv$formula)) paste0("binary with P(1) = ", .sd_num(cv$a))
                 else paste0("binary, assigned by a logistic model of other covariates: P(1) = expit(logit(", .sd_num(cv$a), ") + gamma'z) with ", .sd_coef(cv$formula, cv$coef, data)),
        uniform = paste0("uniform on (", .sd_num(cv$a), ", ", .sd_num(cv$b), ")"),
        categorical = paste0("categorical with levels ", paste(cv$levels, collapse = ", "), " and probabilities ", .sd_num(cv$prob)),
        fixed = "fixed values supplied by the user, reused as they are",
        .sd_stop(paste0("the covariate kind '", cv$kind, "'")))
      if (!is.function(cv)) {
        P$add("covariate", nm, "distribution", txt)
        if (cv$kind != "fixed" && is.null(cv$formula)) drawn <- c(drawn, nm)
      }
      dep <- !is.function(cv) && !is.null(cv$formula)
      cov[[length(cov) + 1L]] <- if (dep) .sd_p(nm, ": ", txt, ". It is drawn after the covariates without a formula (in the order of the list), from its own stream with seed ", off(400L + match(nm, names(spec$covariates))),
          ": one number U per subject, and the value is 1 when U > 1 - P(1).", src = .sd_cite("robins2000")) else .sd_p(nm, ": ", txt, ".")
    }
    if (length(drawn)) {
      cov <- c(cov, list(.sd_p("The covariates drawn by the package use the stream with seed ", off(1L), ", in the order ", paste(drawn, collapse = ", "), ". ",
        if (is.null(spec$cor)) "They are independent: a normal covariate is mean + sd * qnorm(U); a binary one is 1 when U > 1 - p; a uniform one is min + (max - min) U; a categorical one is the first level whose cumulative probability reaches U."
        else "They are linked by a Gaussian copula: independent standard normal scores e = qnorm(U) are drawn for all of them, z = L e with L the lower Cholesky factor of the correlation matrix (one number stands for the correlation of every pair), and each covariate is the quantile of its distribution at pnorm(z) (a normal one is mean + sd z; binary 1 when pnorm(z) > 1 - p).",
        src = .sd_cite("beyersmann2009", "sec. 4.5", extension = !is.null(spec$cor)))))
      if (!is.null(spec$cor)) P$add("covariate", "all", "correlation of the normal scores", .sd_val(spec$cor))
    }
  } else if (!is.null(spec$data)) {
    cov <- list(.sd_p("The covariates were supplied as a data frame with ", spec$data$rows, " rows and the columns ", paste(spec$data$columns, collapse = ", "),
                      "; they were used as they are and are not random. Their origin must be described by the user."))
  } else cov <- list(.sd_p("No covariates."))

  if (length(tvn) || continuous_tv) {
    tv <- spec$time_covariates
    tvl <- names(tv)
    if (continuous_tv) cov <- c(cov, list(.sd_p("The following covariates change over follow-up. They are measured at the times 0 = b_1 < b_2 < ... < b_J = ", .sd_num(spec$measure_times),
      " and held constant until the next measurement: interval j is (b_j, b_(j+1)], the last one without an upper end.")))
    cov <- c(cov, list(.sd_p(if (continuous_tv) "The value in force in interval j is drawn at b_j. At each measurement the covariates are drawn in the order " else "The following covariates change over follow-up. Value 0 is the one in force in interval 1; value j - 1, measured at the end of interval j - 1, is in force in interval j. At each measurement they are drawn in the order ", paste(tvl, collapse = ", "),
      "; a formula may use the baseline covariates, the current value of a covariate listed before, the previous value of any covariate (name_lag) and the number k of the interval in which the value is in force. A binary covariate has P(1) = expit(intercept + gamma'z) and is 1 when U > 1 - P(1); a normal one is intercept + gamma'z + sd * qnorm(U).",
      src = .sd_cite("stensrud2021", "sec. 2 and 6.2", extension = continuous_tv))),
      list(.sd_math("binary: P(L_j = 1) = expit(a + gamma'z_j), L_j = I(U > 1 - P(L_j = 1)); normal: L_j = a + gamma'z_j + sd qnorm(U)",
                    "\\Pr(L_j = 1) = \\mathrm{expit}(a + \\gamma^\\top z_j), \\qquad L_j = a + \\gamma^\\top z_j + \\mathrm{sd}\\, \\Phi^{-1}(U)")))
    for (c in seq_along(tv)) {
      z <- tv[[c]]; nm <- tvl[c]
      ini <- z[["initial"]]; if (is.null(ini)) ini <- list(intercept = z[["intercept"]], sd = z[["sd"]])
      if (is.null(ini[["sd"]])) ini$sd <- z[["sd"]]
      txt <- function(m) paste0("intercept ", .sd_num(m[["intercept"]]), if (z$type == "normal") paste0(", sd ", .sd_num(m[["sd"]])), "; covariates: ", if (is.null(m[["formula"]])) "none" else .sd_coef(m[["formula"]], m[["coef"]], data))
      P$add("time covariate", nm, "type", z$type); P$add("time covariate", nm, "value at time 0", txt(ini)); P$add("time covariate", nm, "later values", txt(z))
      if (!is.null(z[["component"]])) P$add("time covariate", nm, "component of the treatment", z$component)
      cov <- c(cov, list(.sd_p(nm, " (", z$type, "): at time 0, ", txt(ini), ". Later values: ", txt(z), ".")))
    }
  }

  # ---- 3. model of the event times ----
  model <- list()
  if (hx) {
    grid <- s$grid
    P$add("hazard function", "all", "grid", .sd_num(grid))
    for (k in seq_len(K)) P$add("hazard function", lab[k], "code of h(t, x)", .sd_val(causes[[k]][["hazard"]]))
    model <- c(list(.sd_p("The cause-specific hazards are functions h_k(t, x) of time and of the covariates of a subject, supplied by the user. Their code is:", src = .sd_cite("beyersmann2009", "sec. 3.1"))),
      lapply(seq_len(K), function(k) .sd_p("Event type ", k, " (", lab[k], "): ", .sd_val(causes[[k]][["hazard"]]))),
      list(.sd_p("The hazards that generated the data are not the functions themselves but their piecewise constant form on the grid 0 = g_0 < g_1 < ... < g_J, J = ", length(grid), ", g_1, ..., g_J = ", .sd_num(grid),
                 ". In interval j = (g_(j-1), g_j] the hazard of a subject is the mean of the function over the interval by the three-point Gauss-Legendre rule:", src = .sd_cite("abramowitz_stegun1964", "table 25.4")),
           .sd_math("lambda_kj(x) = {5 h_k(m_j - d_j, x) + 8 h_k(m_j, x) + 5 h_k(m_j + d_j, x)} / 18, m_j = (g_(j-1) + g_j) / 2, d_j = sqrt(0.6) (g_j - g_(j-1)) / 2",
                    "\\lambda_{kj}(x) = \\frac{5 h_k(m_j - d_j, x) + 8 h_k(m_j, x) + 5 h_k(m_j + d_j, x)}{18}, \\quad m_j = \\frac{g_{j-1} + g_j}{2}, \\quad d_j = \\sqrt{0.6}\\,\\frac{g_j - g_{j-1}}{2}")))
  } else if (disc) {
    br <- as.double(causes[[1L]][["breaks"]]); nk <- length(br) - 1L
    P$add("event", "both", "end points of the intervals (breaks)", .sd_num(br))
    model <- list(.sd_p("Time is discrete: interval j = 1, ..., ", nk, " is (breaks[j], breaks[j + 1]] and an event of interval j has the time breaks[j + 1]. Within an interval the competing event (type 2, ", lab[2L], ") precedes the event of interest (type 1, ", lab[1L], ").",
                        src = .sd_cite("stensrud2021", "Appendix E")),
                  .sd_math("logit h_k(j | x) = intercept_k(j) + beta_k(j)'x", "\\mathrm{logit}\\, h_k(j \\mid x) = \\alpha_{kj} + \\beta_{kj}^\\top x"))
    for (k in 1:2) {
      cz <- causes[[k]]
      if (length(bad <- setdiff(names(cz), c("scale", "breaks", "intercept", "formula", "coef")))) .sd_stop(paste0("the element(s) ", paste(bad, collapse = ", "), " of a discrete cause"))
      P$add("event", lab[k], "intercepts of the intervals (one value: all intervals)", .sd_num(cz[["intercept"]]))
      cf <- "none"
      if (!is.null(cz[["formula"]])) {
        cf <- if (!is.matrix(cz[["coef"]])) .sd_coef(cz[["formula"]], cz[["coef"]], data)
              else paste0("one set per interval: ", paste(vapply(seq_len(nk), function(i) paste0("interval ", i, " (", .sd_coef(cz[["formula"]], cz[["coef"]][, i], data), ")"), ""), collapse = ", "))
        P$add("event", lab[k], "log odds ratios of the hazard", cf)
      }
      model <- c(model, list(.sd_p("Event type ", k, " (", lab[k], "): intercepts ", .sd_num(cz[["intercept"]]), "; covariates: ", cf, ".", src = .sd_cite("stensrud2020", "sec. 6.2"))))
    }
  } else if (cif) {
    constrained <- any(scales == "cif_conditional")
    model <- list(.sd_p("The model is specified through the cumulative incidence F_k(t | x) = P(T <= t, type k | x)", if (constrained) " (constrained model)." else " of every event type (joint model).", src = .sd_cite("jeong_fine2007")))
    for (k in seq_len(if (constrained) 1L else K)) {
      cz <- causes[[k]]; b <- if (is.null(cz[["baseline"]])) "gompertz" else cz[["baseline"]]
      al <- .sim_cif_link(cz, lab[k])
      .sd_record(P, "event", lab[k], cz, data)
      model <- c(model, list(.sd_p("Event type ", k, " (", lab[k], "): baseline ", b, ", link with alpha = ", .sd_num(al), " (0: proportional subdistribution hazards, 1: proportional odds), eta = beta'x",
        if (!is.null(cz[["formula"]])) paste0(" with ", .sd_coef(cz[["formula"]], cz[["coef"]], data)) else " = 0", "."), .sd_cif_form(b)))
      model <- c(model, list(if (al == 0) .sd_math("F_k(t | x) = 1 - exp(-exp(eta) u(t))", "F_k(t \\mid x) = 1 - \\exp\\{-e^{\\eta} u(t)\\}")
                             else .sd_math("F_k(t | x) = 1 - (1 + alpha exp(eta) u(t))^(-1/alpha)", "F_k(t \\mid x) = 1 - \\{1 + \\alpha e^{\\eta} u(t)\\}^{-1/\\alpha}")))
      if (b == "spline") model <- c(model, list(.sd_p("Here s is evaluated at y = (log t - k_min) / (k_max - k_min) with the knots rescaled in the same way (so k_min becomes 0 and k_max 1); the coefficients gamma refer to this scale.")), .sd_rcs())
      if (b %in% c("logistic3", "mix_weibull", "mix_loglogistic", "mix_lognormal"))
        model <- c(model, list(.sd_math("u(t) = ((1 - F0(t))^(-alpha) - 1) / alpha (alpha = 0: -log(1 - F0(t)))", "u(t) = \\{(1 - F_0(t))^{-\\alpha} - 1\\}/\\alpha")))
      if (!is.null(cz[["tvc"]])) {
        J <- length(cz[["knots"]]) - 1L
        cm <- if (is.matrix(cz[["tvc"]][["coef"]])) cz[["tvc"]][["coef"]] else matrix(cz[["tvc"]][["coef"]], nrow = 1L)
        v <- character(J)
        for (j in seq_len(J)) {
          v[j] <- .sd_coef(cz[["tvc"]][["formula"]], cm[, j], data)
          P$add("event", lab[k], paste0("time-varying effects on spline coefficient ", j), v[j])
        }
        model <- c(model, list(.sd_p("The covariates of ", .sd_val(cz[["tvc"]][["formula"]]), " act on the spline coefficients, log u(t) = s(log t; gamma + delta'z): gamma_j becomes gamma_j + delta_j'z for j = 1, ..., ", J,
          " (gamma_0 is not changed), with ", paste0("delta_", seq_len(J), " = (", v, ")", collapse = ", "), ".", src = .sd_cite("mozumder2018", "eq. (21)"))))
      }
    }
    if (constrained) {
      cz <- causes[[2L]]
      .sd_record(P, "event", lab[2L], cz, data)
      G <- switch(cz[["cond"]], logistic = "G(t) = (1 - exp(-rate t)) / (1 + exp(-rate (t - centre)))", weibull = "G(t) = 1 - exp(-(lambda t)^kappa)",
                  loglogistic = "G(t) = (lambda t)^kappa / (1 + (lambda t)^kappa)", lognormal = "G(t) = Phi((log t - mu) / sigma)", .sd_stop("this conditional distribution"))
      model <- c(model, list(.sd_p("Event type 2 (", lab[2L], ") takes the remaining probability: F_2(t | x) = (1 - F_1(inf | x)) G(t) with ", G, " (", cz[["cond"]], ").",
        if (!is.null(cz[["timing_formula"]])) " The covariates of the timing rescale time, exp(eta) being a time ratio." else "",
        if (!is.null(cz[["shape_formula"]])) " The covariates of the shape are added to the logarithm of kappa (Weibull and log-logistic forms), of sigma (log-normal form) or of rate (logistic form)." else "", src = .sd_cite("shi2013"))))
    }
  } else if (sub) {
    s1 <- causes[[1L]]; fam <- .sd_family(s1[setdiff(names(s1), c("scale", "plateau", "formula", "coef", "tt"))], "the baseline of the subdistribution")
    .sd_record(P, "event", lab[1L], s1, data)
    model <- list(.sd_p("Event type 1 (", lab[1L], ") has a proportional subdistribution hazard (Fine and Gray model) with baseline F_10(t) = p0 G(t), p0 = ", .sd_num(s1[["plateau"]]),
                        ", where G is the ", fam$baseline, " distribution with ", fam$formula$text, " without covariates, and eta = beta'x",
                        if (!is.null(s1[["formula"]])) paste0(" with ", .sd_coef(s1[["formula"]], s1[["coef"]], data)) else " = 0", ".", src = .sd_cite("beyersmann2012", "eq. (5.59)")),
                  .sd_math("F_1(t | x) = 1 - (1 - p0 G(t))^exp(eta)", "F_1(t \\mid x) = 1 - \\{1 - p_0 G(t)\\}^{\\exp(\\eta)}"))
    if (fam$baseline == "rp") model <- c(model, .sd_rp(s1))
    if (!is.null(s1[["tt"]])) model <- c(model, list(.sd_p("The time-varying effects act on the subdistribution hazard of event type 1:"),
      .sd_math("lambda_1(t | x) = lambda_10(t) exp(eta + sum_j g_j(t) gamma_j'z_j), lambda_10 = p0 G'(t) / (1 - p0 G(t))", "\\lambda_1(t \\mid x) = \\lambda_{10}(t) \\exp\\{\\eta + \\sum_j g_j(t) \\gamma_j^\\top z_j\\}")),
      .sd_tt_sentences(P, lab[1L], s1[["tt"]], data, "event"))
    fam2 <- .sd_family(causes[[2L]], lab[2L])
    .sd_record(P, "event", lab[2L], causes[[2L]], data)
    model <- c(model, list(.sd_p("Event type 2 (", lab[2L], ") is the competing event; its time, given that it occurs, has the ", fam2$baseline, " distribution on the ", fam2$scale, " scale, ",
      "covariates: ", if (!is.null(causes[[2L]][["formula"]])) .sd_coef(causes[[2L]][["formula"]], causes[[2L]][["coef"]], data) else "none", "."), fam2$formula), if (fam2$baseline == "rp") .sd_rp(causes[[2L]]))
  } else {
    model <- list(.sd_p(if (K == 1L) "The event time has the following hazard model." else "The process is specified through the cause-specific hazards h_k(t | x) = dH_k(t | x) / dt.", src = .sd_cite("beyersmann2009", "sec. 3.1")))
    for (k in seq_len(K)) {
      cz <- causes[[k]]; fam <- .sd_family(cz, lab[k])
      if (fam$scale == "PO") model <- c(model, list(.sd_p("Event type ", k, " has proportional odds.", src = .sd_cite("royston_parmar2002", "sec. 2"))))
      if (fam$scale == "additive") model <- c(model, list(.sd_p("Event type ", k, " has additive effects on its hazard.", src = .sd_cite("lin_ying1994"))))
      .sd_record(P, "event", lab[k], cz, data)
      model <- c(model, list(.sd_p("Event type ", k, " (", lab[k], "): ", fam$baseline, " on the ", fam$scale, " scale, covariates: ",
        if (!is.null(cz[["formula"]])) .sd_coef(cz[["formula"]], cz[["coef"]], data) else "none", "; baseline parameters in the table."), fam$formula), if (fam$baseline == "rp") .sd_rp(cz))
      if (!is.null(cz[["tt"]])) model <- c(model, list(.sd_math("h_k(t | x) = h_k0(t | x) exp(sum_j g_j(t) gamma_j'z_j)", "h_k(t \\mid x) = h_{k0}(t \\mid x) \\exp\\{\\sum_j g_j(t) \\gamma_j^\\top z_j\\}")),
                                                     .sd_tt_sentences(P, lab[k], cz[["tt"]], data, "event"))
    }
  }
  if (!hx && !disc) for (k in seq_along(causes)) model <- c(model, .sd_offset_anc(causes[[k]], lab[k], data))
  if (!hx && !is.null(s$origin)) model <- c(model, list(.sd_p(paste(s$origin, collapse = ". "), ". For a table of times t_j and cumulative hazards H_j the rate of interval j is (H_j - H_(j-1)) / (t_j - t_(j-1)), with t_0 = 0 and H_0 = 0; for a fitted model the times are its failure times and H its baseline cumulative hazard. The cuts and rates used are in the table.",
    src = .sd_cite("breslow1974"))))
  if (!is.null(s$cure)) {
    cu <- spec$cure
    if (length(bad <- setdiff(names(cu), c("type", "fraction", "formula", "coef")))) .sd_stop(paste0("the element(s) ", paste(bad, collapse = ", "), " of 'cure'"))
    P$add("cure", s$cure$type, "cured fraction at covariates zero", .sd_num(cu$fraction))
    if (!is.null(cu$formula)) P$add("cure", s$cure$type, "log odds ratios of being cured", .sd_coef(cu$formula, cu$coef, data))
    mix <- s$cure$type == "mixture"
    model <- c(model, list(.sd_p("A cured fraction pi(x) = expit(logit(", .sd_num(cu$fraction), ") + gamma'z)", if (!is.null(cu$formula)) paste0(" with ", .sd_coef(cu$formula, cu$coef, data)) else "",
        " is added (", s$cure$type, " model); S_u is the survival function of the model above, F_u = 1 - S_u.", src = if (mix) .sd_cite("farewell1982") else .sd_cite("chen1999", "sec. 2")),
      if (mix) .sd_math("S(t | x) = pi(x) + (1 - pi(x)) S_u(t | x)", "S(t \\mid x) = \\pi(x) + \\{1 - \\pi(x)\\} S_u(t \\mid x)")
      else .sd_math("S(t | x) = pi(x)^F_u(t | x)", "S(t \\mid x) = \\pi(x)^{F_u(t \\mid x)}")))
  }
  if (identical(s$frailty$type, "marginal")) {
    fr <- s$frailty
    P$add("cluster effect", "gamma", "variance", .sd_num(fr$variance))
    model <- c(model, list(.sd_p("The event of the first type is dependent within a cluster. Conditionally on a cluster effect z, gamma distributed with mean 1 and variance v = ", .sd_num(fr$variance),
      ", its cumulative incidence is P1(t | x, z) = 1 - exp(-z psi^-1(1 - P1(t | x))), with psi(s) = (1 + v s)^(-1/v) and P1(t | x) the model above, which is therefore the marginal cumulative incidence. ",
      "z is the quantile of its distribution at a uniform number from the stream with seed ", off(2L), " (state i for cluster i). For subject i, E = -log(U) from the stream with seed ", off(3L),
      " and U1 = 1 - (1 + v E / z)^(-1/v) is uniform on (0, 1); U1 replaces the uniform number that decides the first event type, and its time is the value at which P1(t | x) = U1.",
      src = .sd_cite("scheike_sun2010", "sec. 2.1, eq. (1)", extension = TRUE))))
  } else if (!is.null(s$frailty)) {
    fr <- s$frailty
    if (length(bad <- setdiff(names(spec$frailty), c("dist", "variance", "level", "shared_across_causes", "cor", "type")))) .sd_stop(paste0("the element(s) ", paste(bad, collapse = ", "), " of 'frailty'"))
    P$add("frailty", fr$dist, "variance", .sd_num(fr$variance)); P$add("frailty", fr$dist, "level", fr$level)
    if (K > 1L) P$add("frailty", fr$dist, "shared by the event types", as.character(fr$shared))
    if (!is.null(spec$frailty$cor)) P$add("frailty", fr$dist, "correlation of the normal scores", .sd_val(spec$frailty$cor))
    model <- c(model, list(.sd_p(if (isTRUE(s$subdistribution)) "The subdistribution hazard of the first event type and the hazard of the time distribution of the second are multiplied" else "Every hazard is multiplied", " by an unobserved frailty z with mean 1 and variance ", .sd_num(fr$variance), ", ",
      if (fr$dist == "gamma") "gamma distributed (shape and rate 1 / variance)" else "log-normally distributed (log z normal with mean -s^2/2 and variance s^2 = log(1 + variance))",
      ", one per ", fr$level, if (K > 1L) (if (fr$shared) ", shared by the event types" else ", one per event type") else "",
      ". It is drawn as the quantile of its distribution at a uniform number from the stream with seed ", off(2L), ", in which the i-th state belongs to ", fr$level, " i",
      if (K > 1L && !fr$shared) " and gives one number per event type, in their order" else "",
      if (!is.null(spec$frailty$cor)) "; the frailties of the event types are linked by a Gaussian copula (e = qnorm(U), z = L e with L the lower Cholesky factor of the correlation matrix, U replaced by pnorm(z); one number stands for the correlation of every pair)" else "", ".",
      src = .sd_cite(if (fr$dist == "gamma") "clayton1978" else "balan_putter2020", extension = !is.null(spec$frailty$cor)))))
  }
  if (!is.null(spec$cluster)) {
    cl <- s$clusters
    P$add("cluster", "all", "number of clusters", .sd_num(cl[["n"]])); P$add("cluster", "all", "cluster sizes", paste(unique(c(cl[["size_min"]], cl[["size_max"]])), collapse = " to "))
    model <- c(model, list(.sd_p("Subjects are grouped into ", cl[["n"]], " clusters (", if (inherits(spec$cluster, "formula")) paste0("given by ", .sd_val(spec$cluster)) else "consecutive blocks of equal size", ")",
                                  if (is.null(s$frailty)) "; the clusters carry no dependence." else ".")))
  }

  # ---- 4. algorithm ----
  groups <- !is.null(spec$censoring_strata)
  mech <- if (!groups) .sd_mechanisms(censoring)
  all_mech <- if (groups) unlist(lapply(censoring, .sd_mechanisms), recursive = FALSE) else mech
  tau <- if (is.null(tl)) s$tau else s$trial$end
  alg <- list(.sd_p("The following steps are applied to every subject i = 1, ..., n. U denotes a uniform number on (0, 1); the numbers of one subject are used in the order stated. The quantile of a distribution at U is the time at which its distribution function (not its survival function) equals U."))
  if (hx) {
    alg <- c(alg, list(
      .sd_step("Draw U1, U2 from the stream with seed ", off(0L), ". With the all-cause hazard lambda_j(x) = sum_k lambda_kj(x) and its cumulative value Lambda(t | x), the event time solves Lambda(T | x) = -log(1 - U1); in the interval j that holds the solution,", src = .sd_cite("beyersmann2009", "sec. 3.2")),
      .sd_math("T = g_(j-1) + {-log(1 - U1) - Lambda(g_(j-1) | x)} / lambda_j(x); the type is the first k with U2 <= (lambda_1j + ... + lambda_kj) / lambda_j",
               "T = g_{j-1} + \\frac{-\\log(1 - U_1) - \\Lambda(g_{j-1} \\mid x)}{\\lambda_j(x)}, \\qquad \\Pr(\\text{type } k) = \\lambda_{kj}(x) / \\lambda_j(x)"),
      .sd_p("When Lambda(g_J | x) is below -log(1 - U1) the subject is censored at g_J, the end of the grid.")))
  } else if (continuous_tv) {
    alg <- c(alg, list(
      .sd_step("The intervals j = 1, ..., J are processed in order; every stream gives one state to every subject, also to those whose follow-up has ended. First the covariates in force in interval j are drawn: covariate number c of the list uses the stream seed_k, k = 19901 + c for j = 1 and k = 20001 + 100 j + c for j >= 2, one number U per subject."),
      .sd_step("Events of interval j: from the stream seed_k, k = 20000 + 100 j, draw U1 and U2. With H(t | x_j) the all-cause cumulative hazard of the model above at the covariate values x_j of the interval (t is the time since the origin), a subject without an event before b_j has the candidate time T that solves", src = .sd_cite("beyersmann2009", "sec. 3.2", extension = TRUE)),
      .sd_math("H(T | x_j) - H(b_j | x_j) = -log U1; the type is the first k with U2 <= (h_1(T | x_j) + ... + h_k(T | x_j)) / (h_1(T | x_j) + ... + h_K(T | x_j))",
               "H(T \\mid x_j) - H(b_j \\mid x_j) = -\\log U_1, \\qquad \\Pr(\\text{type } k) = h_k(T \\mid x_j) / \\textstyle\\sum_l h_l(T \\mid x_j)"),
      .sd_p("With e_i the smaller of tau and the censoring time of the subject (below): the event is observed in interval j when T <= min(e_i, b_(j+1)), and the row of the interval is (start, stop] = (b_j, T] with status equal to the type. Otherwise the row is (b_j, min(e_i, b_(j+1))] with status 0, and the next interval follows when e_i > b_(j+1). T is found by a safeguarded Newton iteration on log t.")))
  } else if (switching) {
    P$add("switching", "all", "treatment covariate", tl$treatment)
    P$add("switching", "all", "noncompliance rate (experimental arm)", .sd_num(tl$noncompliance))
    P$add("switching", "all", "drop-in rate (other arm)", .sd_num(tl$dropin))
    v <- data[[tl$treatment]]
    lev <- if (is.factor(v)) levels(droplevels(v)) else sort(unique(v))
    P$add("switching", "all", "arms (control, experimental)", paste(as.character(lev), collapse = ", "))
    alg <- c(alg, list(
      .sd_step("Events with a change of arm. The experimental arm is ", tl$treatment, " = ", as.character(lev[2L]), ", the other ", tl$treatment, " = ", as.character(lev[1L]), ". Write H_a and h_ka for the all-cause cumulative hazard and the hazard of type k of the model above with the subject's covariates as they are (assigned arm), and H_o and h_ko for the same with the value of ", tl$treatment,
               " exchanged. From the stream with seed ", off(30002L), " draw U1, ..., U5.", src = .sd_cite("lakatos1988", "sec. 2", extension = TRUE)),
      .sd_math("S = -log(U1) / r (infinite when r = 0), r = noncompliance rate in the experimental arm, drop-in rate in the other; T0 solves H_a(T0) = -log U2",
               "S = -\\log(U_1)/r, \\qquad H_a(T_0) = -\\log U_2"),
      .sd_p("When T0 <= S there is no change of arm: T = T0 and the type is the first k with U3 <= (h_1a(T) + ... + h_ka(T)) / sum_l h_la(T). Otherwise the subject changes arm at S and, from then on, has the hazards of the other arm:"),
      .sd_math("H_o(T) = H_o(S) - log U4; the type is the first k with U5 <= (h_1o(T) + ... + h_ko(T)) / (h_1o(T) + ... + h_Ko(T))",
               "H_o(T) = H_o(S) - \\log U_4"),
      .sd_p("switch_time = S when S is before the observed time, otherwise missing.")))
  } else if (tvm) {
    if (!is.null(censd)) {
      P$add("censoring", "discrete", "intercepts of the intervals (one value: all intervals)", .sd_num(censd[["intercept"]]))
      if (!is.null(censd[["formula"]])) P$add("censoring", "discrete", "log odds ratios of the hazard", .sd_coef(censd[["formula"]], censd[["coef"]], data))
    }
    alg <- c(alg, list(
      .sd_step("The intervals j = 1, 2, ... are processed in order, each with its own streams (every stream gives one state to every subject, also to those whose follow-up has ended). ",
        if (length(tvn)) "First the covariates in force in interval j are drawn (value 0 for j = 1): covariate number c of the list uses k = 19901 + c for j = 1 and k = 20001 + 100 j + c for j >= 2." else ""),
      .sd_step("Events of interval j: from the stream k = 20000 + 100 j draw U1 and U2; if U1 < h_2(j | x) the event is of type 2, otherwise it is of type 1 when U2 < h_1(j | x). The hazards use the covariate values in force in the interval (name_lag: the value before it; for j = 1 the value at time 0).", src = .sd_cite("stensrud2021", "Appendix E")),
      if (!is.null(censd)) .sd_step("Censoring of interval j: from the stream k = 20001 + 100 j draw U; the subject is censored in the interval, before both events, when U > 1 - expit(intercept(j) + gamma(j)'x); intercepts ", .sd_num(censd[["intercept"]]), if (!is.null(censd[["formula"]])) paste0(", covariates ", .sd_coef(censd[["formula"]], censd[["coef"]], data)), ".", src = .sd_cite("stensrud2021", "sec. 6.3"))))
    alg <- Filter(Negate(is.null), alg)
  } else if (disc) {
    alg <- c(alg, list(.sd_step("For the intervals j = 1, 2, ... in order: draw U; if U < h_2(j | x) the event is of type 2 in interval j; otherwise draw U again and, if it is below h_1(j | x), the event is of type 1 in interval j. The time of an event is the end of its interval, T = breaks[j + 1]; T is infinite when no event happens in any interval.",
                                src = .sd_cite("stensrud2021", "Appendix E"))))
  } else if (cif) {
    spline_h <- s$K > 1L && any(vapply(causes, function(cz) identical(cz[["baseline"]], "spline"), NA)) && all(scales == "cif")
    alg <- c(alg, list(.sd_step("Draw U1, U2, U3. ", if (spline_h) paste0("Let h = tau = ", .sd_num(tau), " (finite horizon)") else "Let h be infinity",
        ". The event type is the first k with U1 < F_1(h | x) + ... + F_k(h | x); when U1 exceeds the sum, the subject has no event", if (spline_h) " before tau" else "", ".",
        src = .sd_cite("larson1985", "eq. (1)", extension = spline_h)),
      .sd_step("The event time of type k solves F_k(T | x) = U2 F_k(h | x): closed-form inverse for the Gompertz, Weibull and mixture baselines, otherwise root finding on log t (Illinois method). U3 is used only by a censoring model given as one specification list.", src = .sd_cite("beyersmann2012", "eq. (5.61)"))))
  } else if (sub) {
    alg <- c(alg, list(if (has_tt) .sd_step("Draw U1, U2. Solve the cumulative subdistribution hazard of type 1, Lambda_1(T | x) = -log U1 (numerical integration and inversion, below). When it has no solution, the subject has the competing event, with T the quantile of its distribution at U2.", src = .sd_cite("beyersmann2012", "eq. (5.60)-(5.61)", extension = TRUE))
      else .sd_step("Draw U1, U2, U3. With F_1(inf | x) = 1 - (1 - p0)^exp(eta): if U1 < F_1(inf | x) the event type is 1 and G(T) = (1 - (1 - U2 F_1(inf | x))^exp(-eta)) / p0; otherwise the type is 2 and T is the quantile of its distribution at U2. U3 is used only by a censoring model given as one specification list.", src = .sd_cite("beyersmann2012", "eq. (5.61)", extension = TRUE))))
  } else if (!is.null(s$cure)) {
    alg <- c(alg, list(.sd_step("Draw U1, U2. The subject is cured (T infinite) when U1 < pi(x). Otherwise ",
      if (s$cure$type == "mixture") "T is the quantile of F_u at U2 (mixture model)." else "T solves F_u(T | x) = log(U1) / log(pi(x)) (non-mixture model; U2 is not used).", src = if (s$cure$type == "mixture") .sd_cite("farewell1982") else .sd_cite("chen1999", "sec. 2", extension = TRUE))))
  } else {
    closed <- !has_tt && all(vapply(causes, function(cz) (if (is.null(cz[["baseline"]])) "weibull" else cz[["baseline"]]) %in% c("exponential", "weibull", "gompertz", "lognormal", "loglogistic"), NA))
    alg <- c(alg, list(if (closed) .sd_step(if (K == 1L) "Draw U1, U2. T is the quantile of the event-time distribution at U1 (inversion); U2 is used only by a censoring model given as one specification list."
                                            else paste0("Draw U1, ..., U", K + 1L, ". For every event type k a latent time T_k is the quantile at U_k of the distribution with survival function exp(-H_k), that is H_k(T_k | x) = -log(1 - U_k); T is the smallest and the type is its index; U", K + 1L, " is used only by a censoring model given as one specification list."),
                                            src = .sd_cite("beyersmann2009", "sec. 3.1"))
      else .sd_step("Draw U1, U2", if (!has_tt) ", U3", ". Solve H_1(T | x) + ... + H_K(T | x) = -log U1 (safeguarded Newton iteration on log t in [-40, 40]); T is infinite when the sum never reaches -log U1. ",
                    "The type is the first k with U2 <= (h_1(T) + ... + h_k(T)) / (h_1(T) + ... + h_K(T)).", if (!has_tt) " U3 is used only by a censoring model given as one specification list." else "",
                    src = .sd_cite("beyersmann2009", "sec. 3.2 and 4.5"))))
    if (has_tt) alg <- c(alg, list(.sd_p("The cumulative hazards are integrals computed with a 20-point Gauss-Legendre rule in log t on panels that break at the cuts and at the knots of the baseline. The first panel of a subject starts at log t = -23, or lower in steps of 20 until the cumulative hazard below it is under 1e-7; below it the hazard of each event type is taken as a power of t.")))
  }
  # censoring
  if (groups) {
    alg <- c(alg, list(.sd_step("Censoring depends on the group ", .sd_val(spec$censoring_strata), "; every group draws its times with its own streams (seed of group g: seed_k with k = 7000 + 1000 g, groups in the order of their levels; in these streams the i-th state belongs to the i-th subject of the group, in the order of the data).")))
    gv <- eval(spec$censoring_strata[[2L]], d, environment(spec$censoring_strata))
    lev <- if (is.factor(gv)) levels(droplevels(gv)) else as.character(sort(unique(gv)))      # the order of .sim_cens_groups()
    for (g in seq_along(lev)) {
      m <- .sd_mechanisms(censoring[[lev[g]]])
      base <- .seed_plus(seed, as.integer(7000L + 1000L * g))
      if (is.null(m)) alg <- c(alg, list(.sd_p("Group ", lev[g], ": no random censoring.")))
      for (j in seq_along(m)) alg <- c(alg, list(.sd_p("Of ", .sd_mechanism(P, m[[j]], paste0("group ", lev[g], " mechanism ", j), data), " Stream seed ", format(as.integer(.seed_plus(base, 100L + j))), ".")))
    }
  } else if (length(mech)) {
    own <- is.null(tg) && length(mech) == 1L && !is.function(mech[[1L]]) && mech[[1L]]$kind == "model" && !has_tt && !disc && is.null(s$cure) && !hx && !continuous_tv && !switching
    if (own) alg <- c(alg, list(.sd_step("Censoring time C from the parametric model: ", .sd_mechanism(P, mech[[1L]], "model", data),
                                        " It is the quantile of that distribution at the uniform number reserved for it in Step 1.", src = .sd_cite("beyersmann2009", "sec. 3.2"))))
    else {
      alg <- c(alg, list(.sd_step("Draw one censoring time per mechanism; C is the smallest. All mechanisms are independent of each other and, given the covariates",
                                  if (.sim_has_informative(censoring)) " and the frailty" else "", ", of the event time.", src = .sd_cite("beyersmann2012", "sec. 2.1.3 and 5.1", extension = length(mech) > 1L))))
      for (j in seq_along(mech)) {
        m <- mech[[j]]
        stream <- if (is.function(m)) " It is evaluated in R and uses whatever random numbers the function draws." else if (m$kind == "administrative") "" else paste0(" Stream seed ", off(100L + j), ".")
        alg <- c(alg, list(.sd_p(.sd_mechanism(P, m, paste0("mechanism ", j), data), stream)))
      }
    }
  } else if (is.null(censd)) alg <- c(alg, list(.sd_step("No random censoring.")))
  if (tvm) alg <- c(alg, list(.sd_step("Follow-up of a subject ends in interval j at the first of: the censoring time c of the other mechanisms or tau", if (is.finite(tau)) paste0(" = ", .sd_num(tau)), " when it is before the end of the interval (stop = c, status 0); censoring in discrete time in this interval (stop = middle of the interval, status 0); an event (stop = end of the interval, status = its type); c equal to the end of the interval (stop = c, status 0). Otherwise the row of the interval has status 0 and the next interval follows.",
    if (!length(tvn)) " Only the last row of every subject is kept (time = stop)." else "")))
  else if (continuous_tv) alg <- c(alg, list(.sd_p("The censoring time of a subject is C", if (is.finite(tau)) paste0(", limited by tau = ", .sd_num(tau)), "; e_i above is the smaller of the two.")))
  else if (hx) alg <- c(alg, list(.sd_step("Observe time = min(T, C, tau) with tau = ", .sd_num(tau), if (!is.null(spec$tau) && !identical(as.double(spec$tau), as.double(tau))) " (tau of the call, never beyond g_J)",
    ", and status = event type when T is not later than the censoring, else 0.")))
  else if (is.null(spec$interval)) alg <- c(alg, list(.sd_step("Observe time = min(T, C", if (is.finite(tau)) paste0(", tau = ", .sd_num(tau)) else "", ") and status = event type when T is not later than the censoring (a tie goes to the event), else 0.")))
  else {
    iv <- s$interval
    P$add("examinations", "all", "scheduled times", .sd_num(iv$visits)); P$add("examinations", "all", "probability of a missed examination", .sd_num(iv$miss)); P$add("examinations", "all", "standard deviation of the jitter", .sd_num(iv$jitter))
    alg <- c(alg, list(.sd_step("Follow-up ends at c = ", if (length(mech) || groups) paste0("min(C", if (is.finite(tau)) paste0(", tau = ", .sd_num(tau)), ")") else if (is.finite(tau)) paste0("tau = ", .sd_num(tau)) else "infinity", ". The event is observed only through examinations. From the stream with seed ", off(3L),
        ", for the scheduled times s_j (", .sd_num(iv$visits), ") in order, two numbers are drawn, W1 and W2; examination j is at v_j = s_j + ", .sd_num(iv$jitter), " qnorm(W2) and is attended when W1 >= ", .sd_num(iv$miss), ", v_j > 0 and v_j <= c. ",
        "left is the largest attended v_j before T (0 when there is none) and right the smallest attended v_j at or after T (infinity when there is none); status is the event type when right is finite, else 0.",
        src = .sd_cite("zeng_mao_lin2016", "sec. 2", extension = TRUE))))
  }
  if (is.finite(tau)) P$add("censoring", "all", "administrative censoring time tau", .sd_num(tau))
  if (!is.null(spec$round)) {
    rd <- spec$round
    P$add("ties", "all", names(rd), .sd_num(rd[[1L]]))
    alg <- c(alg, list(.sd_step("Tied times: the observed time is replaced by ", if (!is.null(rd$step)) paste0("ceiling(time / ", .sd_num(rd$step), ") * ", .sd_num(rd$step))
      else paste0("round(time, ", .sd_num(rd$digits), ") with the function round() of R, at least 10^-", .sd_num(rd$digits)), if (is.finite(tau)) ", never beyond tau" else "", ". The times of the truth are not rounded.")))
  }
  if (!is.null(spec$entry)) {
    e <- spec$entry
    etxt <- if (is.function(e)) { P$add("entry", "all", "user function", paste(trimws(deparse(e)), collapse = " ")); "returned by a function supplied by the user (code in the table of parameters)" }
            else gsub("C =", "E =", sub("^entry: ", "", .sd_mechanism(P, e, "entry", data)), fixed = TRUE)
    alg <- c(alg, list(.sd_step("Delayed entry (left truncation): an entry time E is drawn, ", etxt, " A subject is observed only if its observed time is later than E",
      if (!is.null(spec$round)) " (E rounded as the times)" else "", "; the others are discarded and further subjects are drawn until ", s$n, " are observed (", s$discarded, " were discarded, ", s$generated, " drawn up to the last one observed). ",
      "Subjects are drawn in blocks b = 1, 2, 3, ... of 1000, 2000, 4000, ... subjects (at most 10^6 each); block b uses the base seed seed_k with k = 1000 b (its streams are then derived from this base seed in the same way) and, for the entry times drawn by the package, stream 101 of the seed seed_k with k = 1000 b + 500, in place of the seeds named above, ",
      "which are those of a sample without truncation. The kept subjects are the first ", s$n, " observed ones of this sequence.", src = .sd_cite("andersen1993", "sec. III.3.1"))))
  }
  if (!is.null(tg)) {
    if (length(bad <- setdiff(names(spec$target), c("censored", "events")))) .sd_stop(paste0("the element(s) ", paste(bad, collapse = ", "), " of 'target'"))
    if (!is.null(tg$censored)) P$add("target", "all", "censoring proportion of the population", .sd_num(tg$censored))
    if (!is.null(tg$events)) P$add("target", "all", "shares of the event types", .sd_val(tg$events))
    alg <- c(alg, list(.sd_p("Calibration, carried out before the steps above: ",
      if (!is.null(tg$censored)) paste0("the parameter of the random censoring mechanism was solved so that the probability of censoring in the population is ", .sd_num(tg$censored), " (solved mechanism: ", .sim_cens_text(tg$censoring), "). ") else "",
      if (!is.null(tg$events)) paste0("The hazards of the event types were multiplied by ", paste0(names(tg$multipliers), " ", sprintf("%.15g", as.double(tg$multipliers)), collapse = ", "), " so that the shares of the events are ", .sd_val(tg$events), ". ") else "",
      "A calibration sample of ", tg$draws, " subjects (seed ", off(7777L), ") was used with P(censored) = mean{I(already censored) + I(event)(1 - G(T))} and P(type k observed) = mean{I(type k) G(T)}, G the survival function of the solved censoring time; ",
      "bisection on the log of the censoring parameter, fixed-point iteration on the multipliers. The parameters in the table are the solved ones.", src = .sd_cite("beyersmann2012", "sec. 2.1.3", extension = TRUE))))
  }

  if (!is.null(spec$marker)) {
    mk <- spec$marker; ms <- s$marker
    for (j in seq_along(mk$names)) { P$add("marker", mk$names[j], "noise (standard deviation on the logit scale)", .sd_num(mk$noise[j]))
      P$add("marker", mk$names[j], "calibration intercept", .sd_num(mk$intercept[j])); P$add("marker", mk$names[j], "calibration slope", .sd_num(mk$slope[j])) }
    P$add("marker", "all", "horizon", .sd_num(mk$time))
    alg <- c(alg, list(.sd_step("Marker(s) ", paste(mk$names, collapse = ", "), ": with F = P(event of type ", ms$cause, " by time ", .sd_num(mk$time), " | covariates) of the model above, the score is logit(F) + noise e, e standard normal and independent of everything else, ",
      "and the predicted risk (column <name>_risk) is expit((score - intercept) / slope), so that logit(F) = intercept + slope logit(predicted risk) when the noise is zero. Marker j draws from the stream seed_k with k = 600 + j, one uniform number per subject, e = Phi^(-1)(U). The marker does not change the event or censoring times.",
      src = .sd_cite("steyerberg2004", "calibration intercept and slope", extension = TRUE))))
  }

  # ---- options added to the steps above ----
  for (st in strat) {
    alg <- c(alg, list(.sd_step("Baseline by stratum (event type ", lab[st$cause], "): the stratum of a subject is the value of ", .sd_val(st$formula), ". For a subject of stratum l the parameters of the event type are those described above with the elements listed for stratum l in the table of parameters put in their place; ",
      "the formulas above are written with the values of stratum '", names(st$by)[1L], "'. The whole sample is generated once per stratum from the same random numbers, and every subject keeps the time of its own stratum.", src = .sd_cite("therneau2000", "sec. 3.2"))))
  }
  if (continuous_tv) P$add("time-varying covariates", "all", "measurement times", .sd_num(spec$measure_times))
  if (!is.null(spec$weights)) {
    P$add("weights", "all", "case weights", .sd_val(spec$weights))
    alg <- c(alg, list(.sd_step("The column 'weight' is ", .sd_val(spec$weights), " of the covariates. It does not change the model that generated the data.")))
  }
  if (!is.null(tl)) {
    st <- s$trial; lk <- st$looks
    a <- tl$accrual
    atxt <- if (is.function(a)) { P$add("trial", "accrual", "user function", .sd_val(a)); "returned by a function of n supplied by the user, whose code is listed in the table of parameters" }
            else if (is.numeric(a) && a == 0) { P$add("trial", "accrual", "length", "0"); "0 for every subject" }
            else if (is.numeric(a)) { P$add("trial", "accrual", "length", .sd_num(a)); paste0("uniform on (0, ", .sd_num(a), "): A = ", .sd_num(a), " U") }
            else { P$add("trial", "accrual", "cut points", .sd_num(a$cut)); P$add("trial", "accrual", "relative rates", .sd_num(a$rate))
                   "of a piecewise uniform distribution with the relative entry rates r_j on (c_(j-1), c_j] listed in the table: with M_j = sum_(l <= j) r_l (c_l - c_(l-1)) and u = U M_m, A = c_(j-1) + (u - M_(j-1)) / r_j in the interval j with M_(j-1) <= u < M_j" }
    P$add("trial", "all", "follow-up after accrual", .sd_num(tl$followup))
    P$add("trial", "all", "study end (calendar time)", .sd_num(st$end))
    P$add("trial", "all", "subjects generated", .sd_num(planned))
    if (!is.null(tl$events)) P$add("trial", "all", "events of the analyses", .sd_num(tl$events))
    if (!is.null(tl$calendar)) P$add("trial", "all", "calendar times of the analyses", .sd_num(tl$calendar))
    if (!is.null(st$count)) P$add("trial", "all", "cause whose events are counted", st$count)
    P$add("trial", "all", "realised calendar times of the analyses", .sd_num(lk$calendar))
    alg <- c(alg, list(
      .sd_step("Calendar time of entry A", if (is.numeric(a) && a > 0 || is.list(a)) paste0(" (one number U per subject from the stream with seed ", off(30001L), ")"), ": ", atxt, ".", src = .sd_cite("lakatos1988", "sec. 4", extension = TRUE)),
      .sd_step("The study ends at the calendar time L = (end of accrual) + (follow-up) = ", .sd_num(st$end), "; no subject is followed longer than L from entry. Analyses: ",
        if (!is.null(tl$events)) paste0("analysis l is at the calendar time of the d_l-th smallest A + time among the events", if (!is.null(st$count)) paste0(" of type '", st$count, "'"), " of all subjects, d = ", .sd_num(tl$events), "; when fewer than d_l events occur by L the analysis is at L")
        else if (!is.null(tl$calendar)) paste0("at the calendar times ", .sd_num(tl$calendar))
        else "one analysis at L",
        ". Realised calendar times: ", .sd_num(lk$calendar), "; events at them: ", .sd_num(lk$events), "."),
      .sd_step("Data of an analysis at calendar time c: the subjects with A < c; time and status as above when A + time <= c, otherwise time = c - A and status 0. The returned data are those of the last analysis (c = ", .sd_num(lk$calendar[nrow(lk)]), "); sim_look() gives an earlier one.")))
  }

  # ---- 5. truth ----
  tr <- x@truth
  truth <- if (is.null(tr$times)) list(.sd_p("The true quantities were not computed (truth = FALSE).")) else list(.sd_p(
    "Stored with the data (x@truth): the cumulative incidence of every event type and the survival function at ", length(tr$times), " times up to ", .sd_num(max(tr$times)),
    " and the restricted mean survival time up to ", .sd_num(tr$tau_rmst), ", at ", nrow(tr$survival), " covariate row(s)", if (identical(s$frailty$type, "conditional")) ", conditional on a frailty of one" else "",
    ". These are values of the generating model, not estimates: ",
    if (hx) "the exact values for the piecewise constant hazards (formulas below)."
    else if (switching) "the values by assigned arm, including the changes of arm (intention to treat; formulas below)."
    else if (continuous_tv) paste0("the mean over covariate histories, evaluated by Monte Carlo (formulas below). For every covariate row, ", max(2000L, s$truth_paths %/% nrow(tr$survival)),
      " histories are drawn from the models of the covariates with the streams of the data and k + 1000000, with a frailty of one. Largest Monte Carlo standard error: ", .sd_num(.sx_signif(tr$mcse, 2L)), ".")
    else if (length(tvn)) paste0("the g-formula, evaluated by Monte Carlo over ", s$truth_paths, " covariate histories per run (divided among the covariate rows, at least 2000 each): covariate values are drawn from their models and the sums F_1(j) = sum_(s <= j) h_1(s) {1 - h_2(s)} S(s - 1), F_2 and S are accumulated along each history, then averaged. The histories use the streams of the data with k + 1000000. Largest Monte Carlo standard error: ", .sd_num(.sx_signif(tr$mcse, 2L)), ".")
    else if (disc) "the sums F_1(j) = sum_(s <= j) h_1(s) {1 - h_2(s)} S(s - 1), F_2(j) = sum_(s <= j) h_2(s) S(s - 1) and S(j) = prod_(s <= j) {1 - h_1(s)} {1 - h_2(s)}, as step functions of the interval ends."
    else if (cif) "closed forms of the model, the restricted mean by numerical integration."
    else if (!is.null(s$cure)) "closed form of S(t | x), the restricted mean by numerical integration."
    else if (has_tt) "S(t) = exp(-sum_k H_k(t)) and F_k(t) = int_0^t h_k S by Gauss-Legendre quadrature in log time."
    else if (sub) "the closed form of F_1(t | x), F_2(t | x) = (1 - F_1(inf | x)) G_2(t), the restricted mean by numerical integration."
    else "S(t) = exp(-sum_k H_k(t)) and F_k(t) = int_0^t h_k(u) S(u) du by composite 20-point Gauss-Legendre quadrature, each panel refined until sum_k {F_k(b) - F_k(a)} = S(a) - S(b) holds to 1e-11.", src = .sd_cite("beyersmann2012", "sec. 3.1")))
  if (!is.null(tr$times) && hx) truth <- c(truth, list(
    .sd_math("S(t | x) = exp{-Lambda(t | x)}; F_k(t | x) = sum over the intervals j with g_(j-1) < t of (lambda_kj / lambda_j) {S(g_(j-1)) - S(min(t, g_j))}; restricted mean = int_0^tau S(u | x) du",
             "S(t \\mid x) = e^{-\\Lambda(t \\mid x)}, \\qquad F_k(t \\mid x) = \\sum_{j: g_{j-1} < t} \\frac{\\lambda_{kj}}{\\lambda_j} \\{S(g_{j-1}) - S(\\min(t, g_j))\\}")))
  if (!is.null(tr$times) && switching) truth <- c(truth, list(
    .sd_p("With r the rate of change of the assigned arm, the probabilities of being event-free without and after a change of arm are"),
    .sd_math("P0(t) = exp{-r t - H_a(t)}; P1(t) = int_0^t r exp{-r s - H_a(s)} exp[-{H_o(t) - H_o(s)}] ds",
             "P_0(t) = e^{-rt - H_a(t)}, \\qquad P_1(t) = \\int_0^t r e^{-rs - H_a(s)} e^{-\\{H_o(t) - H_o(s)\\}} ds"),
    .sd_math("S(t) = P0(t) + P1(t); F_k(t) = int_0^t {h_ka(u) P0(u) + h_ko(u) P1(u)} du; restricted mean = int_0^tau S(u) du",
             "S(t) = P_0(t) + P_1(t), \\qquad F_k(t) = \\int_0^t \\{h_{ka}(u) P_0(u) + h_{ko}(u) P_1(u)\\} du"),
    .sd_p("The integrals are computed by 20-point Gauss-Legendre quadrature, each panel halved until sum_k {F_k(b) - F_k(a)} = S(a) - S(b) holds to 1e-11.", if (!is.null(spec$censoring)) " They do not depend on the censoring.")))
  if (!is.null(tr$times) && continuous_tv) truth <- c(truth, list(
    .sd_math("S(t | x) = E_L exp{-int_0^t sum_k h_k(u | x, L(u)) du}; F_k(t | x) = E_L int_0^t h_k(u | x, L(u)) exp{-int_0^u sum_l h_l(v | x, L(v)) dv} du",
             "F_k(t \\mid x) = E_L \\int_0^t h_k(u \\mid x, L(u)) \\exp\\Big\\{-\\int_0^u \\sum_l h_l(v \\mid x, L(v)) dv\\Big\\} du"),
    .sd_p("L is the history of the time-varying covariates; the integrals are computed interval by interval for every history and averaged. The restricted mean is the mean of int_0^tau of the survival function of the histories.")))
  if (!is.null(tr$times) && ncol(tr$at)) truth <- c(truth, list(.sd_p("Covariate rows of the truth: ", paste(vapply(seq_len(nrow(tr$at)), function(i)
    paste0("(", paste(names(tr$at), vapply(tr$at, function(v) as.character(v[i]), ""), sep = " = ", collapse = ", "), ")"), ""), collapse = " "), ".")))

  if (!is.null(tr$marker)) {
    tm <- tr$marker
    truth <- c(truth, list(.sd_p("True values of the marker(s) (x@truth$marker), over ", tm$rows, " covariate rows", if (tm$rows_drawn) " drawn from the specifications with the base seed seed_k, k = 599" else " of the data", ", taken with equal probability: ",
      "AUC(t) with all subjects without the event of interest by t as controls, the truncated concordance C(t), the Brier score and index of prediction accuracy, the calibration curve observed(r) = P(event by t | predicted risk r), observed/expected, ICI, E50, E90, the logistic recalibration intercept and slope and the net benefit. ",
      "The cumulative incidence of each row is that of the model at 100 times t (g/100)^2; the integrals over the error of the marker are exact normal probabilities or the trapezoidal rule on the scale of the score.",
      src = {
        cs <- list(.sd_cite("blanche2013", "controls without the event of interest"), .sd_cite("wolbers2014", "eqs. (2.3)-(2.4)"), .sd_cite("gerds2014", "eq. (1)"), .sd_cite("austin2020", "ICI, E50, E90"), .sd_cite("vickers2006", "net benefit"))
        list(key = vapply(cs, function(z) z$key, ""), text = paste(vapply(cs, function(z) z$text, ""), collapse = "; "))
      })))
  }
  if (!is.null(tr$separable) && length(tvn)) {
    sp <- tr$separable
    truth <- c(truth, list(.sd_p("Separable effects of ", sp$treatment, " (a = 0: ", sp$levels[1L], ", a = 1: ", sp$levels[2L], ") on ", sp$cause, ": the g-formula for time-varying covariates over ", sp$rows, " histories with the same random numbers for the four combinations (a_Y, a_D). The hazard of the event of interest and the covariates of component Y see the treatment set to a_Y, the hazard of the competing event and the covariates of component D see it set to a_D. Largest Monte Carlo standard error ", .sd_num(.sx_signif(sp$mcse, 2L)), ". Weighted estimators consistent for this mechanism: ", if (length(sp$estimators)) paste(sp$estimators, collapse = ", ") else "none", ".", src = .sd_cite("stensrud2021", "eq. (19) and sec. 7.1", extension = TRUE))))
  } else if (!is.null(tr$separable)) {
    sp <- tr$separable
    truth <- c(truth, list(.sd_p("Separable effects of ", sp$treatment, " (a = 0: ", sp$levels[1L], ", a = 1: ", sp$levels[2L], ") on ", sp$cause, ": the cumulative incidence under (a_Y, a_D) uses the hazard of the event of interest with the treatment set to a_Y and the hazard of the competing event",
      if (K > 2L) "s" else "", " with the treatment set to a_D, averaged over ", sp$rows, " covariate rows", if (!is.null(s$entry)) " drawn without the truncation" else " (equally spaced among those of the data)", if (identical(s$frailty$type, "conditional")) " with their drawn frailties" else "",
      if (disc) ", with the sums above." else ".", src = if (disc) .sd_cite("stensrud2020", "eq. (10)") else .sd_cite("martinussen2020", "sec. 2.4")),
      if (!disc) .sd_math("P_1(t, a_Y, a_D) = E int_0^t exp{-H_1(s | a_Y, W) - H_2(s | a_D, W)} dH_1(s | a_Y, W)", "P_1(t, a_Y, a_D) = E \\int_0^t \\exp\\{-\\Lambda_1(s \\mid a_Y, W) - \\Lambda_2(s \\mid a_D, W)\\} \\, d\\Lambda_1(s \\mid a_Y, W)")))
    truth <- Filter(Negate(is.null), truth)
    if (!sp$identified) truth <- c(truth, list(.sd_p("The frailty is an unobserved common cause of the events: the separable effects are those of the generating model but are not identified from the covariates.")))
  }

  # ---- 6. reproduction ----
  rng <- spec$rng
  repro <- list(
    .sd_p("Call: ", paste(trimws(deparse(x@model_call)), collapse = " ")),
    .sd_p("Random numbers: rng = \"", rng, "\", seed = ", format(as.integer(seed)), if (is.null(spec$seed)) " (no seed was given: this one was drawn from the generator of the session; giving it as 'seed' reproduces the data)" else "", ". ",
      if (rng == "core") "The generator is SplitMix64 of the C++ core: with 64-bit unsigned arithmetic, every output adds 0x9E3779B97F4A7C15 to the state and returns z = state after z = (z xor (z >> 30)) * 0xBF58476D1CE4E5B9, z = (z xor (z >> 27)) * 0x94D049BB133111EB, z xor (z >> 31). A stream with seed s gives subject i the state v_i + 1, where v_i is the i-th output of SplitMix64 started at s, taken modulo 2^52; "
      else paste0("The generator is that of R (", paste(spec$rng_kind, collapse = ", "), "). A stream with seed s calls set.seed(s) and gives subject i the state v_i + 1, v_i = R_unif_index(2^52); "),
      "the uniform numbers of the subject are U = (floor(w / 2^11) + 0.5) / 2^53 for the successive outputs w of SplitMix64 started at that state", if (rng == "R") " (the arithmetic is that of the core: add 0x9E3779B97F4A7C15 to the state, then z = (z xor (z >> 30)) * 0xBF58476D1CE4E5B9, z = (z xor (z >> 27)) * 0x94D049BB133111EB, z xor (z >> 31))", ". ",
      "The stream k = 0 has the seed itself (modulo 2^31 - 1); the seed of stream k > 0 is the first output of SplitMix64 started at seed * 2^32 + k (seed taken modulo 2^32), modulo 2^31 - 1. Below, seed_k denotes this number. The event times use k = 0, the covariates k = 1, the frailties k = 2, censoring mechanism j k = 100 + j, covariate j of the list when it has a formula k = 400 + j",
      if (!is.null(tl)) ", the entry times of the trial k = 30001", if (switching) ", the events with a change of arm k = 30002", if (tvm || continuous_tv) "; the streams of the intervals are named in the algorithm." else ".",
      src = .sd_cite("steele2014")),
    .sd_p("With the same version of the package, the same call and seed give the same data.",
      if (any(vapply(spec$covariates, is.function, NA)) || is.function(spec$entry) || any(vapply(all_mech, is.function, NA)))
        " A function supplied by the user draws from the generator of the R session, which this seed does not set: fix it with set.seed() before the call and report that seed too." else "",
      src = .sd_cite("morris2019", "sec. 4.1")))

  # ---- 7. limitations ----
  lim <- list()
  if (any(vapply(spec$covariates, is.function, NA)) || is.function(spec$entry) || any(vapply(all_mech, is.function, NA)))
    lim <- c(lim, list(.sd_p("Functions supplied by the user are listed as code; the package does not know their distributions.")))
  if (!is.null(spec$data)) lim <- c(lim, list(.sd_p("The covariates were supplied as data; how they were obtained is not part of this description.")))
  if (.sim_has_informative(censoring)) lim <- c(lim, list(.sd_p("The censoring is informative (it depends on the frailty of the event): estimators that assume independent censoring are biased on these data.")))
  lim <- c(lim, list(.sd_p("This describes one data set. The aims, estimands, methods and performance measures of a simulation study, its number of repetitions and its Monte Carlo errors are to be reported by the user.", src = .sd_cite("morris2019", "sec. 3"))))

  sections <- list("Overview" = over, "Covariates" = cov, "Model of the event times" = model, "Algorithm" = alg, "True values" = truth, "Reproduction" = repro, "Limitations" = lim)
  keys <- unique(unlist(lapply(sections, function(sc) lapply(sc, function(b) b$src$key))))
  refs <- sort(unname(vapply(.bib[keys], `[[`, character(1), 2L)))
  list(sections = sections, parameters = P$get(), references = refs)
}

# ---- rendering ----
.sd_tex <- function(s) {
  s <- gsub("\\", "\001", s, fixed = TRUE)
  for (ch in c("&", "%", "$", "#", "_", "{", "}")) s <- gsub(ch, paste0("\\", ch), s, fixed = TRUE)
  s <- gsub("~", "\\textasciitilde{}", s, fixed = TRUE); s <- gsub("^", "\\textasciicircum{}", s, fixed = TRUE)
  s <- gsub("<", "\\textless{}", s, fixed = TRUE); s <- gsub(">", "\\textgreater{}", s, fixed = TRUE); s <- gsub("|", "\\textbar{}", s, fixed = TRUE)
  gsub("\001", "\\textbackslash{}", s, fixed = TRUE)
}
.sd_md <- function(s) gsub("([\\\\`*_<>|#\\[\\]])", "\\\\\\1", s, perl = TRUE)

.sd_render <- function(d, format) {
  sec <- d$sections; par <- d$parameters
  out <- character(0); add <- function(...) out <<- c(out, ...)
  wrap <- function(s, indent = 0L, exdent = 0L) strwrap(s, width = 100L, indent = indent, exdent = exdent)
  title <- "Data-generating mechanism of the simulated data"
  if (format == "text") add(title, strrep("=", nchar(title)))
  if (format == "markdown") add(paste("#", title))
  if (format == "latex") add(paste0("\\section*{", title, "}"))
  for (i in seq_along(sec)) {
    h <- paste0(i, ". ", names(sec)[i])
    if (format == "text") add("", h) else if (format == "markdown") add("", paste("##", h)) else add("", paste0("\\subsection*{", h, "}"))
    step <- 0L; blocks <- sec[[i]]
    for (j in seq_along(blocks)) {
      b <- blocks[[j]]
      if (b$type == "math") {
        if (format == "latex") add(paste0("\\[ ", b$latex, " \\]")) else if (format == "markdown") add("", paste0("    ", b$text)) else add(wrap(b$text, 6L, 6L))
        next
      }
      if (b$type == "step") step <- step + 1L
      text <- if (format == "latex") .sd_tex(b$text) else if (format == "markdown") .sd_md(b$text) else b$text
      if (!is.null(b$src)) text <- paste0(text, " [", if (format == "latex") .sd_tex(b$src$text) else b$src$text, "]")
      lead <- if (b$type == "step") paste0("Step ", step, ". ") else ""
      if (format == "text") add(wrap(paste0(lead, text), 2L, if (b$type == "step") 10L else 2L))
      else add("", if (b$type == "step") paste0(if (format == "latex") "\\paragraph{Step " else "**Step ", step, if (format == "latex") ".} " else ".** ", text) else text)
    }
  }
  h <- c("Parameters", "References")
  if (format == "text") {
    add("", h[1L], paste0("  ", par$component, " [", par$element, "] ", par$parameter, ": ", par$value))
    add("", h[2L]); for (r in d$references) add(wrap(r, 2L, 4L))
  } else if (format == "markdown") {
    add("", paste("##", h[1L]), "", "| component | element | parameter | value |", "|---|---|---|---|",
        paste0("| ", .sd_md(par$component), " | ", .sd_md(par$element), " | ", .sd_md(par$parameter), " | ", .sd_md(par$value), " |"))
    add("", paste("##", h[2L]), "", paste("-", .sd_md(d$references)))
  } else {
    add("", paste0("\\subsection*{", h[1L], "}"), "\\begin{tabular}{llp{4cm}p{6cm}}", "\\hline", "component & element & parameter & value \\\\", "\\hline",
        paste0(.sd_tex(par$component), " & ", .sd_tex(par$element), " & ", .sd_tex(par$parameter), " & ", .sd_tex(par$value), " \\\\"), "\\hline", "\\end{tabular}")
    add("", paste0("\\subsection*{", h[2L], "}"), "\\begin{itemize}", paste("\\item", .sd_tex(d$references)), "\\end{itemize}")
  }
  out
}

#' Describe how a simulated data set was generated
#'
#' @description
#' Writes the complete data-generating mechanism of a result of \code{\link{sim_surv}}: the covariate distributions, the model of every
#' event type with the parameter values used, the numbered algorithm, how the stored truth was computed, the random-number streams that
#' reproduce the data, and the source of every step.
#'
#' \strong{Use it when} a simulation has to be reported in a thesis or an article, checked by a second person, or re-implemented in other
#' software. \strong{Use something else when} only a short overview is wanted (\code{print()} or \code{summary()} of the simulated data), or
#' an HTML file with the data summary is wanted (\code{\link{report}}).
#'
#' @param x a result of \code{\link{sim_surv}} (class \code{SurvXSim}).
#' @param format \code{"text"} (default, plain text), \code{"markdown"} or \code{"latex"} (a fragment to be included in a document; it
#'   needs no package beyond the standard classes).
#' @return An S7 object of class \code{SurvXSimDescription}. \code{print()} and \code{summary()} show the text (\code{summary()} the table of
#'   parameters only), \code{as.character()} gives the lines of the text (to be written with \code{writeLines()}), and \code{as.data.frame()}
#'   gives the table of parameters (\code{component}, \code{element}, \code{parameter}, \code{value}). The properties \code{sections},
#'   \code{parameters}, \code{references} and \code{format} hold the content.
#' @section Details:
#' The text is built from the evaluated arguments that \code{sim_surv} stores with the data, not from the unevaluated call, so values held
#' in variables are written as numbers. With \code{target} the solved parameters are reported. Numbers are written with 15 significant
#' digits. An argument or element for which no description exists stops the function, so that nothing is omitted silently. The structure
#' follows the reporting of data-generating mechanisms and of seeds recommended by Morris, White and Crowther (2019); the aims, estimands,
#' methods and performance measures of a whole simulation study are not known to the function and are left to the user.
#' @section Interpreting the result:
#' A source in square brackets after a sentence is the work on which the step rests; the words "extension of the source" mark a step that goes
#' beyond it and was checked by simulation. The table of parameters is complete for the model: together with the algorithm and the seeds it
#' determines the data.
#' @section Assumptions:
#' The description is that of the generating mechanism, so no statistical assumption is involved. Functions supplied by the user are listed
#' as code, and their distributions are not described.
#' @section Messages:
#' An object that is not a result of \code{sim_surv} stops with a message that names its class; an object made by a version that did not
#' store the arguments stops and asks for it to be created again.
#' @section Works with:
#' \code{\link{sim_surv}} (every option) and \code{\link{report}}. The regression generics, \code{predict()} and \code{plot()} are not
#' defined for the description and say so.
#' @section Validation:
#' Tests describe a result for every option of \code{sim_surv} and check that the parameter values appear (\code{test-sim-describe.R}).
#' Completeness of the text: a re-implementation in Python from the printed description and the table of parameters alone
#' (\code{validation/simulate/reproduce_from_description.py} of the source repository) rebuilds the data of 66 scenarios covering the
#' generators and options (offsets, covariates on shape parameters, strata, case weights, time-varying covariates, trial layout, treatment
#' switching and hazard functions \eqn{h(t,x)} included) subject by subject with \code{rng = "core"}: statuses, categories and clusters are
#' equal and the times and covariates agree to a relative tolerance of 1e-8. Not covered: \code{rng = "R"}. Of a function supplied by the
#' user the code is printed; the re-implementation translates it by hand.
#' See \code{vignette("known-truth", package = "SurvX")} for the generators and their validation.
#' @seealso \code{\link{sim_surv}}, \code{\link{report}}
#' @references \code{sx_references("sim_describe")}
#' @examples
#' d <- sim_surv(n = 200, causes = list(baseline = "weibull", rate = 0.2, shape = 1.2, formula = ~ x,
#'   coef = 0.5),
#'               covariates = list(x = sim_normal()), censoring = cens_uniform(0, 8), seed = 1,
#'                 rng = "core")
#' sim_describe(d)
#' @export
sim_describe <- function(x, format = c("text", "markdown", "latex")) {
  .sx_check_args()
  if (!S7::S7_inherits(x, SurvXSim)) stop("sim_describe() takes the result of sim_surv(); an object of class '", class(x)[1L], "' was given", call. = FALSE)
  format <- match.arg(format)
  d <- .sim_description(x)
  SurvXSimDescription(model_call = x@model_call, format = format, sections = d$sections, parameters = d$parameters, references = d$references)
}

.sd_lines <- function(x) .sd_render(list(sections = x@sections, parameters = x@parameters, references = x@references), x@format)
S7::method(print, SurvXSimDescription) <- function(x, ...) { cat(.sd_lines(x), sep = "\n"); invisible(x) }
S7::method(summary, SurvXSimDescription) <- function(object, ...) { print(object@parameters, row.names = FALSE, right = FALSE); invisible(object) }
S7::method(as.character, SurvXSimDescription) <- function(x, ...) .sd_lines(x)
S7::method(as.data.frame, SurvXSimDescription) <- function(x, ...) x@parameters
S7::method(plot, SurvXSimDescription) <- function(x, ...)
  stop("plot() is not defined for the result of sim_describe(), which is a text; use print(), as.character() or as.data.frame()", call. = FALSE)

# HTML report of a simulated data set: the description of sim_describe() and the summary of the data
S7::method(report, SurvXSim) <- function(x, file = NULL, ...) {
  .sx_check_args()
  if (is.null(file)) stop("file must be given, for example file = tempfile(fileext = \".html\")", call. = FALSE)
  esc <- function(s) gsub(">", "&gt;", gsub("<", "&lt;", gsub("&", "&amp;", s)))
  d <- .sim_description(x)
  body <- character(0)
  for (i in seq_along(d$sections)) {
    body <- c(body, paste0("<h2>", i, ". ", esc(names(d$sections)[i]), "</h2>"))
    step <- 0L
    for (b in d$sections[[i]]) {
      if (b$type == "step") step <- step + 1L
      body <- c(body, if (b$type == "math") paste0("<pre>", esc(b$text), "</pre>")
                else paste0("<p>", if (b$type == "step") paste0("<b>Step ", step, ".</b> "), esc(b$text), if (!is.null(b$src)) paste0(" <span class='src'>[", esc(b$src$text), "]</span>"), "</p>"))
    }
  }
  data_summary <- utils::capture.output(summary(x))
  html <- c("<!DOCTYPE html><html><head><meta charset='utf-8'><title>SurvX simulation</title>",
            "<style>body{font-family:system-ui,sans-serif;max-width:1100px;margin:2em auto;color:#222;line-height:1.5}",
            "table{border-collapse:collapse;font-size:13px;margin:1em 0}th,td{border-bottom:1px solid #ddd;padding:4px 8px;text-align:left;vertical-align:top}",
            "pre{background:#f6f6f6;padding:.6em 1em;overflow-x:auto}.src{color:#666;font-size:90%}</style></head><body>",
            "<h1>Data-generating mechanism of the simulated data</h1>", paste0("<p>", format(Sys.time(), "%Y-%m-%d %H:%M"), "</p>"),
            body, "<h2>Parameters</h2>", .html_table(d$parameters), "<h2>Summary of the generated data</h2>", paste0("<pre>", esc(paste(data_summary, collapse = "\n")), "</pre>"),
            "<h2>References</h2>", paste0("<p>", esc(d$references), "</p>"), "</body></html>")
  writeLines(html, file, useBytes = TRUE)
  invisible(file)
}
