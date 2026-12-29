# Everything the user sees: print, summary, estimates, confint, plot and the usual extractors.
# Text is assembled as character vectors by the .render_* functions; print() shows the short form,
# summary() returns a FitSummary whose print() shows the long form.

# ----------------------------------------------------------------------------------------------
# formatting helpers
# ----------------------------------------------------------------------------------------------
.num <- function(x, d = 3L) {
  x <- as.numeric(x)
  out <- formatC(x, format = "f", digits = d)
  big <- is.finite(x) & abs(x) >= 1e7                    # a diverging hazard ratio has hundreds of digits: scientific notation
  if (any(big)) out[big] <- formatC(x[big], format = "e", digits = 2L)
  out[!is.finite(x)] <- "-"
  out
}

.pval <- function(p) {
  out <- ifelse(is.na(p), "-", ifelse(p < 0.001, "<0.001", formatC(p, format = "f", digits = 3L)))
  as.character(out)
}

.ci_text <- function(lo, hi, d = 2L) paste0(.num(lo, d), " to ", .num(hi, d))

.pct <- function(level) paste0(format(.sx_pct(level), trim = TRUE), "%")

# a data frame of strings as aligned lines: first column left-justified, the others right-justified
.table_lines <- function(df, indent = 2L) {
  if (!nrow(df)) return(character(0))
  cols <- lapply(seq_along(df), function(j) {
    v <- c(names(df)[j], as.character(df[[j]]))
    w <- max(nchar(v))
    formatC(v, width = w, flag = if (j == 1L) "-" else "")
  })
  paste0(strrep(" ", indent), do.call(paste, c(cols, sep = "  ")))
}

.zq <- function(level) .sx_qnorm(.sx_upper_prob(level))

# one row per coefficient, with Wald interval and test; expo: which rows get the exponentiated columns
.est_frame <- function(cause, term, role, scale, est, se, level, expo) {
  w <- .sx_wald(est, se, level, rep_len(expo, length(est)))
  one <- function(v) rep_len(v, length(est))                                # no rows for a model without coefficients
  data.frame(cause = one(cause), term = as.character(term), role = one(role), scale = one(scale),
             estimate = unname(est), se = unname(se), lower = w$lo, upper = w$hi, z = w$z, p = w$p,
             exp_estimate = w$eest, exp_lower = w$elo, exp_upper = w$ehi, stringsAsFactors = FALSE, row.names = NULL)
}

# ratios: 2 decimals, 3 when the ratio is close to one (effects of continuous covariates per unit)
.ratio_digits <- function(r) ifelse(is.finite(r) & .sx_ew("absdiff", .sx_ew("neglog_floor", as.double(r)), 0) < 0.1, 3L, 2L)

.ratio_text <- function(r, lo, hi) {
  dg <- .ratio_digits(r)
  list(ratio = vapply(seq_along(r), function(i) .num(r[i], dg[i]), character(1)),
       ci = vapply(seq_along(r), function(i) .ci_text(lo[i], hi[i], dg[i]), character(1)))
}

# readable names of the columns of the design matrix: "sexM" becomes "sex: M vs F"
.pretty_terms <- function(term, xlevels) {
  out <- term
  for (v in names(xlevels)) {
    lev <- xlevels[[v]]
    if (length(lev) < 2L) next
    for (l in lev[-1L]) out[term == paste0(v, l)] <- paste0(v, ": ", l, " vs ", lev[1L])
  }
  out
}

# the table of covariate effects shown to the user: ratio, interval, z, p
.effect_lines <- function(e, label, level, xlevels = NULL) {
  rt <- .ratio_text(e$exp_estimate, e$exp_lower, e$exp_upper)
  df <- data.frame(term = .pretty_terms(e$term, xlevels), ratio = rt$ratio, ci = rt$ci,
                   z = .num(e$z, 2L), p = .pval(e$p), stringsAsFactors = FALSE)
  names(df) <- c("", label, paste(.pct(level), "CI"), "z", "p")
  .table_lines(df)
}

# directcif(estimation = "constrained"): a fit that does not converge because the information matrix is singular is usually one
# parameter of the conditional distribution of the time of another cause running off. The parameters are named with their estimates; a modified
# logistic distribution that has reached its limit, the exponential distribution (sc_cond_limit), is named with the family that contains it.
.dc_cond_hint <- function(x) {
  if (isTRUE(x@converged) || !identical(x@estimation, "constrained") || !length(x@index)) return(character(0))
  if (bitwAnd(as.integer(x@flags), 10L) == 0L) return(character(0))
  i <- which(x@index$role == "conditional")
  if (!length(i)) return(character(0))
  est <- stats::coef(x)[i]
  r <- .C(SX_cond_limit, as.integer(length(x@cond)), as.integer(unname(.cond_codes[x@cond])), as.double(est), at = integer(length(x@cond)),
          rc = integer(1), NAOK = TRUE, PACKAGE = "SurvX")
  at <- if (r$rc == 0L) which(r$at == 1L) else integer(0)
  j <- 2L * at                                                   # position of c, the second parameter of each distribution
  c(paste0("  parameters of the time distribution of the other causes: ",
           paste0(names(est), " = ", format(signif(est, 4L)), collapse = ", ")),
    if (length(at))
      paste0("  ", names(est)[j], " runs to minus infinity: the timing of cause ", x@index$cause[i][j], " is close to exponential, which cond = \"logistic\" ",
             "reaches only in the limit, so the likelihood has no maximum; use cond = \"weibull\", which contains the exponential distribution")
    else if (any(x@cond == "logistic"))
      "  a value far from the others means that the likelihood is flat there: the modified logistic (cond = \"logistic\") cannot follow a timing close to exponential; try cond = \"weibull\" (or \"loglogistic\", \"lognormal\")")
}

.se_of <- function(object) .sx_se(object@vcov)

.status_lines <- function(converged, flags) {
  out <- character(0)
  ft <- setdiff(.flag_text(flags), c("sum of fitted CIFs exceeds 1 within follow-up", "sum of fitted CIFs exceeds 1 at infinity"))
  if (!isTRUE(converged))
    out <- c(out, "WARNING: the fit did NOT converge. Standard errors, intervals and tests should not be used.")
  else if (length(ft)) out <- c(out, "NOTE: the search ended, but an estimate is not reliable: its value, standard error, interval and Wald test should not be used.")
  if (length(ft)) out <- c(out, paste0("  reason: ", paste(ft, collapse = "; ")))
  out
}

# ----------------------------------------------------------------------------------------------
# estimates(): one tidy data frame for every model class
# ----------------------------------------------------------------------------------------------

#' Estimates as a data frame
#'
#' @description
#' All coefficients of a fitted model in one data frame, with standard errors, Wald confidence
#' limits and tests, and for regression coefficients the exponentiated estimate (hazard ratio,
#' subdistribution hazard ratio or odds ratio, see the column \code{scale}) with its limits.
#'
#' \strong{Use it when} the coefficients of a regression model are to be reported, tabulated or
#' combined across models (\code{rbind} of several \code{estimates()} tables), in one format for every
#' model class. Other results (curves, tests, evaluations) have no coefficients and are refused with
#' a message; use \code{summary()} and \code{as.data.frame()} for them.
#' @param object a regression model fitted by \code{\link{cox}}, \code{\link{fg}}, \code{\link{csc}},
#'   \code{\link{directcif}}, \code{\link{parsurv}}, \code{\link{cure}}, \code{\link{cifreg_binom}},
#'   \code{\link{pseudo_glm}}, or a model with \code{\link{frailty}} terms.
#' @param level confidence level.
#' @param ... not used.
#' @details
#' Standard errors are the square roots of the diagonal of the inverse observed information (for
#' \code{fg()} the robust sandwich variance by default, for weighted direct models the sandwich with
#' one score per subject). Limits are Wald intervals \eqn{\hat\beta \pm z_{1-(1-level)/2}\,SE} on
#' the estimation scale, and \code{exp_*} columns are their exponentials; \code{p} is the two-sided
#' Wald test of a zero coefficient.
#' @section Interpreting the table:
#' \code{estimate} and \code{se} are on the scale of estimation (log hazard ratio, log odds, log
#' shape, ...); \code{exp_estimate} with \code{exp_lower} and \code{exp_upper} is the effect on the
#' scale named in \code{scale} (hazard ratio, subdistribution hazard ratio, time ratio, odds ratio of
#' cure, ...), the one to report. Confidence limits and p-values are Wald limits and tests; for small
#' samples, compare nested models with a likelihood ratio test (\code{anova}-style: twice the
#' difference of \code{logLik()}).
#' @return
#' a data frame with the columns \code{cause, term, role, scale, estimate, se, lower, upper,
#'   z, p, exp_estimate, exp_lower, exp_upper}. \code{role} is \code{"beta"} for regression
#'   coefficients; for direct models also \code{"baseline"}, \code{"alpha"} and \code{"conditional"}
#'   (on the scale used for estimation; \code{summary()} shows them on the natural scale), and for the
#'   constrained model \code{"share"}, \code{"share_beta"} (log odds ratio of the share),
#'   \code{"timing"} (log time ratio) and \code{"shape"} (log factor on the shape of \eqn{G_k}).
#' @references
#' Wald A (1943) Tests of statistical hypotheses concerning several parameters when the number of
#'   observations is large. Transactions of the American Mathematical Society 54:426-482.
#'
#' Casella G, Berger RL (2002) Statistical Inference, 2nd ed. Duxbury, Section 10.3.
#'
#' White H (1982) Maximum likelihood estimation of misspecified models. Econometrica 50:1-25.
#'
#' All references: \code{sx_references("estimates")}.
#' @seealso
#' \code{\link{SurvX-methods}} (print, summary, coef, confint), \code{\link{sx_references}}.
#' @examples
#' set.seed(4)
#' d <- data.frame(time = rexp(200), status = rbinom(200, 1, 0.7), x = rnorm(200))
#' estimates(cox(Event(time, status) ~ x, d))
#' @export
estimates <- S7::new_generic("estimates", "object", function(object, level = 0.95, ...) { .sx_check_args(); S7::S7_dispatch() })

S7::method(estimates, CoxFit) <- function(object, level = 0.95, ...) {
  .sx_check_args()
  .est_frame(NA_integer_, names(object@coefficients), "beta", "log hazard ratio", object@coefficients, .se_of(object), level, TRUE)
}

S7::method(estimates, FineGrayFit) <- function(object, level = 0.95, ...) {
  .sx_check_args()
  .est_frame(object@cause, names(object@coefficients), "beta", "log subdistribution hazard ratio",
             object@coefficients, .se_of(object), level, TRUE)
}

S7::method(estimates, CSCFit) <- function(object, level = 0.95, ...) {
  .sx_check_args()
  do.call(rbind, lapply(seq_len(object@K), function(k) {
    m <- object@models[[k]]
    .est_frame(k, names(m$coefficients), "beta", "log cause-specific hazard ratio", m$coefficients,
               .sx_se(m$vcov), level, TRUE)
  }))
}

.link_scale <- function(link) {
  if (identical(link, "PH")) "log subdistribution hazard ratio"
  else if (identical(link, "PO")) "log odds ratio of the cumulative incidence"
  else "log effect on the generalized odds rate scale"
}

.link_of_cause <- function(object, k) if (object@estimation == "joint") object@link[k] else object@link[1L]

S7::method(estimates, DirectCIFFit) <- function(object, level = 0.95, ...) {
  .sx_check_args()
  ix <- object@index
  scale <- ifelse(ix$role == "beta", vapply(ix$cause, function(k) .link_scale(.link_of_cause(object, k)), character(1)),
                  ifelse(ix$role == "alpha", "alpha of the generalized odds rate link",
                         ifelse(ix$role == "share_beta", "odds ratio of the share of this cause",
                                ifelse(ix$role == "timing", "log time ratio of the events of this cause",
                                       ifelse(ix$role == "shape", "log factor on the shape of the time distribution of this cause",
                                              "estimation scale")))))
  .est_frame(ix$cause, ix$term, ix$role, scale, object@coefficients, .se_of(object), level,
             ix$role %in% c("beta", "share_beta", "timing", "shape"))
}

# ----------------------------------------------------------------------------------------------
# extractors shared by the regression models
# ----------------------------------------------------------------------------------------------
# as.data.frame() of a regression fit is the table of estimates(), the same for every model
S7::method(as.data.frame, SurvXFit) <- function(x, row.names = NULL, optional = FALSE, level = 0.95, ...) estimates(x, level = level)
S7::method(as.data.frame, CSCFit) <- function(x, row.names = NULL, optional = FALSE, level = 0.95, ...) estimates(x, level = level)
S7::method(as.data.frame, ParCSCFit) <- function(x, row.names = NULL, optional = FALSE, level = 0.95, ...) estimates(x, level = level)

S7::method(coef, SurvXFit) <- function(object, ...) {
  .sx_method_cause(list(...), object, "coef()")
  object@coefficients
}

S7::method(vcov, SurvXFit) <- function(object, ...) {
  .sx_method_cause(list(...), object, "vcov()")
  object@vcov
}

S7::method(nobs, SurvXFit) <- function(object, ...) object@n

# "nobs" is the count in the penalty of BIC(): the number of events for a partial (or pseudo-partial) likelihood
# (Volinsky & Raftery 2000, sec. 3; as survival), the number of subjects for a full likelihood
S7::method(logLik, SurvXFit) <- function(object, ...) {
  partial <- S7::S7_inherits(object, CoxFit) || S7::S7_inherits(object, FineGrayFit)
  structure(object@loglik, df = length(object@coefficients), nobs = if (partial) object@nevent else object@n, class = "logLik")
}

S7::method(formula, SurvXFit) <- function(x, ...) stats::formula(x@terms)

S7::method(formula, CSCFit) <- function(x, ...) stats::formula(x@terms)

S7::method(confint, SurvXFit) <- function(object, parm, level = 0.95, ...) {
  .sx_method_cause(list(...), object, "confint()")
  est <- object@coefficients; se <- .se_of(object)
  up <- .sx_upper_prob(level); a <- .sx_ew("complement", up)
  w <- .sx_wald(est, se, level, FALSE)
  out <- cbind(w$lo, w$hi)
  dimnames(out) <- list(names(est), paste(format(.sx_ew("mul", c(a, up), 100), trim = TRUE, digits = 3L), "%"))
  if (missing(parm)) out else .sx_parm_rows(out, parm)
}

S7::method(coef, CSCFit) <- function(object, ...) {
  .sx_method_cause(list(...), object, "coef()")
  lapply(object@models, function(m) m$coefficients)
}

S7::method(vcov, CSCFit) <- function(object, ...) {
  .sx_method_cause(list(...), object, "vcov()")
  lapply(object@models, function(m) m$vcov)
}

S7::method(nobs, CSCFit) <- function(object, ...) object@n

S7::method(confint, CSCFit) <- function(object, parm, level = 0.95, ...) {
  .sx_method_cause(list(...), object, "confint()")
  up <- .sx_upper_prob(level); a <- .sx_ew("complement", up)
  chosen <- !missing(parm)
  lapply(object@models, function(m) {
    w <- .sx_wald(m$coefficients, .sx_se(m$vcov), level, FALSE)
    out <- cbind(w$lo, w$hi)
    dimnames(out) <- list(names(m$coefficients), paste(format(.sx_ew("mul", c(a, up), 100), trim = TRUE, digits = 3L), "%"))
    if (chosen) .sx_parm_rows(out, parm) else out
  })
}

# ----------------------------------------------------------------------------------------------
# Cox, Fine-Gray, cause-specific Cox: text
# ----------------------------------------------------------------------------------------------
# lines describing strata, (entry, time] data and the robust variance of Cox-type fits
.design_lines <- function(x) {
  out <- character(0)
  if (!is.null(x@strata))
    out <- c(out, paste0("  Strata: ", paste(x@strata_vars, collapse = ", "), " (", length(x@strata_levels),
                         " strata, each with its own baseline hazard)"))
  if (!is.null(x@entry))
    out <- c(out, "  Data: (entry, time] intervals (delayed entry or time-varying covariates; Andersen & Gill 1982)")
  if (isTRUE(x@robust))
    out <- c(out, if (!is.null(x@cluster))
      paste0("  Standard errors: robust, clustered on ", length(unique(x@cluster)), " clusters (Lin & Wei 1989)")
      else "  Standard errors: robust sandwich (Lin & Wei 1989)")
  out
}

# a model whose linear predictor is the offset alone
.sx_offset_only <- "No coefficients: the offset is the linear predictor; the baseline is estimated from these data."

.render_cox <- function(x, level, detail) {
  e <- estimates(x, level = level)
  df <- length(x@coefficients); lrt <- .sx_lr(x@loglik, x@loglik_null, df); lr <- lrt$stat
  pv <- .pval(.sx_pchisq_upper(lr, df))
  out <- c(paste0("Cox proportional hazards regression (", x@ties, " method for ties)"),
           paste0("  ", if (is.null(x@entry)) "Subjects" else "Rows", ": ", x@n, "   events: ", x@nevent, "   censored: ", x@n - x@nevent),
           .design_lines(x),
           "",
           if (df > 0L) c("Effect of covariates: hazard ratio (HR)", .effect_lines(e, "HR", level, x@xlevels), "") else .sx_offset_only,
           .tt_lines(x, level),
           .reading_lines(e[!grepl("^tt\\(", e$term), , drop = FALSE], x@xlevels, "PH", "the event", level),
           "",
           sprintf("Fit: log partial likelihood %.2f | AIC %.2f | %d coefficients", x@loglik, .sx_aic(x@loglik, df), df),
           if (df > 0L) sprintf("     likelihood ratio test against no covariates: chi-square %.2f on %d df, p %s", lr, df,
                                if (startsWith(pv, "<")) sub("<", "< ", pv) else paste("=", pv)))
  if (is.null(x@entry) && is.null(x@strata) && is.null(x@tt) && is.null(x@weights) && is.null(x@offset) && df > 0L)
    out <- c(out, .cindex_line(x@X %*% x@coefficients, x@time, x@status))
  if (detail)
    out <- c(out, sprintf("     log partial likelihood without covariates: %.3f; iterations: %d", x@loglik_null, x@iterations))
  if (detail && df > 0L)
    out <- c(out, "",
             "HR > 1: the event occurs at a higher rate; HR < 1: at a lower rate.",
             "Numeric covariates: effect of a one-unit increase; categorical covariates: level against the reference level.",
             "Check proportional hazards with ph_test(fit); absolute risks with predict(fit, newdata, times, type = \"survival\").")
  c(out, .status_lines(x@converged, x@flags))
}

# time-varying coefficients: what the tt() rows mean and the HR at the quartiles of the event times
.tt_lines <- function(x, level) {
  if (is.null(x@tt)) return(character(0))
  te <- tt_effect(x, level = level)
  tab <- data.frame(covariate = te$term, time = format(signif(te$time, 4)), HR = sprintf("%.3f", te$hr),
                    ci = sprintf("%.3f to %.3f", te$lower, te$upper), stringsAsFactors = FALSE)
  names(tab)[4] <- paste0(.sx_round(.sx_pct(level)), "% CI")
  c("Time-varying effects: tt(x) is the change of log HR of x per unit of g(t); HR of x at time t = exp(b_x + b_tt g(t)):",
    .table_lines(tab), "(tt_effect(fit, times) for other times)", "")
}

.render_fg <- function(x, level, detail) {
  e <- estimates(x, level = level)
  out <- c(paste0("Fine-Gray regression for the cumulative incidence of cause ", x@cause),
           paste0("  Subjects: ", x@n, "   events of cause ", x@cause, ": ", x@nevent,
                  "   other events: ", sum(x@status != 0L & x@status != x@cause), "   censored: ", sum(x@status == 0L)),
           if (!is.null(x@entry)) paste0("  Delayed entry: ", if (!is.null(x@cens_z)) "case weights 1/H of the entry model with Cox censoring weights"
                                            else if (identical(x@entry_weights, "geskus")) "censoring and truncation weights of Geskus (2011)"
                                            else "weights of Zhang, Zhang and Fine (2011)"),
           if (!is.null(x@weights)) "  Case weights: the censoring and entry distributions are estimated with the weights",
           if (!is.null(x@strata)) paste0("  Model strata: ", paste(x@strata_vars, collapse = ", "), " (", length(x@strata_levels), " levels)"),
           if (!is.null(x@cens_text)) paste0("  Censoring groups: ", x@cens_text, " (", length(x@cens_levels), " levels)")
           else if (!is.null(x@cens_group)) "  Censoring groups: the model strata",
           if (!is.null(x@cens_z)) paste0("  Censoring model: Cox regression on ", x@cens_formula, " (Breslow baseline; coefficients ",
                                          paste(names(x@cens_coefficients), format(unname(x@cens_coefficients), digits = 3), sep = " = ", collapse = ", "), ")"),
           if (!is.null(x@trunc_z)) paste0("  Entry model: Cox regression in reversed time on ", x@trunc_formula, " (case weights 1/H; coefficients ",
                                           paste(names(x@trunc_coefficients), format(unname(x@trunc_coefficients), digits = 3), sep = " = ", collapse = ", "), ")")
           else if (!is.null(x@cens_z) && !is.null(x@entry)) "  Entry model: marginal distribution of the entry time (case weights 1/H)",
           if (!is.null(x@trunc_weight)) .fg_weight_line(x@trunc_weight),
           if (!is.null(x@offset)) paste0("  Offset: ", paste(x@offset_terms, collapse = " + ")),
           paste0("  Standard errors: ", if (x@variance == "model") "model-based"
                  else if (x@variance == "bootstrap") paste0("bootstrap of the subjects (", attr(x@vcov_boot, "B"), " samples)")
                  else if (x@variance == "analytic") paste0("analytic over ", if (is.null(x@cluster)) "subjects" else "clusters",
                                                            " (infinitesimal jackknife; includes the estimated weights)")
                  else if (isTRUE(x@scan)) "robust sandwich (Fine & Gray 1999)"
                  else if (is.null(x@entry)) paste0("robust sandwich over ", if (is.null(x@cluster)) "subjects" else "clusters",
                                                    " (Fine & Gray 1999, with the estimated censoring distribution)")
                  else paste0("robust sandwich over ", if (is.null(x@cluster)) "subjects" else "clusters",
                              " (Lin & Wei 1989), censoring weights taken as known")),
           if (!isTRUE(x@scan) && !is.null(x@entry) && x@variance == "robust")
             "  Note: these standard errors can be too small because the estimation of the weights is ignored; variance = \"bootstrap\" accounts for it",
           if (x@variance == "bootstrap" && !is.null(x@cluster)) "  The bootstrap resamples whole clusters",
           "",
           if (nrow(e)) c("Effect of covariates: subdistribution hazard ratio (sHR)", .effect_lines(e, "sHR", level, x@xlevels), "") else .sx_offset_only,
           sub("^  ", "", .reading_cif(e, x@xlevels, "PH", paste("cause", x@cause), level)))
  if (detail)
    out <- c(out, "",
             sprintf("Log pseudo-likelihood: %.3f (null model: %.3f); iterations: %d", x@loglik, x@loglik_null, x@iterations),
             if (nrow(e)) c("sHR > 1: higher cumulative incidence of this cause at every time; sHR < 1: lower.",
                            "The size of an sHR is not a ratio of risks; use predict() for absolute risks.",
                            "Numeric covariates: effect of a one-unit increase; categorical covariates: level against the reference level."))
  c(out, .status_lines(x@converged, x@flags))
}

.render_csc <- function(x, level, detail) {
  e <- estimates(x, level = level)
  out <- c(paste0("Cause-specific Cox regression (", x@ties, " method for ties)"),
           paste0("  ", if (is.null(x@entry)) "Subjects" else "Rows", ": ", x@n, "   censored: ", sum(x@status == 0L)),
           .design_lines(x), .csc_offset_lines(x))
  for (k in seq_len(x@K)) {
    m <- x@models[[k]]
    ek <- e[e$cause == k, , drop = FALSE]
    out <- c(out, "", paste0("Cause ", k, " (", m$nevent, " events)", if (nrow(ek)) ": cause-specific hazard ratio (csHR)"),
             if (nrow(ek)) .effect_lines(ek, "csHR", level, x@xlevels) else .sx_offset_only,
             .reading_lines(ek, x@xlevels, "PH", paste0("cause ", k, " among subjects still event-free"), level, "csHR"))
    pk <- length(m$coefficients); lrt <- .sx_lr(m$loglik, m$loglik_null, pk); lr <- lrt$stat
    pv <- .pval(lrt$p)
    out <- c(out, if (pk > 0L) sprintf("Fit: log partial likelihood %.2f | AIC %.2f | LR test %.2f on %d df, p %s", m$loglik,
                          .sx_aic(m$loglik, pk), lr, pk, if (startsWith(pv, "<")) sub("<", "< ", pv) else paste("=", pv))
                  else sprintf("Fit: log partial likelihood %.2f | AIC %.2f", m$loglik, .sx_aic(m$loglik, pk)),
             if (is.null(x@entry) && is.null(x@strata) && pk > 0L)
               .cindex_line(x@X %*% m$coefficients, x@time, as.integer(x@status == k), ", other causes as censored"),
             .status_lines(m$converged, m$flags))
  }
  if (detail && nrow(e))
    out <- c(out, "",
             "csHR: effect on the rate of one cause among subjects who are still event-free.",
             "A covariate can raise the rate of a cause and still lower its cumulative incidence,",
             "because the incidence also depends on the other causes; use predict() for absolute risks.",
             "Numeric covariates: effect of a one-unit increase; categorical covariates: level against the reference level.",
             "Check proportional hazards with ph_test(fit).")
  c(out, "", "Check: the cumulative incidences of all causes and the event-free probability add up to one (coherent by construction).")
}

# ----------------------------------------------------------------------------------------------
# direct models: text
# ----------------------------------------------------------------------------------------------
.base_label <- c(gompertz = "Gompertz", gompertz3 = "three-parameter Gompertz", weibull = "Weibull",
                 mix_weibull = "Weibull with plateau", mix_loglogistic = "log-logistic with plateau",
                 mix_lognormal = "log-normal with plateau", logistic3 = "modified logistic", spline = "restricted cubic spline")

.link_label <- function(link) {
  if (identical(link, "PH")) "proportional subdistribution hazards (PH)"
  else if (identical(link, "PO")) "proportional odds (PO)"
  else if (identical(link, "GOR")) "generalized odds rate, alpha estimated (GOR)"
  else paste0("generalized odds rate, ", link)
}

.effect_name <- function(link) {
  if (identical(link, "PH")) c("sHR", "subdistribution hazard ratio (sHR)")
  else if (identical(link, "PO")) c("OR", "odds ratio of the cumulative incidence (OR)")
  else c("exp(b)", "exp(coefficient) on the generalized odds rate scale")
}

# predicted CIF of cause k at typical covariate values (see .profile) with interval; times may contain Inf
.typical_risk <- function(x, k, times, level) {
  pr <- tryCatch(.direct_predict(x, .dc_rows(.dc_profile(x), 1L), times, k, TRUE), error = function(e) NULL)
  if (is.null(pr)) return(NULL)
  Fv <- drop(pr$cif); se <- drop(pr$se)
  ci <- .cif_interval(Fv, se, .zq(level))
  data.frame(time = times, risk = Fv, se = se, lower = ci$lower, upper = ci$upper)
}

# lines on delayed entry, weights, strata, clusters and offsets of a joint direct fit (ADR-027) and of a constrained fit (entry,
# weights, clusters; ADR-029)
.dc_modifier_lines <- function(x) {
  if (x@estimation == "weighted") return(.dc_weighted_lines(x))
  c(if (!is.null(x@entry)) "  Delayed entry: each contribution is conditional on being event-free at the entry time",
    if (!is.null(x@weights)) "  Case weights: given",
    if (!is.null(x@strata)) paste0("  Strata: ", paste(x@strata_vars, collapse = ", "), " (", length(x@strata_levels),
                                   " levels); each stratum has its own baseline parameters, the effects and alpha are common"),
    if (.csc_has_offset(x)) paste0("  Offset: ", paste(c(x@offset_terms, if (!is.null(x@cause_offset)) "cause_offset"), collapse = ", ")),
    if (isTRUE(x@robust)) paste0("  Standard errors: robust sandwich over ", if (is.null(x@cluster)) "subjects" else "clusters",
                                 if (!is.null(x@cluster)) paste0(" (", length(unique(x@cluster)), ")") else ""))
}

# modifiers of a weighted fit (ADR-028): entry, weights of the censoring and entry distributions, case weights, strata,
# offset, clusters
.dc_weighted_lines <- function(x) {
  g <- function(nm) tryCatch(S7::prop(x, nm), error = function(e) NULL)
  grp <- g("cens_group"); cz <- g("cens_formula"); tz <- g("trunc_formula"); ew <- g("entry_weights")
  where <- if (is.null(grp)) "" else paste0(" within ", length(unique(grp)), " groups (",
                                            g("cens_text") %||% paste(x@strata_vars %||% "strata", collapse = ", "), ")")
  c(if (!is.null(x@entry)) paste0("  Delayed entry: ", if (!is.null(cz))
      paste0("case weight 1 / H(entry | z) from ", if (is.null(tz)) "the marginal entry distribution" else paste0("a Cox model for the entry time (~ ", tz, ")"))
      else if (identical(ew, "geskus")) "weights G(t-) H(t) / {G(X-) H(X)} (Geskus 2011)"
      else "weights b(t) S(X-) / {b(X) S(t-)} (Zhang, Zhang & Fine 2011)"),
    if (!is.null(grp) || !is.null(cz)) paste0("  Censoring distribution: ", if (is.null(cz)) "Kaplan-Meier" else paste0("Cox model (~ ", cz, ")"), where),
    if (!is.null(x@weights)) "  Case weights: given",
    if (!is.null(x@strata)) paste0("  Strata: ", paste(x@strata_vars, collapse = ", "), " (", length(x@strata_levels),
                                   " levels); each stratum has its own baseline parameters, the effects and alpha are common"),
    if (.csc_has_offset(x)) paste0("  Offset: ", paste(c(x@offset_terms, if (!is.null(x@cause_offset)) "cause_offset"), collapse = ", ")),
    if (!is.null(x@cluster)) paste0("  Clusters: ", length(unique(x@cluster)), "; the sandwich variances are sums over the clusters"))
}

.has_plateau <- function(x, k) {
  if (x@estimation == "constrained") return(TRUE)
  b <- if (x@estimation == "joint") x@baseline[k] else x@baseline[1L]
  !b %in% c("weibull", "spline")
}

# baseline (and conditional) parameters on their natural scale
.natural_table <- function(e, level) {
  nat <- function(term, v) ifelse(grepl("^log_", term), .sx_ew("exp", v), ifelse(grepl("^logit_", term), .sx_ew("plogis", v), v))
  name <- sub("^logit_", "", sub("^log_", "", e$term))
  data.frame(parameter = name, estimate = nat(e$term, e$estimate), lower = nat(e$term, e$lower), upper = nat(e$term, e$upper),
             stringsAsFactors = FALSE)
}

.render_direct <- function(x, level, detail) {
  e <- estimates(x, level = level)
  est_text <- switch(x@estimation,
    joint = "joint likelihood of all causes (Jeong & Fine 2006, 2007)",
    weighted = paste0("weighted likelihood for cause ", x@interest, " alone, censoring weights as in Fine & Gray (1999)"),
    constrained = if (x@K > 2L) paste0(x@K, " causes with long-run risks adding up to one (Shi, Cheng & Jeong 2013, ",
                                        "extended with multinomial shares of the competing causes)")
                  else "two causes with long-run risks adding up to one (Shi, Cheng & Jeong 2013)")
  cnt <- table(factor(x@status, levels = 0:x@K))
  out <- c("Direct parametric regression for the cumulative incidence function",
           paste0("  Estimation: ", est_text),
           paste0("  Subjects: ", x@n, "   censored: ", cnt[[1L]], "   ",
                  paste0("cause ", seq_len(x@K), ": ", as.integer(cnt[-1L]), collapse = "   ")),
           if (.is_ic(x)) sub("^  Subjects: [0-9]+   ", "  Observed as: ", .ic_count_line(x@interval$type)))
  out <- c(out, .dc_modifier_lines(x))
  if (x@estimation == "weighted")
    out <- c(out, paste0("  Standard errors: ", switch(x@diagnostics$variance %||% "robust",
      ipcw = "sandwich with the term for the estimated censoring distribution",
      robust = "sandwich, censoring distribution treated as known",
      model = "inverse information of the pseudo-likelihood (censoring distribution treated as known)")))
  tables <- list()
  for (k in unique(x@index$cause)) {
    ek <- e[e$cause == k, , drop = FALSE]
    if (all(ek$role %in% c("conditional", "share", "share_beta", "timing", "shape"))) {
      oth <- setdiff(seq_len(x@K), x@interest)
      cj0 <- x@cond[min(match(k, oth), length(x@cond))]
      cj <- c(logistic = "modified logistic", weibull = "Weibull", loglogistic = "log-logistic", lognormal = "log-normal")[[cj0]]
      et <- ek[ek$role == "timing", , drop = FALSE]
      eh <- ek[ek$role == "shape", , drop = FALSE]
      gcov <- if (nrow(et) || nrow(eh)) "covariates on its time scale and shape below" else "no covariates"
      if (nrow(et) && !nrow(eh)) gcov <- "covariates on its time scale (accelerated failure time) below"
      if (x@K > 2L) {
        out <- c(out, "", paste0("Cause ", k, ": cumulative incidence = (1 - long-run risk of cause ", x@interest, ") x share(z) x G(t)"),
                 paste0("  G: ", cj, " distribution of the time to a cause ", k, " event; ", gcov))
        es <- ek[ek$role == "share_beta", , drop = FALSE]
        if (k == oth[1L]) out <- c(out, "  Share: reference cause of the multinomial shares")
        else if (nrow(es)) {
          es$term <- sub("^share_", "", es$term)
          out <- c(out, paste0("  Effect of covariates on the share (odds of cause ", k, " rather than cause ", oth[1L],
                               " among subjects who do not fail from cause ", x@interest, "): OR"),
                   .effect_lines(es, "OR", level, x@xlevels))
        }
      } else
        out <- c(out, "", paste0("Cause ", k, ": cumulative incidence = (1 - long-run risk of cause ", x@interest, ") x G(t)"),
                 paste0("  G: ", cj, " distribution of the time to a cause ", k, " event; ", gcov))
      if (nrow(et)) {
        et$term <- sub("^time_", "", et$term)
        out <- c(out, paste0("  Effect of covariates on the timing of cause ", k, " events: time ratio (TR > 1: later events)"),
                 .effect_lines(et, "TR", level, x@xlevels))
      }
      if (nrow(eh)) {
        eh$term <- sub("^shape_", "", eh$term)
        sh <- switch(cj0, weibull = , loglogistic = "kappa", lognormal = "sigma", logistic = "the steepness (rate x centre)")
        out <- c(out, paste0("  Effect of covariates on the shape of G: factor on ", sh),
                 .effect_lines(eh, "factor", level, x@xlevels))
      }
      ek <- ek[ek$role == "conditional", , drop = FALSE]
      pl <- .typical_risk(x, k, Inf, level)
      if (!is.null(pl)) out <- c(out, sprintf("  Long-run risk at typical covariate values: %s (%s CI %s)", .num(pl$risk, 3L), .pct(level), .ci_text(pl$lower, pl$upper, 3L)))
      if (detail) {
        nt <- .natural_table(ek, level)
        out <- c(out, if (nrow(et) || nrow(eh)) "  Parameters of G (covariates of G at zero)" else "  Parameters of G", .table_lines(data.frame(` ` = nt$parameter, estimate = .num(nt$estimate, 4L),
                                                                   ci = .ci_text(nt$lower, nt$upper, 4L), check.names = FALSE), 4L))
        tables[[paste0("conditional.", k)]] <- nt
      }
      next
    }
    link <- .link_of_cause(x, k); en <- .effect_name(link)
    b <- if (x@estimation == "joint") x@baseline[k] else x@baseline[1L]
    out <- c(out, "", paste0("Cause ", k, ": baseline ", .base_label[[b]], ", link ", .link_label(link)))
    eb <- ek[ek$role == "beta", , drop = FALSE]
    if (nrow(eb)) out <- c(out, paste0("  Effect of covariates: ", en[2L]), .effect_lines(eb, en[1L], level, x@xlevels),
                           .reading_cif(eb, x@xlevels, link, paste("cause", k), level))
    ez <- ek[ek$role == "tvc", , drop = FALSE]
    if (nrow(ez)) {
      vz <- unique(sub("^gamma[0-9]+:", "", ez$term))
      out <- c(out, paste0("  Time-varying effect of ", paste(vz, collapse = ", "), ": interaction with the spline of log time; ",
                           "the effect changes with time, so the coefficient above is not the effect at every time (see cif_plot())"))
    }
    ea <- ek[ek$role == "alpha", , drop = FALSE]
    if (nrow(ea))
      out <- c(out, sprintf("  alpha = %s (%s CI %s); alpha = 0 is the PH model, alpha = 1 the PO model",
                            .num(ea$estimate, 3L), .pct(level), .ci_text(ea$lower, ea$upper, 3L)))
    if (.has_plateau(x, k)) {
      pl <- .typical_risk(x, k, Inf, level)
      if (!is.null(pl) && is.finite(pl$risk)) {
        if (pl$risk < 0.9995)
          out <- c(out, sprintf("  Long-run risk (plateau) at typical covariate values: %s (%s CI %s)", .num(pl$risk, 3L), .pct(level), .ci_text(pl$lower, pl$upper, 3L)))
        else out <- c(out, "  Long-run risk at typical covariate values: no plateau below 1 (the cumulative incidence keeps rising)")
      }
    }
    if (detail) {
      ev <- x@time[x@status == k]
      if (length(ev) >= 4L) {
        tq <- .sx_signif(.sx_quantile(ev, c(0.25, 0.5, 0.75)), 3L)
        tr <- .typical_risk(x, k, tq, level)
        if (!is.null(tr)) {
          out <- c(out, "  Predicted cumulative incidence at typical covariate values",
                   .table_lines(data.frame(time = format(tr$time, trim = TRUE), risk = .num(tr$risk, 3L), ci = .ci_text(tr$lower, tr$upper, 3L)), 4L))
          tables[[paste0("risk.", k)]] <- tr
        }
      }
      nt <- .natural_table(ek[ek$role == "baseline", , drop = FALSE], level)
      out <- c(out, paste0("  Baseline parameters", if (!is.null(x@strata)) paste0(" (stratum ", x@strata_levels[1L], ")") else ""),
               .table_lines(data.frame(` ` = nt$parameter, estimate = .num(nt$estimate, 4L),
                                       ci = .ci_text(nt$lower, nt$upper, 4L), check.names = FALSE), 4L))
      tables[[paste0("baseline.", k)]] <- nt
      ez <- ek[ek$role %in% c("strata", "tvc"), , drop = FALSE]
      if (nrow(ez)) {
        out <- c(out, "  Shifts of the baseline parameters (strata; time-varying effects), estimation scale",
                 .table_lines(data.frame(` ` = ez$term, estimate = .num(ez$estimate, 4L), ci = .ci_text(ez$lower, ez$upper, 4L),
                                         check.names = FALSE), 4L))
        tables[[paste0("shift.", k)]] <- ez
      }
    }
  }
  out <- c(out, "")
  if (ncol(x@X)) out <- c(out, paste0("Typical covariate values: ", .profile(x)$label, " (mean of numeric, most frequent level of categorical covariates)",
                                      if (S7::S7_inherits(x, DirectCIFFit) && !is.null(x@strata)) paste0("; risks printed for stratum ", x@strata_levels[1L]),
                                      if (S7::S7_inherits(x, DirectCIFFit) && .csc_has_offset(x)) "; offset at its sample mean"))
  if (x@estimation == "weighted")
    out <- c(out, sprintf("Weighted log pseudo-likelihood: %.3f on %d parameters (compare weighted fits only)", x@loglik, length(x@coefficients)))
  else {
    ic <- .sx_ic(x@loglik, length(x@coefficients), x@n)
    out <- c(out, sprintf("Fit: log-likelihood %.2f | AIC %.2f | BIC %.2f | %d parameters", x@loglik, ic$aic, ic$bic, length(x@coefficients)))
  }
  d <- x@diagnostics
  if (isTRUE(d$n_exceed_range > 0))
    out <- c(out, sprintf("NOTE: for %d of %d subjects the fitted risks of all causes add up to more than 1 within follow-up",
                          as.integer(d$n_exceed_range), x@n),
             sprintf("  (largest sum %.3f). The joint model assumes that some subjects never fail; consider", d$max_sum_range),
             "  estimation = \"weighted\" or \"constrained\".")
  out <- c(out, .status_lines(x@converged, x@flags), .dc_cond_hint(x))
  if (detail) {
    links <- unique(vapply(unique(x@index$cause[!x@index$role %in% c("conditional", "share", "share_beta", "timing", "shape")]), function(k) .link_of_cause(x, k), character(1)))
    out <- c(out, "", "How to read the effects")
    if ("PH" %in% links) out <- c(out, "  sHR > 1: higher cumulative incidence of this cause at every time; its size is not a ratio of risks.")
    if ("PO" %in% links) out <- c(out, "  OR: ratio of the odds F/(1 - F) of having had the event by time t; the same at every time.")
    if (any(!links %in% c("PH", "PO"))) out <- c(out, "  exp(b): effect on the generalized odds rate scale; between a hazard ratio (alpha = 0) and an odds ratio (alpha = 1).")
    out <- c(out, "  Numeric covariates: effect of a one-unit increase; categorical covariates: level against the reference level.",
             "  Absolute risks for a patient: predict(fit, newdata, times).")
  }
  list(text = out, tables = tables)
}

# ----------------------------------------------------------------------------------------------
# print and summary of the regression models
# ----------------------------------------------------------------------------------------------
.render <- function(x, level, detail) {
  r <- if (S7::S7_inherits(x, DirectCIFFit)) .render_direct(x, level, detail)
       else if (S7::S7_inherits(x, ParSurvFit)) list(text = .render_par(x, level, detail), tables = list())
       else list(text = if (S7::S7_inherits(x, CoxFit)) .render_cox(x, level, detail)
                        else if (S7::S7_inherits(x, FineGrayFit)) .render_fg(x, level, detail)
                        else if (S7::S7_inherits(x, BinRegJointFit)) .render_binjoint(x, level, detail)
                        else if (S7::S7_inherits(x, BinRegFit)) .render_binreg(x, level, detail)
                        else if (S7::S7_inherits(x, PseudoGLMFit)) .render_pseudo(x, level, detail)
                        else .render_csc(x, level, detail), tables = list())
  r$text <- c(r$text, "", .method_lines(.method_keys(x)))
  r
}

.print_fit <- function(x, level = 0.95, ...) {
  cat(.render(x, level, FALSE)$text, sep = "\n")
  invisible(x)
}

.summary_fit <- function(object, level = 0.95, ...) {
  r <- .render(object, level, TRUE)
  FitSummary(model_call = object@model_call, coefficients = estimates(object, level = level), tables = r$tables, text = r$text)
}

S7::method(print, SurvXFit) <- .print_fit
S7::method(print, CSCFit) <- .print_fit
S7::method(summary, SurvXFit) <- .summary_fit
S7::method(summary, CSCFit) <- .summary_fit

S7::method(print, FitSummary) <- function(x, ...) {
  cat(x@text, sep = "\n")
  invisible(x)
}

S7::method(as.data.frame, FitSummary) <- function(x, ...) x@coefficients

S7::method(coef, FitSummary) <- function(object, ...) object@coefficients

# ----------------------------------------------------------------------------------------------
# Kaplan-Meier and Aalen-Johansen
# ----------------------------------------------------------------------------------------------
.default_times <- function(tmax) {
  tt <- .sx_pretty(0, tmax, 5L)
  tt[tt > 0 & tt <= tmax]
}

.at_risk <- function(x, lev, times) {
  g <- x@group == lev
  y <- .sx_n_at_risk(x@time[g], times)
  # delayed entry (AJFit, HazardFit): subjects with entry >= t have not entered yet, so they are not at risk at t
  if ((S7::S7_inherits(x, AJFit) || S7::S7_inherits(x, HazardFit)) && !is.null(x@entry)) y <- .sx_ew("sub", y, .sx_n_at_risk(x@entry[g], times))
  y
}

S7::method(print, KMFit) <- function(x, ...) {
  cn <- x@counts
  df <- data.frame(group = cn$group, n = cn$n, events = cn$events, median = ifelse(is.na(cn$median), "not reached", format(cn$median, trim = TRUE)),
                   ci = paste0(ifelse(is.na(cn$median.lower), "-", format(cn$median.lower, trim = TRUE)), " to ",
                               ifelse(is.na(cn$median.upper), "not reached", format(cn$median.upper, trim = TRUE))),
                   stringsAsFactors = FALSE)
  names(df) <- c("group", "n", "events", "median survival", paste(.pct(x@level), "CI"))
  if (nrow(df) == 1L) df <- df[-1L]
  out <- c("Kaplan-Meier estimate of the survival function", .table_lines(df))
  if (!is.null(x@test))
    out <- c(out, sprintf("Log-rank test: chi-square = %.2f on %d df, p = %s", x@test$statistic, x@test$df, .pval(x@test$p.value)))
  bd <- attr(x@curves, "band")
  if (!is.null(bd)) {
    bt <- data.frame(group = names(bd$q), boundary = .num(unname(bd$q), 3L), from = .num(bd$range[, 1L], 3L), to = .num(bd$range[, 2L], 3L),
                     stringsAsFactors = FALSE)
    if (nrow(bt) == 1L) bt <- bt[-1L]
    out <- c(out, paste0("Simultaneous ", .pct(bd$level), " band, ", if (bd$type == "ep") "equal precision" else "Hall-Wellner",
                         " (multiplier resampling, B = ", bd$B, "); columns band.lower and band.upper of as.data.frame()"), .table_lines(bt))
  }
  cat(out, "", .method_lines(.method_keys(x)), sep = "\n")
  invisible(x)
}

.km_tables <- function(object, times) {
  if (is.null(times)) times <- .default_times(max(object@time))
  out <- lapply(names(object@curves), function(lev) {
    cv <- object@curves[[lev]]
    data.frame(time = times, n.risk = .at_risk(object, lev, times), surv = .step_at(cv$time, cv$surv, times, 1),
               se = .step_at(cv$time, cv$se, times, 0), lower = .step_at(cv$time, cv$lower, times, 1), upper = .step_at(cv$time, cv$upper, times, 1))
  })
  stats::setNames(out, names(object@curves))
}

S7::method(summary, KMFit) <- function(object, times = NULL, ...) {
  .sx_check_args()
  tabs <- .km_tables(object, times)
  text <- "Kaplan-Meier estimate of the survival function"
  for (lev in names(tabs)) {
    tb <- tabs[[lev]]
    df <- data.frame(time = format(tb$time, trim = TRUE), at.risk = tb$n.risk, survival = .num(tb$surv, 3L), ci = .ci_text(tb$lower, tb$upper, 3L),
                     stringsAsFactors = FALSE)
    names(df) <- c("time", "at risk", "survival", paste(.pct(object@level), "CI"))
    text <- c(text, if (length(tabs) > 1L) c("", paste0("Group: ", lev)), .table_lines(df))
  }
  if (!is.null(object@test))
    text <- c(text, "", sprintf("Log-rank test: chi-square = %.2f on %d df, p = %s", object@test$statistic, object@test$df, .pval(object@test$p.value)))
  FitSummary(model_call = object@model_call, coefficients = object@counts, tables = tabs, text = text)
}

S7::method(as.data.frame, KMFit) <- function(x, ...) {
  do.call(rbind, lapply(names(x@curves), function(lev) cbind(group = rep(lev, nrow(x@curves[[lev]])), x@curves[[lev]], stringsAsFactors = FALSE)))
}

S7::method(print, AJFit) <- function(x, ...) {
  cn <- x@counts
  if (nrow(cn) == 1L) cn <- cn[-1L]
  names(cn) <- sub("^cause\\.", "cause ", names(cn))
  out <- c("Aalen-Johansen estimate of the cumulative incidence functions", .table_lines(cn))
  if (!is.null(x@tests)) out <- c(out, .aj_test_lines(x@tests))
  bd <- attr(x@curves, "band")
  if (!is.null(bd)) {
    bt <- data.frame(group = rep(rownames(bd$q), ncol(bd$q)), cause = rep(seq_len(ncol(bd$q)), each = nrow(bd$q)),
                     q = .num(as.vector(bd$q), 3L),
                     from = .num(as.vector(bd$range[, , 1L]), 3L), to = .num(as.vector(bd$range[, , 2L]), 3L), stringsAsFactors = FALSE)
    if (nrow(bd$q) == 1L) bt <- bt[-1L]
    names(bt)[names(bt) == "q"] <- "boundary"
    out <- c(out, paste0("Simultaneous ", .pct(bd$level), " band, ", if (bd$type == "ep") "equal precision" else "Hall-Wellner",
                         " (multiplier resampling, B = ", bd$B, "); columns band.lower.k and band.upper.k of as.data.frame()"),
             .table_lines(bt))
  }
  out <- c(out, "Use summary(x, times = ...) for the cumulative incidence at chosen times.", "", .method_lines(.method_keys(x)))
  cat(out, sep = "\n")
  invisible(x)
}

# the lines of the group-comparison test of an AJFit: Gray's test or the area-between-curves test
.aj_test_lines <- function(tests) {
  if (identical(attr(tests, "method"), "area")) {
    tt <- data.frame(cause = tests$cause, T = .num(tests$statistic, 3L), p = .pval(tests$p.value), stringsAsFactors = FALSE)
    return(c("Area-between-curves test (wild bootstrap) for equal cumulative incidence across groups", .table_lines(tt)))
  }
  if (identical(attr(tests, "method"), "ks")) {
    tt <- data.frame(cause = tests$cause, Q = .num(tests$statistic, 3L), p = .pval(tests$p.value), stringsAsFactors = FALSE)
    db <- attr(tests, "diff_band")
    tt$band <- vapply(tests$cause, function(j) { u <- db$curves[db$curves$cause == j, , drop = FALSE]
      if (!nrow(u)) "" else paste0("+-", .num(db$q[j], 3L)) }, character(1))
    names(tt)[4L] <- paste0(.pct(db$level), " band of the difference")
    return(c(paste0("Kolmogorov-Smirnov type test (Lin 1997, wild bootstrap) for equal cumulative incidence; Q = sup |F(", db$groups[1L],
                    ") - F(", db$groups[2L], ")|"), .table_lines(tt),
             if (any(nzchar(tt[[4L]]))) paste0("Band: difference of the curves F(", db$groups[1L], ") - F(", db$groups[2L], ") +- this value, for all times together; if Q is above it, the band leaves out 0 at some time (the curves differ).")))
  }
  tt <- data.frame(cause = tests$cause, chi = .num(tests$statistic, 2L), df = tests$df, p = .pval(tests$p.value), stringsAsFactors = FALSE)
  names(tt) <- c("cause", "chi-square", "df", "p")
  c(if (identical(attr(tests, "method"), "pepe_mori"))
      "Pepe and Mori test (weighted area between the curves, weight from the censoring times) for equal cumulative incidence"
    else "Gray's test for equal cumulative incidence across groups", .table_lines(tt))
}

.aj_tables <- function(object, times) {
  if (is.null(times)) times <- .default_times(max(object@time))
  out <- lapply(names(object@curves), function(lev) {
    cv <- object@curves[[lev]]
    tb <- data.frame(time = times, n.risk = .at_risk(object, lev, times))
    for (j in seq_len(object@K)) for (nm in c("cif", "se", "lower", "upper"))
      tb[[paste0(nm, ".", j)]] <- .step_at(cv$time, cv[[paste0(nm, ".", j)]], times, if (nm == "se") 0 else if (nm == "cif") 0 else NA_real_)
    tb
  })
  stats::setNames(out, names(object@curves))
}

S7::method(summary, AJFit) <- function(object, times = NULL, ...) {
  .sx_check_args()
  tabs <- .aj_tables(object, times)
  text <- "Aalen-Johansen estimate of the cumulative incidence functions"
  for (lev in names(tabs)) {
    tb <- tabs[[lev]]
    df <- data.frame(time = format(tb$time, trim = TRUE), at.risk = tb$n.risk, stringsAsFactors = FALSE)
    names(df) <- c("time", "at risk")
    for (j in seq_len(object@K)) {
      df[[paste("cause", j)]] <- .num(tb[[paste0("cif.", j)]], 3L)
      df[[paste0(.pct(object@level), " CI (", j, ")")]] <- .ci_text(tb[[paste0("lower.", j)]], tb[[paste0("upper.", j)]], 3L)
    }
    text <- c(text, if (length(tabs) > 1L) c("", paste0("Group: ", lev)), .table_lines(df))
  }
  if (!is.null(object@tests)) text <- c(text, "", .aj_test_lines(object@tests))
  FitSummary(model_call = object@model_call, coefficients = object@counts, tables = tabs, text = text)
}

S7::method(as.data.frame, AJFit) <- function(x, ...) {
  do.call(rbind, lapply(names(x@curves), function(lev) cbind(group = rep(lev, nrow(x@curves[[lev]])), x@curves[[lev]], stringsAsFactors = FALSE)))
}

# predict(): the estimate, its standard error and interval at chosen times, one block per group (the table of summary(), as a
# data frame); the values are step-function look-ups in the core (SX_step_at)
.predict_times <- function(times) {
  if (!is.null(times) && (!is.numeric(times) || anyNA(times) || any(!is.finite(times)) || any(times < 0)))
    stop("times: give finite, non-negative times", call. = FALSE)
  times
}
.predict_stack <- function(tabs) {
  do.call(rbind, lapply(names(tabs), function(lev) cbind(group = lev, tabs[[lev]], stringsAsFactors = FALSE, row.names = NULL)))
}
S7::method(predict, KMFit) <- function(object, times = NULL, ...) {
  .sx_check_args()
  .sx_predict_args(list(...), "km()", "single")
  .predict_stack(.km_tables(object, .predict_times(times)))
}
S7::method(predict, AJFit) <- function(object, times = NULL, ...) {
  .sx_check_args()
  .sx_predict_args(list(...), "aj()", "all")
  .predict_stack(.aj_tables(object, .predict_times(times)))
}

# ----------------------------------------------------------------------------------------------
# model comparison
# ----------------------------------------------------------------------------------------------
S7::method(print, ModelComparison) <- function(x, ...) {
  cv <- x@folds >= 2L
  tab <- x@table
  has <- function(m) m %in% x@measures
  out <- c(paste0("Comparison of prediction models for cause ", x@cause,
                  if (cv) paste0(": ", x@folds, "-fold cross-validation") else ": apparent performance (no cross-validation)"),
           if (!is.null(x@landmark)) paste0("From the landmark ", format(x@landmark$s), ": ", x@landmark$n,
                                            " subjects event-free and under observation then; times and risks are those of the window after it"),
           paste0("  Measures: ", paste(x@measures, collapse = ", ")),
           if (length(x@by) && length(unique(tab$model)) > 1L) paste0("  Best model (the one the differences are taken from): ", .sx_by_text[[x@by]]))
  col <- function(nm) if (cv) paste0(nm, "_cv") else nm
  se_txt <- function(est, se, d) ifelse(is.finite(se), paste0(.num(est, d), " (", .num(se, d), ")"), .num(est, d))
  dif_txt <- function(d, p, model, ref) ifelse(is.finite(p), paste0(.num(d, 4L), " (p ", .pval(p), ")"),
                                              ifelse(is.finite(d) & d == 0, ifelse(model == ref, "best", "the same"), "-"))
  # the models in the order of the first measure asked for, best first
  by <- if (length(x@by)) x@by else if (has("calibration")) "calib_error"
  if (!is.null(by)) for (t in unique(tab$time)) {
    s <- tab[tab$time == t, , drop = FALSE]
    s <- s[if (by == "ibs") order(.sx_same(x@integrated[[col("ibs")]][match(s$model, x@integrated$model)]), na.last = TRUE)
           else order(.sx_same(s[[col(by)]]), decreasing = by == "auc", na.last = TRUE), , drop = FALSE]
    v <- function(nm) s[[col(nm)]] %||% rep(NA_real_, nrow(s))
    df <- list("model (best first)" = s$model)
    if (has("brier")) df <- c(df, list("Brier (SE)" = se_txt(v("brier"), v("brier_se"), 4L), "difference from best" = dif_txt(v("brier_diff"), v("brier_diff_p"), s$model, v("reference")),
                                       "IPA %" = .num(.sx_pct(v("ipa")), 1L)))
    if (has("auc")) df <- c(df, list("AUC (SE)" = se_txt(v("auc"), v("auc_se"), 3L)))
    if (has("auc")) df <- c(df, list("AUC difference" = ifelse(is.finite(v("auc_diff_p")), paste0(.num(v("auc_diff"), 4L), " (p ", .pval(v("auc_diff_p")), ")"), "-")))
    if (has("calibration")) df <- c(df, list("calibration error" = .num(v("calib_error"), 3L), "O/E" = .num(v("oe"), 2L), "ICI" = .num(v("ici"), 3L)))
    if (has("d")) df <- c(df, list("D (CI)" = ifelse(is.finite(v("d")), paste0(.num(v("d"), 3L), " (", .num(v("d_lower"), 3L), " to ", .num(v("d_upper"), 3L), ")"), "-"),
                                   "R2_D" = .num(v("r2_d"), 3L)))
    df <- as.data.frame(df, check.names = FALSE, stringsAsFactors = FALSE)
    out <- c(out, "", paste0("Time horizon ", format(t, trim = TRUE)), .table_lines(df))
  }
  ib <- x@integrated
  if (!is.null(ib)) {
    v <- function(nm) ib[[col(nm)]]
    o <- order(.sx_same(v("ibs")), na.last = TRUE)
    df <- data.frame(model = ib$model, ibs = se_txt(v("ibs"), v("se"), 4L), dif = dif_txt(v("diff"), v("diff_p"), ib$model, v("reference")),
                     ipa = .num(.sx_pct(v("ipa")), 1L), stringsAsFactors = FALSE)[o, ]
    names(df) <- c("model (best first)", "integrated Brier (SE)", "difference from best", "IPA %")
    out <- c(out, "", paste0("Over the times ", format(min(tab$time)), " to ", format(max(tab$time))), .table_lines(df))
  }
  th <- x@threshold
  if (!is.null(th)) {
    sfx <- if (cv) "_cv" else ""
    for (t in unique(th$time)) {
      s <- th[th$time == t, , drop = FALSE]
      s <- s[order(s$cutoff, match(s$model, unique(s$model))), , drop = FALSE]
      df <- data.frame(cutoff = format(s$cutoff), model = s$model, positive = paste0(.num(.sx_pct(s[[paste0("positive", sfx)]]), 1L), "%"),
                       sensitivity = .num(s[[paste0("sensitivity", sfx)]], 3L), specificity = .num(s[[paste0("specificity", sfx)]], 3L),
                       PPV = .num(s[[paste0("ppv", sfx)]], 3L), NPV = .num(s[[paste0("npv", sfx)]], 3L), check.names = FALSE)
      out <- c(out, "", paste0("At risk cutoffs, time horizon ", format(t, trim = TRUE), if (cv) " (cross-validated)" else ""), .table_lines(df))
    }
    out <- c(out, "Positive: share of subjects with a predicted risk at least the cutoff. Sensitivity: share of cases called positive; specificity: share of non-cases called negative; PPV: share of those called positive who are cases; NPV: share of those called negative who are not. The models are read at the same cutoff, so compare the share of positives with the other values. No interval or test: assess() gives intervals.")
  }
  ft <- x@fit
  note <- rep("", nrow(ft))
  if (!is.null(ft$folds_not_converged)) note <- ifelse(ft$folds_not_converged > 0, paste0("not converged in ", ft$folds_not_converged, " fold(s)"), note)
  if (!is.null(ft$folds_failed)) note <- ifelse(ft$folds_failed > 0, paste0("failed in ", ft$folds_failed, " fold(s)"), note)
  if (!is.null(ft$converged)) note <- ifelse(!is.na(ft$converged) & !ft$converged, paste(note, "full-data fit not converged"), note)
  if (!is.null(ft$flags)) note <- ifelse(is.finite(ft$flags) & bitwAnd(as.integer(ifelse(is.finite(ft$flags), ft$flags, 0)), 15L) > 0L,
                                         trimws(paste(note, "full-data fit not converged")), note)
  note[is.na(ft$folds_failed)] <- "left out (see the warning)"      # a model that could not be fitted or predict
  df <- data.frame(model = ft$model, aic = .num(ft$aic, 1L), note = trimws(note), stringsAsFactors = FALSE)
  names(df) <- c("model", "AIC", "")
  has_aic <- any(is.finite(ft$aic))
  if (!has_aic) df <- df[-2L]
  lr <- x@lr
  out <- c(out, "", if (has_aic || any(nzchar(trimws(note)))) c("Fit to the full data", .table_lines(df), ""),
           if (!is.null(lr)) c("Nested models: likelihood-ratio tests on the full data (the test of whether the added terms or parameters matter)",
                               .table_lines(data.frame(model = lr$smaller, within = lr$larger, "chi-square" = .num(lr$chisq, 2L), df = lr$df, p = .pval(lr$p), check.names = FALSE)),
                               "For nested models the paired tests of the Brier score and AUC on the same data are unreliable; rely on this test.", ""),
           if (has("brier")) c("Brier: mean squared error of the predicted risk (smaller is better).",
                               "IPA: gain over a prediction that ignores the covariates, in percent (larger is better; 0 = no gain)."),
           if (has("ibs")) "Integrated Brier: the average of the Brier score over the times (smaller is better).",
           if (has("auc")) "AUC: probability that a subject with the event by that time has the higher predicted risk.",
           if (has("calibration")) "Calibration error: mean absolute difference between predicted and observed risk in risk groups.",
           if (has("d")) "D: separation of the predicted risks (the normal scores of the risk at that time in a Cox model, Collett 2015, sec. 3.12.1); R2_D: explained variation; larger is better, no test of a difference between models.",
           if (has("brier") || has("ibs")) "Difference from best: the score minus that of the best model, with the p-value of the paired test.",
           if (has("auc")) "AUC difference: AUC minus that of the best model (negative = worse).",
           if (length(unique(x@table$model)) > 1L) "Every pair of models, with p-values adjusted for the number of pairs (Holm): as.data.frame(x, what = \"differences\")",
           if (has("brier") || has("ibs") || has("auc"))
             if (x@se == "estimated") "Standard errors and p-values include the estimation of the censoring distribution (Blanche et al. 2013)."
             else "Standard errors and p-values take the censoring weights as known (se = \"conservative\").",
           if (has("calibration")) c("O/E: observed (Aalen-Johansen) over mean predicted risk (1 = calibrated in the large); ICI: mean absolute",
                                     "difference between the predicted risk and a smooth calibration curve (Austin et al. 2020)."),
           "The C index is not shown: it is not a proper measure for risks at a time horizon (see ?compare_models).",
           if (has_aic) c("AIC is shown for models fitted by a full likelihood of the data: joint and constrained direct models,",
                          "parametric and cure models; it can be compared among these models only."), "",
           .method_lines(.method_keys(x)))
  cat(out, sep = "\n")
  invisible(x)
}

S7::method(summary, ModelComparison) <- function(object, ...) object@table

S7::method(as.data.frame, ModelComparison) <- function(x, row.names = NULL, optional = FALSE, what = c("table", "integrated", "fit", "differences", "lr", "threshold"), ...) {
  what <- match.arg(what)
  if (what == "lr") {
    if (is.null(x@lr)) stop("no two models are nested with a likelihood (or the data are clustered), so there is no likelihood-ratio test", call. = FALSE)
    return(x@lr)
  }
  if (what == "differences") {
    p <- x@pairs_data
    one <- function(risks, label) {
      d <- if (!is.null(risks)) .sx_pair_diffs(p$labels, p$time, p$status, p$times, x@cause, risks, x@measures, cl = p$cl, cens = p$cens)
      if (!is.null(d)) cbind(data = label, d)
    }
    out <- rbind(one(p$cv, "cv"), one(p$app, "apparent"))
    if (is.null(out)) stop("there are no differences: compare two or more models with measures = \"brier\", \"auc\" or \"ibs\"", call. = FALSE)
    return(out)
  }
  if (what == "threshold") {
    if (is.null(x@threshold)) stop("the values at cutoffs were not computed: use measures = \"threshold\" and cutoffs =", call. = FALSE)
    return(x@threshold)
  }
  if (what == "integrated" && is.null(x@integrated)) stop("the integrated Brier score was not computed: use measures = \"ibs\" with two or more times", call. = FALSE)
  switch(what, table = x@table, integrated = x@integrated, fit = x@fit)
}

.sx_no_comparison_figure <- paste("this comparison has no measure that is drawn: D and the values at cutoffs are tables (print(x), as.data.frame(x));",
                                  "the figure shows \"brier\", \"ibs\", \"auc\" or \"calibration\" of measures =")
# the scores without their rounding errors, so that models with the same predictions have the same place
.sx_same <- function(v) .sx_ew("round_digits", v, 10)
# the note under the figure: what the orange diamond and the bars are
.sx_comparison_note <- function(marked, bars, several) {
  said <- c(if (marked) paste0("orange diamond: the best model", if (several) " at each time"), if (bars) "bars: 95% confidence intervals")
  if (length(said)) { s <- paste(said, collapse = "; "); paste0(toupper(substr(s, 1L, 1L)), substring(s, 2L), ".") }
}
S7::method(plot, ModelComparison) <- function(x, measure = c("ipa", "brier", "auc", "calib_error", "ici", "oe", "ibs"), times = NULL,
                                               highlight = TRUE, reference = TRUE, interval = TRUE, col = "#0072B2", title = .sx_auto,
                                               subtitle = .sx_auto, xlab = .sx_auto, ylab = .sx_auto, caption = .sx_auto, main = NULL, cex = 0.85, ...) {
  .sx_check_args()
  if (!is.null(main) && inherits(title, "sx_auto")) title <- main                  # `main` is the earlier name of `title`
  cv <- x@folds >= 2L
  tab <- x@table
  if (missing(measure)) {
    have <- c("ipa", "auc", "calib_error", "ibs")
    measure <- have[have %in% c(sub("_cv$", "", names(tab)), if (!is.null(x@integrated)) "ibs")][1L]
    if (is.na(measure)) stop(.sx_no_comparison_figure, call. = FALSE)
  } else {
    if (identical(measure, "calibration")) measure <- "calib_error"      # the name of measures =
    measure <- match.arg(measure)
  }
  if (measure == "ibs") {
    if (is.null(x@integrated)) stop("the integrated Brier score was not computed: use measures = \"ibs\" with two or more times", call. = FALSE)
    tab <- x@integrated
    tab$time <- paste(format(min(x@table$time)), "to", format(max(x@table$time)))
    for (e in c("", "_cv")) { tab[[paste0("ibs_lower", e)]] <- tab[[paste0("lower", e)]]; tab[[paste0("ibs_upper", e)]] <- tab[[paste0("upper", e)]] }
    times <- NULL
  }
  nm <- if (cv) paste0(measure, "_cv") else measure
  tt <- unique(tab$time); if (!is.null(times)) tt <- tt[tt %in% times]
  if (!length(tt)) stop("none of the requested times is in the comparison", call. = FALSE)
  if (is.null(tab[[nm]])) stop("this comparison has no ", measure, ": it was not asked for in measures = ", call. = FALSE)
  smaller <- measure %in% c("brier", "calib_error", "ici", "ibs")
  label <- c(ipa = "IPA (gain over the null model)", brier = "Brier score (smaller is better)",
             auc = "AUC (larger is better)", calib_error = "calibration error (smaller is better)",
             ici = "ICI, integrated calibration index (smaller is better)",
             oe = "observed / expected risk (closest to 1 is best)", ibs = "integrated Brier score (smaller is better)")[[measure]]
  if (cv) label <- paste0(label, ", ", x@folds, "-fold cross-validated")
  if (!is.null(x@landmark)) label <- paste0(label, ", from time ", format(x@landmark$s))
  # one common order of the models, best on top: mean rank over the time horizons
  mods <- unique(tab$model)
  key <- function(v) .sx_same(if (measure == "oe") .sx_ew("absdiff", v, 1) else if (smaller) v else .sx_ew("neg", v))   # smaller key = better
  rk <- sapply(tt, function(t) { s <- tab[tab$time == t, , drop = FALSE]; v <- s[[nm]][match(mods, s$model)]
                                 rank(key(v), na.last = "keep") })
  ord <- order(.sx_rowmeans(matrix(rk, nrow = length(mods)), na.rm = TRUE), decreasing = TRUE)
  mods <- mods[ord]; ny <- length(mods); nt <- length(tt)
  # the labels are written once, at the left; their width is measured with the font metrics of the
  # device, so neither the names nor the axis title are cut
  din <- grDevices::dev.size("in")
  lab_in <- max(.text_inches(mods, 0.9 * cex)) + 0.15
  panel_in <- max(0.9, (din[1L] - lab_in - 0.2) / nt)
  op <- graphics::par(no.readonly = TRUE); on.exit(graphics::par(op))
  graphics::layout(matrix(seq_len(nt), 1L), widths = c(lab_in + panel_in, rep(panel_in, nt - 1L)))
  has_ci <- measure %in% c("brier", "auc", "oe", "ibs") && any(is.finite(tab[[paste0(measure, "_lower", if (cv) "_cv")]]))
  lb <- .sx_text_set(list(title = NULL, sub = NULL, xlab = label, ylab = NULL), title, subtitle, xlab, ylab, caption,
                     .sx_comparison_note(highlight && any(is.finite(tab[[nm]])), interval && has_ci, nt > 1L))
  lab_l <- if (is.null(lb$xlab)) character(0) else .wrap_inches(lb$xlab, din[1L] - 0.4, cex)
  main_l <- if (is.null(lb$title)) character(0) else .wrap_inches(lb$title, din[1L] - 0.4, 1.1 * cex, font = 2L)
  sub_l <- if (is.null(lb$sub)) character(0) else .wrap_inches(lb$sub, din[1L] - 0.4, 0.85 * cex)
  cap_l <- if (is.null(lb$caption)) character(0) else .wrap_inches(lb$caption, din[1L] - 0.4, 0.8 * cex)
  graphics::par(cex = cex, oma = c(0.6 + 1.1 * length(lab_l) + 0.95 * length(cap_l), if (is.null(lb$ylab)) 0 else 1.4,
                                   (if (length(main_l)) 0.6 + 1.3 * length(main_l) else 0.3) + 1.0 * length(sub_l), 0),
                mgp = c(2, 0.5, 0), tcl = -0.25)
  for (j in seq_len(nt)) {
    s <- tab[tab$time == tt[j], , drop = FALSE]; v <- s[[nm]][match(mods, s$model)]
    # 95% intervals of the Brier score and AUC (influence functions) and of O/E (Aalen-Johansen), from the core
    lo <- hi <- rep(NA_real_, ny)
    lo_nm <- paste0(measure, "_lower", if (cv) "_cv"); hi_nm <- paste0(measure, "_upper", if (cv) "_cv")
    if (measure %in% c("brier", "auc", "oe", "ibs") && !is.null(s[[lo_nm]]) && !is.null(s[[hi_nm]])) {
      lo <- s[[lo_nm]][match(mods, s$model)]; hi <- s[[hi_nm]][match(mods, s$model)]
    }
    graphics::par(mai = c(0.35, if (j == 1L) lab_in else 0.1, 0.3, 0.1) * c(cex, 1, cex, 1))
    xr <- range(c(v, lo, hi, if (reference && measure == "ipa") 0, if (reference && measure == "oe") 1), finite = TRUE)
    xr <- xr + c(-1, 1) * 0.08 * max(diff(xr), 1e-8)
    .sx_canvas(list(...), NA, xlim = xr, ylim = c(0.5, ny + 0.5), yaxt = "n", xaxt = "n", xlab = "", ylab = "", bty = "l")
    at <- pretty(xr, n = 3L); at <- at[at >= xr[1L] & at <= xr[2L]]
    graphics::axis(1L, at = at, labels = format(at, trim = TRUE), cex.axis = 0.85)
    graphics::abline(h = seq_len(ny), col = "grey92", lwd = 0.8)
    if (reference && measure == "ipa") graphics::abline(v = 0, lty = 2, col = "grey55")
    if (reference && measure == "oe") graphics::abline(v = 1, lty = 2, col = "grey55")
    ok <- is.finite(lo) & is.finite(hi)
    if (interval && any(ok)) graphics::segments(lo[ok], seq_len(ny)[ok], hi[ok], seq_len(ny)[ok], col = "grey50", lwd = 1.2)
    best <- if (all(is.na(v))) integer(0) else which.min(key(v))
    pc <- rep(col, ny); ps <- rep(19, ny); if (highlight && length(best)) { pc[best] <- "#D55E00"; ps[best] <- 18 }
    graphics::points(v, seq_len(ny), pch = ps, col = pc, cex = ifelse(ps == 18, 1.6, 1.1))
    graphics::title(main = paste(if (measure == "ibs") "times" else "time", format(tt[j], trim = TRUE)), font.main = 1, cex.main = 1, line = 0.6)
    if (j == 1L) graphics::axis(2L, at = seq_len(ny), labels = mods, las = 1L, tick = FALSE, cex.axis = 0.9, line = -0.5)
  }
  .sx_mtext(lb$ylab, side = 2, outer = TRUE, line = 0.2, cex = cex)
  for (i in seq_along(lab_l)) graphics::mtext(lab_l[i], side = 1, outer = TRUE, line = 1.1 * (i - 1L) + 0.2, cex = cex)
  for (i in seq_along(cap_l)) graphics::mtext(cap_l[i], side = 1, outer = TRUE, line = 1.1 * length(lab_l) + 0.95 * (i - 1L) + 0.6, adj = 0.02, cex = 0.8 * cex, col = "grey25")
  ln <- 0.2
  for (i in rev(seq_along(sub_l))) { graphics::mtext(sub_l[i], side = 3, outer = TRUE, line = ln, cex = 0.85 * cex); ln <- ln + 1.0 }
  ln <- ln + 0.1
  for (i in rev(seq_along(main_l))) { graphics::mtext(main_l[i], side = 3, outer = TRUE, line = ln, font = 2, cex = 1.1 * cex); ln <- ln + 1.3 }
  invisible(x)
}

# ----------------------------------------------------------------------------------------------
# plots
# ----------------------------------------------------------------------------------------------
.step_xy <- function(time, y, y0) list(x = c(0, time), y = c(y0, y))

# what is drawn of group g of a Kaplan-Meier fit: the step function from time 0 to the last observed time of the group (the curves of
# the fit hold the event times only) and the distinct censored times
.km_drawn <- function(x, g) {
  s <- x@curves[[g]]; own <- as.integer(x@group) == g; last <- max(x@time[own]); k <- nrow(s)
  add <- if (!k || s$time[k] < last) 1L else 0L
  ext <- function(v) c(1, v, if (add) (if (k) v[k] else 1))
  list(time = c(0, s$time, if (add) last), surv = ext(s$surv), lower = ext(s$lower), upper = ext(s$upper),
       censored = sort(unique(x@time[own & x@status == 0L])), last = last,
       band = if (!is.null(s$band.lower) && any(is.finite(s$band.lower)))   # the simultaneous band, missing outside its range
         list(lower = .step_at(s$time, s$band.lower, c(0, s$time, if (add) last), NA_real_), upper = .step_at(s$time, s$band.upper, c(0, s$time, if (add) last), NA_real_)))
}
.km_subtitle <- function(x, conf.int, band, more = "") {
  b <- attr(x@curves, "band")
  paste0("Kaplan-Meier estimate of the survival probability", if (isTRUE(conf.int)) paste0(", ", format(.sx_pct(x@level)), "% pointwise intervals"),
         if (isTRUE(band) && !is.null(b)) .band_text(b), more)
}

S7::method(plot, KMFit) <- function(x, conf.int = length(x@curves) == 1L, risk.table = TRUE, legend = TRUE, mark.times = NULL,
                                    percent = FALSE, grid = FALSE, median = FALSE, censor.marks = TRUE, band = TRUE, labels = NULL, col = NULL, lty = NULL, lwd = 2,
                                    title = .sx_auto, subtitle = .sx_auto, xlab = .sx_auto, ylab = .sx_auto, caption = .sx_auto,
                                    main = NULL, xlim = NULL, ylim = c(0, 1), cex = 0.85, ...) {
  .sx_check_args()
  .sx_method_cause(list(...), x, "plot()")
  cv <- x@curves; ng <- length(cv); keys <- .sx_curve_names(labels, names(cv))
  if (is.null(col)) col <- rep_len(.okabe_ito, ng)
  col <- rep_len(col, ng)
  nrow_rt <- if (isTRUE(risk.table)) ng else 0L
  if (!is.null(main) && inherits(title, "sx_auto")) title <- main                # `main` is the earlier name of `title`
  if (!is.logical(band) || length(band) != 1L || is.na(band)) stop("band must be TRUE or FALSE", call. = FALSE)
  lty <- .sx_lty(ng, lty, skip = if (band && any(vapply(seq_len(ng), function(g) !is.null(.km_drawn(x, g)$band), NA))) 3L)
  lb <- .sx_text_set(list(title = NULL, sub = .km_subtitle(x, conf.int, band),
                          xlab = "Time", ylab = "Survival probability"), title, subtitle, xlab, ylab, caption)
  leg <- if (ng > 1L && isTRUE(legend)) keys else NULL
  bot <- 4.2 + if (nrow_rt) 1.6 + 1.1 * nrow_rt else 0
  op <- graphics::par(mgp = c(2.6, 0.7, 0), cex = cex); on.exit(graphics::par(op))
  # the left margin follows the longest group label of the risk table (lines of the device), at most 40% of the width of the figure
  lab_w <- if (nrow_rt && ng > 1L) max(graphics::strwidth(keys, units = "inches", cex = 0.95)) / (graphics::par("csi") * cex) + 1.2 else 0
  .sx_base_margins(lb, leg, 0.85, legend_at = "above", left = max(4.5, min(lab_w, 0.4 * graphics::par("din")[1L] / graphics::par("csi"))), bottom = bot)
  xr <- if (is.null(xlim)) c(0, max(x@time)) else xlim
  .sx_canvas(list(...), NA, xlim = xr, ylim = ylim, xlab = if (is.null(lb$xlab)) "" else lb$xlab, ylab = if (is.null(lb$ylab)) "" else lb$ylab, bty = "l", yaxt = "n", main = "")
  .prob_axis(percent)
  if (isTRUE(grid)) graphics::abline(h = graphics::axTicks(2L), col = "grey92", lwd = 0.8)
  for (g in seq_len(ng)) {
    s <- cv[[g]]; dr <- .km_drawn(x, g); tt <- dr$time
    if (isTRUE(conf.int)) {
      pg <- .step_poly(tt, dr$lower, dr$upper)
      if (!is.null(pg)) graphics::polygon(pg$x, pg$y, col = grDevices::adjustcolor(col[g], alpha.f = 0.15), border = NA)
    }
    if (band && !is.null(dr$band)) for (v in dr$band) graphics::lines(tt, v, type = "s", col = col[g], lty = 3L, lwd = 1)   # simultaneous band: dotted limits
    graphics::lines(tt, dr$surv, type = "s", col = col[g], lty = lty[g], lwd = lwd)
    cens <- dr$censored
    if (isTRUE(censor.marks) && length(cens)) graphics::points(cens, .step_at(s$time, s$surv, cens, 1), pch = 3, cex = 0.5, col = col[g])
    if (length(mark.times)) {
      mt <- mark.times[mark.times <= dr$last]              # no value after the end of the curve
      v <- .step_at(s$time, s$surv, mt, 1)
      graphics::points(mt, v, pch = 19, cex = 0.6, col = col[g])
      if (length(mt)) graphics::text(mt, v, labels = if (percent) sprintf("%.1f%%", .sx_pct(v)) else sprintf("%.3f", v), pos = 3, cex = 0.7, col = col[g], offset = 0.35)
    }
    if (isTRUE(median) && is.finite(x@counts$median[g]))
      graphics::segments(c(xr[1L], x@counts$median[g]), c(0.5, 0.5), c(x@counts$median[g], x@counts$median[g]), c(0.5, 0), lty = 3, col = col[g])
  }
  if (length(mark.times)) graphics::abline(v = mark.times, lty = 3, col = "grey65")
  if (!is.null(leg)) .sx_legend_above(leg, col = col, lty = lty, lwd = lwd, cex = 0.85)
  .sx_decorate(lb, leg, 0.85, legend_at = "above", bottom = bot)
  if (nrow_rt) .risk_table(x@time, if (ng > 1L) factor(x@group, levels = names(cv), labels = keys) else NULL, xr)
  invisible(x)
}

S7::method(plot, CoxFit) <- function(x, newdata = NULL, times = NULL, legend = TRUE, labels = NULL, col = NULL, lty = NULL, lwd = 2,
                                     title = .sx_auto, subtitle = .sx_auto, xlab = .sx_auto, ylab = .sx_auto, caption = .sx_auto, ...) {
  .sx_check_args()
  .sx_method_cause(list(...), x, "plot()")
  .no_tt(x, "plot()")
  if (is.null(times)) times <- sort(unique(c(0, x@time[x@status == 1L], max(x@time))))
  P <- stats::predict(x, newdata = newdata, times = times, type = "survival")
  .known_curves(P, "plot()")
  if (is.null(newdata)) P <- matrix(.sx_colmeans(P), 1L)
  n <- nrow(P)
  if (is.null(col)) col <- rep_len(.okabe_ito, n)
  col <- rep_len(col, n); lty <- .sx_lty(n, lty)
  labels <- .sx_curve_names(labels, if (!is.null(rownames(newdata))) rownames(newdata) else if (n > 1L) paste("profile", seq_len(n)) else "average")
  lb <- .sx_text_set(list(title = NULL, sub = if (is.null(newdata)) "Cox model: survival averaged over the subjects of the sample (Breslow baseline)"
                                              else "Cox model: predicted survival at the given covariate values (Breslow baseline)",
                          xlab = "Time", ylab = "Survival probability"), title, subtitle, xlab, ylab, caption)
  leg <- if (n > 1L && isTRUE(legend)) labels else NULL
  op <- .sx_base_margins(lb, leg); on.exit(graphics::par(op))
  .sx_canvas(list(...), NA, xlim = c(0, max(times)), ylim = c(0, 1), xlab = if (is.null(lb$xlab)) "" else lb$xlab,
                 ylab = if (is.null(lb$ylab)) "" else lb$ylab, las = 1, bty = "l")
  for (i in seq_len(n)) graphics::lines(times, P[i, ], type = "s", col = col[i], lty = lty[i], lwd = lwd)
  if (!is.null(leg)) .sx_legend_below(leg, col = col, lty = lty, lwd = lwd)
  .sx_decorate(lb, leg)
  invisible(x)
}

# ----------------------------------------------------------------------------------------------
# further S3 generics, so that update(), model.matrix() and friends work as for lm() or coxph()
# ----------------------------------------------------------------------------------------------
S7::method(getCall, SurvXFit) <- function(x, ...) x@model_call
# update(fit, . ~ . - x): the new formula is formed from the formula as written, so that strata(), cluster(), frailty() and
# tt() terms are kept (formula(fit) shows the covariate terms only); otherwise as stats::update.default
.sx_update <- function(object, formula., ..., evaluate = TRUE) {
  call <- object@model_call
  if (is.null(call)) stop("the fit has no call to update", call. = FALSE)
  extras <- match.call(expand.dots = FALSE)$...
  if (!missing(formula.)) {
    full <- attr(object@terms, "sx_formula") %||% stats::formula(object@terms)
    call$formula <- stats::update.formula(full, formula.)
  }
  if (length(extras)) {
    there <- !is.na(match(names(extras), names(call)))
    for (a in names(extras)[there]) call[[a]] <- extras[[a]]
    if (any(!there)) call <- as.call(c(as.list(call), extras[!there]))
  }
  if (evaluate) eval(call, parent.frame()) else call
}
S7::method(update, SurvXFit) <- .sx_update
S7::method(update, CSCFit) <- .sx_update
S7::method(update, ParCSCFit) <- .sx_update
S7::method(getCall, CSCFit) <- function(x, ...) x@model_call
S7::method(terms, SurvXFit) <- function(x, ...) x@terms
S7::method(terms, CSCFit) <- function(x, ...) x@terms
S7::method(model.matrix, SurvXFit) <- function(object, ...) object@X
S7::method(model.matrix, CSCFit) <- function(object, ...) object@X

# the partial likelihood of cause-specific Cox models factorises over causes (Prentice et al. 1978),
# so the log partial likelihood of the whole model is the sum over causes
S7::method(logLik, CSCFit) <- function(object, ...) {
  structure(.sx_reduce("sum", vapply(object@models, function(m) m$loglik, numeric(1))),
            df = sum(vapply(object@models, function(m) length(m$coefficients), integer(1))),
            nobs = sum(vapply(object@models, function(m) as.integer(m$nevent), integer(1))), class = "logLik")
}

#' Methods for fitted models
#'
#' @description
#' Every model of SurvX is an S7 object: its parts are read with \code{@} (\code{fit@coefficients},
#' \code{fit@vcov}, \code{fit@converged}; \code{S7::props(fit)} lists them all). The usual S3 generics
#' of R work as for \code{lm()} or \code{survival::coxph()}.
#'
#' \describe{
#'   \item{\code{print(fit)}}{covariate effects as hazard ratios, subdistribution hazard ratios or odds
#'     ratios with confidence intervals and p-values; for direct models also the long-run risk
#'     (plateau) at typical covariate values and a warning when the fit did not converge.}
#'   \item{\code{summary(fit, level = 0.95)}}{everything in \code{print} and in addition the predicted
#'     cumulative incidence at the quartiles of the event times, the baseline parameters on their
#'     natural scale and a note on how to read the effects. The result is an object whose
#'     \code{@coefficients} is the table of \code{\link{estimates}} and \code{@tables} the other tables;
#'     \code{as.data.frame()} returns the coefficient table.}
#'   \item{\code{coef}, \code{vcov}, \code{confint}, \code{logLik}, \code{AIC}, \code{BIC}, \code{nobs}}{as
#'     usual; coefficients are on the scale used for estimation (log ratios, log or logit baseline
#'     parameters). For \code{csc()} fits \code{coef}, \code{vcov} and \code{confint} return one element per cause.
#'     The penalty of \code{BIC} counts the events for a partial likelihood (\code{cox()}, \code{csc()} with Cox models,
#'     \code{fg()}), as recommended for censored data by Volinsky and Raftery (2000) and done by \pkg{survival}, and the
#'     subjects for a full likelihood (parametric, direct and cure models); \code{nobs} returns the subjects. An
#'     \code{AIC} or \code{BIC} of a partial likelihood cannot be compared with that of a full likelihood. Two
#'     criteria keep their own definition: \code{BIC} of \code{fg_path()} counts the subjects, the criterion by which
#'     it chooses the penalty (Fu et al. 2017, eq. 12); \code{AIC} and \code{BIC} of
#'     \code{directcif(estimation = "weighted")} are of a weighted pseudo-likelihood and compare only weighted fits
#'     (links, baselines) of the same data.}
#'   \item{\code{anova(fit1, fit2, ...)}}{likelihood-ratio tests of nested models of the same kind fitted to
#'     the same data, smallest first: twice the gain in log-likelihood against a chi-squared
#'     distribution with the number of added parameters. Cox and cause-specific Cox models use the log
#'     partial likelihood (as \code{anova.coxph} of the survival package, with which the tests agree);
#'     parametric, cure, frailty, joint and constrained direct models the full log-likelihood. Fine-Gray
#'     and weighted direct models maximise pseudo-likelihoods, for which the test is not valid; there
#'     \code{anova} stops and points to the Wald tests of \code{summary()}. The result is a data frame of
#'     class \code{"anova"}.}
#'   \item{\code{estimates(fit)}, \code{as.data.frame(fit)}}{all of this in one data frame, including the
#'     exponentiated effects (the same table for every regression model; for frailty models
#'     \code{as.data.frame(fit, what = "frailty")} gives the frailty of every cluster).}
#'   \item{\code{predict(fit, newdata, times, cause)}}{absolute risks; see \code{\link{predict.SurvX}}.}
#'   \item{\code{plot(fit, ...)}}{for \code{directcif()}, \code{fg()}, \code{csc()} and \code{aj()} the same as
#'     \code{\link{cif_plot}(fit, ...)}: cumulative incidence curves of every cause with confidence bands and
#'     the number at risk; every element can be switched off. For \code{cox()} predicted survival curves.}
#'   \item{\code{formula}, \code{terms}, \code{model.matrix}, \code{getCall}, \code{update}}{as for \code{lm()};
#'     \code{update(fit, link = "PO")} refits with a changed argument. \code{formula(fit)} shows the covariate terms; a new
#'     formula given to \code{update} (for example \code{. ~ . - x}) is formed from the formula as written, so that its
#'     \code{strata()}, \code{cluster()}, \code{frailty()} and \code{tt()} terms are kept.}
#'   \item{\code{print}, \code{summary(x, times)}, \code{plot}, \code{as.data.frame} for \code{km()} and \code{aj()}}{
#'     median survival with its confidence limits, survival or cumulative incidence with confidence
#'     intervals and numbers at risk at chosen times, tests between groups, curves with confidence bands.}
#'   \item{\code{print}, \code{summary}, \code{plot}, \code{as.data.frame} for \code{compare_models()}}{
#'     models ranked by the Brier score at every time horizon, with the standard errors of the Brier
#'     score and AUC, the difference from the best model with its p-value, the observed/expected ratio
#'     and the ICI, and a short explanation of each measure.}
#'   \item{\code{plot(x, measure = "ipa", times = NULL, highlight = TRUE, reference = TRUE, interval = TRUE, col, title, subtitle, xlab, caption, cex = 0.85)} for a comparison}{
#'     one panel per time horizon with the models in the same order in every panel (best on top, by the
#'     mean rank over the horizons); the best model at each horizon is drawn as an orange diamond, the others as circles
#'     (\code{highlight = FALSE} switches this off) and, for the IPA, a dashed line marks no gain over the
#'     null model (\code{reference = FALSE} switches it off; for the O/E the line marks 1). \code{measure} is
#'     one of \code{"ipa"}, \code{"brier"}, \code{"auc"}, \code{"calib_error"}, \code{"ici"}, \code{"oe"};
#'     the Brier score, AUC and O/E are drawn with their 95\% intervals (\code{interval = FALSE} omits them). The note under
#'     the figure explains what is drawn.}
#'   \item{Objects with their own methods}{\code{\link{turnbull}} (\code{TurnbullFit}),
#'     \code{\link{frailty}} models (\code{FrailtyFit}), \code{\link{time_effects}}
#'     (\code{TimeEffects}), \code{\link{adjusted_risk}} (\code{AdjustedRisk}) and
#'     \code{\link{model_scan}} (\code{ModelScan}) have \code{print}, \code{summary}, \code{plot},
#'     \code{as.data.frame} and, where it applies, \code{predict} and \code{report}; their help
#'     pages describe the arguments.}
#'   \item{Texts of a figure}{every figure has the arguments \code{title}, \code{subtitle}, \code{xlab}, \code{ylab} and
#'     \code{caption} (the note under the figure): the package text when the argument is not given, a string to replace it,
#'     \code{NULL} to remove it; \code{main} is the earlier name of \code{title}. The legend is placed outside the data region
#'     and never covers a curve.}
#'   \item{\code{cex}}{every plot (\code{plot()} of \code{km()}, of a comparison, and \code{cif_plot()}) has a
#'     \code{cex} argument for the size of all text, default 0.85; titles, captions and axis titles are
#'     wrapped to the width of the device so that they never run off the page.}
#' }
#' @references
#' Akaike H (1974) A new look at the statistical model identification. IEEE Transactions on Automatic
#'   Control 19:716-723 (\code{AIC}).
#'
#' Schwarz G (1978) Estimating the dimension of a model. Annals of Statistics 6:461-464 (\code{BIC}).
#'
#' Fu Z, Parikh CR, Zhou B (2017) Penalized variable selection in competing risks regression. Lifetime Data Analysis
#' 23:353-376.
#'
#' Volinsky CT, Raftery AE (2000) Bayesian information criterion for censored survival models. Biometrics 56:256-262.
#'
#' Wilks SS (1938) The large-sample distribution of the likelihood ratio for testing composite
#'   hypotheses. Annals of Mathematical Statistics 9:60-62 (likelihood ratio tests).
#'
#' Casella G, Berger RL (2002) Statistical Inference, 2nd ed. Duxbury, Section 5.5 (delta method).
#'
#' Efron B, Tibshirani RJ (1993) An Introduction to the Bootstrap. Chapman and Hall (bootstrap bands
#'   of \code{plot()} for Fine-Gray and cause-specific Cox models).
#'
#' Levenberg K (1944) Quarterly of Applied Mathematics 2:164-168; Marquardt DW (1963) Journal of the
#'   Society for Industrial and Applied Mathematics 11:431-441 (optimiser of the parametric models).
#' @seealso \code{\link{sx_references}} for the references of the method behind any fitted object.
#' @name SurvX-methods
#' @examples
#' set.seed(5)
#' n <- 300
#' x <- rbinom(n, 1, 0.5)
#' t1 <- rexp(n, 0.4 * exp(0.6 * x)); t2 <- rexp(n, 0.3); cens <- runif(n, 0, 4)
#' d <- data.frame(time = pmin(t1, t2, cens), x = x)
#' d$status <- ifelse(d$time == cens, 0, ifelse(t1 < t2, 1, 2))
#' fit <- directcif(Event(time, status) ~ x, d)
#' fit
#' summary(fit)
#' confint(fit)
#' estimates(fit)
#' fit_po <- update(fit, link = "PO")
#' AIC(fit, fit_po)
#' plot(fit, newdata = data.frame(x = 0:1), labels = c("x = 0", "x = 1"))
NULL

# distribution of the case weights 1 / H(Y | z) of a covariate-dependent entry law, with a warning when they are extreme
# (Vakulenko-Lagun et al. 2022, guidelines 3-4: look at the weights; large ones make the estimate unstable)
.fg_weight_line <- function(w) {
  q <- .sx_quantile(w, c(0, 0.5, 0.9, 1))
  paste0("  Entry weights 1/H: min ", format(q[1L], digits = 3), ", median ", format(q[2L], digits = 3), ", 90% ", format(q[3L], digits = 3),
         ", max ", format(q[4L], digits = 3),
         if (.sx_cmp("gt", q[4L], 10)) "\n  Warning: some entry weights exceed 10; the estimate and its standard error are then unstable (heavy tail); variance = \"bootstrap\" is available")
}
