\name{cindex}
\alias{cindex}
\alias{print.SurvXConcordance}
\alias{summary.SurvXConcordance}
\alias{as.data.frame.SurvXConcordance}
\title{Concordance index}
\usage{
cindex(
  object,
  time = NULL,
  status = NULL,
  newdata = NULL,
  cause = 1L,
  method = c("harrell", "uno"),
  tau = Inf,
  times = NULL,
  level = 0.95,
  weights = NULL,
  cluster = NULL,
  tied_censoring = c("control", "exclude")
)

\method{print}{SurvXConcordance}(x, digits = 4L, ...)

\method{summary}{SurvXConcordance}(object, ...)

\method{as.data.frame}{SurvXConcordance}(x, ...)
}
\arguments{
\item{object}{a fitted model of the package, or a numeric risk score (higher = earlier event),
one per subject of \code{time} and \code{status}.}

\item{time, status}{follow-up time and status (0 = censored, 1..K = cause) when \code{object} is a
score: finite times from 0 and whole numbers, without missing values. Not given with a fitted model, which is evaluated on the
outcome of its own data or of \code{newdata}.}

\item{newdata}{for a fitted model (a numeric score takes none): data on which to compute C (default: the data of the fit;
must contain the outcome variables).}

\item{cause}{cause of interest.}

\item{method}{\code{"harrell"} (all comparable pairs have weight 1) or \code{"uno"} (inverse
probability of censoring weights, \eqn{\hat G} the Kaplan-Meier estimate of the censoring
distribution: \eqn{1/\hat G(T_i-)^2} for a pair whose control is still event-free at the case's
time \eqn{T_i}, and \eqn{1/\{\hat G(T_i-)\hat G(T_j-)\}} for a control that failed from a
competing cause at \eqn{T_j \le T_i}).}

\item{tau}{(positive; \code{Inf}: all) only events at times \eqn{\le} \code{tau} define comparable pairs (Uno et al. 2011
recommend a \code{tau} where follow-up is still adequate).}

\item{times}{(a numeric score takes none) for a model without a linear predictor for the cause (Fine-Gray, cause-specific,
direct, parametric and cure models), the risk score is the predicted risk at this one time;
default: the median follow-up time, or the time of the fit for \code{\link{cifreg_binom}} and \code{\link{pseudo_glm}} at one
time. A Cox model uses its linear predictor.}

\item{level}{confidence level.}

\item{weights}{case weights, one per subject (a vector, or a column of \code{newdata}): the pair weight is multiplied by the weights of both subjects, as in the data set in which each subject is repeated \code{weights[i]} times; the censoring distribution is estimated with the weights.}

\item{cluster}{clusters of dependent subjects (a vector, or a column of \code{newdata}): the standard error then sums the jackknife influences within clusters.
Rows of \code{newdata} with a missing value in a variable of the model are left out, with their weights and clusters.}

\item{tied_censoring}{subject censored at the time \eqn{T_i} of a case: \code{"control"} (default) compares it with the
case (it was event-free at \eqn{T_i}; with \code{method = "uno"} the pair weight is \eqn{1/\hat G(T_i-)^2}), as
\code{survival::concordance}; \code{"exclude"} leaves the pair out, as the estimators of Wolbers et al. (2014),
eqs. (3.2) and (3.4), with \eqn{A_{ij} = I(T_i < T_j)} (with \code{method = "uno"} the weight is
\eqn{1/\{\hat G(T_i-)\hat G(T_i)\}}). The two agree when no censoring time equals an event time of the cause.}

\item{x}{the result of \code{cindex()}.}

\item{digits}{number of decimals printed.}

\item{...}{not used.}
}
\value{
an object of class \code{SurvXConcordance}: a list with \code{concordance}, \code{se},
  \code{lower}, \code{upper}, \code{counts} (weighted numbers of concordant, discordant and tied
  pairs and the number of comparable pairs), \code{dfbeta}, \code{method}, \code{tau}, \code{cause},
  \code{level}, \code{tied_censoring}, \code{competing} (whether there are competing events) and
  \code{n}.
}
\description{
Harrell's concordance index C of a risk score and Uno's version with inverse probability of
censoring weights; with competing risks, the C index of one cause of Wolbers et al. (2009) and its
weighted version (Wolbers et al. 2014). One function adapts to both kinds of data: without
competing events the competing-risks versions are exactly Harrell's and Uno's. Standard errors
from the infinitesimal jackknife.

\strong{Use it} to describe how well a score ranks subjects by the time to the event over the
whole follow-up. \strong{Do not use it} to compare models that predict the risk by a fixed time
\eqn{t}: the C index is not a proper measure for \eqn{t}-year risks (Blanche, Kattan and Gerds
2019), so a wrong model can have a higher C. For that use the AUC at \eqn{t} and the Brier score
(\code{\link{auc_t}}, \code{\link{brier_score}}, \code{\link{compare_models}}), which is why the
comparison tables of the package do not report C.

\strong{Use it when} one number is wanted for how well a risk score that does not change with time orders the subjects
by the time of their event, over the whole follow-up, with right censoring and possibly competing risks.

\strong{Use something else when} the predicted risks of an event by a given time are evaluated (\code{\link{auc_t}},
\code{\link{brier_score}}, \code{\link{assess}}): the C index of such risks is not proper (Blanche et al. 2019). To compare
models out of sample use \code{\link{compare_models}}.
}
\details{
A pair \eqn{(i, j)} is comparable when \eqn{i} has the event of interest at \eqn{T_i \le \tau}
and \eqn{j} is known to be event-free at \eqn{T_i}: \eqn{T_j > T_i}, or \eqn{T_j = T_i} with
\eqn{j} censored, or (competing risks) \eqn{j} failed from another cause at any time. Events of
interest at the same time are not compared. The pair is concordant when \eqn{i} has the higher
score; tied scores count 1/2. \eqn{C} is the weighted share of concordant pairs.

The standard error is \eqn{(\sum_u d_u^2)^{1/2}} with \eqn{d_u = (N_u - C D_u)/D}, where
\eqn{N_u} and \eqn{D_u} are the weighted concordance and the weight of the comparable pairs that
contain subject \eqn{u} and \eqn{D} the total weight: the infinitesimal jackknife of
\code{survival::concordance}. With Uno's weights the estimation of \eqn{\hat G} is ignored, as
there. The computation sorts the subjects once and uses binary indexed trees, so it takes
\eqn{O(n \log n)} time.

The summaries of Cox, cause-specific Cox and parametric survival models show Harrell's C of the
fitted model on its own data (for cause-specific models, of each cause with the other causes as
censored).
}
\section{Interpreting the result}{

0.5 is no better than chance, 1 is perfect ranking; 0.6 to 0.75 is common for clinical scores.
Harrell's C depends on the censoring distribution when the score is not perfectly
proportional; Uno's version removes that dependence up to \code{tau}.
}

\section{Messages and common problems}{

\describe{
  \item{\code{give time and status with a numeric score}}{a numeric score carries no outcome.}
  \item{\code{cindex() needs a regression model ...}}{a curve or table was passed instead of a model.}
  \item{\code{give newdata (the data of the fit could not be found)}}{the data used for the fit no longer exists under its
    name; pass it as \code{newdata}.}
  \item{\code{the score is missing or infinite for ... subjects}}{no subject is left out silently: remove them first.
    For a model, a covariate far outside the data or a separated effect can give an infinite score.}
  \item{\code{time and status belong to a numeric score}}{with a fitted model give \code{newdata} instead.}
  \item{\code{times must be one time}}{the score of a model without a linear predictor is its risk at one time.}
  \item{\code{concordance} is \code{NA} with 0 pairs}{no pair is comparable: no event of the cause, or \code{tau} lies
    before the first event.}
}
A value below 0.5 usually means that the score is oriented the wrong way: a higher score must mean an earlier event.
}

\section{Works with}{

Fitted models of the package (\code{\link{cox}}, \code{\link{fg}}, \code{\link{csc}}, \code{\link{directcif}},
\code{\link{parsurv}}, \code{\link{cure}}) or any numeric score. The result has \code{print()}, \code{summary()},
\code{as.data.frame()} (one row), \code{nobs()} and \code{\link{sx_references}}; it is not a model and has no \code{plot()} or \code{predict()}. \code{\link{assess}} with
\code{measures = "cindex"} reports the same index next to the other measures; for risks at a time use \code{\link{auc_t}}.
}

\section{Validation}{

Harrell's C and its standard error equal \code{survival::concordance(..., reverse = TRUE)} and,
with \code{method = "uno"}, \code{timewt = "n/G2"} with \code{ymax = tau} (validation suite,
\code{validation/r_reference/R/07_assess.R}); with competing risks Uno's version equals \code{pec::cindex} when no censoring time equals an event time; with such ties
\code{tied_censoring = "exclude"} gives eq. (3.4) of Wolbers et al. (2014), and \code{pec::cindex} uses a third convention (a control censored at
\eqn{T_i} is compared, with the weight of eq. 3.4); each of the three is reproduced by a direct computation over all pairs
(\code{validation/oracle_tests/test-cindex-competing.R}). The C++ code
is tested against a direct computation over all pairs.
Data of a model with delayed entry are refused, because the index follows every subject from time 0; evaluate from a later
time with \code{\link{assess}(landmark = , measures = "cindex")}.
A landmark supermodel is refused: it predicts from a landmark time (\code{\link{assess}(landmark = )}).
}

\examples{
set.seed(3)
n <- 300
d <- data.frame(x = rnorm(n))
t1 <- rexp(n, 0.3 * exp(0.8 * d$x)); t2 <- rexp(n, 0.2); cens <- runif(n, 0, 5)
d$time <- pmin(t1, t2, cens)
d$status <- ifelse(d$time == cens, 0, ifelse(t1 < t2, 1, 2))
cindex(d$x, d$time, d$status)                  # Wolbers' C for cause 1
cindex(d$x, d$time, d$status, method = "uno", tau = 3)
cindex(fg(Event(time, status) ~ x, d), times = 2)
}
\references{
Harrell FE, Califf RM, Pryor DB, Lee KL, Rosati RA (1982) Evaluating the yield of medical tests.
  JAMA 247:2543-2546.

Uno H, Cai T, Pencina MJ, D'Agostino RB, Wei LJ (2011) On the C-statistics for evaluating overall
  adequacy of risk prediction procedures with censored survival data. Statistics in Medicine
  30:1105-1117.

Wolbers M, Koller MT, Witteman JCM, Steyerberg EW (2009) Prognostic models with competing risks:
  methods and application to coronary risk prediction. Epidemiology 20:555-561.

Wolbers M, Blanche P, Koller MT, Witteman JCM, Gerds TA (2014) Concordance for prognostic models
  with competing risks. Biostatistics 15:526-539.

Blanche P, Kattan MW, Gerds TA (2019) The c-index is not proper for the evaluation of t-year
  predicted risks. Biostatistics 20:347-357.

Therneau T, Atkinson E (2024) Concordance. Vignette of the survival package.

All references: \code{sx_references("cindex")}.
}
\seealso{
\code{\link{auc_t}}, \code{\link{compare_models}}, \code{vignette("prediction", "SurvX")}.
}
