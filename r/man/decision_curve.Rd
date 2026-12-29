\name{decision_curve}
\alias{decision_curve}
\alias{print.DecisionCurve}
\alias{as.data.frame.DecisionCurve}
\alias{summary.DecisionCurve}
\alias{plot.DecisionCurve}
\title{Decision curve analysis}
\usage{
decision_curve(
  risks,
  time = NULL,
  status = NULL,
  data = NULL,
  t,
  cause = 1L,
  thresholds = seq(0, 0.5, by = 0.01),
  weights = NULL
)

\method{print}{DecisionCurve}(x, ...)

\method{as.data.frame}{DecisionCurve}(x, ...)

\method{summary}{DecisionCurve}(object, ...)

\method{plot}{DecisionCurve}(
  x,
  ylim = NULL,
  col = NULL,
  lty = NULL,
  lwd = 2,
  legend = TRUE,
  reference = TRUE,
  title = .sx_auto,
  subtitle = .sx_auto,
  xlab = .sx_auto,
  ylab = .sx_auto,
  caption = .sx_auto,
  main = NULL,
  ...
)
}
\arguments{
\item{risks}{a named list of predicted risks of the cause by \code{t} (numeric vectors, one per
subject), or of fitted models of the package (their predictions for \code{data} at \code{t}).
A single numeric vector or model is allowed. The names must differ; without names the sources are called "model 1", "model 2", ...}

\item{time, status}{follow-up time and status (0 = censored, 1..K = cause: whole numbers, one for each time); with fitted models and
\code{data} they may be omitted (taken from the formula of the first model).}

\item{data}{data for the predictions of fitted models. When \code{time} and \code{status} are omitted, the rows with a missing value in a
variable of any of the models are left out for every source, so that all are compared on the same subjects.}

\item{t}{the time horizon.}

\item{cause}{cause of interest.}

\item{thresholds}{risk thresholds \eqn{p} in \eqn{[0, 1)}; they are put in increasing order and repeated values are used once.}

\item{weights}{case weights, one per subject (a vector or a column of \code{data}): the Kaplan-Meier and Aalen-Johansen estimates and the share above each threshold are weighted.}

\item{x, object}{the result of \code{decision_curve()}.}

\item{...}{further graphical parameters (\code{plot}); not used otherwise.}

\item{ylim, col, lty, lwd}{graphical parameters (every model has a colour and a line type of its own when \code{col} and \code{lty} are not given); \code{ylim} defaults to a range from a
little below 0 to the largest net benefit.}

\item{legend}{draw the legend (below the panel).}

\item{reference}{draw the \dQuote{treat all} and \dQuote{treat none} strategies.}

\item{title, subtitle, xlab, ylab, caption}{the texts of the figure: the package text when not given, a string to replace it,
\code{NULL} to remove it. The default caption explains how to read the curves. \code{main} is the earlier name of \code{title}.}

\item{main}{earlier name of \code{title}.}
}
\value{
an object of class \code{DecisionCurve}: a list with \code{table} (columns
  \code{model}, \code{threshold}, \code{net_benefit}, including the rows of "treat all" and
  "treat none"), \code{t}, \code{cause} and \code{n}. Methods \code{print}, \code{plot} and
  \code{as.data.frame}.
}
\description{
Net benefit of deciding by predicted risks at a time horizon, against treating everybody or
nobody, over a range of risk thresholds (Vickers and Elkin 2006), with right censoring and
competing risks (Vickers et al. 2008).

\strong{Use it when} the question is whether deciding by a model (treat, screen, refer) would do more good than harm at
one time horizon, at the thresholds that matter for the decision. Right censoring and competing risks are allowed; delayed
entry is not.

\strong{Use something else when} the question is how accurate, discriminating or calibrated the risks are
(\code{\link{brier_score}}, \code{\link{assess}}), or which of several models predicts best out of sample
(\code{\link{compare_models}}). Net benefit does not measure the effect of the treatment itself.
}
\details{
Treating the subjects whose predicted risk is at least \eqn{p} has net benefit
\eqn{NB(p) = \pi_p F_p(t) - \pi_p \{1 - F_p(t)\} p/(1-p)}, with \eqn{\pi_p} the share of subjects
above the threshold and \eqn{F_p(t)} the Kaplan-Meier (Aalen-Johansen) risk of the cause by
\eqn{t} among them: true positives minus false positives per subject, the false ones weighted by
the odds of the threshold. Treating everybody has \eqn{F(t) - \{1 - F(t)\} p/(1-p)}, treating
nobody 0. When the follow-up of the few subjects above a high threshold ends before \eqn{t}, their estimate at the last time is used:
read the curve only where enough subjects are above the threshold.
}
\section{Interpreting the result}{

A model is useful at threshold \eqn{p} when its net benefit is above both "treat all" and
"treat none". A net benefit of 0.05 means the same as finding 5 more true cases per 100 subjects
with no false positives. Look only at the thresholds a decision maker would use.
}

\section{Messages and common problems}{

\describe{
  \item{\code{give time and status, or fitted models with data}}{numeric risks carry no outcome; pass \code{time} and
    \code{status}.}
  \item{\code{the risks of ... must be probabilities in [0, 1], one per subject}}{a linear predictor or a percentage was
    passed, or the length differs from the number of subjects.}
  \item{\code{the names of risks must differ}}{two sources with one name could not be told apart in the table and the figure.}
  \item{\code{thresholds must be in [0, 1)}}{thresholds are probabilities; at 1 the weight \eqn{p/(1-p)} is infinite.}
  \item{\code{t must be one positive finite time}}{one horizon per call.}
  \item{\code{... is an object of class '...', which predicts no risk for each subject}}{a curve or table (for example the
    result of \code{\link{km}}) was passed instead of a regression model.}
  \item{Warning \code{t = ... is beyond the last observed time}}{no subject is followed that long; the curve has no meaning.}
}
}

\section{Works with}{

\code{risks} takes numeric vectors or fitted models of the package (\code{\link{cox}}, \code{\link{fg}},
\code{\link{csc}}, \code{\link{parsurv}}, \code{\link{directcif}} and others that predict a risk). The result has
\code{print()}, \code{summary()}, \code{plot()}, \code{ggplot2::autoplot()}, \code{as.data.frame()}, \code{nobs()} and \code{\link{sx_references}}. It is not
a model: \code{predict()} and \code{coef()} are not defined. The same curve is computed by \code{\link{assess}} with
\code{measures = "decision"}.
}

\section{Validation}{

Equals the definition computed with \code{survival::survfit} and \code{dcurves::dca} with a
\code{Surv} outcome and the same thresholds (validation suite, \code{validation/r_reference/R/07_assess.R}).
}

\section{Editing the figure and drawing it yourself}{

The texts of the figure are arguments (\code{title}, \code{subtitle}, \code{xlab}, \code{ylab}, \code{caption}; a string
replaces the text of the package, \code{NULL} removes it). The ggplot2 figure (\code{ggplot2::autoplot()}, or
\code{engine = "ggplot2"} where offered) is an ordinary \code{ggplot} object that is changed with \code{+}, and the
numbers drawn are in \code{p$data} and \code{p$layers[[i]]$data}. Every base figure accepts
\code{xlim} and \code{ylim}. See \code{\link{SurvX-figures}}, also for what cannot be changed in a base figure.
}

\examples{
set.seed(3)
n <- 400
d <- data.frame(x = rnorm(n))
t1 <- rexp(n, 0.3 * exp(0.8 * d$x)); t2 <- rexp(n, 0.2); cens <- runif(n, 0, 5)
d$time <- pmin(t1, t2, cens)
d$status <- ifelse(d$time == cens, 0, ifelse(t1 < t2, 1, 2))
fit <- fg(Event(time, status) ~ x, d)
dc <- decision_curve(list("Fine-Gray" = fit), data = d, t = 2, thresholds = seq(0, 0.6, 0.02))
dc
plot(dc)
}
\references{
Vickers AJ, Elkin EB (2006) Decision curve analysis: a novel method for evaluating prediction
  models. Medical Decision Making 26:565-574.

Vickers AJ, Cronin AM, Elkin EB, Gonen M (2008) Extensions to decision curve analysis, a novel
  method for evaluating diagnostic tests, prediction models and molecular markers. BMC Medical
  Informatics and Decision Making 8:53.

All references: \code{sx_references("decision_curve")}.
}
\seealso{
\code{\link{brier_score}}, \code{\link{compare_models}}, \code{vignette("prediction", "SurvX")}.
}
