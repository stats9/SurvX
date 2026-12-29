\name{gs_derived}
\alias{gs_derived}
\title{Derived group-sequential tests from repeated confidence intervals}
\usage{
gs_derived(
  design,
  z,
  events = NULL,
  type = c("one_sided", "two_sided", "equivalence"),
  hr = NULL,
  alpha = NULL,
  beta = NULL,
  margin = NULL,
  procedure = 2L
)
}
\arguments{
\item{design}{a design from \code{\link{gs_design}} with \code{sides = 2} and no futility rule; it fixes the parent test (boundary family or
spending function) of every sequence of intervals.}

\item{z}{statistics observed at analyses 1, ..., t (positive when the experimental group does better).}

\item{events}{observed events or \code{NULL}; see \code{\link{gs_rci}}.}

\item{type}{\code{"one_sided"}, \code{"two_sided"} or \code{"equivalence"}.}

\item{hr}{hazard ratio of the alternative, in (0, 1) (\code{"one_sided"} and \code{"two_sided"}).}

\item{alpha}{Type I error: one-sided for \code{"one_sided"} and \code{"equivalence"}, not for \code{"two_sided"} (the level is that of the design).}

\item{beta}{Type II error (\code{"one_sided"}, and \code{"two_sided"} with \code{procedure = 2}) or error of the second procedure (\code{"equivalence"}).}

\item{margin}{equivalence margin on the hazard ratio, greater than 1 (\code{"equivalence"}).}

\item{procedure}{1 or 2, for \code{"two_sided"} (default 2) and \code{"equivalence"}; no effect for \code{"one_sided"}.}
}
\value{
A data frame with one row per analysis: the intervals used (\code{hr_lower_1}, \code{hr_upper_1}, \code{hr_lower_2}, \code{hr_upper_2},
  of the two levels; for the first sequence the interval that decides rejection) and \code{decision} (\code{continue} or the decision made). Attributes
  \code{type}, \code{decision} (final decision or \code{"continue"}), \code{stopped_at}, \code{levels} (levels of the two sequences),
  \code{hr_reference} (hazard ratios drawn as reference lines by \code{\link{monitor_plot}}) and \code{information_needed}: the
  information and the events at the last analysis for which the half-widths of the two final intervals add up to the distance to the
  alternative (or to the margin), the information form of eq. 10.16 (one-sided, two-sided and equivalence of the second procedure;
  \code{NULL} for the first procedures, whose power is found by trying maximum information levels).
}
\description{
Decision rules built from the repeated confidence intervals of \code{\link{gs_rci}}: a one-sided test of the null hypothesis
of no effect against a hazard ratio \code{hr}, a two-sided test with early acceptance of the null hypothesis, and a two-sided test of
equivalence. The rules can be applied to the data of a running trial, and the intervals stay valid whatever decision is taken.

\strong{Use it when} a monitoring committee wants a formal stop or continue rule from the same intervals it is shown
(\code{\link{gs_rci}}), including a rule to stop for lack of effect, or an equivalence decision.

\strong{Use something else when} the boundaries of the planned test are enough, or an exact stage-wise p-value is wanted
(\code{\link{gs_monitor}}).
}
\details{
Write \eqn{\theta = -\log(\mbox{hazard ratio})}{theta = -log(hazard ratio)}, so that the null value is 0 and an effect is positive.
The intervals are those of \code{\link{gs_rci}} at the stated levels, with the parent test of the design (Jennison and Turnbull 2025, ch. 10).
\describe{
 \item{\code{type = "one_sided"}}{(sec. 10.3.2-10.3.3). Lower and upper confidence sequences of one-sided error \code{alpha} and
  \code{beta}, that is repeated intervals of level \eqn{1-2\alpha}{1 - 2 alpha} and \eqn{1-2\beta}{1 - 2 beta} (eq. 10.12-10.15). The
  test stops at the first analysis at which the null hazard ratio 1 is outside the lower sequence (reject, eq. 10.10) or the hazard ratio
  \code{hr} is outside the upper sequence (accept). The Type I error at hazard ratio 1 is at most \code{alpha}, the Type II error at
  \code{hr} at most \code{beta}.}
 \item{\code{type = "two_sided"}}{(sec. 10.3.1). \code{procedure = 1}: one sequence of level \eqn{1-\alpha}{1 - alpha} (the level of the
  design); reject when its interval lies wholly above \eqn{\delta}{delta} or wholly below \eqn{-\delta}{-delta} on the scale of
  \eqn{\theta}{theta} (hazard ratio below \code{hr} or above \code{1/hr}), accept when it lies inside \code{(hr, 1/hr)}; the last analysis rejects or accepts.
  \code{procedure = 2}: reject when the interval of level \eqn{1-\alpha}{1 - alpha} excludes the hazard ratio 1; accept when the interval of
  level \eqn{1-2\beta}{1 - 2 beta} lies inside \code{(hr, 1/hr)}. In both the Type I error is at most \code{alpha}; the power at \code{hr} and
  \code{1/hr} is met by the choice of the maximum information (procedure 2: at least \code{1 - beta} when the final half-widths add up to \eqn{\delta}{delta}).}
 \item{\code{type = "equivalence"}}{(sec. 10.3.4). With margin \code{m = margin > 1}, equivalence is declared when the repeated interval of
  level \eqn{1-2\alpha}{1 - 2 alpha} lies inside \code{(1/m, m)} and rejected when it lies outside on one side (\code{procedure = 1});
  or rejected when the interval of level \eqn{1-\beta}{1 - beta} excludes 1 (\code{procedure = 2}). The probability of declaring
  equivalence at the margin is at most \code{alpha}.}
}
At the last planned analysis a decision is always made. If both a rejection and an acceptance are allowed, the null hypothesis is
rejected (maximum power at unchanged Type I error), and equivalence is declared (the error at the margin stays protected); a wide final interval that
allows neither leads to acceptance of the null hypothesis, or to rejection of equivalence. With \code{type = "two_sided"}, \code{procedure = 1} rejects only when
the interval lies beyond \code{hr} (not merely beyond 1), so it needs more information than procedure 2 for the same power.
}
\section{Interpreting the result}{

The first row whose \code{decision} is not \code{continue} is where the rule stops; later rows are shown for information only, because
the intervals remain valid after the rule would have stopped. The rules are slightly conservative: the attained error rates are below the nominal
ones because sample paths that cross one boundary are also counted in the other error (sec. 10.3.2).
}

\section{Assumptions and how to check them}{

As \code{\link{gs_rci}}. The maximum information must be planned so that the final intervals are narrow enough to decide (sec. 10.3.2-10.3.3);
the rule is correct otherwise but the final decision then defaults to the conservative one.
}

\section{Messages and common problems}{

\code{'procedure' must be 1 or 2}, \code{'hr' must be in (0, 1)}, \code{'margin' must be greater than 1}, \code{'alpha'}/\code{'beta'} in (0, 0.5),
\code{has no meaning with type = ...} (an argument that belongs to another \code{type} or \code{procedure} was given), and the messages of \code{\link{gs_rci}}.
}

\section{Works with}{

\code{\link{gs_design}}, \code{\link{gs_rci}}, \code{\link{gs_monitor}}, \code{\link{monitor_plot}}.
}

\section{Validation}{

The intervals are those of \code{gs_rci()} (validated there); the decision rules are checked by simulation of the canonical process: Type I error
at hazard ratio 1, Type II error at \code{hr} and the error at the margin are below the nominal values, and a one-sided derived test with a Pocock parent reproduces the information ratio 1.52 of Table 10.3.
No other package implements these rules (no oracle).
}

\examples{
d <- gs_design(hr = 0.7, power = 0.9, alpha = 0.05, sides = 2, k = 3)
gs_derived(d, z = c(1.0, 1.8), type = "one_sided", hr = 0.7, alpha = 0.025, beta = 0.1)
gs_derived(d, z = c(1.0, 3.5), type = "two_sided", hr = 0.7, procedure = 1)
gs_derived(d, z = c(0.2, 0.3, 0.1), type = "equivalence", margin = 1.3, alpha = 0.05, beta = 0.1,
  procedure = 2)
}
\references{
\itemize{
  \item Jennison and Turnbull (2025), sec. 10.3. \code{sx_references("gs_derived")}.
  \item Jennison and Turnbull (1989). Interim analyses: the repeated confidence interval approach. Journal of the Royal Statistical Society B 51:305-361.
}
}
\seealso{
\code{\link{gs_rci}}, \code{\link{gs_monitor}}, \code{\link{gs_design}}
}
