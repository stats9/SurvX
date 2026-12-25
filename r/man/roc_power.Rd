\name{roc_power}
\alias{roc_power}
\title{Sample size and power of tests of the area under an ROC curve}
\usage{
roc_power(
  auc = NULL,
  null = 0.5,
  cases = NULL,
  power = NULL,
  design = c("one", "independent", "paired"),
  method = c("obuchowski", "hanley"),
  index = c("auc", "pauc", "sensitivity"),
  ratio = 1,
  alpha = 0.05,
  sides = 2,
  b = 1,
  b_null = 1,
  fpr = NULL,
  correlation = NULL
)
}
\arguments{
\item{auc}{the accuracy under the alternative (one curve) or of the second test (two curves): area, partial area or
sensitivity according to \code{index}.}

\item{null}{value under the null hypothesis (one curve), or accuracy of the first test (two curves).}

\item{cases}{number of cases; give it to compute the power or the detectable accuracy.}

\item{power}{target power. Exactly one of \code{auc}, \code{cases} and \code{power} is left \code{NULL} and solved
for.}

\item{design}{\code{"one"} curve, two \code{"independent"} samples or two \code{"paired"} tests of the same subjects.}

\item{method}{\code{"obuchowski"} (binormal; default) or \code{"hanley"} (exponential; area only, not paired).}

\item{index}{\code{"auc"}, \code{"pauc"} (partial area between the false positive rates \code{fpr}) or
\code{"sensitivity"} (at the false positive rate \code{fpr}; \code{auc} and \code{null} are then sensitivities
between 0 and 1, and the test compares their normal quantiles).}

\item{ratio}{controls per case.}

\item{alpha}{significance level.}

\item{sides}{1 or 2.}

\item{b, b_null}{ratio of the standard deviations (controls over cases) of the binormal model under the alternative and
under the null hypothesis.}

\item{fpr}{false positive rates: two limits for \code{"pauc"}, one value for \code{"sensitivity"}.}

\item{correlation}{correlations of the two paired tests in controls and cases (two numbers), for \code{"paired"}.}
}
\value{
An object of class \code{SurvXPower}; \code{result} has power, cases, controls, total and the unrounded number
  of cases.
}
\description{
Number of subjects, power or detectable accuracy of a test of one ROC curve against a fixed value, or of the
difference of two curves from independent or paired samples (Hanley and McNeil 1982; Obuchowski and McClish 1997).
}
\details{
\strong{Use it when} a study of the accuracy of a marker is planned. \strong{Use something else when} the outcome is a
time to an event (\code{\link{sample_size_surv}}).

With the method of Obuchowski and McClish the number of cases is
  \eqn{[z_\alpha \sqrt{V_0} + z_\beta \sqrt{V_1}]^2 / \delta^2}{(z_a sqrt(V0) + z_b sqrt(V1))^2 / delta^2}
  (their equation 2) with the variances of their equations 4 and 5 and Table I. \code{pROC::power.roc.test} uses rounded
  constants of the same formula, so the numbers differ slightly. The variance leaves
  out the covariance of the two estimated parameters of the curve, as the authors propose (their sections 3.1 and 4). For areas
  and for sensitivities at a false positive rate below 0.5 the numbers are therefore cautious: with 200 cases and 200 controls
  the sensitivities 0.6 and 0.75 at the rate 0.1 have the power 0.76 by the formula and 0.93 in 200000 simulated trials (normal
  values, curve from means and standard deviations, test of exact size), the areas 0.7 and 0.8 have 0.97 and 0.99. Above 0.5 the
  formula is slightly optimistic (sensitivities 0.8 and 0.9 at the rate 0.7: 0.98 and 0.97). With the method of Hanley and
  McNeil the variance is that of the exponential model and the smallest number of cases that reaches the power is returned.

\strong{Interpreting the result:} the numbers hold for the assumed accuracy, ratio of standard deviations and, for
paired tests, correlations; examine their effect with several values.
}
\section{Editing the figure and drawing it yourself}{

The texts of the figure are arguments (\code{title}, \code{subtitle}, \code{xlab}, \code{ylab}, \code{caption}; a string
replaces the text of the package, \code{NULL} removes it). The ggplot2 figure (\code{ggplot2::autoplot()}, or
\code{engine = "ggplot2"} where offered) is an ordinary \code{ggplot} object that is changed with \code{+}, and the
numbers drawn are in \code{p$data} and \code{p$layers[[i]]$data}. Every base figure accepts
\code{xlim} and \code{ylim}. See \code{\link{SurvX-figures}}, also for what cannot be changed in a base figure.
}

\examples{
roc_power(auc = 0.8, null = 0.7, power = 0.9)
r <- roc_power(auc = 0.85, null = 0.75, power = 0.8, design = "paired", correlation = c(0.5, 0.5))
r
plot(r)
}
\references{
Hanley JA, McNeil BJ (1982). \emph{Radiology} 143:29-36.

Obuchowski NA, McClish DK (1997). \emph{Statistics in Medicine} 16:1529-1542.

All references: \code{sx_references("roc_power")}.
}
\seealso{
\code{\link{roc_curve}}, \code{\link{sample_size_surv}}.
}
