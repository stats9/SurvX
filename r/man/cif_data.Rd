\name{cif_data}
\alias{cif_data}
\alias{cif_plot}
\title{Cumulative incidence curves of fitted models}
\usage{
cif_data(
  x,
  newdata = NULL,
  cause = NULL,
  type = c("profile", "marginal", "unadjusted"),
  times = NULL,
  conf.int = TRUE,
  level = NULL,
  B = 200L,
  seed = NULL,
  rng = c("R", "core"),
  interval = c("cloglog", "percentile")
)

cif_plot(
  x,
  newdata = NULL,
  cause = NULL,
  type = c("profile", "marginal", "unadjusted"),
  layout = c("panels", "overlay", "stacked"),
  times = NULL,
  conf.int = TRUE,
  level = NULL,
  B = 200L,
  seed = NULL,
  rng = c("R", "core"),
  interval = c("cloglog", "percentile"),
  risk.table = TRUE,
  legend = TRUE,
  caption = NULL,
  band = TRUE,
  reference = FALSE,
  mark.times = NULL,
  percent = FALSE,
  grid = FALSE,
  labels = NULL,
  cause.names = NULL,
  col = NULL,
  lty = NULL,
  lwd = 2,
  title = NULL,
  subtitle = .sx_auto,
  xlab = .sx_auto,
  ylab = .sx_auto,
  main = NULL,
  xlim = NULL,
  ylim = NULL,
  cex = 0.85,
  engine = c("base", "ggplot2"),
  ...
)
}
\arguments{
\item{x}{a model fitted by \code{\link{directcif}}, \code{\link{fg}} or \code{\link{csc}} (Cox or parametric baseline), an
\code{\link{aj}} estimate, or a named list of these for a comparison (models with the same event types; the names must differ).}

\item{newdata}{data frame of covariate values, one curve per row; every value must be known. It is refused when \code{x} has only
\code{\link{aj}} estimates, which have no covariates.}

\item{cause}{causes to show: whole numbers from 1 to the number of causes of the model; default all.}

\item{type}{\code{"profile"}, \code{"marginal"} or \code{"unadjusted"}; see Details. Without effect on an \code{\link{aj}} estimate.}

\item{times}{time points; default a fine grid (direct models) or the event times (step functions). The curve of a group of an \code{\link{aj}}
estimate ends at the last observed time of the group; \code{cif_data()} gives values after it only at \code{times} that are asked for
(the last value, as \code{predict}), and \code{cif_plot()} does not draw them.}

\item{conf.int}{compute pointwise confidence intervals and standard errors; with \code{FALSE} these columns are missing.}

\item{level}{confidence level; \code{NULL} (default): the level of the fit for an \code{\link{aj}} estimate (for several models that of the
\code{aj()} estimates among them, when it is the same), and 0.95 for the other models.}

\item{B}{number of bootstrap samples for Fine-Gray and cause-specific Cox models; with fewer than 2 there are no intervals.}

\item{seed}{seed of the bootstrap: a whole number, or \code{NULL} (default) to take the seed
from the random numbers of the session (so that \code{set.seed()} before the call governs the
result). With \code{rng = "R"} and a number the state of the session's generator is left as it
was; with \code{rng = "core"} a whole number is required.}

\item{rng}{random number generator of the resampling: \code{"R"} (default), R's own
generator (see \code{RNGkind()}), or \code{"core"}, the generator of the C++ core, which is
seeded by \code{seed} and leaves R's generator alone. The Python package uses the same core
generator, so the same \code{seed} gives the same draws there. The two choices give different
results.}

\item{interval}{\code{"cloglog"} or \code{"percentile"} for bootstrap intervals.}

\item{layout}{\code{"panels"} (one panel per cause), \code{"overlay"} (all causes in one panel) or
\code{"stacked"} (the cumulative incidences of the causes stacked on each other, with the
event-free probability on top; one panel per model and covariate profile; with some of the causes in \code{cause} the area on
top is the probability of no event of these causes).}

\item{risk.table}{show the number of subjects at risk under the time axis; with delayed entry only subjects who have entered are counted.}

\item{legend}{show the legend.}

\item{caption}{a note printed under the figure: a string, or \code{NULL} (default) for none. A logical value (earlier use) is
read as a switch of the subtitle: \code{FALSE} removes it.}

\item{band}{draw the simultaneous confidence band of an \code{\link{aj}} estimate fitted with \code{band =} (default
\code{TRUE}): dotted step lines above and below the curve, over the range where the band is defined. Nothing is drawn
for other models or for an estimate without a band; \code{band = FALSE} omits it. \code{cif_data()} returns the band
as the columns \code{band_lower} and \code{band_upper} (missing outside the range and for models without a band).}

\item{reference}{add the Aalen-Johansen estimate of the whole sample for comparison.}

\item{mark.times}{time points (finite, non-negative) at which the values of the curves are written on the plot, computed at exactly these times;
\code{NULL}: none. A time outside the drawn part of a curve is left out; not used with \code{layout = "stacked"}.}

\item{percent}{label the probability axis in percent.}

\item{grid}{draw light horizontal grid lines.}

\item{labels}{labels of the curves (model and profile combinations), in the order of the legend.}

\item{cause.names}{names of the causes, e.g. \code{c("relapse", "death")}; one for each cause, without missing values.}

\item{col, lty, lwd}{colours, line types and width of the curves; colours and types are recycled. When not given, every curve has a
colour and a line type of its own. With \code{layout = "overlay"} the line type shows the cause and the colour the curve (the cause
as well when there is one curve); with \code{layout = "stacked"} \code{col} gives the colours of the causes and the other two are not used.}

\item{title, subtitle, xlab, ylab}{the texts of the figure: the package text when not given (no title; the subtitle states the
covariate values used, the level of the intervals and the simultaneous band, the axis titles are \dQuote{Time} and the quantity), a string to replace it, \code{NULL} to remove it.
\code{main} is the earlier name of \code{title}.}

\item{main}{earlier name of \code{title}.}

\item{xlim, ylim}{limits of the axes.}

\item{cex}{size of all text, relative to the device font (default 0.85). With
\code{engine = "ggplot2"} the theme's base size is \code{12 * cex} points.}

\item{engine}{\code{"base"} (default, no dependencies) or \code{"ggplot2"} (returns a ggplot object;
the table of numbers at risk is not drawn).}

\item{...}{passed to \code{plot.default} (base engine).}
}
\value{
a data frame with the columns \code{model, cause, profile, time, cif, se, lower, upper, step,
  method}; attribute \code{"description"} says which covariate values were used.
}
\description{
Computes the cumulative incidence function of every cause for one or several models, at chosen
covariate values, at typical covariate values, as the average over the sample, or from the same
models fitted without covariates. \code{cif_plot()} draws the result; \code{cif_data()} returns it
as a data frame for tables or other graphics.

\strong{Use it when} the cumulative incidence of every cause is to be shown or tabulated over
time for competing-risks models, at chosen or typical covariate values or averaged over the sample,
with pointwise confidence intervals, or when several models (or a model and the non-parametric
estimate) are to be compared on one plot.

\strong{Use something else when} predictions are wanted only at a few times
(\code{\link{predict.SurvX}}, faster and without bootstrap); when standardised risks under
interventions, their differences and ratios with standard errors are the target
(\code{\link{adjusted_risk}}); for one event type (\code{plot(km(...))}, or \code{predict} of a
\code{\link{cox}} or \code{\link{parsurv}} model); or when the predictive accuracy of the model is
the question (\code{\link{assess}}).
}
\details{
\describe{
  \item{\code{type = "profile"} (default)}{one curve at typical covariate values: the mean of every
    numeric covariate and the most frequent level of every categorical covariate.}
  \item{\code{newdata}}{one curve for every row; \code{type} is then ignored.}
  \item{\code{type = "marginal"}}{the average of the predicted curves of all subjects.}
  \item{\code{type = "unadjusted"}}{the same model fitted without covariates (for a direct model the
    parametric curve of Jeong and Fine 2006; for Fine-Gray the model with all coefficients zero; for cause-specific Cox the
    Aalen-Johansen estimate, also with delayed entry; with strata one curve per stratum).}
}
A \code{\link{csc}} model with \code{offset()} or \code{cause_offset} is supported (Cox or parametric baseline): with
\code{newdata} every offset variable must be in \code{newdata} (an error otherwise, never a silent 0); the typical
profile uses the sample mean of each offset; the marginal curve uses the offsets of the sample; and
\code{type = "unadjusted"} ignores them, like every covariate. In the bootstrap (Cox baseline) the offsets are resampled with
their subjects. A \code{\link{csc}} model with a parametric baseline and \code{strata()} gives one typical profile per
stratum, uses the stratum of every row of \code{newdata} and of the sample (marginal curve); its \code{type = "unadjusted"}
curves are those of the parametric models fitted without covariates, strata and offsets.

Curves of all causes are computed: a Fine-Gray model is refitted for every other cause and a
weighted direct model is refitted for every other cause, with the same covariates, weights, strata, clusters, offsets and entry times.

Pointwise confidence intervals: delta method for direct models, parametric cause-specific models and the Aalen-Johansen estimator,
nonparametric bootstrap of the subjects, or of whole clusters for a fit with \code{cluster()}, for Fine-Gray and cause-specific Cox models (Efron and
Tibshirani 1993); both on the complementary log-log scale, \eqn{F^{\exp(\pm z\,se/(F \log F))}},
so that the limits stay in [0, 1]. \code{interval = "percentile"} gives bootstrap percentile limits instead.
}
\section{Interpreting the curves and intervals}{

\itemize{
  \item A \emph{profile} curve is the risk of one kind of subject (the typical one, or the rows of
    \code{newdata}); a \emph{marginal} curve is the average risk of the population of the data
    (standardisation), the natural choice for comparing treatments "as if everybody had received
    each"; an \emph{unadjusted} curve ignores the covariates and shows how the model compares with
    the data.
  \item The intervals (shaded) are pointwise: each covers the true incidence at its own time with the stated
    probability; they are not a band for the whole curve. The simultaneous band of \code{aj(band = )} (dotted) is. Parametric models (\code{directcif},
    parametric \code{csc}) use the delta method; Fine-Gray and Cox-baseline \code{csc} fits use the
    bootstrap (\code{B} resamples of subjects, or of clusters with \code{cluster()}), with
    \code{seed} (or \code{set.seed()} before the call) for reproducibility.
  \item \code{reference = TRUE} adds the Aalen-Johansen estimate: a model whose unadjusted curve
    departs from it fits the data poorly. With delayed entry the estimate uses the entry times of the fit.
}
}

\section{Messages and common problems}{

\itemize{
  \item "cif_data() takes models fitted by directcif(), fg(), csc() or an aj() estimate; an object of
    class ...": other models (for one event type, for example) are refused with their class.
  \item Models with \code{\link{frailty}} terms are refused: the curve of a subject depends on the
    frailty of its cluster; the message points to \code{predict(fit, newdata, times, frailty = ...)}.
  \item A warning "the cumulative incidences of the causes add up to more than 1": separate
    Fine-Gray models of the causes need not be compatible; use \code{\link{csc}} for curves that
    form one competing-risks model.
  \item "newdata has missing values in row(s) ...": a curve needs every covariate; \code{predict()} returns a missing value for such a row.
  \item "... the estimated incidences of the causes together passed 1 and were limited to 1" (warning): a row of \code{newdata} lies far
    outside the data, or very few subjects are at risk at some event times; the curves of such a row are not reliable.
  \item "the models have different event types": the models of a list must have the same number of causes.
  \item "... the model could not be fitted for cause ..." (warning): the curves of that cause are left out.
  \item "... the model could not be fitted without covariates" (\code{type = "unadjusted"}): the
    refit without covariates failed; the message gives the reason.
  \item "reference = TRUE (Aalen-Johansen) is not available for interval-censored data".
  \item Bootstrap intervals take time for large data; reduce \code{B} for exploration and set
    \code{conf.int = FALSE} to see the curves first.
}
}

\section{Works with}{

Fits of \code{\link{fg}}, \code{\link{csc}} (Cox or parametric baseline), \code{\link{directcif}}
(also interval-censored) and \code{\link{aj}} estimates, alone or as a named list; fits with
delayed entry, weights, strata, clusters and offsets are bootstrapped with the same settings.
\code{plot()} of these models calls \code{cif_plot()}. Refused with a message: models with
\code{\link{frailty}} terms and models for one event type (\code{\link{cox}}, \code{\link{parsurv}},
\code{\link{cure}}), whose survival curves come from \code{predict}.
}

\section{Editing the figure and drawing it yourself}{

The texts of the figure are arguments (\code{title}, \code{subtitle}, \code{xlab}, \code{ylab}, \code{caption}; a string
replaces the text of the package, \code{NULL} removes it). The ggplot2 figure (\code{ggplot2::autoplot()}, or
\code{engine = "ggplot2"} where offered) is an ordinary \code{ggplot} object that is changed with \code{+}, and the
numbers drawn are in \code{p$data} and \code{p$layers[[i]]$data}. Every base figure accepts
\code{xlim} and \code{ylim}. See \code{\link{SurvX-figures}}, also for what cannot be changed in a base figure.
}

\examples{
set.seed(6)
n <- 300
x <- rbinom(n, 1, 0.5)
t1 <- rexp(n, 0.4 * exp(0.6 * x)); t2 <- rexp(n, 0.3); cens <- runif(n, 0, 4)
d <- data.frame(time = pmin(t1, t2, cens), x = x)
d$status <- ifelse(d$time == cens, 0, ifelse(t1 < t2, 1, 2))
fit <- directcif(Event(time, status) ~ x, d)
head(cif_data(fit))
cif_plot(fit)
cif_plot(fit, newdata = data.frame(x = 0:1), cause = 1, risk.table = FALSE)
cif_plot(list("direct PH" = fit, "Fine-Gray" = fg(Event(time, status) ~ x, d)), B = 50)
cif_plot(fit, layout = "stacked", conf.int = FALSE)
}
\references{
Jeong J-H, Fine JP (2006) J R Stat Soc C 55:187-200.
Efron B, Tibshirani RJ (1993) An Introduction to the Bootstrap. Chapman and Hall, New York.
Kalbfleisch JD, Prentice RL (2002) The Statistical Analysis of Failure Time Data, 2nd ed. Wiley,
  Section 8.2 (cumulative incidence functions).

All references: \code{sx_references("cif_data")}.
}
\seealso{
\code{\link{aj}}, \code{\link{fg}}, \code{\link{csc}}, \code{\link{directcif}},
\code{\link{predict.SurvX}}, \code{\link{hazard_plot}}.
}
