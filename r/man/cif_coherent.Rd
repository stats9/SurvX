\name{cif_coherent}
\alias{cif_coherent}
\title{Coherent cumulative incidences from separately fitted models}
\usage{
cif_coherent(
  ...,
  newdata,
  times,
  tau = NULL,
  interval = NULL,
  level = 0.95,
  B = 2000L,
  gamma = 0.5,
  seed = NULL,
  rng = c("R", "core"),
  threads = 1L
)
}
\arguments{
\item{...}{two or more fitted models of different causes: \code{\link{fg}} fits (also with
\code{frailty()}), \code{\link{fg_path}} (at its selected penalty), \code{\link{directcif}}, \code{\link{csc}} and competing-risks
\code{\link{rforest}} fits. An argument named by a number, such as \code{"2" = fit}, takes that cause
of a model that holds several causes; without a name all its causes are used. A subset of the causes
is allowed.}

\item{newdata}{data frame of the subjects, with the variables of every model.}

\item{times}{times at which the incidences are returned (not negative).}

\item{tau}{horizon up to which the curves are made coherent; at least \code{max(times)} (default).}

\item{interval}{confidence intervals: \code{TRUE} is possible only when every model is an \code{fg()}
fit without \code{frailty()}, all fitted to the same rows (same times, event codes, entry times,
case weights and clusters). The default (\code{NULL}) computes them in that case.}

\item{level}{confidence level.}

\item{B}{number of multiplier draws of the intervals.}

\item{gamma}{constant of the rule that decides which constraints are treated as active in the
intervals (Fang and Santos 2019): a number between 0 and 1.}

\item{seed}{seed of the multiplier draws: a whole number, or \code{NULL} (default) to take the seed
from R's generator.}

\item{rng}{\code{"R"} (default) draws with R's generator; \code{"core"} uses the generator of the core
with the given seed and leaves R's generator untouched.}

\item{threads}{number of threads (at most 1024) of the computations of the intervals; the results do not depend on it.
With many subjects (thousands) several threads shorten the run.}
}
\value{
An S7 object of class \code{SurvXCoherentCIF} with the slots \code{estimates} (one row per
  subject, cause and time: \code{cif}, \code{se}, \code{lower}, \code{upper} of the separate model and
  \code{coherent}, \code{coherent_lower}, \code{coherent_upper}), \code{levels} (subjects by causes),
  \code{removed} (the removed area of each subject; zero when nothing was changed), \code{kappa},
  \code{causes}, \code{times}, \code{tau}. Methods: \code{print}, \code{summary}, \code{as.data.frame},
  \code{confint}, \code{plot}, \code{autoplot}.
}
\description{
Cumulative incidences predicted by models fitted one cause at a time, such as one \code{\link{fg}}
model per cause, can add up to more than one, which is impossible. \code{cif_coherent()} replaces the
predicted curves of every subject by the nearest curves that are non-decreasing and add up to at most
one up to the horizon \code{tau}. The fitted models and their coefficients are not changed.

\strong{Use it when} separate models of the cumulative incidence are reported together as risks of one
subject (Austin et al. 2022).
\strong{Use something else when} only coherent risks are needed and the subdistribution hazard ratios are
not: \code{\link{csc}} and \code{\link{rforest}} are coherent by construction.
}
\details{
For every subject the coherent curves are \eqn{G_k(t) = \min\{F_k(t), c_k\}}{G_k(t) = min(F_k(t), c_k)}
with levels \eqn{c_k} that add up to one; every curve with a level above zero loses the same area
\eqn{\int (F_k - c_k)_+ dt}{integral of (F_k - c_k)+}. When the predicted incidences at \code{tau} add up
to at most one, nothing is changed. \eqn{G} is the projection of \eqn{F} on a closed convex set
(Zarantonello 1971), so that for any coherent true incidences \eqn{F_0} the summed integrated squared
error of \eqn{G} is not larger than that of \eqn{F}. This holds for every subject. It does not say that
one cause at one time is improved.

\strong{Intervals.} The separate incidences have complementary log-log limits from the infinitesimal
jackknife of the coefficients and of the baseline hazard (Zhang, Zhang and Fine 2011), the estimation of
the censoring and entry distributions included. The coherent incidences have symmetric limits, the
estimate plus and minus the quantile of the absolute value of its directional derivative applied to
multiplier draws of the same influence functions (Fang and Santos 2019; Hong and Li 2018; Lin, Wei and
Ying 1993). The intervals do not include model misspecification: where a model is wrong they refer to
its limit.
A curve can be set to zero altogether: with three or more causes, or when one predicted incidence is
small against the excess of the others, its whole area is smaller than the area the others have to give
up. Its interval limits are then \code{NA}.
}
\section{Assumptions and how to check them}{

The change of the curves needs no assumption: it applies to any non-negative curves. The estimates and the
intervals are only as good as the models: check the proportionality of the subdistribution hazards
(\code{\link{ph_test}}, \code{\link{cum_resid_test}}) and the calibration (\code{\link{assess}}) of each
model. The intervals assume independent subjects (or clusters) and censoring as in \code{\link{fg}}, and
large samples.
}

\section{Messages and common problems}{

\describe{
  \item{"intervals need all models fitted to the same subjects"}{missing covariate values removed rows from
    one model only: fit every model on the same complete data.}
  \item{"confidence intervals are available only when every model is an fg() fit"}{use
    \code{interval = FALSE}, or fit every cause with \code{fg()}.}
  \item{"every cause may be given once only"}{name an argument by its cause (\code{"2" = fit}) to take one
    cause of a model that holds several.}
  \item{"tau must be a positive number not smaller than the largest of the times"}{raise \code{tau}.}
}
}

\section{Works with}{

The result answers \code{print}, \code{summary}, \code{as.data.frame}, \code{confint}, \code{plot},
\code{autoplot} and \code{\link{sx_references}}. It is not a fitted model: \code{coef}, \code{vcov},
\code{logLik}, \code{predict}, \code{residuals} and \code{nobs} stop with a message; use them on the fits.
The evaluators (\code{\link{assess}}, \code{\link{compare_models}}) do not take it.
}

\section{Validation}{

The closed form agrees with the solution of the quadratic programme to \eqn{10^{-15}}. Coverage of the
symmetric intervals was studied for two causes only (400 replications, \eqn{n} = 500 and 1500,
96 settings): mean 94.1\%, minimum 90.3\% (the intervals of the separate incidences in the same runs:
mean 93.7\%, minimum 89.3\%), with 8 settings below the separate intervals by more than two standard
errors (1 to 2.5 percentage points). Under misspecified Fine-Gray models the integrated squared error
was 4 to 15\% smaller on average, and 16 to 34\% smaller among the subjects whose curves were changed.
The separate intervals of \code{predict(fit, se = TRUE)} for \code{fg()} come from the same influence
functions; they agree with the numerical infinitesimal jackknife, every estimate refitted, to
\eqn{10^{-10}} for all weighting options.

Coverage of the 95\% intervals was studied by simulation with three causes, 500 and 1500 subjects and
all three Fine-Gray models misspecified (1000 replications; the target is the limit of the coherent
curves): the separate intervals covered 94.5\% on average (at least 93.4\%), the coherent intervals
94.1\% on average and at least 89.5\%. The lowest values occur with 500 subjects at times where the
curve is cut in only about half of the samples; with 1500 subjects the lowest value was 92.5\%.
}

\section{Editing the figure and drawing it yourself}{

The texts of the figure are arguments (\code{title}, \code{subtitle}, \code{xlab}, \code{ylab}, \code{caption}; a string
replaces the text of the package, \code{NULL} removes it). The ggplot2 figure (\code{ggplot2::autoplot()}, or
\code{engine = "ggplot2"} where offered) is an ordinary \code{ggplot} object that is changed with \code{+}, and the
numbers drawn are in \code{p$data} and \code{p$layers[[i]]$data}. Every base figure accepts
\code{xlim} and \code{ylim}. See \code{\link{SurvX-figures}}, also for what cannot be changed in a base figure.
}

\section{Interpreting the result}{

A subject with a removed area of zero had coherent predictions already. A large removed area means that
the separate models disagree for that subject: the models should be checked (\code{\link{ph_test}},
\code{\link{cum_resid_test}}) before the risks are used. In the plot the dashed curves are those of the
separate models, the solid curves the coherent ones, and the dotted curve their total, which cannot
exceed one after the change.
}

\examples{
set.seed(1)
n <- 300
d <- data.frame(x = rnorm(n))
t1 <- rexp(n, 0.15 * exp(0.8 * d$x))
t2 <- rexp(n, 0.10 * exp(-0.5 * d$x))
cens <- runif(n, 0, 15)
d$time <- pmin(t1, t2, cens)
d$status <- ifelse(d$time == cens, 0L, ifelse(t1 < t2, 1L, 2L))
f1 <- fg(Event(time, status) ~ x, d, cause = 1)
f2 <- fg(Event(time, status) ~ x, d, cause = 2)
nd <- data.frame(x = c(0, 2.5))
res <- cif_coherent(f1, f2, newdata = nd, times = 1:12, B = 500, seed = 1)
res
summary(res)
plot(res, subject = 2)
## the standard errors of one model alone
predict(f1, nd, times = c(3, 6), se = TRUE)
}
\references{
Austin PC, Putter H, Lee DS, Steyerberg EW (2022). Estimation of the absolute risk of cardiovascular
  disease and other events: issues with the use of multiple Fine-Gray subdistribution hazard models.
  Circulation: Cardiovascular Quality and Outcomes 15:e008368.

Zarantonello EH (1971). Projections on convex sets in Hilbert space and spectral theory. In:
  Contributions to Nonlinear Functional Analysis, Academic Press, 237-424.

Fang Z, Santos A (2019). Inference on directionally differentiable functions. Review of Economic Studies
  86:377-412.

Hong H, Li J (2018). The numerical delta method. Journal of Econometrics 206:379-394.

Zhang X, Zhang MJ, Fine J (2011). A proportional hazards regression model for the subdistribution with
  right censored and left truncated competing risks data. Statistics in Medicine 30:1933-1951.

Lin DY, Wei LJ, Ying Z (1993). Checking the Cox model with cumulative sums of martingale-based
  residuals. Biometrika 80:557-572.

All references: \code{sx_references("cif_coherent")}.
}
\seealso{
\code{\link{fg}}, \code{\link{csc}}, \code{\link{cif_plot}}
}
