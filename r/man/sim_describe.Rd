\name{sim_describe}
\alias{sim_describe}
\title{Describe how a simulated data set was generated}
\usage{
sim_describe(x, format = c("text", "markdown", "latex"))
}
\arguments{
\item{x}{a result of \code{\link{sim_surv}} (class \code{SurvXSim}).}

\item{format}{\code{"text"} (default, plain text), \code{"markdown"} or \code{"latex"} (a fragment to be included in a document; it
needs no package beyond the standard classes).}
}
\value{
An S7 object of class \code{SurvXSimDescription}. \code{print()} and \code{summary()} show the text (\code{summary()} the table of
  parameters only), \code{as.character()} gives the lines of the text (to be written with \code{writeLines()}), and \code{as.data.frame()}
  gives the table of parameters (\code{component}, \code{element}, \code{parameter}, \code{value}). The properties \code{sections},
  \code{parameters}, \code{references} and \code{format} hold the content.
}
\description{
Writes the complete data-generating mechanism of a result of \code{\link{sim_surv}}: the covariate distributions, the model of every
event type with the parameter values used, the numbered algorithm, how the stored truth was computed, the random-number streams that
reproduce the data, and the source of every step.

\strong{Use it when} a simulation has to be reported in a thesis or an article, checked by a second person, or re-implemented in other
software. \strong{Use something else when} only a short overview is wanted (\code{print()} or \code{summary()} of the simulated data), or
an HTML file with the data summary is wanted (\code{\link{report}}).
}
\section{Details}{

The text is built from the evaluated arguments that \code{sim_surv} stores with the data, not from the unevaluated call, so values held
in variables are written as numbers. With \code{target} the solved parameters are reported. Numbers are written with 15 significant
digits. An argument or element for which no description exists stops the function, so that nothing is omitted silently. The structure
follows the reporting of data-generating mechanisms and of seeds recommended by Morris, White and Crowther (2019); the aims, estimands,
methods and performance measures of a whole simulation study are not known to the function and are left to the user.
}

\section{Interpreting the result}{

A source in square brackets after a sentence is the work on which the step rests; the words "extension of the source" mark a step that goes
beyond it and was checked by simulation. The table of parameters is complete for the model: together with the algorithm and the seeds it
determines the data.
}

\section{Assumptions}{

The description is that of the generating mechanism, so no statistical assumption is involved. Functions supplied by the user are listed
as code, and their distributions are not described.
}

\section{Messages}{

An object that is not a result of \code{sim_surv} stops with a message that names its class; an object made by a version that did not
store the arguments stops and asks for it to be created again.
}

\section{Works with}{

\code{\link{sim_surv}} (every option) and \code{\link{report}}. The regression generics, \code{predict()} and \code{plot()} are not
defined for the description and say so.
}

\section{Validation}{

Tests describe a result for every option of \code{sim_surv} and check that the parameter values appear (\code{test-sim-describe.R}).
Completeness of the text: a re-implementation in Python from the printed description and the table of parameters alone
(\code{validation/simulate/reproduce_from_description.py} of the source repository) rebuilds the data of 66 scenarios covering the
generators and options (offsets, covariates on shape parameters, strata, case weights, time-varying covariates, trial layout, treatment
switching and hazard functions \eqn{h(t,x)} included) subject by subject with \code{rng = "core"}: statuses, categories and clusters are
equal and the times and covariates agree to a relative tolerance of 1e-8. Not covered: \code{rng = "R"}. Of a function supplied by the
user the code is printed; the re-implementation translates it by hand.
See \code{vignette("known-truth", package = "SurvX")} for the generators and their validation.
}

\examples{
d <- sim_surv(n = 200, causes = list(baseline = "weibull", rate = 0.2, shape = 1.2, formula = ~ x,
  coef = 0.5),
              covariates = list(x = sim_normal()), censoring = cens_uniform(0, 8), seed = 1,
                rng = "core")
sim_describe(d)
}
\references{
\code{sx_references("sim_describe")}
}
\seealso{
\code{\link{sim_surv}}, \code{\link{report}}
}
