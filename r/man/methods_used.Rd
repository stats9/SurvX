\name{methods_used}
\alias{methods_used}
\title{What was run: the settings of a fit or result}
\usage{
methods_used(x, ...)
}
\arguments{
\item{x}{a fit or result of SurvX (for example from \code{\link{cox}}, \code{\link{fg}}, \code{\link{csc}},
\code{\link{km}}, \code{\link{assess}}, \code{\link{compare_models}}), or a named list of them with unique, non-empty names.
There is no default.}

\item{...}{not used.}
}
\value{
An object of class \code{SurvXMethodsUsed} with the table in \code{x@table} (columns \code{setting}, one column per object and,
for several objects, \code{differs} with a star where the objects differ). \code{print} shows the table;
\code{as.data.frame} returns it. An object made before settings were kept is listed with a note instead of values.
}
\description{
\code{methods_used()} prints the record of what was run to produce a fitted model or a result: the version of SurvX and
of R, the function, every argument as it was resolved when the object was built (defaults filled in, choices such as
\code{ties} settled, the seed that was drawn when \code{seed = NULL}), the random number generator, and the number of rows
removed for missing values. Given a named list of fits it prints one table and marks the settings that differ.

\strong{Use it when} a result is to be reported or reproduced: the table states what the \code{Methods} section of a paper
needs, and the recorded seed with \code{rng} reproduces the random draws of the call.

\strong{Use something else when} the published sources of the methods are wanted: \code{\link{sx_references}} takes the same
object and lists them; \code{methods_used()} does not repeat them. The call as it was typed is \code{x@model_call}.
}
\details{
Every fit and every result that has a seed, a number of resamples or other resolved arguments stores them in the slot
\code{settings} when it is built; nothing is recomputed from the call, so the table states what was done, not what the call
would do now. Data and long vectors (weights, clusters) are recorded by their kind and length, formulas, calls and functions
(for example the \code{tt} function of \code{\link{cox}}) as text. The seed is described in
the section below. Classes that already kept their resolved arguments in a slot
\code{settings} of their own (designs, forests, simulations) are shown as they are, without the versions.
}
\section{Which seed is recorded}{

\itemize{
  \item SurvX has no seed of its own: there is no fixed or default value set when the package or the session starts.
  \item The record belongs to one fit or result, not to the session. Each call keeps its own seed; a later call with
    another seed does not change the record of an earlier object, and the record of one object says nothing about the
    seeds of other calls.
  \item With \code{seed = } given, that number is recorded (row \code{seed chosen by}: \dQuote{the user}).
  \item With \code{seed = NULL}, a call that needs random numbers draws one seed from the session generator, uses it
    for all its random steps and records it (\dQuote{the call}). Calling the function again with \code{seed} set to
    that number reproduces the draws.
  \item The number given to \code{set.seed()} is \strong{not} recorded, only the seed that the call drew after it.
    Random numbers drawn outside SurvX calls (data simulation by \code{rnorm()}, a random split of the data) are not
    recorded at all.
  \item Results that are plain tables or lists (\code{cif_data()}, \code{cif_plot()}, \code{calibration()},
    \code{importance()}, \code{roc_compare()}, \code{area_test()}, \code{rmtl_test()}, \code{simulate()}) keep the
    same record with them: \code{methods_used(x)} shows it, and \code{attr(x, "seed")} gives the number where random
    numbers were used. Selecting columns (\code{x[, 1:3]}) drops the record; selecting rows keeps it.
  \item The row \code{seed} is \code{NULL} where the call used no random numbers.
}
}

\section{Interpreting the result}{

A row such as \code{ties  efron} states that the Efron approximation was used; \code{rows removed for missing values  3}
states that three rows of the data were left out because a variable of the model was missing, so the model was fitted to the
other rows. \code{seed  329194521} with \code{rng  R} means that the call drew that seed from the session generator. In a list
of fits a star in \code{differs} marks a setting that is not the same in all of them. The table does not say whether a setting
is suitable for the data.
}

\section{Messages and common problems}{

\itemize{
  \item \dQuote{methods_used(): 'x' must be a SurvX fit or result, or a named list of them}: give a fitted object or
  \code{list(a = fit1, b = fit2)}.
  \item \dQuote{a list of fits needs unique, non-empty names}: name every element.
  \item \dQuote{no settings were recorded for this object}: the object was made before settings were kept; refit it.
}
}

\section{Works with}{

Every fit and result of the package: models (\code{\link{cox}}, \code{\link{csc}}, \code{\link{fg}}, \code{\link{fg_path}},
\code{\link{directcif}}, \code{\link{parsurv}}, \code{\link{cure}}, \code{\link{pseudo_glm}}, \code{\link{cifreg_binom}}),
estimators (\code{\link{km}}, \code{\link{aj}}, \code{\link{rmtl}}), evaluators (\code{\link{assess}},
\code{\link{compare_models}}, \code{\link{model_scan}}), forests, ROC curves and the other result classes.
Landmark supermodels carry the settings of the fit they were built from. A number or text is refused.
}

\examples{
set.seed(1)
d <- data.frame(time = rexp(100), status = rbinom(100, 1, 0.8), x = rnorm(100), g = gl(2, 50))
d$x[3] <- NA
a <- cox(Event(time, status) ~ x + g, d)
methods_used(a)   # the version, the resolved ties, and one row removed for a missing value
b <- cox(Event(time, status) ~ x + g, d, ties = "breslow")
methods_used(list(efron = a, breslow = b))    # a star in 'differs' marks ties
k <- km(Event(time, status) ~ g, d, band = "ep")
methods_used(k)                       # the seed that was drawn for the band
}
\references{
No statistical method is involved; the sources of the methods behind a fit are listed by \code{\link{sx_references}}.
All references: \code{sx_references("methods_used")}.
}
\seealso{
\code{\link{sx_references}}, \code{\link{report}}.
}
