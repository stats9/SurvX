\name{expand_scenarios}
\alias{expand_scenarios}
\title{Scenarios of a simulation study from the combinations of factors}
\usage{
expand_scenarios(..., fixed = list(), build = NULL)
}
\arguments{
\item{...}{named alternatives, each a vector or a list; names inside a list label its elements.}

\item{fixed}{arguments of \code{sim_surv()} added to every scenario.}

\item{build}{a function of the varying values that returns arguments of \code{sim_surv()}; without it the names of \code{...}
are taken as arguments of \code{sim_surv()}.}
}
\value{
A named list of class \code{sx_scenarios} with the table of factors in the attribute \code{"factors"}.
}
\description{
\code{expand_scenarios()} builds one argument list of \code{\link{sim_surv}} for every combination of the stated alternatives.
}
\details{
\strong{Use it when} a study varies several factors, such as sample size, effect and censoring.

\strong{Use something else when} the scenarios are few: write them as a named list.
}
\section{Messages and common problems}{

\code{'build' must return a named list}: return the arguments of \code{sim_surv()} by name.
}

\examples{
names(expand_scenarios(n = c(100, 500), tau = c(5, 10)))
}
\references{
Morris TP, White IR, Crowther MJ (2019). Using simulation studies to evaluate statistical methods. \emph{Statistics in
Medicine} 38:2074-2102.

All references: \code{sx_references("expand_scenarios")}.
}
\seealso{
\code{\link{sim_study}}
}
