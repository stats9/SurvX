\name{risk_input}
\alias{risk_input}
\alias{SurvXRisk}
\title{Predicted risks from any source}
\usage{
risk_input(risk, times, cause = 1L, label = NULL)
}
\arguments{
\item{risk}{predicted probabilities that the event of interest (the cause \code{cause}) has occurred by the times:
a vector (one time) or a matrix or data frame with one row per subject and one column per time. For competing risks
give the cumulative incidence of the cause, not one minus the survival.}

\item{times}{the times (horizons) of the columns of \code{risk}: positive, increasing, one per column.}

\item{cause}{the cause (competing risks) or 1 (one event type) the risks refer to.}

\item{label}{a name for the source, used in tables and plots.}
}
\value{
An S7 object of class \code{SurvXRisk} with the slots \code{risk} (matrix), \code{times}, \code{cause},
  \code{label} and \code{n}; \code{print()}, \code{summary()}, \code{as.data.frame()} and \code{plot()} (histograms).
}
\description{
Wraps predicted risks produced outside the package (another R package, a machine-learning model, Python) so that
\code{\link{assess}} can evaluate them with the same measures as the models of the package. The constructor only
validates and labels the predictions; it computes nothing.

\strong{Use it when} the predictions come from a model that SurvX did not fit. \strong{Not needed} for the models of
the package, which \code{assess()} takes directly.
}
\section{Editing the figure and drawing it yourself}{

The texts of the figure are arguments (\code{title}, \code{subtitle}, \code{xlab}, \code{ylab}, \code{caption}; a string
replaces the text of the package, \code{NULL} removes it). The ggplot2 figure (\code{ggplot2::autoplot()}, or
\code{engine = "ggplot2"} where offered) is an ordinary \code{ggplot} object that is changed with \code{+}, and the
numbers drawn are in \code{p$data} and \code{p$layers[[i]]$data}. Every base figure accepts
\code{xlim} and \code{ylim}. See \code{\link{SurvX-figures}}, also for what cannot be changed in a base figure.
}

\examples{
set.seed(1)
p <- runif(100, 0, 0.5)
r <- risk_input(p, times = 2, label = "my model")
r
}
\references{
Gerds TA, Kattan MW (2021) Medical Risk Prediction Models: With Ties to Machine Learning. Chapman and
  Hall/CRC. All references: \code{sx_references("risk_input")}.
}
\seealso{
\code{\link{assess}}
}
