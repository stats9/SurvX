\name{adaptive_crp}
\alias{adaptive_crp}
\title{Conditional rejection probability of a group-sequential design (CRP principle)}
\usage{
adaptive_crp(design, z, at = 1L, hr = NULL)
}
\arguments{
\item{design}{an object from \code{\link{gs_design}} (spending or fixed boundary family, with or without futility, one- or two-sided; not an equivalence design
or inner wedge).}

\item{z}{the statistic observed at analysis \code{at} (positive when the experimental group does better).}

\item{at}{the number of the analysis, from 1 to one less than the number of analyses. Default 1.}

\item{hr}{hazard ratio under which the probability is computed; default \code{NULL}: the null hypothesis, that is 1, or the
\code{margin} of a non-inferiority design.}
}
\value{
A data frame with one row: \code{analysis}, \code{z}, \code{information}, \code{reject} (probability of rejecting at a later analysis; for
  a two-sided design both tails), \code{futility} (probability of stopping for futility later, 0 when the design has no futility rule) and \code{hr}.
}
\description{
Given the statistic observed at an interim analysis of a planned group-sequential design (\code{\link{gs_design}}), the probability that the
planned design rejects the null hypothesis at one of its later analyses, under a hazard ratio \code{hr} (default: under the null hypothesis,
a hazard ratio of 1, or of the margin of a non-inferiority design).
Under the null hypothesis this is the conditional error of the design, the level that a redesigned remainder of the trial may use
(Mueller and Schaefer 2001, 2004).

\strong{Use it when} the design must be changed at an interim analysis and the type I error kept: the remainder of the trial is then tested at
a conditional level at most this value. With \code{hr} at the planned hazard ratio it is the conditional power of the planned design.

\strong{Use something else when} the design was planned as an adaptive combination test (\code{\link{adaptive_design}}, \code{\link{cond_error}}),
or for a fixed-sample reference test (\code{\link{cond_power}}).
}
\details{
By independent increments the remainder of the design after analysis \eqn{k} is a canonical process with information
\eqn{I_j - I_k} started from the observed score \eqn{z \sqrt{I_k}}{z * sqrt(I_k)}; its boundaries are \eqn{(b_j \sqrt{I_j} - z \sqrt{I_k})/\sqrt{I_j - I_k}}{(b_j * sqrt(I_j) - z * sqrt(I_k))/sqrt(I_j - I_k)}
and the crossing probabilities come from the recursion of \code{\link{gs_design}} (Wassmer and Brannath 2016, eq. 6.14 and sec. 6.3.3;
Jennison and Turnbull 2025, sec. 23.5). For a design with two analyses and no early rejection this is equation (6.13).
}
\section{Interpreting the result}{

Under the null hypothesis (the default) the value is the conditional type I error: the largest level at which a modified second part may test, which keeps the overall type I error at
the planned level in expectation over the interim data. With the planned hazard ratio it is the chance that the planned design still succeeds.
}

\section{Messages and common problems}{

\code{lies outside its continuation region}: the statistic would already have stopped the trial. \code{inner wedge} and equivalence designs are not offered.
}

\section{Works with}{

\code{\link{gs_design}}, \code{\link{cond_power}} (for a fixed-sample reference test).
}

\examples{
d <- gs_design(hr = 0.7, power = 0.9, alpha = 0.05, sides = 1, k = 3)
adaptive_crp(d, z = 1.2, at = 1)
adaptive_crp(d, z = 1.2, at = 1, hr = 0.7)
}
\references{
\itemize{
  \item Wassmer and Brannath (2016), sec. 6.3.3. \code{sx_references("adaptive_crp")}.
  \item Mueller and Schaefer (2001). Adapting group sequential designs. Biometrics 57:886-891.
}
}
\seealso{
\code{\link{adaptive_design}}, \code{\link{cond_power}}, \code{\link{gs_design}}
}
