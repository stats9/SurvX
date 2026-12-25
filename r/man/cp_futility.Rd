\name{cp_futility}
\alias{cp_futility}
\title{Futility level that corresponds to a conditional power threshold}
\usage{
cp_futility(
  design,
  cp0,
  hr = NULL,
  theta = NULL,
  info2 = NULL,
  events2 = NULL,
  ratio = 1
)
}
\arguments{
\item{design}{an object from \code{\link{adaptive_design}}.}

\item{cp0}{conditional power threshold(s), in (0, 1).}

\item{hr, theta, info2, events2, ratio}{the effect size and the second-stage size, as in \code{\link{adaptive_analysis}} (log-rank scale: \code{hr},
\code{events2}, \code{ratio}; information scale: \code{theta}, \code{info2}; \code{ratio} then has no effect).}
}
\value{
A data frame with \code{cp0}, \code{theta} (and \code{hr}), \code{information2} (and \code{events2}), the conditional error
  \code{conditional_error}, the first-stage level \code{p1} and its statistic \code{z1}, and \code{design_futility}, the level of the design given.
  \code{p1} is \code{NA} when the conditional error function of the design has no such value (below the first-stage level, or above one half for the circular function).
}
\description{
The first-stage p-value at which the conditional power of the second stage equals \code{cp0}, for a design from \code{\link{adaptive_design}},
an effect size and a second-stage size. Stopping when the conditional power is below \code{cp0} is the same as stopping when the first-stage
p-value exceeds this value, so the value can be given as \code{futility} when the design is built.

\strong{Use it when} the stopping rule at the interim analysis is stated as a conditional power threshold but the design needs a p-value
level (Wassmer and Brannath 2016, sec. 7.2).

\strong{Use something else when} only the conditional power at an observed p-value is wanted (\code{\link{adaptive_analysis}}).
}
\details{
The conditional error \eqn{A = \Phi\{\Phi^{-1}(cp_0) - \theta\sqrt{I_2}\}}{A = pnorm(qnorm(cp0) - theta * sqrt(I2))} gives
\eqn{\alpha_0 = A^{-1}(A)}{alpha0 = A^(-1)(A)} through the conditional error function of the design (eq. 7.2 solved for
\eqn{A(\alpha_0)}{A(alpha0)}; the inverse of the conditional error function is explicit for the three tests). The inverse of Fisher's
product test and of the inverse normal test does not depend on the futility level when the critical value is that of the test without early
rejection (the default of \code{adaptive_design}); for the circular function it depends on the first-stage level of the design, so the value belongs
to the design given and the design has to be rebuilt with it.
}
\section{Interpreting the result}{

Stopping the trial when \eqn{p_1}{p1} exceeds \code{p1} stops it when the conditional power at the stated effect and second-stage size is below \code{cp0}.
If \code{p1} differs from \code{design_futility} the design stops at a different conditional power than \code{cp0}; build the design with \code{futility = p1}.
A large \code{cp0} with a small effect gives a low level: the trial stops early.
}

\section{Assumptions and how to check them}{

As for \code{\link{adaptive_analysis}}: normal statistics, independent stages, the effect and the second-stage size given are those of the
conditional power.
}

\section{Messages and common problems}{

\code{'cp0' must be numbers in (0, 1)}. A value \code{NA} in \code{p1} means that no first-stage p-value of the continuation region has that
conditional error.
}

\section{Works with}{

\code{\link{adaptive_design}}, \code{\link{adaptive_analysis}}, \code{\link{cond_error}}.
}

\examples{
d <- adaptive_design("fisher", alpha = 0.05, futility = 0.5)
cp_futility(d, cp0 = c(0.1, 0.2, 0.3), hr = 0.7, events2 = 80)
}
\references{
\itemize{
  \item Wassmer and Brannath (2016), sec. 7.2. \code{sx_references("cp_futility")}.
  \item Lan, Simon and Halperin (1982). Stochastically curtailed tests in long-term clinical trials. Sequential Analysis 1:207-219.
}
}
\seealso{
\code{\link{adaptive_analysis}}, \code{\link{adaptive_design}}, \code{\link{cond_power}}
}
