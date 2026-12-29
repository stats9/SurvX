\name{cond_error}
\alias{cond_error}
\title{Conditional error function of an adaptive design}
\usage{
cond_error(design, p1)
}
\arguments{
\item{design}{an object from \code{\link{adaptive_design}}.}

\item{p1}{first-stage p-values, in [0, 1].}
}
\value{
A numeric vector of the same length as \code{p1}.
}
\description{
Evaluates the conditional error function \eqn{A(p_1)}{A(p1)} of a design from \code{\link{adaptive_design}}: the probability, under
the null hypothesis, that the trial rejects at the end given the first-stage p-value \eqn{p_1}{p1}.

\strong{Use it when} the second stage is redesigned after the interim analysis and the level for the second-stage p-value is needed:
reject if \eqn{p_2 \le A(p_1)}{p2 <= A(p1)}.

\strong{Use something else when} the planned test is a group-sequential design or a fixed-sample test: use \code{\link{adaptive_crp}}
(conditional rejection probability), which gives the same quantity for the planned test.
}
\details{
\eqn{A(p_1) = 1}{A(p1) = 1} for \eqn{p_1 \le \alpha_1}{p1 <= alpha1}, \eqn{A(p_1) = 0}{A(p1) = 0} for \eqn{p_1 > \alpha_0}{p1 > alpha0}, and in between
\eqn{\min\{1, (c/p_1)^{1/w}\}}{min(1, (c/p1)^(1/w))} for the Fisher test, \eqn{1 - \Phi\{(u - w_1 z_1)/w_2\}}{1 - pnorm((u - w1 * z1)/w2)} with
\eqn{z_1 = \Phi^{-1}(1-p_1)}{z1 = qnorm(1 - p1)} for the inverse normal test (Wassmer and Brannath 2016, eq. 6.11 and sec. 6.3.2) and
\eqn{1 - \Phi(\sqrt{u^2 - z_1^2})}{1 - pnorm(sqrt(u^2 - z1^2))} for the circular function (eq. 6.10). The values are computed by the core.
}
\section{Interpreting the result}{

Each value is the significance level that the second-stage p-value must meet for the null hypothesis to be rejected; it is 1 when the first
stage already rejected and 0 when the trial stops for futility.
}

\section{Messages and common problems}{

\code{'p1' must be numbers in [0, 1]}.
}

\section{Works with}{

\code{\link{adaptive_design}}, \code{\link{adaptive_analysis}} (uses it for the conditional power).
}

\examples{
d <- adaptive_design("inverse_normal", alpha = 0.05, futility = 0.5)
cond_error(d, c(0.001, 0.01, 0.1, 0.4, 0.6))
}
\references{
\itemize{
  \item Wassmer and Brannath (2016), sec. 6.3. \code{sx_references("cond_error")}.
  \item Proschan and Hunsberger (1995). Designed extension of studies based on conditional power. Biometrics 51:1315-1324.
}
}
\seealso{
\code{\link{adaptive_design}}, \code{\link{adaptive_analysis}}, \code{\link{adaptive_crp}}
}
