\name{adaptive_analysis}
\alias{adaptive_analysis}
\title{Interim analysis of a two-stage adaptive design: conditional power and re-assessment of the second stage}
\usage{
adaptive_analysis(
  design,
  p1 = NULL,
  z1 = NULL,
  info1 = NULL,
  events1 = NULL,
  info2 = NULL,
  events2 = NULL,
  hr = NULL,
  theta = NULL,
  cp = NULL,
  info2_min = NULL,
  info2_max = NULL,
  events2_min = NULL,
  events2_max = NULL,
  ratio = 1
)
}
\arguments{
\item{design}{an object from \code{\link{adaptive_design}}.}

\item{p1, z1}{the first-stage one-sided p-value (in (0, 1)) or the first-stage statistic \eqn{\Phi^{-1}(1-p_1)}{qnorm(1 - p1)}; one of them. For a log-rank
test \code{z1} is positive when the experimental group does better.}

\item{info1, events1}{first-stage information, or first-stage events of a log-rank test. Needed for the interim estimate of the effect.}

\item{info2, events2}{second-stage information or events (one or several values) at which the conditional power is computed.}

\item{hr, theta}{the effect used for the conditional power: a hazard ratio (log-rank scale; \eqn{\theta = -\log hr}{theta = -log(hr)}) or the drift
\eqn{\theta}{theta} per unit of information (information scale). One or several values; optional when the first-stage information is given
(the interim estimate is then used).}

\item{cp}{target conditional power in (0, 1) for the re-assessment of the second-stage information, or \code{NULL} (default) for none.}

\item{info2_min, info2_max, events2_min, events2_max}{bounds of the re-assessed second-stage information or events. The upper bound is required with \code{cp};
the lower bound defaults to 0.}

\item{ratio}{allocation ratio (experimental to control) of the log-rank test; default 1. No effect on the information scale.}
}
\value{
An S7 object of class \code{SurvXAdaptiveAnalysis}. \code{as.data.frame()} gives one row per effect size and second-stage size:
  \code{scenario} (\code{"given"} or \code{"estimate"}), \code{theta}, \code{hr} (log-rank scale), \code{information2} (and \code{events2}),
  \code{conditional_power}, and with \code{cp}: \code{information2_reassessed} (and \code{events2_reassessed}), \code{conditional_power_reassessed}.
  \code{summary()} adds the interim decision, the conditional error and the conditional power at the futility level.
}
\description{
Given the first-stage p-value of a design from \code{\link{adaptive_design}}: the decision at the interim analysis, the conditional error
\eqn{A(p_1)}{A(p1)} that the second stage must meet, the conditional power of the second stage at chosen effect sizes, and the second-stage
information (number of events) needed to reach a target conditional power.

\strong{Use it when} an adaptive design is running and the interim analysis decides whether and how to continue: stop, or change the
size of the second stage on the basis of the conditional power, with the type I error kept.

\strong{Use something else when} the trial is a planned group-sequential design with a fixed-sample reference test (\code{\link{cond_power}}),
or the planned group-sequential design itself is changed (\code{\link{adaptive_crp}}).
}
\details{
With \eqn{Z_k = \Phi^{-1}(1-p_k)}{Z_k = qnorm(1 - p_k)} and \eqn{Z_2 \sim N(\theta\sqrt{I_2}, 1)}{Z_2 ~ N(theta * sqrt(I2), 1)} the second stage rejects
when \eqn{p_2 \le A(p_1)}{p2 <= A(p1)}, so that the conditional power is
\deqn{CP_\theta = 1 - \Phi\{\Phi^{-1}(1 - A(p_1)) - \theta\sqrt{I_2}\}}{CP = 1 - pnorm(qnorm(1 - A(p1)) - theta * sqrt(I2))}
(Wassmer and Brannath 2016, eq. 7.2; for Fisher's product test and the inverse normal test the explicit forms of sec. 7.1.2 follow from
\code{A}). The second-stage information that reaches the conditional power \code{cp} at the effect \eqn{\theta}{theta} is
\deqn{I_2 = \{(\Phi^{-1}(cp) + \Phi^{-1}(1 - A(p_1)))/\theta\}^2}{I2 = ((qnorm(cp) + qnorm(1 - A(p1))) / theta)^2}
(eq. 7.4, the sample size formula of the z-test with the level replaced by the conditional error), bounded below and above
(\code{info2_min}, \code{info2_max} or \code{events2_min}, \code{events2_max}; eq. 7.6). The effect is the minimal relevant or planned effect
(\code{theta} or \code{hr}; sec. 7.4.1) and, when the first-stage information is given, the interim estimate
\eqn{\hat\theta_1^+ = \max(Z_1/\sqrt{I_1}, 0)}{max(z1 / sqrt(I1), 0)} (sec. 7.4.2). For a log-rank test the information is
\eqn{d\,r/(1+r)^2}{d * r / (1 + r)^2} for \code{d} events and allocation ratio \code{r}, the effect is \eqn{\theta = -\log(hr)}{theta = -log(hr)}, and
formulas 7.1-7.4 hold asymptotically (sec. 7.1.1, 9.1). The conditional power at the futility level of the design (\code{cp_at_futility}) is the
threshold of conditional power that the binding futility rule implies (sec. 7.2). The bounds are not defaults: the second stage is not
enlarged beyond the largest information that the trial can afford, and a small interim estimate would otherwise ask for a very large second stage
(sec. 7.4.2).
}
\section{Editing the figure and drawing it yourself}{

The texts of the figure are arguments (\code{title}, \code{subtitle}, \code{xlab}, \code{ylab}, \code{caption}; a string
replaces the text of the package, \code{NULL} removes it). The ggplot2 figure (\code{ggplot2::autoplot()}, or
\code{engine = "ggplot2"} where offered) is an ordinary \code{ggplot} object that is changed with \code{+}, and the
numbers drawn are in \code{p$data} and \code{p$layers[[i]]$data}. Every base figure accepts
\code{xlim} and \code{ylim}. See \code{\link{SurvX-figures}}, also for what cannot be changed in a base figure.
}

\section{Interpreting the result}{

The interim decision is \code{reject}, \code{stop (retain)} or \code{continue}. If the trial continues, the second stage is analysed with its own
p-value \eqn{p_2}{p2}, and the null hypothesis is rejected when \eqn{p_2 \le A(p_1)}{p2 <= A(p1)}, whatever the size of the second stage that was chosen
using the interim data. The conditional power is the chance of that rejection if the true effect is the chosen one; it rises with the second-stage
information and with the effect. The re-assessed information is the smallest second stage (within the bounds) that has that chance. A value at the
upper bound means that the target is not reached within the bounds (the achieved power is in \code{conditional_power_reassessed}); a value at the
lower bound means that the target is already reached with less. The interim estimate is noisy: when it is near zero the formula asks for the
upper bound, so the choice of the bound decides the outcome.
}

\section{Assumptions and how to check them}{

The two stage-wise p-values come from independent data (for survival data from the independent increments of the log-rank statistic) and the
rule that determines the second stage may depend on the first-stage data in any way. The conditional power formulas assume a normal statistic with
known information; with estimated nuisance parameters or few events they are approximate (sec. 7.3). The information of the second stage cannot
be fixed again after the second-stage data are seen.
}

\section{Messages and common problems}{

\code{give 'info2' ... or 'events2'}: the second-stage size is needed. \code{give the information scale ... or the log-rank scale ..., not both}: the
two scales were mixed. \code{'info2_max' is required with 'cp'}: the target needs an upper bound. \code{the interim estimate needs 'info1' or 'events1'}: no
effect was given and no first-stage information. \code{the design stops at the first stage}: the re-assessment does not apply (reported as NaN).
}

\section{Works with}{

\code{\link{adaptive_design}}, \code{\link{cond_error}}, \code{\link{cp_futility}}, \code{\link{adaptive_inference}} (the inference after the second stage),
\code{\link{logrank_test}} (the first-stage statistic), \code{summary()}, \code{as.data.frame()}, \code{plot()} and \code{autoplot()} (the conditional power
against the second-stage size, one curve per effect, with the planned and the re-assessed sizes marked; the arguments \code{title}, \code{subtitle}, \code{xlab}, \code{ylab}
replace (a string) or remove (\code{NULL}) the texts, and \code{caption} (a note under the figure, none by default) and the layer switches \code{legend}, \code{reference} (reference lines), \code{interval} (error bars) and \code{shade} (shaded ranges), which apply where the figure has that layer; stops with a message when the trial does not continue).
}

\section{Validation}{

The conditional power agrees with \pkg{rpact} (\code{getConditionalPower} for the inverse normal and Fisher tests) and, for a fixed sample size, with \pkg{gsDesign}; the
re-assessed information reproduces the target conditional power exactly (tests in \code{test-gs-adaptive.R}); the conditional power is also checked by
simulation of the second stage.
}

\examples{
d <- adaptive_design("inverse_normal", alpha = 0.025, futility = 0.5)
# interim: p1 = 0.10 after 60 events; plan 60 more events; hazard ratio 0.7 is the minimal relevant
# effect
a <- adaptive_analysis(d, p1 = 0.10, events1 = 60, events2 = 60, hr = 0.7)
a
as.data.frame(a)
# events needed for 80 percent conditional power, between 30 and 240 events
adaptive_analysis(d, p1 = 0.10, events1 = 60, events2 = 60, hr = 0.7, cp = 0.8, events2_min = 30,
  events2_max = 240)
}
\references{
\itemize{
  \item Wassmer and Brannath (2016), ch. 7. \code{sx_references("adaptive_analysis")}.
  \item Cui, Hung and Wang (1999). Modification of sample size in group sequential clinical trials. Biometrics 55:853-857.
  \item Proschan and Hunsberger (1995). Designed extension of studies based on conditional power. Biometrics 51:1315-1324.
}
}
\seealso{
\code{\link{adaptive_design}}, \code{\link{adaptive_inference}}, \code{\link{cond_error}}, \code{\link{cp_futility}}, \code{\link{cond_power}}
}
