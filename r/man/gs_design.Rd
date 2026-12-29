\name{gs_design}
\alias{gs_design}
\title{Group-sequential design for the comparison of survival}
\usage{
gs_design(
  hr,
  power = 0.9,
  alpha = 0.05,
  sides = 2L,
  k = 3L,
  timing = NULL,
  spending = c("obf", "pocock", "hsd", "kim_demets"),
  spending_par = NULL,
  futility = c("none", "non_binding", "binding", "inner_wedge"),
  futility_spending = c("hsd", "obf", "pocock", "kim_demets"),
  futility_par = NULL,
  margin = 1,
  ratio = 1,
  survival = NULL,
  accrual = 0,
  followup = NULL,
  loss = 0,
  integration = c("exact", "simpson"),
  grid = 18L,
  boundary = c("spending", "pocock", "obf", "wang_tsiatis", "haybittle_peto"),
  boundary_par = NULL,
  equivalence = NULL
)
}
\arguments{
\item{hr}{hazard ratio of the alternative (experimental over control); positive and below \code{margin}
(1 for a test of superiority; swap the groups for a hazard ratio above 1). May be left out, or equal to 1, with
\code{equivalence}.}

\item{power}{power at \code{hr}, in (0, 1); default 0.9.}

\item{alpha}{type I error, in (0, 1); the total over both tails when \code{sides = 2}. Default 0.05.}

\item{sides}{1 or 2 (default). Two-sided designs are symmetric: the type I error is spent equally in the two tails.}

\item{k}{number of analyses (1 to 50; default 3). One analysis is the fixed design.}

\item{timing}{information fractions of the analyses: increasing, in (0, 1], the last equal to 1. Default
\code{(1:k)/k}. The events of an analysis are its fraction of the final events.}

\item{spending}{family of the spending function of the type I error: \code{"obf"} (default; Lan-DeMets function that
approximates the O'Brien-Fleming boundaries), \code{"pocock"} (Lan-DeMets approximation of Pocock's), \code{"hsd"}
(Hwang-Shih-DeCani, parameter \eqn{\gamma}) or \code{"kim_demets"} (power family \eqn{t^\rho}, parameter \eqn{\rho}).}

\item{spending_par}{parameter of \code{spending}: \eqn{\gamma} of \code{"hsd"} (default -4; negative values spend late)
or \eqn{\rho} of \code{"kim_demets"} (positive; default 2). The other two families have none.}

\item{futility}{\code{"none"} (default), \code{"non_binding"} or \code{"binding"} (one-sided tests), or
\code{"inner_wedge"} (two-sided tests; stopping when the statistic is small in absolute value). A futility rule needs
at least two analyses.}

\item{futility_spending}{family of the spending function of the type II error, as \code{spending}; default
\code{"hsd"}.}

\item{futility_par}{parameter of \code{futility_spending} (default -2 for \code{"hsd"}); used only with a futility rule.}

\item{margin}{non-inferiority margin on the hazard ratio, at least 1 (default 1: a test of superiority). With a margin
above 1 the null hypothesis is a hazard ratio of \code{margin} or more, the test is one-sided and \code{hr} may be 1
(equal hazards).}

\item{ratio}{allocation ratio, experimental per control subject (default 1).}

\item{survival}{hazard of the control group: a number (constant rate), a list with \code{rate} and \code{cut}
(piecewise constant), with \code{median}, or with \code{time} and \code{surv}, as in \code{\link{sample_size_surv}}.
Without it the design gives information and events only.}

\item{accrual}{duration of the uniform entry of subjects (default 0: all enter at time 0), in the time unit of the
hazards.}

\item{followup}{duration of follow-up after the end of accrual (needed with \code{survival}).}

\item{loss}{hazard of loss to follow-up, equal in both groups (default 0).}

\item{integration}{\code{"exact"} (default) or \code{"simpson"}: the probability of an event as in
\code{\link{sample_size_surv}}.}

\item{grid}{grid parameter of the numerical integration, a whole number from 6 to 64 (default 18; errors below
\eqn{10^{-8}}).}

\item{boundary}{rule of the efficacy boundaries: \code{"spending"} (default; the error-spending function chosen by
\code{spending}) or a fixed family: \code{"pocock"} (constant boundary on the \eqn{Z} scale), \code{"obf"}
(O'Brien-Fleming, proportional to \eqn{1/\sqrt{t}} for the information fraction \eqn{t}), \code{"wang_tsiatis"}
(proportional to \eqn{t^{\Delta - 1/2}}, with \eqn{\Delta} in \code{boundary_par}) or \code{"haybittle_peto"} (the same
limit before the last analysis, the last boundary chosen for the type I error). A fixed family has no futility rule and
no spending function, and its boundaries do not depend on the sample size, only on the information fractions.}

\item{boundary_par}{parameter of \code{boundary}: \eqn{\Delta} between -0.5 and 0.5 for \code{"wang_tsiatis"} (required;
0 is O'Brien-Fleming and 0.5 is Pocock), the limit \eqn{Z} of the earlier analyses for \code{"haybittle_peto"} (default 3).}

\item{equivalence}{\code{NULL} (default) or a number above 1: the equivalence margin on the hazard ratio. The groups are
equivalent when the hazard ratio lies between \code{1 / equivalence} and \code{equivalence}. The design is two-sided
(\code{sides = 2}), planned for equal hazards (\code{hr} left out or 1), uses the inner wedge to stop and declare
equivalence (\code{futility} left out or \code{"inner_wedge"}; one analysis is a fixed design), error spending
(\code{boundary = "spending"}) and no non-inferiority \code{margin}. \code{alpha} is then the risk of declaring equivalence at
the margin and \code{power} the probability of declaring it at the hazard ratio 1.}
}
\value{
An S7 object of class \code{SurvXGSDesign}. \code{as.data.frame()} gives one row per analysis with the
  information fraction and information, the events, the boundaries on the \eqn{Z}, one-sided p-value and hazard-ratio
  scales (efficacy; futility when there is a rule; for an inner wedge \code{z_futility} is the limit of \eqn{|Z|}),
  the cumulative type I error and power, and, with \code{survival}, the subjects enrolled and the calendar time of the
  analysis under the alternative (and under the null hypothesis). Slot \code{result} holds the maximum information, the
  final events and subjects (also rounded up), the type I error and power achieved, the expected events, subjects and
  time under both hypotheses, the probabilities of stopping at each analysis and the inflation of the information
  over the fixed design. Methods: \code{print}, \code{summary} (adds the stopping probabilities),
  \code{as.data.frame}, \code{plot} and \code{autoplot} (\code{what = "z"}, \code{"p"}, \code{"hr"} or
  \code{"spending"}, \code{"crossing"}, \code{"expected"}, \code{"timeline"} or \code{"power"}; \code{x_axis = "information"} or \code{"time"};
  \code{title}, \code{subtitle}, \code{xlab} and \code{ylab} replace the texts of the figure, and \code{NULL} removes one; \code{caption} (a note under the figure, none by default) and the layer switches \code{legend}, \code{reference} (reference lines), \code{interval} (error bars) and \code{shade} (shaded ranges), which apply where the figure has that layer;
  \code{autoplot()} returns a \pkg{ggplot2} object that can be changed further with \code{+}).
}
\description{
Plans a group-sequential test of the log-rank statistic: boundaries, maximum information, events and, when the control
survival is given, subjects and calendar times of the analyses, with the expected events, subjects and time under the
null hypothesis and the alternative. The statistics of the analyses have the canonical joint distribution (Jennison and
Turnbull 2025, sec. 3.1, 17.2); the boundaries come from error spending (Lan and DeMets 1983) and the crossing
probabilities from the recursive integration of Jennison and Turnbull (2025, sec. 31.2).
}
\details{
\strong{Use it when} a trial compares two groups by the log-rank test (or the score test of the Cox model with one
binary covariate) and is to be stopped early for efficacy, futility or both, and the number of events, subjects and the
calendar times of the analyses are needed. The groups are assumed to have proportional hazards. With
\code{equivalence} it plans a two-sided test of equivalence: the groups are declared equivalent when the hazard ratio is
shown to lie between \code{1 / equivalence} and \code{equivalence}.

\strong{Use something else when} one analysis only is planned (\code{\link{sample_size_surv}}, \code{\link{power_surv}});
the effect is a cause-specific or subdistribution hazard ratio, a restricted mean or a non-proportional hazard (the
designs of \code{\link{sample_size_surv}} with those types are fixed-sample); or the trial has already produced data
(analysis after the trial is a separate stage of this plan and is not part of this function).

The \eqn{k} statistics \eqn{Z_1, \ldots, Z_k} are jointly normal with mean \eqn{\theta\sqrt{I_j}}{theta sqrt(I_j)}
and covariance \eqn{\sqrt{I_j/I_l}}{sqrt(I_j/I_l)} for \eqn{j \le l}, where \eqn{I_j} is the information of analysis
\eqn{j} (Jennison and Turnbull 2025, eq. 3.1, 17.1-17.2) and the drift is \eqn{\theta = \log(\code{margin}) -
\log(\code{hr})}{theta = log(margin) - log(hr)}. The information of the log-rank statistic with \eqn{d} events is
\eqn{d\,q(1-q)}{d q (1-q)}, with \eqn{q} the share of the experimental group (Schoenfeld 1983; \eqn{d/4} for equal
groups, Jennison and Turnbull 2025, sec. 17.2). The efficacy boundaries \eqn{b_j} solve
\eqn{P_0(\text{no crossing before } j,\ Z_j \ge b_j) = f(t_j) - f(t_{j-1})}{P0(no crossing before j, Z_j >= b_j) = f(t_j) - f(t_(j-1))}
for the spending function \eqn{f} (Lan and DeMets 1983; Hwang, Shih and De Cani 1990; Kim and DeMets 1987;
Jennison and Turnbull 2025, eq. 8.2-8.6, sec. 31.4.1) at the information fractions \eqn{t_j}. A futility rule adds
lower boundaries from the spending of the type II error under the alternative (sec. 8.3-8.4: \code{"binding"}, where the
type I error is computed with the futility boundaries, and \code{"non_binding"}, where the efficacy boundaries are those of
the design without futility and the type I error ignores the futility boundaries, sec. 5.3; the stopping probabilities and
expected size under the null hypothesis assume that the rule is followed), or, for two-sided tests,
an inner wedge (sec. 8.2.5). The maximum information is the value for which the last boundaries meet at the stated
power (sec. 8.3.2, 31.4.2). Two-sided tests are symmetric and the power is that of the upper boundary.

With \code{equivalence} the design is the two-sided inner-wedge test of Jennison and Turnbull (2025, ch. 6) with the roles of
the hypotheses exchanged, as in their sec. 7.4.2: the null hypothesis of the wedge test is the hazard ratio 1 and its
alternatives the hazard ratios \code{equivalence} and \code{1 / equivalence} (\eqn{\theta = \pm\log(\code{equivalence})}{theta = +/- log(equivalence)}),
and accepting the wedge null hypothesis is the declaration of equivalence. At each analysis the trial stops and declares
non-equivalence if \eqn{|Z_k|}{|Z_k|} reaches the efficacy boundary \code{z_efficacy} and declares equivalence if
\eqn{|Z_k|}{|Z_k|} is below the inner limit \code{z_futility}; at the last analysis the two limits coincide.
The inner limits come from spending, by \code{futility_spending}, the risk \code{alpha} of declaring equivalence at the margin;
the efficacy boundaries from spending, by \code{spending}, the risk \code{1 - power} of failing to declare equivalence at the hazard ratio 1.
\code{alpha} is the risk of declaring equivalence at the margin (the consumer's risk, \eqn{\beta} in the book), \code{power}
the probability of declaring equivalence when the hazard ratio is 1. The book derives the test for a crossover trial with known variance; its
use for the log-rank statistic rests on the canonical joint distribution of that statistic (sec. 17.2) and is an extension,
checked by a simulation of the canonical process and by a Monte Carlo with the package's own log-rank statistic. The
rule is the same as two one-sided tests of the hazard ratios \code{equivalence} and \code{1 / equivalence} at the last analysis.
The hazard-ratio columns are the limits for the estimated hazard ratio, above 1; the reciprocals are the lower limits.
With \code{survival} the subjects are those for which the planned events are reached when the hazard ratio is 1, \code{time_null}
and \code{subjects_null} are the calendar times and subjects enrolled at hazard ratio 1, and \code{time} and \code{subjects} those when the
hazard ratio is \code{equivalence}.

With \code{boundary} the efficacy boundaries are those of a fixed family, \eqn{b_k = c\,t_k^{\Delta - 1/2}}{b_k = c t_k^(Delta - 1/2)}
on the information fractions \eqn{t_k} (Wang and Tsiatis 1987; \eqn{\Delta = 0.5} is Pocock 1977 and \eqn{\Delta = 0}
O'Brien and Fleming 1979; Jennison and Turnbull 2025, sec. 2.7.1), or a constant limit before the last analysis
(Haybittle 1971, Peto et al. 1976); the constant \eqn{c} (or the last boundary) is the value for which the type I error
equals \code{alpha} (sec. 31.3.2), and the maximum information is the value that gives the stated power with these
boundaries (sec. 5.3). The boundaries then do not change with the number of events.

With \code{survival}, subjects enter uniformly over \code{accrual}, the control hazard is that of \code{survival}, the
experimental hazard is \code{hr} times it, and subjects are followed to \code{accrual + followup}. The number of
subjects is the final events divided by the probability of an event by the end of follow-up (Schoenfeld 1983, sec. 2.1;
Pintilie 2002, eq. 5-7), and the calendar time of an analysis is the time at which the expected number of events
reaches its planned events (an extension of the cited sources, checked against \pkg{rpact}). The expectations under the
null hypothesis and the alternative are the sums over the analyses of the probability of stopping there times the
quantity planned there; under the null hypothesis the calendar times are those of the hazard ratio \code{margin}.
}
\section{Editing the figure and drawing it yourself}{

The texts of the figure are arguments (\code{title}, \code{subtitle}, \code{xlab}, \code{ylab}, \code{caption}; a string
replaces the text of the package, \code{NULL} removes it). The ggplot2 figure (\code{ggplot2::autoplot()}, or
\code{engine = "ggplot2"} where offered) is an ordinary \code{ggplot} object that is changed with \code{+}, and the
numbers drawn are in \code{p$data} and \code{p$layers[[i]]$data}. Every base figure accepts
\code{xlim} and \code{ylim}. See \code{\link{SurvX-figures}}, also for what cannot be changed in a base figure.
}

\section{Interpreting the result}{

Example: \code{gs_design(hr = 0.7, power = 0.9, alpha = 0.05, sides = 1, k = 3, survival = list(median = 12),
accrual = 12, followup = 18)} needs 274.3 events at the last analysis and 402.7 subjects. The first analysis is at 91.4
events (11.6 months): the trial stops for efficacy if the log-rank statistic is at least 3.20 (one-sided p-value
0.0007; the observed hazard ratio would be at most the value in \code{hr_efficacy}). A hazard-ratio boundary is where the
estimated hazard ratio, \eqn{\exp(-Z/\sqrt{I})}{exp(-Z/sqrt(I))}, lies when the statistic is on its boundary. The
expected events under the alternative are smaller than the maximum because the trial may stop early; under the null
hypothesis the trial usually runs to the end. \code{inflation} is the maximum information divided by that of the
fixed-sample design with the same type I error and power: the price of the interim analyses. The boundaries and the
maximum information are not a hazard ratio or a risk difference: they are on the scale of the log-rank statistic.
With \code{margin > 1} the hazard-ratio boundary is the largest observed hazard ratio that still shows non-inferiority.
How to read the figures: on the Z scale the trial stops when the statistic leaves the region between the boundaries
(the dotted line is no effect, Z = 0); on the p-value scale (logarithmic axis) the dotted line is the nominal one-sided
level, and a boundary far below it means that the early analysis spends little of the type I error; on the hazard-ratio
scale (logarithmic axis) the dotted line is a hazard ratio of 1, and the efficacy boundary is the estimate that must be
reached to stop. The solid line with circles is the efficacy boundary and the dashed line with triangles the futility
boundary, so the two remain distinguishable in grey scale. The spending figure shows the cumulative error spent
against the information fraction, with the planned analyses as points. The crossing figure shows, under the alternative
and under the null hypothesis, the probability of stopping at each analysis, split into stopping for efficacy and for
futility (hatched in the base figure); its bars add up to the probability of stopping in \code{summary()}. The expected
figure compares the expected events, subjects and calendar time with the planned maximum (dotted line at 100 percent), the
expected value in the original unit written above each bar: a bar well below 100 percent is the saving of the interim
analyses, and subjects stay at 100 percent when every subject has enrolled before the first analysis. The
timeline figure (needs \code{survival}, \code{accrual} and \code{followup}) puts accrual, follow-up and each analysis on the
calendar axis: filled diamonds are the analysis times under the alternative, open diamonds those under the null
hypothesis, each labelled with the events at that analysis. The power figure (\code{what = "power"}) gives the overall power of
the planned boundaries against the final number of events (from 40 to 160 percent of the planned number; the information of the
analyses is scaled, the limits are kept as planned): the dotted line is the planned power, the filled point the planned design, and
the curve shows how much power a shortfall or a surplus of events costs or buys. It is not available for an equivalence design.
With \code{equivalence}, \code{z_efficacy} is the boundary for \eqn{|Z|}{|Z|} above which non-equivalence is declared and \code{z_futility}
the limit below which equivalence is declared (the printed columns are \code{z_nonequiv} and \code{z_equiv}); on the hazard-ratio scale
equivalence is declared when the estimate lies between \code{1 / hr_equiv} and \code{hr_equiv}, and non-equivalence when it lies outside
\code{1 / hr_nonequiv} to \code{hr_nonequiv}. At the first analysis the equivalence limit is near 0, so equivalence can hardly be declared then;
most designs stop for equivalence at the later analyses and for non-equivalence at the middle ones when the hazard ratio is at the margin. The
summary gives the probabilities of stopping at the margin and at the hazard ratio 1, and \code{result$producer_risk} and
\code{result$consumer_risk} the two error rates achieved. In the figures the solid line is the boundary for non-equivalence
and the dashed line the limit for equivalence, drawn on both sides of 0 (Z scale) or of the hazard ratio 1; the trial continues
between them. In the crossing and expected figures the two scenarios are the hazard ratio at the margin and the hazard ratio 1.
}

\section{Assumptions and how to check them}{

Proportional hazards between the groups: check with \code{\link{ph_test}} on pilot data; with a hazard ratio that
changes with time the information and the power differ from those planned (a simulation of the whole trial is then
needed). Uniform entry and constant loss; a control hazard that is a good guess (the planned events and times move with
it, the boundaries do not: they depend only on the information fractions). The log-rank statistic has the canonical
distribution only approximately in small trials (Jennison and Turnbull 2025, sec. 4.5).
}

\section{Messages and common problems}{

\code{'hr' is required}: only a design with \code{equivalence} is planned without it. \code{'power' must be larger than the type I error}: a power
at or below \code{alpha / sides} is reached without any effect. \code{'hr' must be below 'margin'}: the alternative is on the wrong side; swap the groups.
\code{an equivalence design is planned for equal hazards}, \code{an equivalence design is two-sided},
\code{'margin' (non-inferiority) cannot be combined with 'equivalence'}, \code{an equivalence design has the inner wedge as its rule}:
\code{equivalence} fixes these arguments. \code{'design' is an equivalence design} (from \code{sample_size_surv()} and \code{power_surv()}):
change the arguments in \code{gs_design()}.
\code{'spending' and 'spending_par' are used with boundary = "spending" only}, \code{a fixed boundary family has no futility
rule}, \code{boundary = "wang_tsiatis" needs 'boundary_par'}: a fixed family and a spending function exclude each other.
\code{a design with fixed boundaries has no spending function to draw}: use \code{what = "z"}, \code{"p"} or \code{"hr"}.
\code{a futility rule needs at least two analyses}. \code{futility = "binding" is defined for one-sided tests}: use
\code{"inner_wedge"} for two-sided tests. \code{the futility rule ends the test before the last analysis}: the spending
functions leave no analysis for the end; use fewer analyses or a later-spending function. \code{'followup' is needed
with 'survival'}. \code{the planned events are not reached by the end of follow-up}: lengthen \code{followup} or raise
the control hazard.
}

\section{Works with}{

\code{print}, \code{summary}, \code{as.data.frame}, \code{plot}, \code{autoplot} and \code{sx_references(x)}.
\code{\link{sample_size_surv}(design = x)} and \code{\link{power_surv}(design = x)} reuse its boundaries and spending
functions for another hazard ratio, power, control survival, entry or follow-up (not for an equivalence design, which they refuse
with a message); \code{power_surv} keeps the planned
boundaries and gives the power for a number of subjects or events. It is a design calculation, not a fitted model: the
regression generics (\code{coef}, \code{predict}, \code{vcov}, ...) and the evaluators refuse it with a message. The
planned analysis is run with \code{\link{logrank_test}} or \code{\link{cox}}.
}

\section{Validation}{

Against \pkg{rpact} 5.0.0 (\code{getSampleSizeSurvival} with \code{accountForObservationTimes}, O'Brien-Fleming type
spending) on 36 designs (2, 3 and 5 analyses; hazard ratios 0.5, 0.7, 0.85; control medians 6 and 24; accrual 6 and
24): events, subjects and expected events agree to a relative difference of \eqn{4.1 \times 10^{-7}} at worst,
calendar times to \eqn{2.3 \times 10^{-7}} and the boundaries to \eqn{7.6 \times 10^{-7}}; the whole design took 0.38 s
against 1.15 s. Against \pkg{gsDesign} 3.11.0 (binding and non-binding futility by spending of the type II error) on 24
designs: maximum information to a relative difference of \eqn{6.5 \times 10^{-6}}, boundaries to
\eqn{1.4 \times 10^{-5}}. The fixed families (\code{boundary}) agree with \pkg{rpact} on 75 one-sided designs (Pocock,
O'Brien-Fleming, Wang-Tsiatis with \eqn{\Delta} = 0.25 and -0.25, Haybittle-Peto; 2 to 10 analyses): boundaries to
\eqn{1.8 \times 10^{-6}} and the inflation of the information to a relative difference of \eqn{2.5 \times 10^{-6}}, and with
\pkg{gsDesign} on 60 two-sided designs: boundaries to \eqn{7 \times 10^{-7}}, maximum information to
\eqn{1.5 \times 10^{-7}}; \pkg{rpact} reports as infinite six boundaries above 7.6, which are not compared. SurvX took
0.8 to 0.95 of the time of \pkg{rpact}. The equivalence design (\code{equivalence}) has no oracle package; it reproduces the fixed information of the book example (309.0)
and, in a Monte Carlo with the package's own log-rank statistic (4000 replicates, margins 1.5 and 1.25), declares equivalence with probability 0.89 at the
hazard ratio 1 (planned 0.90) and 0.044 to 0.049 at the margins (planned 0.05): within two standard errors, slightly on the conservative side. A Monte Carlo study of the
designs (\code{validation/gs_design/run_s10_mc.R} of the source repository) found, over 183 comparisons of the canonical distribution
(400000 replicates), a largest difference of 0.0019, and, in 10000 subject-level trials per scenario analysed with the package's
log-rank test, a size within Monte Carlo error in all ten designs and power as planned in nine. The tenth (allocation 2:1 with the
lower hazard in the larger group, hazard ratio 0.65, loss to follow-up) had power 0.913 against 0.900 planned and stopped earlier than
planned (0.052, 0.547, 0.401 at the three analyses against 0.034, 0.527, 0.440); \code{survival::survdiff} on such trials gives the
same. The drift of the design is the approximation of Schoenfeld (1983) for local alternatives with a constant ratio of the numbers
at risk; for a large effect with unequal allocation, check the operating characteristics by simulation.
}

\examples{
# equivalence of the hazard ratio within 1/1.25 to 1.25: declare equivalence with probability 0.9
# when the hazard ratio is 1,
# and at most 0.05 when it is at the margin; four analyses
e <- gs_design(equivalence = 1.25, power = 0.9, alpha = 0.05, k = 4, survival = list(median = 12),
  accrual = 12, followup = 24)
e
plot(e, what = "z")

# fixed boundary families: Pocock, O'Brien-Fleming, Wang-Tsiatis (Delta = 0.25), Haybittle-Peto (Z =
# 3 before the last analysis)
gs_design(hr = 0.7, k = 4, boundary = "pocock")
as.data.frame(gs_design(hr = 0.7, k = 4, sides = 1, boundary = "haybittle_peto"))[, c("fraction",
  "z_efficacy", "cum_alpha")]

# one-sided test, three analyses, O'Brien-Fleming type spending, 90\% power at a hazard ratio of 0.7;
# control median 12 months, 12 months of entry and 18 months of follow-up
d <- gs_design(hr = 0.7, power = 0.9, alpha = 0.05, sides = 1, k = 3,
               survival = list(median = 12), accrual = 12, followup = 18)
d   # events, subjects, times and boundaries; look at z_efficacy and time
as.data.frame(d)                    # one row per analysis
plot(d, what = "z")                 # the stopping boundaries
plot(d, what = "z", x_axis = "time")
# a non-binding futility rule
f <- gs_design(hr = 0.7, power = 0.9, alpha = 0.05, sides = 1, k = 3, futility = "non_binding")
summary(f)   # the probabilities of stopping at each analysis, under both hypotheses
# the same boundaries for a larger effect, and the power of the design for 300 subjects
sample_size_surv(hr = 0.6, power = 0.8, design = d)
power_surv(n = 300, hr = 0.7, design = d)
}
\references{
Jennison C, Turnbull BW (2025). Group Sequential and Adaptive Methods for Clinical Trials, 2nd ed.
Chapman and Hall/CRC.

Lan KKG, DeMets DL (1983). Discrete sequential boundaries for clinical trials. Biometrika 70:659-663.

Pocock SJ (1977). Group sequential methods in the design and analysis of clinical trials. Biometrika 64:191-199.

O'Brien PC, Fleming TR (1979). A multiple testing procedure for clinical trials. Biometrics 35:549-556.

Wang SK, Tsiatis AA (1987). Approximately optimal one-parameter boundaries for group sequential trials. Biometrics 43:193-199.

Haybittle JL (1971). Repeated assessment of results in clinical trials of cancer treatment. British Journal of Radiology
44:793-797.

Peto R, Pike MC, Armitage P, et al. (1976). Design and analysis of randomized clinical trials requiring prolonged
observation of each patient. I. Introduction and design. British Journal of Cancer 34:585-612.

Hwang IK, Shih WJ, De Cani JS (1990). Group sequential designs using a family of type I error probability spending
functions. Statistics in Medicine 9:1439-1445.

Kim K, DeMets DL (1987). Design and analysis of group sequential tests based on the type I error spending rate function.
Biometrika 74:149-154.

Schoenfeld DA (1983). Sample-size formula for the proportional-hazards regression model. Biometrics 39:499-503.

Pintilie M (2002). Dealing with competing risks: testing covariates and calculating sample size. Statistics in Medicine
21:3317-3324.

All references: \code{sx_references("gs_design")}.
}
\seealso{
\code{\link{sample_size_surv}}, \code{\link{power_surv}}, \code{\link{logrank_test}}, \code{\link{ph_test}}
}
