\name{adaptive_design}
\alias{adaptive_design}
\title{Two-stage adaptive design: combination test or conditional error function}
\usage{
adaptive_design(
  test = c("inverse_normal", "fisher", "circular"),
  alpha = 0.025,
  futility = NULL,
  alpha1 = NULL,
  equal_levels = FALSE,
  weight = NULL,
  grid = 18L,
  k = 2L,
  weights = NULL,
  boundary = c("obf", "pocock", "hsd", "kim_demets"),
  boundary_par = NULL,
  method = c("equal_alpha", "full_alpha", "user"),
  cum_alpha = NULL
)
}
\arguments{
\item{test}{\code{"inverse_normal"} (default), \code{"fisher"} or \code{"circular"}.}

\item{alpha}{one-sided type I error, in (0, 0.5). Default 0.025.}

\item{futility}{\eqn{\alpha_0}{alpha0}: the trial stops and retains the null hypothesis when the first-stage p-value exceeds it.
Default 1 (no stopping), and 0.5 for \code{"circular"}, which needs a value up to 0.5.}

\item{alpha1}{first-stage rejection level, or \code{NULL} (default) to compute it from the level condition. Not available for \code{"circular"}.}

\item{equal_levels}{logical; use equal local levels at the two stages (Pocock type). Not with \code{alpha1}; not for \code{"circular"}.}

\item{weight}{exponent \eqn{w > 0}{w > 0} of the weighted Fisher test (default 1), or first-stage weight \eqn{w_1}{w1} in (0, 1) of the
inverse normal test (default \eqn{\sqrt{1/2}}{sqrt(1/2)}, equal information at the two stages); not used by \code{"circular"}.}

\item{grid}{accuracy of the numerical integration of the inverse normal test, a whole number from 6 to 64; the default is that of \code{\link{gs_design}}. No effect with the other tests.}

\item{k}{number of stages, a whole number from 2 to 6 (default 2). With \code{k} greater than 2 the design is a multi-stage combination test
(Wassmer and Brannath 2016, eq. 6.17-6.19) and \code{alpha1}, \code{equal_levels} and \code{weight} are replaced by \code{weights},
\code{boundary}, \code{method} and \code{cum_alpha}; \code{"circular"} exists only for \code{k = 2}.}

\item{weights}{inverse normal test with \code{k > 2}: the \code{k} stage weights, \eqn{\sum w_j^2 = 1}{sum(w^2) = 1}, fixed before the first interim
analysis; default equal weights \eqn{\sqrt{1/k}}{sqrt(1/k)}. The information fractions of the boundaries are the cumulative sums of \eqn{w_j^2}{w_j^2}.}

\item{boundary}{inverse normal test with \code{k > 2}: spending function of the boundaries, \code{"obf"} (default), \code{"pocock"}, \code{"hsd"} or \code{"kim_demets"}
(Lan-DeMets families as in \code{\link{gs_design}}); \code{boundary_par} is the parameter of \code{"hsd"} and \code{"kim_demets"}.}

\item{boundary_par}{parameter of the spending function \code{"hsd"} or \code{"kim_demets"}; \code{NULL} (default) takes the default of \code{\link{gs_design}}.}

\item{method}{Fisher's test with \code{k > 2}: \code{"equal_alpha"} (default; equal local levels at all stages), \code{"full_alpha"} (local level \code{alpha}
at the last stage, equal levels before) or \code{"user"} (cumulative errors \code{cum_alpha}); the names follow \pkg{rpact}.}

\item{cum_alpha}{Fisher's test, \code{method = "user"}: the cumulative errors spent up to each stage, non-decreasing, the last equal to \code{alpha}.}
}
\value{
An S7 object of class \code{SurvXAdaptiveDesign}. With \code{k > 2}, \code{as.data.frame()} gives one row per stage (\code{stage},
  \code{critical_value}: the threshold on the product of the p-values of the first stages for Fisher's test, the boundary of the combined \eqn{z}{z} statistic
  for the inverse normal test; \code{alpha0}, \code{stage_error}, \code{cumulative_error}); \code{cond_error()}, \code{adaptive_analysis()},
  \code{cp_futility()} and the figures are for \code{k = 2} only and stop with a message for \code{k > 2}; \code{adaptive_inference()} then takes the p-values in \code{p} (inverse normal test). With \code{k = 2}, \code{as.data.frame()} gives one row with the test, \code{alpha},
  \code{alpha1}, \code{alpha0} (futility), \code{critical_value} (product scale \eqn{c} for Fisher's test, \eqn{z} scale \eqn{u} for the
  others), \code{alpha2} (second-stage local level: the probability under the null hypothesis that the combination statistic reaches its critical
  value; not defined for the circular function) and \code{weight}. \code{plot()} and \code{autoplot()} draw the rejection region
  (\code{what = "region"}) or the conditional error function (\code{what = "cef"}), with the futility level where the design has one
  (\code{futility < 1}); \code{\link{cond_error}} evaluates the conditional error function. \code{print()} ends with the source of the method.
}
\description{
Plans a two-stage adaptive design for a one-sided hypothesis: the levels of the first stage (early rejection and stopping for
futility) and the critical value of the combination of the two stage-wise p-values, such that the type I error is
\code{alpha} whatever rule is used at the interim analysis to change the second stage (sample size, number of events, test).

\strong{Use it when} the design of the second stage (for example the number of events) may be changed after seeing the interim
data without losing control of the type I error, and the p-values of the two stages come from independent data (for survival data
the independent increments of the log-rank statistic, see Details).

\strong{Use something else when} the design is fixed in advance and only the boundaries matter (\code{\link{gs_design}}, which is
more efficient because its statistic is not a combination), or when only the conditional power of a running group-sequential
trial is wanted (\code{\link{cond_power}}).
}
\details{
Let \eqn{p_1} and \eqn{p_2} be the one-sided p-values of the first and second stage. The trial stops after the first stage
with rejection of the null hypothesis when \eqn{p_1 \le \alpha_1}{p1 <= alpha1}, stops with retention when \eqn{p_1 > \alpha_0}{p1 > alpha0}
(\code{futility}), and otherwise continues; after the second stage the null hypothesis is rejected when the combination statistic
reaches its critical value. The combination statistics are
\itemize{
  \item \code{"fisher"}: \eqn{p_1 p_2^w \le c}{p1 * p2^w <= c}; with \code{weight} \eqn{w = 1} Fisher's product test (Bauer and Koehne 1994;
    Wassmer and Brannath 2016, sec. 6.2.2), otherwise the weighted version (sec. 6.2.3). The first-stage level cannot be smaller than
    \eqn{c} (the test rejects at the first stage whenever \eqn{p_1 \le c}{p1 <= c}, whatever \eqn{p_2}{p2}).
  \item \code{"inverse_normal"}: \eqn{w_1 \Phi^{-1}(1-p_1) + w_2 \Phi^{-1}(1-p_2) \ge u}{w1 * qnorm(1 - p1) + w2 * qnorm(1 - p2) >= u} with
    \eqn{w_1^2 + w_2^2 = 1}{w1^2 + w2^2 = 1} (Lehmacher and Wassmer 1999; sec. 6.2.4). The weights are fixed in advance, usually
    from the planned information (\eqn{w_1 = \sqrt{t_1}}{w1 = sqrt(t1)}); the pair of statistics has the distribution of a two-stage
    group-sequential test, so the levels come from the recursion of \code{\link{gs_design}}.
  \item \code{"circular"}: the conditional error function \eqn{A(p_1) = 1 - \Phi(\sqrt{u^2 - z_1^2})}{A(p1) = 1 - pnorm(sqrt(u^2 - z1^2))}
    of Proschan and Hunsberger (1995; sec. 6.3.1), rejection when \eqn{p_2 \le A(p_1)}{p2 <= A(p1)}.
}
The levels satisfy the condition (6.1) of Wassmer and Brannath (2016): the probability of rejecting at either stage under the null
hypothesis equals \code{alpha}, because \eqn{p_1}{p1} and \eqn{p_2}{p2} are independent and uniform under the null hypothesis whatever the
interim adaptation (the conditional invariance principle, sec. 6.1). With \code{alpha1 = NULL} and \code{equal_levels = FALSE} the
critical value is that of the test without early rejection and \eqn{\alpha_1}{alpha1} follows (Table 6.1 for Fisher's test, the example
of eq. 6.8 for the inverse normal test, Table 6.4 for the circular function); \code{equal_levels = TRUE} gives equal local levels
at the two stages (Pocock type, Table 6.2); a number in \code{alpha1} fixes the first-stage level and the critical value follows.
With \code{futility = 1} there is no stopping for retention; the inverse normal test then has no early rejection (\eqn{\alpha_1 = 0}{alpha1 = 0})
unless \code{alpha1} is given. Stopping for futility is binding: the type I error is controlled only if the rule is obeyed.
With survival data the statistics of the two stages are not from independent subjects; the independent increments of the
log-rank statistic give approximately independent stage-wise p-values (Wassmer and Brannath 2016, sec. 9.1.1).
}
\section{Editing the figure and drawing it yourself}{

The texts of the figure are arguments (\code{title}, \code{subtitle}, \code{xlab}, \code{ylab}, \code{caption}; a string
replaces the text of the package, \code{NULL} removes it). The ggplot2 figure (\code{ggplot2::autoplot()}, or
\code{engine = "ggplot2"} where offered) is an ordinary \code{ggplot} object that is changed with \code{+}, and the
numbers drawn are in \code{p$data} and \code{p$layers[[i]]$data}. Every base figure accepts
\code{xlim} and \code{ylim}. See \code{\link{SurvX-figures}}, also for what cannot be changed in a base figure.
}

\section{Interpreting the result}{

The conditional error function \eqn{A(p_1)}{A(p1)} is the probability, under the null hypothesis, of rejecting at the end given the
first-stage p-value; the second stage may be redesigned in any way (more or fewer events, a different test statistic) as long as its
p-value is computed from new independent data and the null hypothesis is rejected when it is at most \eqn{A(p_1)}{A(p1)}. The figure of the rejection
region shows the pairs of p-values that lead to rejection: the vertical strip on the left is early rejection, the strip on the right
(beyond the futility level) is stopping with retention.
Fisher's test and the circular function have heavier tails than the inverse normal test: with a large first-stage p-value a small second-stage
p-value rejects more easily, and conversely; the inverse normal test is closer to the usual sequential z-test (Wassmer and Brannath 2016, sec. 6.2.4).
}

\section{Assumptions and how to check them}{

The two stage-wise p-values are independent and uniform under the null hypothesis (or at least conditionally stochastically
larger than uniform) whatever the adaptation of the second stage; for survival data this holds approximately for the
independent increments of the log-rank statistic, with a large enough number of events in each stage. The weights of the inverse
normal test and the whole decision rule are fixed before the interim analysis. The type I error is controlled only if the
rule for stopping for futility is obeyed.
}

\section{Messages and common problems}{

\code{is available only for two-stage designs}: the function needs the conditional error function of the second stage, which for a later stage depends on
all earlier p-values; use a design with \code{k = 2} or \code{as.data.frame()}. \code{stopping for futility is not built for the inverse normal test with more than two stages}:
use Fisher's test, which takes one retention level per interim analysis, or no futility. \code{no adaptive design with these arguments}: the requested first-stage level is below the intrinsic boundary of Fisher's test
(\eqn{\alpha_1 < c}{alpha1 < c}), or \code{futility} is too small for the test to reach \code{alpha}. \code{'futility' ... circular}: the circular function
needs \eqn{\alpha_0 \le 0.5}{alpha0 <= 0.5}. \code{belong to the inverse normal test} or to that of Fisher: with more than two stages an
argument of the other test was given. \code{needs a first-stage level}: the inverse normal test without futility has no early rejection;
the first-stage level is then 0 and the first stage never rejects.
}

\section{Works with}{

\code{\link{cond_error}}, \code{\link{adaptive_analysis}} (conditional power and re-assessment of the second stage at the interim analysis),
\code{\link{cp_futility}} (the futility level from a conditional power threshold), \code{\link{adaptive_inference}} (p-values, confidence bounds and estimates after the trial),
\code{\link{adaptive_crp}} (the same principle for a planned group-sequential design),
\code{\link{gs_design}} (the information fractions and boundaries of the inverse normal test are those of a group-sequential design),
\code{\link{logrank_test}} for the stage-wise statistics, \code{summary()}, \code{as.data.frame()}, \code{plot()} and \code{autoplot()}.
}

\section{Validation}{

Fisher's critical values and first-stage levels reproduce Tables 6.1 and 6.2 of Wassmer and Brannath (2016) (for example
\eqn{\alpha = 0.05}{alpha = 0.05}, \eqn{\alpha_0 = 0.5}{alpha0 = 0.5}: \eqn{\alpha_1 = 0.0233}{alpha1 = 0.0233}, \eqn{c = 0.0087}{c = 0.0087}), the inverse normal
test the examples of sec. 6.2.4 (\eqn{\alpha_1 = 0.0044}{alpha1 = 0.0044}; \eqn{\alpha_1 = 0.0307}{alpha1 = 0.0307}, \eqn{u = 1.871}{u = 1.871}), and the circular function
Table 6.4. For \code{k > 2}: Fisher's thresholds agree with \code{rpact::getDesignFisher} (\code{equalAlpha}, \code{fullAlpha}; 3 and 4 stages, with and without
retention levels) to 4e-12 relative, the inverse normal boundaries with \code{rpact::getDesignInverseNormal} (O'Brien-Fleming and Pocock type, 3 to 5 stages) to 5e-8 at \code{grid = 64}
(8e-7 at the default grid, the quadrature error of the grid). The level condition is checked by numerical integration independent of the core (tests in \code{test-gs-adaptive.R}).
}

\examples{
# alpha1 = 0.0233, c = 0.0087 (Table 6.1)
d <- adaptive_design("fisher", alpha = 0.05, futility = 0.5)
d
as.data.frame(d)
cond_error(d, c(0.01, 0.03, 0.2, 0.6))
plot(d)
adaptive_design("inverse_normal", alpha = 0.025, futility = 0.5, equal_levels = TRUE)
adaptive_design("fisher", alpha = 0.05, k = 3, futility = c(0.5, 0.5))      # three stages
as.data.frame(adaptive_design("inverse_normal", alpha = 0.025, k = 3, boundary = "obf"))
}
\references{
\itemize{
  \item Wassmer and Brannath (2016), ch. 6. \code{sx_references("adaptive_design")}.
  \item Bauer and Koehne (1994). Evaluation of experiments with adaptive interim analyses. Biometrics 50:1029-1041.
  \item Proschan and Hunsberger (1995). Designed extension of studies based on conditional power. Biometrics 51:1315-1324.
  \item Lehmacher and Wassmer (1999). Adaptive sample size calculations in group sequential trials. Biometrics 55:1286-1290.
}
}
\seealso{
\code{\link{cond_error}}, \code{\link{adaptive_analysis}}, \code{\link{adaptive_inference}}, \code{\link{cp_futility}}, \code{\link{adaptive_crp}}, \code{\link{gs_design}}, \code{\link{cond_power}}
}
