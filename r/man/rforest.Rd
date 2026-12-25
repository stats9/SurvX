\name{rforest}
\alias{rforest}
\title{Random forests for survival, competing risks and other outcomes}
\usage{
rforest(
  formula,
  data,
  ntree = 500L,
  mtry = NULL,
  nodesize = NULL,
  nodedepth = NULL,
  splitrule = NULL,
  splitmethod = c("axis", "extratrees", "oblique"),
  nsplit = 10L,
  oblique = NULL,
  cause_weights = NULL,
  sample = c("subsample", "bootstrap", "none", "balanced"),
  class_rule = c("highest", "rfq", "vote"),
  ordinal_performance = c("proportional", "equal"),
  sample_fraction = NULL,
  honesty = FALSE,
  honesty_fraction = 0.5,
  bags = 1L,
  weights = NULL,
  cluster = NULL,
  id = NULL,
  na_action = c("refuse", "impute"),
  nimpute = 2L,
  bs_prob = 0.9,
  quantiles = c(0.1, 0.5, 0.9),
  alpha = 0.05,
  minprop = 0.1,
  ntime = 150L,
  pseudo_time = NULL,
  pseudo_cause = 1L,
  threads = 1L,
  seed = NULL,
  rng = c("R", "core")
)
}
\arguments{
\item{formula}{response \code{~} covariates. Interactions need not be written; factors are split natively.}

\item{data}{a data frame.}

\item{ntree}{number of trees.}

\item{mtry}{number of covariates tried at every node; default \code{ceiling(sqrt(p))}, for regression and
multivariate forests \code{ceiling(p/3)}.}

\item{nodesize}{smallest size of a terminal node; default 15 (survival, competing risks), 10 (probabilities of
classes), 5 (regression) and 1 (classification with \code{sample = "bootstrap"}).}

\item{nodedepth}{largest depth of a tree; \code{NULL}: no limit.}

\item{splitrule}{split statistic. Survival: \code{"logrank"} (default), \code{"logrankscore"}, \code{"maxstat"},
\code{"cindex"}, \code{"bs.gradient"}, \code{"conserve"}, \code{"ctree"}. Competing risks: \code{"gray"}
(default), \code{"logrankcr"}. Regression: \code{"variance"} (default), \code{"maxstat"}, \code{"ctree"}.
Classification: \code{"gini"} (default), \code{"hellinger"}, \code{"ctree"}. Several responses:
\code{"covariance"} (default, numeric responses), \code{"variance"}, \code{"ctree"}.}

\item{splitmethod}{\code{"axis"}: splits on one covariate; \code{"extratrees"}: with cut points drawn uniformly
(Geurts et al. 2006); \code{"oblique"}: on a linear combination of \code{oblique} of the \code{mtry} covariates
drawn at a node (\code{mtry} is then at least 2). The coefficients are one Newton step of the Cox likelihood for
survival outcomes (Jaeger et al. 2024) and the least squares fit of the node scores otherwise.}

\item{nsplit}{number of cut points tried per covariate, drawn at random; 0: all cut points.}

\item{oblique}{covariates per oblique split; default \code{min(mtry, p)}.}

\item{cause_weights}{weights of the causes in the composite split rule of a competing-risks forest; default equal.
\code{c(1, 0)} splits for cause 1 alone.}

\item{sample}{\code{"subsample"} (default): \code{sample_fraction} of the rows without replacement;
\code{"bootstrap"}: with replacement; \code{"none"}: every tree sees all rows (no out-of-bag predictions);
\code{"balanced"} (classification): from every class as many rows as the rarest class has, with replacement
(balanced random forest, as described by O'Brien and Ishwaran 2019). The class probabilities of such a forest are
those of a population with classes of equal size, not of the data.}

\item{class_rule}{how a class is chosen. \code{"highest"} (default): classification, the most probable class; ordinal
forest, the class in whose interval the average of the trees' scores lies. \code{"rfq"} (classification): the class with
the largest ratio of its probability to its share in the data (O'Brien and Ishwaran 2019; with more than two classes
an extension). \code{"vote"} (ordinal): every tree predicts a class and the most frequent one is taken, the
prediction rule of Hornung (2020, sec. 2.2).}

\item{ordinal_performance}{weights of the classes in the criterion by which the scores of an ordinal forest are chosen
(Hornung 2020, eqs. 2-3): \code{"proportional"} (default) to the class shares, aiming at few misclassified rows, or
\code{"equal"}, giving rare classes the same weight.}

\item{sample_fraction}{rows drawn for every tree, as a share of all rows; \code{NULL}: 0.632 without replacement
and 1 with replacement, the bootstrap sample of Breiman (2001). Without effect for \code{"none"} and \code{"balanced"}.}

\item{honesty}{\code{TRUE}: the rows of a tree are divided into a part that chooses the splits and a part that
gives the estimates (Athey et al. 2019).}

\item{honesty_fraction}{share of the first part.}

\item{bags}{trees per group of the little bags variance (Athey et al. 2019); 1: standard errors by the
infinitesimal jackknife (Wager et al. 2014), which needs many trees (of the order of the number of rows). A
standard error that cannot be separated from the simulation error is \code{NA}, with a warning.}

\item{weights}{sampling weights of the rows.}

\item{cluster}{cluster of every row; whole clusters are drawn.}

\item{id}{subject of every row for time-varying covariates, with \code{Event(stop, status, entry = start)}. Whole
subjects are drawn; \code{nodesize} counts rows, that is intervals.}

\item{na_action}{\code{"refuse"} (default): stop when a covariate is missing; \code{"impute"}: adaptive tree
imputation (Ishwaran et al. 2008).}

\item{nimpute}{number of imputation rounds.}

\item{bs_prob}{for \code{splitrule = "bs.gradient"}: the share that fixes the time at which the Brier score is
taken in a node, the last event time with survival above \code{1 - bs_prob} (randomForestSRC 3.10.0).}

\item{quantiles}{for \code{splitrule = "quantile"} of a regression forest: the levels the splits are chosen for
(Athey et al. 2019).}

\item{alpha}{level of the tests of \code{"ctree"} and \code{"maxstat"}.}

\item{minprop}{smallest share of a daughter node in \code{"maxstat"}.}

\item{ntime}{number of points of the time grid of the survival curves; \code{NULL}: every event time.}

\item{pseudo_time}{survival and competing risks: one or more horizons; the forest is then a regression forest of the
jackknife pseudo-values of the cumulative incidence (with one event type: of the risk) of \code{pseudo_cause} at these
times (Mogensen and Gerds 2013). With several horizons every split serves all of them and \code{predict()} gives one
column per horizon (an extension).}

\item{pseudo_cause}{cause of the pseudo-values.}

\item{threads}{number of threads, at most 1024; the results do not depend on it.}

\item{seed, rng}{random numbers: \code{rng = "R"} uses R's generator (set by \code{seed} when given),
\code{rng = "core"} the generator of the core and needs a \code{seed}.}
}
\value{
An object of class \code{SurvXForest}. Its \code{summary()} reports the out-of-bag error; \code{predict()},
  \code{\link{importance}}, \code{\link{min_depth}}, \code{\link{partial_dependence}} and \code{plot()} work on it.
}
\description{
Grows a random forest. The response of the formula decides the kind of forest: \code{Event(time, status)} gives a
survival forest (status 0/1) or a competing-risks forest (status 0, 1, 2, ...); a number a regression forest; a
factor a classification forest; an ordered factor an ordinal forest; \code{cbind()} or \code{mixed()} of several
responses a multivariate forest; a formula without a response an unsupervised forest.

\strong{Use it when} the form of the dependence on the covariates (non-linear effects, interactions, effects that
change with time) is not known and prediction matters more than a small number of interpretable coefficients.
Do not use it to test a treatment effect (see \code{\link{causal_forest}}) or to report a hazard ratio
(\code{\link{cox}}, \code{\link{fg}}).

\strong{Use something else when} you want the effect of a treatment (\code{\link{causal_forest}},
\code{\link{adjusted_risk}}), a small model that can be written down (\code{\link{cox}}, \code{\link{fg}},
\code{\link{directcif}}, \code{\link{parsurv}}), or a description without covariates (\code{\link{km}},
\code{\link{aj}}).
}
\details{
Every tree is grown on a part of the rows (\code{sample}). In each node \code{mtry} covariates are drawn and the split
with the largest statistic of \code{splitrule} is taken (Breiman 2001; Ishwaran et al. 2008), until a daughter would
hold fewer than \code{nodesize} rows. The prediction for a subject is the average over the trees of the estimate in the
terminal node the subject reaches: the Nelson-Aalen and Kaplan-Meier estimates (survival), the Aalen-Johansen estimate of
the cumulative incidence of every cause (competing risks; Ishwaran et al. 2014), the mean or the class shares. An
\emph{out-of-bag} prediction of a training row uses only the trees that did not draw it, and behaves like a prediction of
new data.

Split statistics: \code{"logrank"} (Ishwaran et al. 2008), \code{"logrankscore"}, \code{"maxstat"} (Wright et al. 2017),
\code{"cindex"} (Schmid et al. 2016), \code{"bs.gradient"} and \code{"conserve"} (as in randomForestSRC), \code{"gray"}
and \code{"logrankcr"} (Ishwaran et al. 2014), \code{"covariance"} (Segal and Xiao 2011), and \code{"ctree"}, the
permutation test of Hothorn et al. (2006) with a Bonferroni adjustment over the \code{mtry} covariates, which stops at
level \code{alpha} and does not prefer covariates with many cut points. With \code{Event(stop, status, entry = start)}
the risk sets respect the entry times (Fu and Simonoff 2017), and \code{id} gives time-varying covariates (Yao et al.
2022).

Ordinal forests (Hornung 2020): many sets of scores for the classes are tried with small regression forests, the sets
that predict the classes best are averaged, and the forest is grown on the resulting scores. A class is the interval in
which the average score of the trees lies, the rule by which the sets are compared; \code{class_rule = "vote"} takes the
class most trees predict, as the article does for new subjects. In simulations the average gave fewer misclassified rows
with balanced classes and a higher mean of the class rates with rare classes; the vote gave fewer misclassified rows
with very unbalanced classes.

Standard errors: with \code{bags = 1} the infinitesimal jackknife with the correction for the finite number of trees
(Wager et al. 2014), for subsamples with the finite-sample factor of Wager and Athey (2018); with \code{bags > 1} the
little bags of Athey et al. (2019). They describe the simulation and sampling variability of the forest estimate, not its
bias.
}
\section{Interpreting the result}{

The printed out-of-bag error is one minus Harrell's C for survival and competing risks (0.3 means that of 100 usable
pairs of subjects about 70 are ranked in the right order; 0.5 is chance), the mean squared error for numbers, and the
share of misclassified rows for classes. \code{predict(fit, newdata, times = 5)} giving 0.80 means an estimated
probability of 0.80 of no event up to time 5 for a subject with these covariates; with competing risks the cumulative
incidence 0.20 means an estimated probability of 0.20 that the event of that cause has happened by then. A prediction is
not a causal effect: changing a covariate of a subject need not change the outcome as the forest suggests.
}

\section{Assumptions and how to check them}{

\describe{
  \item{Independent censoring given the covariates}{the terminal-node estimates assume it. Compare predicted and
    observed risks with \code{plot(fit, "calibration")}.}
  \item{Rows are independent}{with several rows per subject or centre give \code{cluster}; whole clusters are drawn.}
  \item{Enough trees}{\code{plot(fit, "error")} must be flat at the right end; standard errors need many more trees than
    predictions.}
  \item{New subjects like the training subjects}{a forest does not extrapolate: outside the observed values the
    prediction stays at the value of the nearest region. \code{plot(fit, "partial")} shows the observed values.}
}
}

\section{Messages and common problems}{

\describe{
  \item{\dQuote{missing values in ...; remove those rows or use na_action = "impute"}}{the covariates named have missing
    values.}
  \item{\dQuote{the response must be Event(time, status), a number, a factor, or cbind() of several responses}}{for
    example \code{Surv()} on the left; use \code{Event()}.}
  \item{\dQuote{strata(), cluster(), tt() and frailty() are not used in forests}}{write the variable as a covariate; give
    clusters with \code{cluster = }.}
  \item{\dQuote{splitrule of a ... forest must be one of: ...}}{the rule belongs to another kind of response.}
  \item{\dQuote{splitmethod = "oblique" combines covariates linearly, so nominal factors ... cannot be used}}{code them
    as indicators or use \code{splitmethod = "axis"}.}
  \item{\dQuote{sample = "balanced" and class_rule = "rfq" both correct for the imbalance of the classes}}{use one.}
  \item{\dQuote{... standard errors are not available: the number of trees is too small ...}}{the simulation error is as
    large as the variance to be estimated: increase \code{ntree} or use \code{bags = 20}.}
  \item{\dQuote{sample = "none" gives no out-of-bag predictions; give newdata}}{every tree has seen every row.}
}
}

\section{Works with}{

\code{predict()}, \code{print()}, \code{summary()}, \code{plot()}, \code{ggplot2::autoplot()}, \code{as.data.frame()},
\code{update()}, \code{formula()}, \code{nobs()}, \code{model.matrix()}, \code{residuals()} (regression);
\code{\link{importance}}, \code{\link{min_depth}}, \code{\link{partial_dependence}}, \code{\link{proximity}};
\code{\link{assess}}, \code{\link{cindex}}, \code{\link{roc_curve}} and \code{\link{adjusted_risk}} with
\code{method = "gformula"} for \code{Event()} responses; predicted risks can be given to \code{\link{risk_input}},
\code{\link{brier_score}} and \code{\link{decision_curve}}. Refused with a message: \code{coef()}, \code{vcov()},
\code{confint()}, \code{logLik()}, \code{AIC()}, \code{BIC()}, \code{anova()}, \code{simulate()} (a forest has no
parameters and no likelihood); \code{cif_data()}, \code{time_effects()}, \code{ph_test()} and \code{report()}.
}

\section{Validation}{

Single trees on all rows give the same partition and terminal estimates as \code{randomForestSRC::rfsrc} and
\code{ranger::ranger} under equal rules (differences below 2e-15; ties and the conventions in which the packages differ
are listed in the register of oracles, section 108); with \code{splitrule = "ctree"} they equal
\code{partykit::ctree} (section 113), for survival when \code{ctree} is applied node by node. Accuracy against a known
truth is within the simulation error of the best of \code{randomForestSRC}, \code{ranger}, \code{aorsf}, \code{grf} and
\code{quantregForest}, or better (section 109). The root split with delayed entry maximises the score test of the
counting-process Cox model (20 of 20 data sets).
}

\section{Predictions}{

\code{predict()} of a survival forest gives the survival probability; with \code{cause = 1} and no \code{type}, as for
a competing-risks forest, the cumulative incidence (the risk). Without \code{newdata} the predictions are out of bag.
\code{\link{cindex}(fit)} without \code{newdata} uses the out-of-bag risks too.
\code{assess()} predicts the rows of \code{data} with all trees, so its values for a forest on its training data are
apparent ones and much too good; give it out-of-bag risks, \code{risk_input(predict(fit, type = "risk", times = t),
times = t)}, or new data.
}

\section{The figures}{

\code{plot(fit, what = )} and \code{ggplot2::autoplot(fit, what = )} draw one of: \code{"error"} (default; the out-of-bag
error against the number of trees), \code{"importance"}, \code{"depth"} (minimal depth), \code{"map"} (distances between
the covariates in the trees), \code{"partial"} and \code{"surface"} (partial dependence on one and on two covariates),
\code{"curves"} (predicted curves of the rows \code{rows} or of \code{newdata}), \code{"calibration"}, \code{"groups"}
(observed curves in groups of the predicted risk), \code{"performance"} (Brier score over time), \code{"risk"} (predictions
of all rows), \code{"observed"} (regression), \code{"confusion"} (classes) and \code{"proximity"} (the rows in the order of
their out-of-bag predictions, of an unsupervised forest in the order of an average-linkage tree of the proximities). Arguments:
\code{variable}, \code{times}, \code{cause}, \code{newdata}, \code{rows}, \code{groups}, \code{level}; \code{hide} (names of
optional parts that are left out; a wrong name is answered by the list of the parts of the figure); \code{colors} (one
colour for a figure of one series, one for each series, or two or more colours between which a heat map runs);
\code{linetypes} and \code{linewidth}.
}

\section{Editing the figure and drawing it yourself}{

The texts of the figure are arguments (\code{title}, \code{subtitle}, \code{xlab}, \code{ylab}, \code{caption}; a string
replaces the text of the package, \code{NULL} removes it). The ggplot2 figure (\code{ggplot2::autoplot()}, or
\code{engine = "ggplot2"} where offered) is an ordinary \code{ggplot} object that is changed with \code{+}, and the
numbers drawn are in \code{p$data} and \code{p$layers[[i]]$data}. Every base figure accepts
\code{xlim} and \code{ylim}. See \code{\link{SurvX-figures}}, also for what cannot be changed in a base figure.
}

\section{Refused calls}{

\code{predict()} stops on an argument that it does not have (for example a misspelt name), on a \code{cause} that the
model cannot give, and on a covariate of \code{newdata} whose type differs from that at the fit. The result of
\code{\link{sim_surv}} is accepted where \code{data} or \code{newdata} is expected.
}

\examples{
set.seed(1)
d <- data.frame(x1 = rnorm(150), x2 = runif(150))
t1 <- rexp(150, exp(d$x1))
cens <- runif(150, 0, 3)
d$time <- pmin(t1, cens)
d$status <- as.integer(t1 <= cens)
fit <- rforest(Event(time, status) ~ x1 + x2, d, ntree = 100, seed = 1)
fit
plot(fit, "groups")
}
\references{
Athey S, Tibshirani J, Wager S (2019). Generalized random forests. Annals of Statistics 47:1148-1178.

Breiman L (2001). Random forests. Machine Learning 45:5-32.

Fu W, Simonoff JS (2017). Survival trees for left-truncated and right-censored data, with application to time-varying covariate data. Biostatistics 18:352-369.

Geurts P, Ernst D, Wehenkel L (2006). Extremely randomized trees. Machine Learning 63:3-42.

Hornung R (2020). Ordinal forests. Journal of Classification 37:4-17.

Hothorn T, Hornik K, Zeileis A (2006). Unbiased recursive partitioning: a conditional inference framework. Journal of Computational and Graphical Statistics 15:651-674.

Ishwaran H, Gerds TA, Kogalur UB, Moore RD, Gange SJ, Lau BM (2014). Random survival forests for competing risks. Biostatistics 15:757-773.

Ishwaran H, Kogalur UB, Blackstone EH, Lauer MS (2008). Random survival forests. Annals of Applied Statistics 2:841-860.

Jaeger BC, Welden S, Lenoir K, Speiser JL, Segar MW, Pandey A, Pajewski NM (2024). Accelerated and interpretable oblique random survival forests. Journal of Computational and Graphical Statistics 33:192-207.

Meinshausen N (2006). Quantile regression forests. Journal of Machine Learning Research 7:983-999.

Mogensen UB, Gerds TA (2013). A random forest approach for competing risks based on pseudo-values. Statistics in Medicine 32:3102-3114.

O'Brien R, Ishwaran H (2019). A random forests quantile classifier for class imbalanced data. Pattern Recognition 90:232-249.

Schmid M, Wright MN, Ziegler A (2016). On the use of Harrell's C for clinical risk prediction via random survival forests. Expert Systems with Applications 63:450-459.

Segal M, Xiao Y (2011). Multivariate random forests. WIREs Data Mining and Knowledge Discovery 1:80-87.

Shi T, Horvath S (2006). Unsupervised learning with random forest predictors. Journal of Computational and Graphical Statistics 15:118-138.

Tang F, Ishwaran H (2017). Random forest missing data algorithms. Statistical Analysis and Data Mining 10:363-377.

Wager S, Athey S (2018). Estimation and inference of heterogeneous treatment effects using random forests. Journal of the American Statistical Association 113:1228-1242.

Wager S, Hastie T, Efron B (2014). Confidence intervals for random forests: the jackknife and the infinitesimal jackknife. Journal of Machine Learning Research 15:1625-1651.

Wright MN, Dankowski T, Ziegler A (2017). Unbiased split variable selection for random survival forests using maximally selected rank statistics. Statistics in Medicine 36:1272-1284.

Yao W, Frydman H, Larocque D, Simonoff JS (2022). Ensemble methods for survival function estimation with time-varying covariates. Statistical Methods in Medical Research 31:2217-2236.

All references: \code{sx_references("rforest")}.
}
\seealso{
\code{\link{causal_forest}}, \code{\link{importance}}, \code{\link{partial_dependence}}, \code{\link{cox}},
  \code{\link{fg}}
}
