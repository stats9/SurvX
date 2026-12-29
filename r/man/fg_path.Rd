\name{fg_path}
\alias{fg_path}
\alias{SurvXFGPath}
\title{Penalised Fine-Gray regression: LASSO, ridge, elastic net, adaptive LASSO, SCAD and MCP}
\usage{
fg_path(
  formula,
  data,
  cause = 1L,
  penalty = c("lasso", "ridge", "enet", "alasso", "scad", "mcp"),
  alpha = 0.5,
  gamma = NULL,
  nu = 1,
  lambda = NULL,
  nlambda = 100L,
  lambda_min_ratio = NULL,
  penalty_factor = NULL,
  standardize = TRUE,
  select = c("cv", "bic", "none"),
  folds = 10L,
  seed = NULL,
  rng = c("R", "core"),
  weights = NULL,
  censoring_strata = NULL,
  entry_weights = c("zhang", "geskus"),
  censoring = NULL,
  truncation = NULL,
  max_iter = 1000L,
  tol = 1e-08
)
}
\arguments{
\item{formula}{\code{Event(time, status) ~ covariates}, as in \code{\link{fg}}: \code{status} 0 =
censored, \code{cause} the event of interest, other values competing events;
\code{Event(time, status, entry = entry)} for delayed entry. \code{strata()} (one baseline per
stratum), \code{offset()} and \code{cluster()} (folds and standard errors) are allowed;
\code{frailty()} and \code{tt()} are not. Every column of the design matrix is penalised
separately: the levels of a factor are selected one by one.}

\item{data}{a data frame. Rows with missing values are removed.}

\item{cause}{the event of interest (default 1).}

\item{penalty}{\code{"lasso"} (default), \code{"ridge"}, \code{"enet"} (elastic net),
\code{"alasso"} (adaptive LASSO), \code{"scad"} or \code{"mcp"}.}

\item{alpha}{for \code{"enet"} only: the share of the LASSO part, \eqn{0 < \alpha \le 1}.}

\item{gamma}{shape of \code{"scad"} (default 3.7, must exceed 2) and of \code{"mcp"} (default 2.7,
must exceed 1); not used otherwise.}

\item{nu}{for \code{"alasso"}: the weights are \eqn{1/|\tilde\beta_j|^\nu}.}

\item{lambda}{\code{NULL} (default: the grid described in Details) or the values of
\eqn{\lambda}; they are sorted from the largest to the smallest.}

\item{nlambda}{number of values of the default grid.}

\item{lambda_min_ratio}{smallest value of the default grid relative to the largest; \code{NULL}:
\eqn{10^{-4}}{1e-4} when there are at least as many subjects as columns, 0.05 otherwise.}

\item{penalty_factor}{one factor \eqn{q_j \ge 0} per column of the design matrix (default 1); 0
leaves a column unpenalised.}

\item{standardize}{\code{TRUE} (default): the penalty applies to the columns scaled to variance 1;
coefficients are always reported on the scale of the data.}

\item{select}{how \eqn{\lambda} is chosen: \code{"cv"} (default, cross-validation), \code{"bic"}
or \code{"none"} (path only).}

\item{folds}{number of cross-validation folds (at least 2).}

\item{seed}{seed of the folds: a whole number, or \code{NULL} to take it from the random numbers of
the session (so that \code{set.seed()} governs the result).}

\item{rng}{\code{"R"} (default) or \code{"core"} (the generator of the C++ core, which needs a
whole-number \code{seed} and leaves R's generator alone).}

\item{weights, censoring_strata, entry_weights, censoring, truncation}{the case weights, censoring
groups, entry-weight form and models of the censoring and entry times of \code{\link{fg}}, with
the same meaning.}

\item{max_iter, tol}{largest number of Newton steps at one \eqn{\lambda}, and the largest violation
of the optimality conditions accepted.}
}
\value{
An S7 object of class \code{SurvXFGPath}: \code{x@lambda}, \code{x@beta} (one row per
\eqn{\lambda}, one column per column of the design matrix, log subdistribution hazard ratios),
\code{x@se}, \code{x@loglik}, \code{x@df}, \code{x@bic}, \code{x@cv} and \code{x@cvse} (missing
without cross-validation), \code{x@converged}, \code{x@convex}, \code{x@kkt} (largest violation of
the optimality conditions), \code{x@pen_weight}, \code{x@index} (positions of \code{"bic"},
\code{"min"} and \code{"1se"}).

Methods:
\tabular{ll}{
  \code{print(x)}, \code{summary(x)} \tab the chosen model; the path \cr
  \code{coef(x, lambda = NULL)} \tab coefficients at the chosen value; \code{"min"}, \code{"1se"},
    \code{"bic"}, \code{"all"} or a value of \code{x@lambda} \cr
  \code{predict(x, newdata, times, lambda = NULL)} \tab cumulative incidence \cr
  \code{plot(x, type = )}, \code{autoplot(x, type = )} \tab coefficient paths (\code{"path"}), the
    criterion against \eqn{\lambda} (\code{"select"}) or both; \code{title}, \code{subtitle}, \code{xlab}, \code{ylab} replace (a string) or
    remove (\code{NULL}) the texts; \code{caption} adds a note under the figure; \code{col}, \code{lty}, \code{lwd}: one colour and line type per column, and the line width; \code{legend}, \code{reference} (marks of the chosen \eqn{\lambda} and the
    zero line) and \code{interval} (the cross-validation bars) switch a layer off \cr
  \code{as.data.frame(x, what = )} \tab \code{"path"} or \code{"coef"} \cr
  \code{logLik}, \code{AIC}, \code{BIC}, \code{nobs}, \code{formula}, \code{update},
    \code{model.matrix} \tab as for other fits, at the chosen value \cr
}
}
\description{
Fits the Fine and Gray (1999) proportional subdistribution hazards model with a penalty on the
coefficients (Fu, Parikh and Zhou 2017) for a sequence of values of the tuning parameter
\eqn{\lambda}, and chooses \eqn{\lambda} by cross-validation or by the Bayesian information
criterion.

\strong{Use it when} there are competing events, the question concerns the cumulative incidence of
one cause, and there are many candidate covariates (possibly correlated, possibly more than
events): to select variables (LASSO, adaptive LASSO, SCAD, MCP) or to shrink them (ridge, elastic
net).

\strong{Use something else when} the covariates are chosen in advance and intervals and tests of
every effect are wanted (\code{\link{fg}}); the effect on the rate of a cause is wanted
(\code{\link{csc}}); there is one event type only and a penalised Cox model is wanted (another
package, for example \pkg{glmnet}).
}
\details{
\subsection{Objective}{
The fit maximises
\deqn{\frac{1}{N} l(\beta) - \sum_j q_j\, p_\lambda(|\beta_j|),}{(1/N) l(beta) - sum_j q_j p_lambda(|beta_j|),}
where \eqn{l} is the log pseudo-likelihood that \code{\link{fg}} maximises (Breslow form for tied
events) and \eqn{N} the sum of the case weights (the number of subjects without weights), so that
an integer weight equals replicated rows (Fu et al. 2017, equation 3). The penalties are
\eqn{p_\lambda(t)}: \eqn{\lambda t} (LASSO, Tibshirani 1997); \eqn{\lambda t^2/2} (ridge);
\eqn{\lambda\{\alpha t + (1-\alpha)t^2/2\}}{lambda (alpha t + (1 - alpha) t^2 / 2)} (elastic net,
Zou and Hastie 2005); \eqn{\lambda t} with the factor \eqn{1/|\tilde\beta_j|^\nu} (adaptive LASSO,
Zou 2006); SCAD (Fan and Li 2001) and MCP (Zhang 2010).
}
\subsection{Path and computation}{
The default grid is log-spaced from the smallest value at which every penalised coefficient is
zero down to \code{lambda_min_ratio} times it, each fit started at the previous one (Simon et al.
2011, section 2.3; for ridge the largest value is that of an elastic net with
\eqn{\alpha = 0.001}, since ridge has no value with zero coefficients). At each \eqn{\lambda} the
log pseudo-likelihood is replaced by its quadratic approximation and the penalised problem solved
by cyclic coordinate descent (Friedman, Hastie and Tibshirani 2010; Breheny and Huang 2011), on
the columns that are non-zero or violate the optimality conditions, which are then checked on all
columns. Without delayed entry the linear-time forward-backward scan of \code{\link{fg}} is used
(Kawaguchi et al. 2021).

SCAD and MCP are not convex: the solution found is a local optimum reached from the previous value
of \eqn{\lambda}; \code{x@convex} is \code{FALSE} where the objective is not locally convex at the
solution (Breheny and Huang 2011, section 4).

The initial values \eqn{\tilde\beta} of the adaptive LASSO are the unpenalised estimate; when that
cannot be fitted (collinear columns, fewer events than columns, separation), the ridge fit with the
smallest BIC. A column whose initial value is exactly zero is held at zero.
}
\subsection{Choice of lambda}{
\code{"cv"}: the cross-validated log pseudo-likelihood
\eqn{\sum_k \{l(\hat\beta_{-k}) - l_{-k}(\hat\beta_{-k})\}}{sum_k (l(beta_-k) - l_-k(beta_-k))}
(Simon et al. 2011, equation 11), where \eqn{l_{-k}} leaves out fold \eqn{k} and the censoring
distribution is estimated on the data of each term. Folds are balanced over the values of
\code{status} and are formed of whole clusters with \code{cluster()}. \code{"min"} is the value with
the largest criterion, \code{"1se"} the largest \eqn{\lambda} within one standard error of it.
Only values at which the fit on all data converged are chosen.
\code{"bic"}: \eqn{-2l + \log(N)\,\mathrm{df}}{-2 l + log(N) df} (Fu et al. 2017, equation 12),
\eqn{\mathrm{df}} the number of non-zero coefficients, and for ridge and elastic net the trace
form given there, which is computed only with \code{select = "bic"} (\code{df} and \code{bic} of
these two penalties are missing otherwise).
}
\subsection{Standard errors}{
Only for the non-zero coefficients of \code{"alasso"}, \code{"scad"} and \code{"mcp"}: the sandwich
of Fu et al. (2017), equation 11. They are conditional on the set of selected variables and on
\eqn{\lambda}; they do not account for the selection, and for the adaptive LASSO they can be too
small: in a simulation of the setting of Fu et al. (2017, section 4) the nominal 95 \% interval
covered 84 to 93 \% (SCAD and MCP: 91 to 97 \%). They are not given with \code{cluster()},
which this formula does not cover.
}
\subsection{Beyond the published method}{
Fu et al. (2017) treat the model without delayed entry, weights, strata, offset and with the
Kaplan-Meier censoring distribution of the whole sample. The penalty is added here to the
pseudo-likelihood that \code{\link{fg}} uses with each of these (ADR-033); the cross-validation
for this pseudo-likelihood and the choice of the initial values of the adaptive LASSO are of the
same kind.
}
}
\section{Editing the figure and drawing it yourself}{

The texts of the figure are arguments (\code{title}, \code{subtitle}, \code{xlab}, \code{ylab}, \code{caption}; a string
replaces the text of the package, \code{NULL} removes it). The ggplot2 figure (\code{ggplot2::autoplot()}, or
\code{engine = "ggplot2"} where offered) is an ordinary \code{ggplot} object that is changed with \code{+}, and the
numbers drawn are in \code{p$data} and \code{p$layers[[i]]$data}. Every base figure accepts
\code{xlim} and \code{ylim}. See \code{\link{SurvX-figures}}, also for what cannot be changed in a base figure.
}

\section{Interpreting the coefficients}{

\eqn{e^{\beta_j}} is the subdistribution hazard ratio of the column, shrunk towards 1 by the
penalty: it is biased towards no effect (little for large effects with SCAD, MCP and the adaptive
LASSO) and is not a ratio of risks. A column with coefficient 0 was not selected; that does not
show that it has no effect, especially among correlated columns, of which LASSO tends to keep one.
Example of a report: \emph{"Of 30 candidate variables, 6 were selected by the LASSO with lambda
chosen by 10-fold cross-validation."}
}

\section{Assumptions and how to check them}{

\describe{
  \item{Proportional subdistribution hazards}{refit the selected variables with \code{\link{fg}}
    and use \code{\link{ph_test}}; the test after selection does not have its nominal level.}
  \item{Independent censoring}{as in \code{\link{fg}}; \code{censoring = ~ ...} allows dependence
    on covariates.}
  \item{Sparsity}{selection penalties suppose that few columns have an effect; otherwise ridge or
    elastic net predict better.}
}
}

\section{Messages and common problems}{

\describe{
  \item{\code{column ... is constant}}{a column without variation cannot be penalised on a common
    scale; remove it.}
  \item{\code{no events of cause ... in the data or in a training fold}}{use fewer folds, or check
    \code{cause}.}
  \item{\code{... values of lambda did not converge}}{increase \code{max_iter} or
    \code{lambda_min_ratio}; very small values give nearly unpenalised fits that may not exist (with
    more columns than events SCAD and MCP estimates then grow without bound). Such values are not chosen.}
  \item{\code{lambda must be a value of the path}}{\code{coef()} and \code{predict()} do not
    interpolate; refit with \code{lambda = }.}
}
}

\section{Works with}{

\describe{
  \item{Data}{every modifier of \code{\link{fg}} except \code{frailty()}: delayed entry, weights,
    strata, cluster, offset, censoring groups, censoring and entry models (with delayed entry the
    censoring model does not allow strata or censoring groups, as in \code{fg}).}
  \item{Evaluation}{\code{\link{assess}} and \code{\link{cindex}} take the fit at its chosen
    \eqn{\lambda} (not with \code{select = "none"}); \code{assess} reports no concordance index for
    it. Predictions can be passed to \code{\link{risk_input}} as a matrix. Evaluation on the data
    of the fit is optimistic, the more so after selection.}
  \item{Refused, with a message}{\code{vcov}, \code{confint}, \code{residuals}, \code{anova},
    \code{simulate}; \code{ph_test}, \code{time_effects}, \code{adjusted_risk}, \code{cif_data},
    \code{estimates}, \code{report} and the other tools for \code{fg} fits: fit \code{\link{fg}}
    with the selected variables. A penalised model enters \code{\link{compare_models}} as
    \code{sx_model("fg_path")}, which chooses \eqn{\lambda} again in every training set; \code{model_scan} does not fit
    penalised models by itself.}
}
}

\section{Validation}{

Every solution satisfies the optimality conditions of the objective to \code{tol}. With
\eqn{\lambda = 0} the fit equals \code{\link{fg}} and integer weights equal replicated rows
(\eqn{10^{-6}}{1e-6} or closer, tests of the package). Without competing events the LASSO, ridge
and elastic net agree with \code{glmnet} (Cox, Breslow ties) to \eqn{10^{-8}}{1e-8}, and with competing
events with \code{fastcmprsk::fastCrrp} to \eqn{2 \times 10^{-8}}{2e-8}. With SCAD and MCP
\code{fastCrrp} can stop at another point; its objective was never smaller than that of \code{fg_path()}.
}

\section{Refused calls}{

\code{predict()} stops on an argument that it does not have (for example a misspelt name), on a \code{cause} that the
model cannot give, and on a covariate of \code{newdata} whose type differs from that at the fit. The result of
\code{\link{sim_surv}} is accepted where \code{data} or \code{newdata} is expected.
}

\examples{
set.seed(2)
n <- 300
X <- matrix(rnorm(n * 10), n, 10, dimnames = list(NULL, paste0("x", 1:10)))
t1 <- rexp(n, exp(0.8 * X[, 1] - 0.6 * X[, 2])); t2 <- rexp(n, 0.5); cens <- runif(n, 0, 3)
d <- data.frame(time = pmin(t1, t2, cens),
                status = ifelse(cens < pmin(t1, t2), 0L, ifelse(t1 < t2, 1L, 2L)), X)
f <- fg_path(Event(time, status) ~ ., d, seed = 1)
f                       # the selected columns: x1 and x2 and a few small ones
coef(f, lambda = "1se") # a sparser choice
plot(f)                 # paths of the coefficients and the cross-validation curve
predict(f, newdata = d[1:3, ], times = c(0.5, 1))
}
\references{
Fu Z, Parikh CR, Zhou B (2017) Penalized variable selection in competing risks regression.
  Lifetime Data Analysis 23:353-376.

Fine JP, Gray RJ (1999) A proportional hazards model for the subdistribution of a competing risk.
  Journal of the American Statistical Association 94:496-509.

Kawaguchi ES, Shen JI, Suchard MA, Li G (2021) Scalable algorithms for large competing risks
  data. Journal of Computational and Graphical Statistics 30:685-693.

Simon N, Friedman J, Hastie T, Tibshirani R (2011) Regularization paths for Cox's proportional
  hazards model via coordinate descent. Journal of Statistical Software 39(5):1-13.

Friedman J, Hastie T, Tibshirani R (2010) Regularization paths for generalized linear models via
  coordinate descent. Journal of Statistical Software 33(1):1-22.

Breheny P, Huang J (2011) Coordinate descent algorithms for nonconvex penalized regression, with
  applications to biological feature selection. Annals of Applied Statistics 5:232-253.

Tibshirani R (1997) The lasso method for variable selection in the Cox model. Statistics in
  Medicine 16:385-395.

Zou H, Hastie T (2005) Regularization and variable selection via the elastic net. Journal of the
  Royal Statistical Society, Series B 67:301-320.

Zou H (2006) The adaptive lasso and its oracle properties. Journal of the American Statistical
  Association 101:1418-1429.

Fan J, Li R (2001) Variable selection via nonconcave penalized likelihood and its oracle
  properties. Journal of the American Statistical Association 96:1348-1360.

Zhang CH (2010) Nearly unbiased variable selection under minimax concave penalty. Annals of
  Statistics 38:894-942.

All references: \code{sx_references("fg_path")}.
}
\seealso{
\code{\link{fg}}, \code{\link{csc}}, \code{\link{ph_test}}, \code{\link{risk_input}}.
}
