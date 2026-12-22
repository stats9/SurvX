\name{representative_tree}
\alias{representative_tree}
\title{The representative tree of a random forest}
\usage{
representative_tree(
  object,
  distance = c("wsv", "d0", "d1", "d2", "d1w"),
  times = NULL,
  cause = NULL,
  newdata = NULL,
  matrix = FALSE,
  ...
)
}
\arguments{
\item{object}{a forest of \code{\link{rforest}} with at least 2 trees, of the survival, competing-risks, regression or
classification family.}

\item{distance}{the distance between trees: \code{"wsv"} (default; it needs no rows and was the best in the simulations
of Laabs et al. 2024), \code{"d0"}, \code{"d1"}, \code{"d2"} or \code{"d1w"}.}

\item{times}{survival and competing-risks forests, distance \code{"d2"}: the times at which the node summaries are taken,
non-negative numbers in the time unit of the data. Default the median of the observed event times. They are also the
times of the estimates in the table of the tree.}

\item{cause}{competing-risks forests: the event type whose cumulative incidence is the node summary of \code{"d2"} and
the estimate of the table. Default 1.}

\item{newdata}{optional data frame of the rows on which the distances \code{"d1"}, \code{"d1w"} and \code{"d2"} are
computed; default the rows the forest was grown on, every tree seeing all of them (the out-of-bag rows differ from tree
to tree and are not used). The distances \code{"wsv"} and \code{"d0"} compare the splits only and ignore the rows.}

\item{matrix}{\code{TRUE}: keep the matrix of the distances between all pairs of trees in the report. Default
\code{FALSE}.}

\item{...}{not used.}
}
\value{
A \code{SurvXRepTree}: the data frame of \code{\link{forest_tree}} for the chosen tree (columns as there) with
  the attribute \code{"representative"}, a list with \code{tree} (its number), \code{distance}, \code{mean_distance}
  (the mean distance of every tree to the others), \code{median_distance}, \code{rows} (the rows used by \code{"d1"},
  \code{"d1w"}, \code{"d2"}), \code{error_tree} and \code{error_forest} (the out-of-bag error measures of the tree and of
  the forest) and, with \code{matrix = TRUE}, \code{dist}. Methods: \code{print()} (the report and the table),
  \code{as.data.frame()}, \code{plot()} and \code{ggplot2::autoplot()} (the figure of \code{\link{forest_tree}}, titled
  as the representative tree with its mean distance and the median of all trees).
}
\description{
Chooses the tree of a forest that is closest to all the other trees, and returns it as the table of
\code{\link{forest_tree}} with a report. The distance between two trees is one of the following (Banerjee et al.
2012, sec. 3; Laabs et al. 2024, sec. 3): \code{"d0"}, the share of the covariates that one tree uses in its splits and
the other does not; \code{"d1"}, the share of the pairs of rows that are in the same terminal node in one tree and in
different nodes in the other; \code{"d1w"}, \code{"d1"} multiplied by \code{"d0"}; \code{"d2"}, the mean squared
difference between the node summaries of the two trees over the rows; \code{"wsv"}, the sum over the covariates of the
squared difference of their usage scores, which weight a split by its depth (Laabs et al. 2024). The representative
tree has the smallest mean distance to the other trees; with equal means the tree with the lowest number is taken.

\strong{Use it when} you want one tree that shows how the forest uses the covariates, for example to draw or to
describe in a paper. The forest may be a survival, competing-risks, regression or classification forest; the report
says how much prediction is lost by using that tree alone.

\strong{Use something else when} you want the forest as a whole (\code{\link{importance}}, \code{\link{min_depth}},
\code{\link{partial_dependence}}), any tree by its number (\code{\link{forest_tree}}) or a single tree grown on all
rows (\code{\link{rforest}} with \code{ntree = 1} and \code{sample = "none"}). The representative tree is a summary of
the forest, not a model that can be reported on its own: its predictions are those of one tree.
}
\details{
The distances are computed in the C++ core, in parallel over the trees (\code{threads} of the forest). The cost of
\code{"d1"}, \code{"d1w"} and \code{"d2"} grows with the square of the number of trees times the number of rows. The
usage score of a covariate \eqn{v} in a tree is \eqn{U(v) = (1 / L) \sum_k 1[s_k = v] / 2^{l_k - 1}}{U(v) = (1/L) sum over
the nodes k split on v of 1/2^(l_k - 1)}, where \eqn{l_k} is the level of node \eqn{k} (root 1) and \eqn{L} the number
of levels with a split (Laabs et al. 2024, sec. 3). Beyond the sources (extensions, project rule 10(c)): an oblique
split counts every covariate of its linear combination, with the full weight of the node; for a competing-risks forest
the node summary of \code{"d2"} is the Aalen-Johansen cumulative incidence of the cause (Banerjee et al. and Laabs et
al. treat binary and continuous outcomes only); a node without estimation rows (no summary) is left out of \code{"d2"}
pair by pair. The report compares the forest and the tree on the out-of-bag measure of the forest (one minus Harrell's C
for survival and competing risks, the mean squared error, the misclassification rate), the tree on the rows that are out
of bag for it.
}
\section{Interpreting the result}{

A mean distance of 0.05 against a median over all trees of 0.08 means that the chosen tree uses the covariates much as
the typical tree does. The distances have no common scale: \code{"d0"} and \code{"d1"} lie between 0 and 1,
\code{"wsv"} and \code{"d2"} do not; compare the mean distance of the tree with the median, the smallest and the largest
over all trees, which the report prints. If the mean distance of the chosen tree is close to the median, the forest has no
tree that stands out as typical. The error line shows the cost: a representative tree with a one-minus-C of 0.32 against
0.28 of the forest gives up 0.04 of the concordance. The error of one tree is measured on its out-of-bag rows only, so
the two numbers are comparable but not on identical rows.
The distances answer different questions. \code{"wsv"}, \code{"d0"} and \code{"d1"} choose the tree that is typical in how it
splits; in a simulation (competing risks) such a tree reproduced the forest's
cumulative incidence no better than a typical tree, whereas the \code{"d2"} tree did far better. If the aim is a tree whose
predictions follow the forest, use \code{"d2"}.
}

\section{Messages and common problems}{

\describe{
  \item{\dQuote{a representative tree needs a forest of at least 2 trees}}{grow more trees (\code{ntree}).}
  \item{\dQuote{representative_tree() works on survival, competing-risks, regression and classification forests; ...}}{
    the family has no node summary that the distances compare.}
  \item{\dQuote{cause must be between 1 and ...}, \dQuote{the forest has one event type: cause must be 1},
    \dQuote{cause applies to competing-risks forests only}}{\code{cause} was given for a forest without such an event
    type.}
  \item{\dQuote{times must be non-negative numbers}}{give times in the time unit of the data.}
  \item{\dQuote{the distance "d1" needs at least 2 rows}}{give \code{newdata} with at least 2 rows.}
  \item{\dQuote{newdata is not used by the distance ...}}{a warning: \code{"wsv"} and \code{"d0"} compare the splits only.}
}
}

\section{Works with}{

\code{print()}, \code{as.data.frame()}, \code{plot()} and \code{ggplot2::autoplot()} of the result, and the arguments of
\code{\link{forest_tree}} for the figure (\code{max_depth}, \code{hide}, texts, colours). It is refused, naming the
reason, for ordinal, multivariate, unsupervised, quantile, pseudo-value and causal forests.
}

\section{Validation}{

The five distances equal their definitions written out in R from the tables of the trees (maximum absolute difference
\eqn{10^{-12}}{1e-12} tested, seven trees, 60 rows); the usage score and \code{"wsv"} reproduce the worked example of
Laabs et al. (2024), \eqn{1/8}{1/8}, and \code{"d0"}, \code{"d1"} the hand examples of Banerjee et al. (2012).
Against \code{timbR} 3.3.4, the implementation of Laabs et al., on the same trees (12 regression and survival forests of 25
trees, 80 rows): \code{"d0"}, \code{"wsv"}, \code{"d1"} and, for regression, \code{"d2"} agree to
\eqn{4.4 \times 10^{-16}}{4.4e-16} and the same tree is chosen in all 42 comparisons; \code{representative_tree()} took between
1/2 and 1/72 of the time (200 and 500 rows, 50 to 200 trees). \code{"d1w"}, and \code{"d2"} for survival and competing-risks
forests, are not offered by \code{timbR}. The competing-risks version is an extension and was checked by simulation.
}

\examples{
set.seed(1)
d <- data.frame(x1 = rnorm(300), x2 = runif(300), g = factor(sample(c("a", "b"), 300, TRUE)))
t1 <- rexp(300, exp(d$x1)); cens <- runif(300, 0, 3)
d$time <- pmin(t1, cens); d$status <- as.integer(t1 <= cens)
f <- rforest(Event(time, status) ~ x1 + x2 + g, d, ntree = 40, nodesize = 30, seed = 1,
  rng = "core")
# the tree closest to all the others; read the mean distance against the median, and the error
# against the forest
r <- representative_tree(f)
r
plot(r)
# another distance: the trees are compared by their predictions at the median event time
representative_tree(f, "d2")
}
\references{
Banerjee M, Ding Y, Noone AM (2012). Identifying representative trees from ensembles. Statistics in Medicine 31:1601-1616.

Laabs BH, Westenberger A, Koenig IR (2024). Identification of representative trees in random forests based on a new tree-based distance measure. Advances in Data Analysis and Classification 18:363-380.

Ishwaran H, Kogalur UB, Blackstone EH, Lauer MS (2008). Random survival forests. Annals of Applied Statistics 2:841-860.

Ishwaran H, Gerds TA, Kogalur UB, Moore RD, Gange SJ, Lau BM (2014). Random survival forests for competing risks. Biostatistics 15:757-773.

All references: \code{sx_references("representative_tree")}.
}
\seealso{
\code{\link{forest_tree}}, \code{\link{rforest}}, \code{\link{importance}}, \code{\link{min_depth}}
}
