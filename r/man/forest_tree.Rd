\name{forest_tree}
\alias{forest_tree}
\title{One tree of a random forest as a table and a figure}
\usage{
forest_tree(object, tree = 1L, times = NULL, cause = NULL, ...)
}
\arguments{
\item{object}{a forest of \code{\link{rforest}} of the survival, competing-risks, regression or classification
family.}

\item{tree}{the tree, a whole number from 1 to the number of trees of the forest. Default 1.}

\item{times}{survival and competing-risks forests: the times at which the estimate of a terminal node is given,
non-negative numbers in the time unit of the data. Default the median of the observed event times (three
significant digits). With several times the table has one column \code{estimate.<time>} for each.}

\item{cause}{competing-risks forests: the event type whose cumulative incidence is the estimate and whose events
are counted in \code{events_cause}. Default 1. A survival forest has one event type; a regression or classification
forest has none.}

\item{...}{not used.}
}
\value{
A data frame of class \code{SurvXTree} with one row for each node of the tree. The root is node 1 and the daughters
of a node have larger numbers than the node. Columns: \code{node}; \code{parent} (\code{NA} for the root);
\code{depth} (root 0); \code{leaf} (terminal node); \code{variable} (the covariate of the split, or
\code{"linear combination"} for an oblique split); \code{split} (the condition that sends a row to the left daughter,
for example \code{x1 <= 0.5} or \code{g in \{a, c\}}; for an oblique split the full combination); \code{cut} (the cut
point, \code{NA} for a nominal covariate and a terminal node); \code{left}, \code{right} (the daughters); \code{gain}
(the value of the split statistic); \code{miss_left} (the share of the rows with a missing value that goes left);
\code{branch} (the condition of the branch that leads to the node); \code{n} (rows that estimate the node, counted with
the repeats of the bootstrap or the subsample; with honesty the estimation sample); \code{events} (events of any
type, survival families); \code{events_cause} (events of the cause, competing risks); and the estimate of the
terminal nodes: \code{estimate} (survival probability, cumulative incidence or mean) or \code{prob.<class>}
(classification). Non-terminal nodes have no estimate (\code{NA}). The attribute \code{"curves"} holds the
estimate of every terminal node over the time grid of the forest. Methods:
\tabular{ll}{
  \code{print()} \tab the nodes with their branch, split, counts and estimates\cr
  \code{as.data.frame()} \tab the table; \code{what = "curves"} gives the long table node, time, value\cr
  \code{plot()}, \code{ggplot2::autoplot()} \tab the figure described below
}
}
\description{
Lists the nodes of one tree stored in a forest of \code{\link{rforest}}: the split of every node, the number of rows
and of events that reach it and, for a terminal node, its estimate. For a survival forest the estimate is the
Kaplan-Meier survival of the rows that estimate the node, for a competing-risks forest their Aalen-Johansen
cumulative incidence of one cause (Ishwaran et al. 2008, 2014), for a regression forest their mean and for a
classification forest their class proportions. The counts and estimates come from the same rows and the same code
as the predictions of the forest. \code{plot()} and \code{autoplot()} draw the tree.

\strong{Use it when} you want to read what one tree of a forest does: which covariates split it, at which values,
how many rows and events reach each node and what each terminal node estimates. The data are those of any
\code{\link{rforest}} fit of the survival, competing-risks, regression or classification family; for a single tree
grown on all rows give \code{ntree = 1} and \code{sample = "none"}.

\strong{Use something else when} you want the forest as a whole: which covariates it relies on
(\code{\link{importance}}, \code{\link{min_depth}}), the shape of an effect (\code{\link{partial_dependence}}) or the
predictions (\code{predict()} of the forest). One tree of a forest is a poor summary of it and changes from tree to
tree; it is not a model that can be reported on its own.
}
\section{Editing the figure and drawing it yourself}{

The texts of the figure are arguments (\code{title}, \code{subtitle}, \code{xlab}, \code{ylab}, \code{caption}; a string
replaces the text of the package, \code{NULL} removes it). The ggplot2 figure (\code{ggplot2::autoplot()}, or
\code{engine = "ggplot2"} where offered) is an ordinary \code{ggplot} object that is changed with \code{+}, and the
numbers drawn are in \code{p$data} and \code{p$layers[[i]]$data}. Every base figure accepts
\code{xlim} and \code{ylim}. See \code{\link{SurvX-figures}}, also for what cannot be changed in a base figure.
}

\section{The figure}{

The tree is drawn from left to right. Each internal node shows the covariate of its split and the number of rows;
the condition that a row must satisfy is written on each branch, and the width of the line grows with the share of
the rows that take the branch. Terminal nodes stand in one column. Each is a box that holds the estimate of the node
over time (survival and competing-risks forests; a dotted line marks the time of the estimate), with a colour strip
that gives the estimate at that time (regression and classification: the whole box is coloured), and is labelled with the estimate, the rows and the events. One colour key
applies to all terminal nodes and does not change with \code{max_depth}. Arguments of \code{plot()} and
\code{autoplot()}: \code{max_depth} (draw down to this depth; deeper subtrees are replaced by an empty box that
names the number of terminal nodes it stands for, and the subtitle says so; default all); \code{time} (one of the
\code{times} of the table, for the colour and the dotted line; default the first); \code{title}, \code{subtitle},
\code{xlab}, \code{ylab}, \code{caption} (default text; a string replaces it; \code{NULL} removes it);
\code{hide} (parts left out without computing again: \code{"branches"}, \code{"branch labels"}, \code{"nodes"},
\code{"node labels"}, \code{"counts"}, \code{"terminal nodes"}, \code{"estimate colour"}, \code{"curves"},
\code{"time marker"}, \code{"terminal labels"}); \code{colors}, \code{linetypes}, \code{linewidth} (the colour of the
curves and the line width of the figure). \code{autoplot()} returns an ordinary \code{ggplot} object.
}

\section{Interpreting the result}{

A branch \code{x1 <= 0.53} sends the rows with \code{x1} up to 0.53 to the left; the right branch holds the rest.
A terminal node with \code{n = 40}, \code{events = 25} and estimate 0.60 at time 1 means that among the 40 rows that
estimate it, the Kaplan-Meier survival at time 1 is 0.60. The numbers are estimates of the rows in the node, not
predictions for new subjects: the forest predicts by averaging over all of its trees. A covariate that splits near the
root separates the data most strongly in this tree, but the same covariate may be absent from another tree. The
estimate of a node with few events is imprecise; read the counts with it. The in-bag rows enter the counts with their
repeats, so \code{n} of the root is not the number of subjects unless the forest was grown with \code{sample = "none"}.
}

\section{Messages and common problems}{

\describe{
  \item{\dQuote{tree must be between 1 and ...}}{the forest has fewer trees; \code{ntree} of the fit is the limit.}
  \item{\dQuote{forest_tree() describes the trees of survival, competing-risks, regression and classification
    forests; ...}}{the nodes of this family carry no estimate that is tabulated; \code{predict(fit, type = "leaf")}
    gives the terminal node of every row.}
  \item{\dQuote{cause must be between 1 and ...}, \dQuote{the forest has one event type: cause must be 1},
    \dQuote{cause applies to competing-risks forests only}}{\code{cause} was given for a forest that has no such
    event type.}
  \item{\dQuote{times must be non-negative numbers}}{give times in the time unit of the data.}
  \item{\dQuote{time must be one of the times of the tree: ...}}{in \code{plot()}, \code{time} selects one of the
    \code{times} that were given to \code{forest_tree()}.}
  \item{\dQuote{hide must name optional parts of this figure: ...}}{a part that the figure does not have (for example
    \code{"curves"} for a regression tree or when only subtrees are drawn).}
}
}

\section{Works with}{

\code{print()}, \code{as.data.frame()}, \code{plot()} and \code{ggplot2::autoplot()} of the result. The function
accepts forests of the survival, competing-risks, regression and classification families; it stops, naming the
reason, for ordinal, multivariate, unsupervised, quantile, pseudo-value and causal forests.
}

\section{Validation}{

One regression tree grown on all rows (10 simulated data sets, 952 nodes) against \code{ranger::treeInfo} (ranger
0.18.0): the split covariate and the cut point equal in every node that is split in the same way (largest difference of
a cut point 0), the terminal means within \eqn{2 \times 10^{-15}}{2e-15} and the rows of the terminal nodes equal; in one
node the two packages split by a different covariate into the same two groups of rows (an exact tie of the criterion).
Tests: walking the table reproduces the terminal node of every row of \code{predict(fit, type = "leaf")} for the four
families; the estimate of a terminal node of a one-tree forest equals its prediction (survival, cumulative incidence of
a cause) to \eqn{10^{-12}}{1e-12}; the counts of the root are the in-bag counts.
}

\examples{
set.seed(1)
d <- data.frame(x1 = rnorm(300), x2 = runif(300), g = factor(sample(c("a", "b"), 300, TRUE)))
t1 <- rexp(300, exp(d$x1)); cens <- runif(300, 0, 3)
d$time <- pmin(t1, cens); d$status <- as.integer(t1 <= cens)
f <- rforest(Event(time, status) ~ x1 + x2 + g, d, ntree = 50, nodesize = 30, seed = 1,
  rng = "core")
# the second tree: look at the branch and split columns, and at n and the estimate of the terminal
# nodes
tt <- forest_tree(f, 2)
tt
# the same tree as a figure: the curve in each box is the node's survival over time
plot(tt)
# a competing-risks forest: the estimate is the cumulative incidence of the chosen cause
d$ev <- ifelse(d$status == 0, 0L, ifelse(d$x2 > 0.5, 1L, 2L))
fc <- rforest(Event(time, ev) ~ x1 + x2 + g, d, ntree = 50, nodesize = 30, seed = 1, rng = "core")
plot(forest_tree(fc, 1, cause = 2, times = 1), max_depth = 2)
}
\references{
Breiman L (2001). Random forests. Machine Learning 45:5-32.

Ishwaran H, Kogalur UB, Blackstone EH, Lauer MS (2008). Random survival forests. Annals of Applied Statistics 2:841-860.

Ishwaran H, Gerds TA, Kogalur UB, Moore RD, Gange SJ, Lau BM (2014). Random survival forests for competing risks. Biostatistics 15:757-773.

All references: \code{sx_references("forest_tree")}.
}
\seealso{
\code{\link{rforest}}, \code{\link{importance}}, \code{\link{min_depth}}, \code{\link{partial_dependence}}
}
