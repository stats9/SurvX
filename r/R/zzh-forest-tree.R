# One tree of a random forest as a table (design note R9_S4_S6_DESIGN.md). The structure and the counts come from the
# C++ core (sc_rf_tree_table, survcore/treerep.hpp; the node estimates from sc_rf_leaf_values): this file decodes the stored split
# descriptions, lays out the table and prints it. No statistic is computed here.

# the covariate levels that go left at a nominal split: bit k of the node's bit set
.rf_tree_levels_left <- function(tr, h, k) {
  words <- tr$level_bits[tr$level_start[h] + 1L + (seq_len(k) - 1L) %/% 32L]
  bit <- (seq_len(k) - 1L) %% 32L
  bitwAnd(bitwShiftR(words, bit), 1L) == 1L
}

# the single tree b of the forest as a one-tree forest (the node arrays sliced; the arrays of coefficients and level sets are shared,
# their offsets are absolute), so that the core works on this tree only
.rf_one_tree <- function(f, b) {
  tr <- f@trees
  i <- tr$tree_start[b] + seq_len(tr$tree_start[b + 1L] - tr$tree_start[b])
  t1 <- tr
  for (k in c("var", "left", "right", "coef_start", "coef_n", "level_start", "cut", "miss", "gain")) t1[[k]] <- tr[[k]][i]
  t1$tree_start <- c(0L, length(i))
  f1 <- f
  f1@trees <- t1; f1@ntree <- 1L
  f1@leaf <- f@leaf[(as.double(seq_len(f@n)) - 1) * f@ntree + b]
  f1@inbag <- f@inbag[(b - 1) * as.double(f@n) + seq_len(f@n)]
  f1
}

# the table of the splits of the one-tree forest f1: one row per node
.rf_tree_splits <- function(f1) {
  tr <- f1@trees
  nm <- colnames(f1@X)
  nn <- length(tr$var)
  var <- tr$var
  fmt <- function(x) format(.sx_signif(x, 4L), trim = TRUE)
  variable <- rep(NA_character_, nn); cut <- rep(NA_real_, nn)
  left_rule <- right_rule <- rep(NA_character_, nn)
  num <- which(var >= 0L & f1@xtype[pmax(var, 0L) + 1L] < 2L)
  if (length(num)) {
    variable[num] <- nm[var[num] + 1L]
    cut[num] <- tr$cut[num]
    left_rule[num] <- paste0(variable[num], " <= ", fmt(tr$cut[num]))
    right_rule[num] <- paste0(variable[num], " > ", fmt(tr$cut[num]))
  }
  for (h in which(var >= 0L & f1@xtype[pmax(var, 0L) + 1L] >= 2L)) {
    j <- var[h] + 1L
    variable[h] <- nm[j]
    lv <- f1@xlevels[[nm[j]]]$levels
    goes <- .rf_tree_levels_left(tr, h, f1@xtype[j])
    left_rule[h] <- paste0(nm[j], " in {", paste(lv[goes], collapse = ", "), "}")
    right_rule[h] <- paste0(nm[j], " in {", paste(lv[!goes], collapse = ", "), "}")
  }
  for (h in which(var == -2L)) {
    s <- tr$coef_start[h] + seq_len(tr$coef_n[h])
    lin <- paste0(fmt(tr$coef_val[s]), " * ", nm[tr$coef_var[s] + 1L], collapse = " + ")
    variable[h] <- "linear combination"
    cut[h] <- tr$cut[h]
    left_rule[h] <- paste0(lin, " <= ", fmt(tr$cut[h]))
    right_rule[h] <- paste0(lin, " > ", fmt(tr$cut[h]))
  }
  left <- ifelse(tr$left >= 0L, tr$left + 1L, NA_integer_)
  right <- ifelse(tr$right >= 0L, tr$right + 1L, NA_integer_)
  branch <- rep(NA_character_, nn)
  branch[left[!is.na(left)]] <- left_rule[!is.na(left)]
  branch[right[!is.na(right)]] <- right_rule[!is.na(right)]
  data.frame(node = seq_len(nn), leaf = var == -1L, variable = variable, split = left_rule, cut = cut, left = left, right = right,
             gain = ifelse(var == -1L, NA_real_, tr$gain), miss_left = ifelse(var == -1L, NA_real_, tr$miss),
             branch = branch, stringsAsFactors = FALSE)
}

#' One tree of a random forest as a table and a figure
#'
#' @description
#' Lists the nodes of one tree stored in a forest of \code{\link{rforest}}: the split of every node, the number of rows
#' and of events that reach it and, for a terminal node, its estimate. For a survival forest the estimate is the
#' Kaplan-Meier survival of the rows that estimate the node, for a competing-risks forest their Aalen-Johansen
#' cumulative incidence of one cause (Ishwaran et al. 2008, 2014), for a regression forest their mean and for a
#' classification forest their class proportions. The counts and estimates come from the same rows and the same code
#' as the predictions of the forest. \code{plot()} and \code{autoplot()} draw the tree.
#'
#' \strong{Use it when} you want to read what one tree of a forest does: which covariates split it, at which values,
#' how many rows and events reach each node and what each terminal node estimates. The data are those of any
#' \code{\link{rforest}} fit of the survival, competing-risks, regression or classification family; for a single tree
#' grown on all rows give \code{ntree = 1} and \code{sample = "none"}.
#'
#' \strong{Use something else when} you want the forest as a whole: which covariates it relies on
#' (\code{\link{importance}}, \code{\link{min_depth}}), the shape of an effect (\code{\link{partial_dependence}}) or the
#' predictions (\code{predict()} of the forest). One tree of a forest is a poor summary of it and changes from tree to
#' tree; it is not a model that can be reported on its own.
#' @param object a forest of \code{\link{rforest}} of the survival, competing-risks, regression or classification
#'   family.
#' @param tree the tree, a whole number from 1 to the number of trees of the forest. Default 1.
#' @param times survival and competing-risks forests: the times at which the estimate of a terminal node is given,
#'   non-negative numbers in the time unit of the data. Default the median of the observed event times (three
#'   significant digits). With several times the table has one column \code{estimate.<time>} for each.
#' @param cause competing-risks forests: the event type whose cumulative incidence is the estimate and whose events
#'   are counted in \code{events_cause}. Default 1. A survival forest has one event type; a regression or classification
#'   forest has none.
#' @param ... not used.
#' @section Editing the figure and drawing it yourself:
#' The texts of the figure are arguments (\code{title}, \code{subtitle}, \code{xlab}, \code{ylab}, \code{caption}; a string
#' replaces the text of the package, \code{NULL} removes it). The ggplot2 figure (\code{ggplot2::autoplot()}, or
#' \code{engine = "ggplot2"} where offered) is an ordinary \code{ggplot} object that is changed with \code{+}, and the
#' numbers drawn are in \code{p$data} and \code{p$layers[[i]]$data}. Every base figure accepts
#' \code{xlim} and \code{ylim}. See \code{\link{SurvX-figures}}, also for what cannot be changed in a base figure.
#' @return A data frame of class \code{SurvXTree} with one row for each node of the tree. The root is node 1 and the daughters
#' of a node have larger numbers than the node. Columns: \code{node}; \code{parent} (\code{NA} for the root);
#' \code{depth} (root 0); \code{leaf} (terminal node); \code{variable} (the covariate of the split, or
#' \code{"linear combination"} for an oblique split); \code{split} (the condition that sends a row to the left daughter,
#' for example \code{x1 <= 0.5} or \code{g in \{a, c\}}; for an oblique split the full combination); \code{cut} (the cut
#' point, \code{NA} for a nominal covariate and a terminal node); \code{left}, \code{right} (the daughters); \code{gain}
#' (the value of the split statistic); \code{miss_left} (the share of the rows with a missing value that goes left);
#' \code{branch} (the condition of the branch that leads to the node); \code{n} (rows that estimate the node, counted with
#' the repeats of the bootstrap or the subsample; with honesty the estimation sample); \code{events} (events of any
#' type, survival families); \code{events_cause} (events of the cause, competing risks); and the estimate of the
#' terminal nodes: \code{estimate} (survival probability, cumulative incidence or mean) or \code{prob.<class>}
#' (classification). Non-terminal nodes have no estimate (\code{NA}). The attribute \code{"curves"} holds the
#' estimate of every terminal node over the time grid of the forest. Methods:
#' \tabular{ll}{
#'   \code{print()} \tab the nodes with their branch, split, counts and estimates\cr
#'   \code{as.data.frame()} \tab the table; \code{what = "curves"} gives the long table node, time, value\cr
#'   \code{plot()}, \code{ggplot2::autoplot()} \tab the figure described below
#' }
#' @section The figure:
#' The tree is drawn from left to right. Each internal node shows the covariate of its split and the number of rows;
#' the condition that a row must satisfy is written on each branch, and the width of the line grows with the share of
#' the rows that take the branch. Terminal nodes stand in one column. Each is a box that holds the estimate of the node
#' over time (survival and competing-risks forests; a dotted line marks the time of the estimate), with a colour strip
#' that gives the estimate at that time (regression and classification: the whole box is coloured), and is labelled with the estimate, the rows and the events. One colour key
#' applies to all terminal nodes and does not change with \code{max_depth}. Arguments of \code{plot()} and
#' \code{autoplot()}: \code{max_depth} (draw down to this depth; deeper subtrees are replaced by an empty box that
#' names the number of terminal nodes it stands for, and the subtitle says so; default all); \code{time} (one of the
#' \code{times} of the table, for the colour and the dotted line; default the first); \code{title}, \code{subtitle},
#' \code{xlab}, \code{ylab}, \code{caption} (default text; a string replaces it; \code{NULL} removes it);
#' \code{hide} (parts left out without computing again: \code{"branches"}, \code{"branch labels"}, \code{"nodes"},
#' \code{"node labels"}, \code{"counts"}, \code{"terminal nodes"}, \code{"estimate colour"}, \code{"curves"},
#' \code{"time marker"}, \code{"terminal labels"}); \code{colors}, \code{linetypes}, \code{linewidth} (the colour of the
#' curves and the line width of the figure). \code{autoplot()} returns an ordinary \code{ggplot} object.
#' @section Interpreting the result:
#' A branch \code{x1 <= 0.53} sends the rows with \code{x1} up to 0.53 to the left; the right branch holds the rest.
#' A terminal node with \code{n = 40}, \code{events = 25} and estimate 0.60 at time 1 means that among the 40 rows that
#' estimate it, the Kaplan-Meier survival at time 1 is 0.60. The numbers are estimates of the rows in the node, not
#' predictions for new subjects: the forest predicts by averaging over all of its trees. A covariate that splits near the
#' root separates the data most strongly in this tree, but the same covariate may be absent from another tree. The
#' estimate of a node with few events is imprecise; read the counts with it. The in-bag rows enter the counts with their
#' repeats, so \code{n} of the root is not the number of subjects unless the forest was grown with \code{sample = "none"}.
#' @section Messages and common problems:
#' \describe{
#'   \item{\dQuote{tree must be between 1 and ...}}{the forest has fewer trees; \code{ntree} of the fit is the limit.}
#'   \item{\dQuote{forest_tree() describes the trees of survival, competing-risks, regression and classification
#'     forests; ...}}{the nodes of this family carry no estimate that is tabulated; \code{predict(fit, type = "leaf")}
#'     gives the terminal node of every row.}
#'   \item{\dQuote{cause must be between 1 and ...}, \dQuote{the forest has one event type: cause must be 1},
#'     \dQuote{cause applies to competing-risks forests only}}{\code{cause} was given for a forest that has no such
#'     event type.}
#'   \item{\dQuote{times must be non-negative numbers}}{give times in the time unit of the data.}
#'   \item{\dQuote{time must be one of the times of the tree: ...}}{in \code{plot()}, \code{time} selects one of the
#'     \code{times} that were given to \code{forest_tree()}.}
#'   \item{\dQuote{hide must name optional parts of this figure: ...}}{a part that the figure does not have (for example
#'     \code{"curves"} for a regression tree or when only subtrees are drawn).}
#' }
#' @section Works with:
#' \code{print()}, \code{as.data.frame()}, \code{plot()} and \code{ggplot2::autoplot()} of the result. The function
#' accepts forests of the survival, competing-risks, regression and classification families; it stops, naming the
#' reason, for ordinal, multivariate, unsupervised, quantile, pseudo-value and causal forests.
#' @section Validation:
#' One regression tree grown on all rows (10 simulated data sets, 952 nodes) against \code{ranger::treeInfo} (ranger
#' 0.18.0): the split covariate and the cut point equal in every node that is split in the same way (largest difference of
#' a cut point 0), the terminal means within \eqn{2 \times 10^{-15}}{2e-15} and the rows of the terminal nodes equal; in one
#' node the two packages split by a different covariate into the same two groups of rows (an exact tie of the criterion).
#' Tests: walking the table reproduces the terminal node of every row of \code{predict(fit, type = "leaf")} for the four
#' families; the estimate of a terminal node of a one-tree forest equals its prediction (survival, cumulative incidence of
#' a cause) to \eqn{10^{-12}}{1e-12}; the counts of the root are the in-bag counts.
#' @references
#' Breiman L (2001). Random forests. Machine Learning 45:5-32.
#'
#' Ishwaran H, Kogalur UB, Blackstone EH, Lauer MS (2008). Random survival forests. Annals of Applied Statistics 2:841-860.
#'
#' Ishwaran H, Gerds TA, Kogalur UB, Moore RD, Gange SJ, Lau BM (2014). Random survival forests for competing risks. Biostatistics 15:757-773.
#'
#' All references: \code{sx_references("forest_tree")}.
#' @seealso \code{\link{rforest}}, \code{\link{importance}}, \code{\link{min_depth}}, \code{\link{partial_dependence}}
#' @examples
#' set.seed(1)
#' d <- data.frame(x1 = rnorm(300), x2 = runif(300), g = factor(sample(c("a", "b"), 300, TRUE)))
#' t1 <- rexp(300, exp(d$x1)); cens <- runif(300, 0, 3)
#' d$time <- pmin(t1, cens); d$status <- as.integer(t1 <= cens)
#' f <- rforest(Event(time, status) ~ x1 + x2 + g, d, ntree = 50, nodesize = 30, seed = 1,
#'   rng = "core")
#' # the second tree: look at the branch and split columns, and at n and the estimate of the terminal
#' # nodes
#' tt <- forest_tree(f, 2)
#' tt
#' # the same tree as a figure: the curve in each box is the node's survival over time
#' plot(tt)
#' # a competing-risks forest: the estimate is the cumulative incidence of the chosen cause
#' d$ev <- ifelse(d$status == 0, 0L, ifelse(d$x2 > 0.5, 1L, 2L))
#' fc <- rforest(Event(time, ev) ~ x1 + x2 + g, d, ntree = 50, nodesize = 30, seed = 1, rng = "core")
#' plot(forest_tree(fc, 1, cause = 2, times = 1), max_depth = 2)
#' @export
forest_tree <- S7::new_generic("forest_tree", "object",
  function(object, tree = 1L, times = NULL, cause = NULL, ...) S7::S7_dispatch())

S7::method(forest_tree, SurvXForest) <- function(object, tree = 1L, times = NULL, cause = NULL, ...) {
  .sx_check_args()
  f <- object
  if (!f@family %in% c("survival", "competing", "regression", "classification"))
    stop("forest_tree() describes the trees of survival, competing-risks, regression and classification forests; the nodes of a ",
         .rf_family_names[[f@family]], " carry no estimate that it can tabulate (use predict(fit, type = \"leaf\") for the terminal nodes)",
         call. = FALSE)
  b <- .rf_count(tree, "tree")
  if (b > f@ntree) stop("tree must be between 1 and ", f@ntree, " (the number of trees of the forest)", call. = FALSE)
  surv <- f@family %in% c("survival", "competing")
  f1 <- .rf_one_tree(f, b)
  tr <- f1@trees
  nn <- length(tr$var)
  sp <- .rf_tree_splits(f1)
  # counts of the members of each node that estimate it (the in-bag rows; with honesty the estimation sample)
  code <- f1@inbag
  honest <- isTRUE(as.logical(f@settings$honesty))
  w <- double(f@n)
  used <- if (honest) .sx_cmp("lt", code, 0) else .sx_cmp("gt", code, 0)
  w[used] <- .sx_ew("abs", code[used])
  if (surv) {
    status <- as.integer(f@status)
    if (f@family == "competing") {
      cause <- if (is.null(cause)) 1L else .rf_count(cause, "cause")
      if (cause > f@ncause) stop("cause must be between 1 and ", f@ncause, call. = FALSE)
    } else {
      if (!is.null(cause) && (length(cause) != 1L || cause != 1)) stop("the forest has one event type: cause must be 1", call. = FALSE)
      cause <- 1L
    }
  } else {
    status <- 0L
    if (!is.null(cause)) stop("cause applies to competing-risks forests only", call. = FALSE)
    if (!is.null(times)) stop("times applies to survival and competing-risks forests only", call. = FALSE)
    cause <- 1L
  }
  r <- do.call(.rf_C, c(list("SX_rf_tree_table"), .rf_args(tr, 1L),
    list(0L, f@n, f1@leaf, w, as.integer(surv), status, as.integer(cause), parent = integer(nn), depth = integer(nn),
         rows = double(nn), ev_all = double(nn), ev_cause = double(nn)), list(.what = "the tree table")))
  out <- cbind(sp[c("node")], data.frame(parent = ifelse(r$parent >= 0L, r$parent + 1L, NA_integer_), depth = r$depth), sp[-1L])
  out$n <- r$rows
  if (surv) {
    out$events <- r$ev_all
    if (f@family == "competing") out$events_cause <- r$ev_cause
  }
  # estimates of the terminal nodes
  grid <- NULL; curves <- NULL; what <- NULL
  if (surv) {
    if (is.null(times)) times <- .sx_signif(.sx_quantile(f@time[f@status > 0L], 0.5), 3L)
    if (!is.numeric(times) || !length(times) || anyNA(times) || any(times < 0)) stop("times must be non-negative numbers", call. = FALSE)
    times <- sort(unique(as.double(times)))
    grid <- sort(unique(c(as.double(f@grid), times)))
    ng <- length(grid)
    at <- match(times, grid)
    if (f@family == "survival") {
      v <- .rf_values(f1, 1L, grid = grid); cols <- seq_len(ng); what <- "survival probability"
    } else {
      v <- .rf_values(f1, 2L, grid = grid); cols <- (cause - 1L) * ng + seq_len(ng)
      what <- paste0("cumulative incidence of cause ", cause)
    }
    M <- matrix(v$value, ncol = v$d, byrow = TRUE)[, cols, drop = FALSE]
    M[is.nan(M)] <- NA_real_
    est <- M[, at, drop = FALSE]
    colnames(est) <- if (length(times) == 1L) "estimate" else paste0("estimate.", format(times, trim = TRUE))
    out <- cbind(out, as.data.frame(est))
    lf <- which(sp$leaf & !is.na(M[, 1L]))
    curves <- data.frame(node = rep(lf, each = ng), time = rep(grid, length(lf)), value = as.vector(t(M[lf, , drop = FALSE])))
  } else {
    v <- .rf_values(f1, 6L)
    M <- matrix(v$value, ncol = v$d, byrow = TRUE)
    M[is.nan(M)] <- NA_real_
    if (f@family == "regression") {
      est <- M[, 1L, drop = FALSE]; colnames(est) <- "estimate"; what <- paste0("mean of ", f@ynames[1L])
    } else {
      est <- M; lv <- f@ylevels[[1L]]
      colnames(est) <- if (length(lv) == ncol(M)) paste0("prob.", lv) else paste0("prob.", seq_len(ncol(M)))
      what <- paste0("class proportions of ", f@ynames[1L])
    }
    out <- cbind(out, as.data.frame(est))
  }
  rownames(out) <- NULL
  class(out) <- c("SurvXTree", "data.frame")
  attr(out, "info") <- list(family = f@family, tree = b, ntree = f@ntree, times = times, cause = if (f@family == "competing") cause,
                            what = what, honest = honest, splitrule = f@splitrule)
  attr(out, "curves") <- curves
  out
}

#' @export
as.data.frame.SurvXTree <- function(x, row.names = NULL, optional = FALSE, what = c("nodes", "curves"), ...) {
  what <- match.arg(what)
  if (what == "curves") {
    cv <- attr(x, "curves")
    if (is.null(cv)) stop("this tree has no curves: they exist for survival and competing-risks forests", call. = FALSE)
    return(cv)
  }
  attr(x, "info") <- NULL; attr(x, "curves") <- NULL; attr(x, "representative") <- NULL
  class(x) <- "data.frame"
  x
}

#' @export
print.SurvXTree <- function(x, ...) {
  i <- attr(x, "info")
  cat("Tree ", i$tree, " of ", i$ntree, " of a ", .rf_family_names[[i$family]], ": ", nrow(x), " nodes, ", sum(x$leaf), " terminal, depth ",
      max(x$depth), "\n", sep = "")
  cat("Estimate: ", i$what, if (!is.null(i$times)) paste0(" at time ", paste(format(i$times, trim = TRUE), collapse = ", ")), "\n", sep = "")
  show <- as.data.frame(x)[c("node", "parent", "depth", "branch", "split", "n", setdiff(names(x), c("node", "parent", "depth", "leaf", "variable", "split", "cut", "left", "right", "gain", "miss_left", "branch", "n")))]
  show$branch[is.na(show$branch)] <- ""
  show$split[is.na(show$split)] <- "(terminal)"
  blank <- function(v, text) { out <- rep("", length(v)); out[!is.na(v)] <- text; out }   # a cell without a value stays empty
  show$parent <- blank(show$parent, as.character(show$parent[!is.na(show$parent)]))
  est <- vapply(show, is.double, logical(1))
  show[est] <- lapply(show[est], function(v) if (all(is.na(v))) blank(v, character()) else blank(v, format(.sx_signif(v[!is.na(v)], 4L))))
  print(show, row.names = FALSE)
  invisible(x)
}

# ----------------------------------------------------------------------------------------------
# figure of a tree (project rule 15; engines and arguments of zzh-forest-plot.R)
# ----------------------------------------------------------------------------------------------
# the text of a branch: the condition without the variable name (the name is written at the node); long sets of levels are shortened
.rf_tree_edge_text <- function(branch, variable) {
  out <- branch
  ok <- !is.na(branch) & !is.na(variable) & startsWith(branch, paste0(variable, " "))
  out[ok] <- substring(branch[ok], nchar(variable[ok]) + 2L)
  long <- !is.na(out) & nchar(out) > 26L
  out[long] <- paste0(substr(out[long], 1L, 23L), "...")
  out
}

.rf_fig_tree <- function(tt, max_depth = NULL, time = NULL) {
  info <- attr(tt, "info")
  nn <- nrow(tt)
  fam <- info$family
  surv <- fam %in% c("survival", "competing")
  if (!is.null(max_depth)) max_depth <- .rf_count(max_depth, "max_depth", min = 0L)
  cut_here <- if (is.null(max_depth)) rep(FALSE, nn) else !tt$leaf & tt$depth == max_depth
  hidden <- if (is.null(max_depth)) rep(FALSE, nn) else tt$depth > max_depth
  endpoint <- (tt$leaf | cut_here) & !hidden
  # estimate column
  est_cols <- grep("^estimate", names(tt), value = TRUE)
  tcol <- 1L
  if (surv && length(info$times) > 1L) {
    if (is.null(time)) time <- info$times[1L]
    tcol <- match(time, info$times)
    if (is.na(tcol)) stop("time must be one of the times of the tree: ", paste(format(info$times, trim = TRUE), collapse = ", "), call. = FALSE)
  } else if (!is.null(time) && surv && !isTRUE(all(time == info$times)))
    stop("time must be one of the times of the tree: ", paste(format(info$times, trim = TRUE), collapse = ", "), call. = FALSE)
  if (fam == "classification") {
    pr <- as.matrix(tt[grep("^prob\\.", names(tt))])
    top <- apply(pr, 1L, function(r) if (all(is.na(r))) NA_integer_ else .sx_which_min(r, max = TRUE))
    est <- ifelse(is.na(top), NA_real_, pr[cbind(seq_len(nn), ifelse(is.na(top), 1L, top))])
  } else est <- tt[[est_cols[tcol]]]
  # positions: leaves in a column on the right, the other nodes at their depth; the leaves are ordered as in the tree
  y <- rep(NA_real_, nn); nleaf_under <- integer(nn); rank <- 0L
  visit <- function(h) {
    if (endpoint[h]) { rank <<- rank + 1L; y[h] <<- .sx_ew("neg", rank); nleaf_under[h] <<- 1L; return(invisible()) }
    visit(tt$left[h]); visit(tt$right[h])
    y[h] <<- .sx_reduce("mean", y[c(tt$left[h], tt$right[h])])
    nleaf_under[h] <<- nleaf_under[tt$left[h]] + nleaf_under[tt$right[h]]
  }
  visit(1L)
  # the number of leaves hidden below a cut node
  full_leaves <- integer(nn)
  for (h in rev(seq_len(nn))) full_leaves[h] <- if (tt$leaf[h]) 1L else full_leaves[tt$left[h]] + full_leaves[tt$right[h]]
  A <- function(x, z) .sx_ew("add", x, z); S <- function(x, z) .sx_ew("sub", x, z)
  M <- function(x, z) .sx_ew("mul", x, z); Dv <- function(x, z) .sx_ew("div", x, z)
  dx <- 1.9; W <- 1.15; H <- 0.8
  inner <- !endpoint & !hidden
  Dm <- if (any(inner)) max(tt$depth[inner]) else 0L
  x0 <- M(Dm + 1L, dx)
  xn <- ifelse(endpoint, x0, M(tt$depth, dx))
  # branches: elbow connectors, the width following the number of rows that take the branch
  child <- which(!is.na(tt$parent) & !hidden)
  par <- tt$parent[child]
  share <- Dv(tt$n[child], tt$n[1L])
  wbin <- ifelse(.sx_cmp("le", share, 1 / 3), 1L, ifelse(.sx_cmp("le", share, 2 / 3), 2L, 3L))
  layers <- list()
  for (k in if (length(child)) 1:3 else integer(0)) {
    ii <- which(wbin == k)
    if (!length(ii)) next
    v <- data.frame(x = xn[par[ii]], y = y[par[ii]], xend = xn[par[ii]], yend = y[child[ii]])
    hz <- data.frame(x = xn[par[ii]], y = y[child[ii]], xend = xn[child[ii]], yend = y[child[ii]])
    layers <- c(layers, list(.fl("seg", rbind(v, hz), "branches", colour = "grey35", lty = 1, size = c(0.45, 0.9, 1.5)[k])))
  }
  if (length(child)) {
    et <- .rf_tree_edge_text(tt$branch[child], tt$variable[par])
    layers <- c(layers, list(.fl("text", data.frame(x = A(xn[par], M(S(xn[child], xn[par]), 0.5)), y = y[child], label = et, pos = 3L),
                                 "branch labels", colour = "grey20", size = 0.9)))
  }
  # internal nodes
  io <- which(inner)
  if (length(io)) layers <- c(layers, list(.fl("point", data.frame(x = xn[io], y = y[io]), "nodes", colour = "grey20", size = 0.9),
    .fl("text", data.frame(x = A(xn[io], 0.06), y = A(y[io], 0.13), label = ifelse(is.na(tt$variable[io]), "", .sx_short(tt$variable[io], 22L)), pos = 4L),
        "node labels", colour = "black", size = 1.05),
    .fl("text", data.frame(x = A(xn[io], 0.06), y = S(y[io], 0.13), label = paste0("n = ", format(tt$n[io], trim = TRUE)), pos = 4L), "counts",
        colour = "grey35", size = 0.8)))
  # terminal boxes
  eo <- which(endpoint)
  xl <- x0; xr <- A(x0, W)
  top <- A(y[eo], H / 2); bot <- S(y[eo], H / 2)
  box <- data.frame(x = c(rep(xl, length(eo)), rep(xl, length(eo)), rep(xl, length(eo)), rep(xr, length(eo))),
                    y = c(bot, top, bot, bot), xend = c(rep(xr, length(eo)), rep(xr, length(eo)), rep(xl, length(eo)), rep(xr, length(eo))),
                    yend = c(bot, top, top, top))
  layers <- c(layers, list(.fl("seg", box, "terminal nodes", colour = "grey35", size = 0.5)))
  hs <- if (surv) 0.2 * H else H   # without curves the whole box is coloured
  withest <- eo[!is.na(est[eo])]
  fill_lab <- NULL
  if (length(withest)) {
    strip <- data.frame(lo_x = rep(xl, length(withest)), hi_x = rep(xr, length(withest)), lo = S(A(y[withest], H / 2), hs),
                        hi = A(y[withest], H / 2), fill = est[withest])
    layers <- c(layers, list(.fl("tile", strip, "estimate colour")))
    fill_lab <- if (fam == "classification") "largest class\nproportion" else if (surv) paste0(if (fam == "survival") "survival probability" else paste0("cumulative incidence\nof cause ", info$cause),
                                                                                              "\nat t = ", format(info$times[tcol], trim = TRUE)) else info$what
  }
  # curves inside the boxes
  cur <- attr(tt, "curves")
  note <- NULL
  if (surv && !is.null(cur) && length(withest)) {
    tmax <- .sx_reduce("max", cur$time)
    vmax <- if (fam == "survival") 1 else max(0.05, .sx_reduce("max", cur$value))
    cur <- cur[cur$node %in% withest, , drop = FALSE]
    start <- if (fam == "survival") 1 else 0
    cx0 <- A(xl, 0.08 * W); cw <- 0.87 * W
    cy0 <- function(h) A(S(y[h], H / 2), 0.07 * H); ch <- H - hs - 0.14 * H
    cc <- do.call(rbind, lapply(withest, function(h) {
      d <- cur[cur$node == h, , drop = FALSE]
      tt0 <- c(0, d$time); vv <- c(start, d$value)
      data.frame(x = A(cx0, M(Dv(tt0, tmax), cw)), y = A(cy0(h), M(Dv(vv, vmax), ch)), group = as.character(h))
    }))
    layers <- c(layers, list(.fl("step", cc, "curves", size = 0.55)))
    t1 <- info$times[tcol]
    mk <- data.frame(x = rep(A(cx0, M(Dv(t1, tmax), cw)), length(withest)), y = cy0(withest), xend = rep(A(cx0, M(Dv(t1, tmax), cw)), length(withest)),
                     yend = A(cy0(withest), ch))
    layers <- c(layers, list(.fl("seg", mk, "time marker", colour = "grey40", lty = 3, size = 0.4)))
    note <- paste0("The curve in each box is the node's ", if (fam == "survival") "Kaplan-Meier survival" else paste0("Aalen-Johansen cumulative incidence of cause ", info$cause),
                   " over time (0 to ", format(.sx_signif(tmax, 3L), trim = TRUE), "), the dotted line marks t = ", format(info$times[tcol], trim = TRUE),
                   " and the colour strip gives the estimate there. ")
  }
  # labels at the right of the boxes
  lab <- vapply(eo, function(h) {
    head <- if (cut_here[h]) paste0("subtree: ", full_leaves[h], " terminal nodes")
            else if (fam == "classification") { pr <- tt[h, grep("^prob\\.", names(tt)), drop = FALSE]
                                                paste0("class ", sub("^prob\\.", "", names(pr)[which.max(unlist(pr))]), " (", format(.sx_signif(max(unlist(pr)), 3L), trim = TRUE), ")") }
            else if (surv) paste0(if (fam == "survival") "S" else "CIF", "(t = ", format(info$times[tcol], trim = TRUE), ") = ", format(.sx_signif(est[h], 3L), trim = TRUE))
            else paste0("mean = ", format(.sx_signif(est[h], 3L), trim = TRUE))
    ev <- if (surv && !cut_here[h]) paste0("\nevents = ", format(if (fam == "competing") tt$events_cause[h] else tt$events[h], trim = TRUE)) else ""
    paste0(head, "\nn = ", format(tt$n[h], trim = TRUE), ev)
  }, "")
  layers <- c(layers, list(.fl("text", data.frame(x = A(xr, 0.05), y = y[eo], label = lab, pos = 4L), "terminal labels", colour = "black", size = 0.9)))
  rep <- attr(tt, "representative")
  ttl <- paste0(if (!is.null(rep)) "Representative tree: tree " else "Tree ", info$tree, " of ", info$ntree)
  sub <- paste0(.rf_family_names[[fam]], ", ", info$splitrule, " splits",
                if (!is.null(rep)) paste0("; mean ", rep$distance_name, " to the other trees ", format(.sx_signif(rep$mean_distance[rep$tree], 3L), trim = TRUE),
                                          " (median of all trees ", format(.sx_signif(rep$median_distance, 3L), trim = TRUE), ")"),
                if (!is.null(max_depth) && any(cut_here)) paste0("; ", sum(cut_here), " subtree", if (sum(cut_here) > 1L) "s", " below depth ", max_depth, " not drawn"))
  cap <- paste0(note, "A row follows the branch whose condition it satisfies; the line width follows the share of rows. n counts the rows that estimate the node",
                if (info$honest) " (the estimation sample)" else " (the in-bag rows, with repeats)", ".")
  fig <- .fig(layers, ttl, sub, "", "", cap, fill_lab = fill_lab)
  fig$axes <- FALSE
  fig$fill_limits <- .rf_range(est[tt$leaf])
  top_y <- A(.sx_reduce("max", y[eo]), 0.75); bot_y <- S(.sx_reduce("min", y[eo]), 0.75)
  fig$ylim <- c(bot_y, top_y)
  fig$xlim <- c(-0.6, A(xr, 2.1 + if (any(cut_here)) 0.5 else 0))
  fig
}

#' @export
plot.SurvXTree <- function(x, max_depth = NULL, time = NULL, title = .sx_auto, subtitle = .sx_auto, xlab = .sx_auto, ylab = .sx_auto,
                           caption = .sx_auto, hide = NULL, colors = NULL, linetypes = NULL, linewidth = 1.6, ...) {
  .rf_show(.rf_fig_tree(x, max_depth, time), "base", title, subtitle, xlab, ylab, caption, hide, colors, linetypes, linewidth, ...)
  invisible(x)
}
S7::method(autoplot, S7::new_S3_class("SurvXTree")) <- function(object, max_depth = NULL, time = NULL, title = .sx_auto, subtitle = .sx_auto,
                                                                  xlab = .sx_auto, ylab = .sx_auto, caption = .sx_auto, hide = NULL,
                                                                  colors = NULL, linetypes = NULL, linewidth = 1.6, ...)
  .rf_show(.rf_fig_tree(object, max_depth, time), "gg", title, subtitle, xlab, ylab, caption, hide, colors, linetypes, linewidth)

# ----------------------------------------------------------------------------------------------
# the representative tree (design note R9_S4_S6_DESIGN.md; core survcore/treerep.hpp)
# ----------------------------------------------------------------------------------------------
.rf_tree_distances <- c(wsv = 4L, d0 = 0L, d1 = 1L, d2 = 2L, d1w = 3L)
.rf_tree_distance_names <- c(wsv = "weighted splitting-variable distance", d0 = "splitting-variable distance (d0)",
                             d1 = "co-membership distance (d1)", d2 = "prediction distance (d2)", d1w = "weighted co-membership distance")

#' The representative tree of a random forest
#'
#' @description
#' Chooses the tree of a forest that is closest to all the other trees, and returns it as the table of
#' \code{\link{forest_tree}} with a report. The distance between two trees is one of the following (Banerjee et al.
#' 2012, sec. 3; Laabs et al. 2024, sec. 3): \code{"d0"}, the share of the covariates that one tree uses in its splits and
#' the other does not; \code{"d1"}, the share of the pairs of rows that are in the same terminal node in one tree and in
#' different nodes in the other; \code{"d1w"}, \code{"d1"} multiplied by \code{"d0"}; \code{"d2"}, the mean squared
#' difference between the node summaries of the two trees over the rows; \code{"wsv"}, the sum over the covariates of the
#' squared difference of their usage scores, which weight a split by its depth (Laabs et al. 2024). The representative
#' tree has the smallest mean distance to the other trees; with equal means the tree with the lowest number is taken.
#'
#' \strong{Use it when} you want one tree that shows how the forest uses the covariates, for example to draw or to
#' describe in a paper. The forest may be a survival, competing-risks, regression or classification forest; the report
#' says how much prediction is lost by using that tree alone.
#'
#' \strong{Use something else when} you want the forest as a whole (\code{\link{importance}}, \code{\link{min_depth}},
#' \code{\link{partial_dependence}}), any tree by its number (\code{\link{forest_tree}}) or a single tree grown on all
#' rows (\code{\link{rforest}} with \code{ntree = 1} and \code{sample = "none"}). The representative tree is a summary of
#' the forest, not a model that can be reported on its own: its predictions are those of one tree.
#' @param object a forest of \code{\link{rforest}} with at least 2 trees, of the survival, competing-risks, regression or
#'   classification family.
#' @param distance the distance between trees: \code{"wsv"} (default; it needs no rows and was the best in the simulations
#'   of Laabs et al. 2024), \code{"d0"}, \code{"d1"}, \code{"d2"} or \code{"d1w"}.
#' @param times survival and competing-risks forests, distance \code{"d2"}: the times at which the node summaries are taken,
#'   non-negative numbers in the time unit of the data. Default the median of the observed event times. They are also the
#'   times of the estimates in the table of the tree.
#' @param cause competing-risks forests: the event type whose cumulative incidence is the node summary of \code{"d2"} and
#'   the estimate of the table. Default 1.
#' @param newdata optional data frame of the rows on which the distances \code{"d1"}, \code{"d1w"} and \code{"d2"} are
#'   computed; default the rows the forest was grown on, every tree seeing all of them (the out-of-bag rows differ from tree
#'   to tree and are not used). The distances \code{"wsv"} and \code{"d0"} compare the splits only and ignore the rows.
#' @param matrix \code{TRUE}: keep the matrix of the distances between all pairs of trees in the report. Default
#'   \code{FALSE}.
#' @param ... not used.
#' @details
#' The distances are computed in the C++ core, in parallel over the trees (\code{threads} of the forest). The cost of
#' \code{"d1"}, \code{"d1w"} and \code{"d2"} grows with the square of the number of trees times the number of rows. The
#' usage score of a covariate \eqn{v} in a tree is \eqn{U(v) = (1 / L) \sum_k 1[s_k = v] / 2^{l_k - 1}}{U(v) = (1/L) sum over
#' the nodes k split on v of 1/2^(l_k - 1)}, where \eqn{l_k} is the level of node \eqn{k} (root 1) and \eqn{L} the number
#' of levels with a split (Laabs et al. 2024, sec. 3). Beyond the sources (extensions, project rule 10(c)): an oblique
#' split counts every covariate of its linear combination, with the full weight of the node; for a competing-risks forest
#' the node summary of \code{"d2"} is the Aalen-Johansen cumulative incidence of the cause (Banerjee et al. and Laabs et
#' al. treat binary and continuous outcomes only); a node without estimation rows (no summary) is left out of \code{"d2"}
#' pair by pair. The report compares the forest and the tree on the out-of-bag measure of the forest (one minus Harrell's C
#' for survival and competing risks, the mean squared error, the misclassification rate), the tree on the rows that are out
#' of bag for it.
#' @return A \code{SurvXRepTree}: the data frame of \code{\link{forest_tree}} for the chosen tree (columns as there) with
#'   the attribute \code{"representative"}, a list with \code{tree} (its number), \code{distance}, \code{mean_distance}
#'   (the mean distance of every tree to the others), \code{median_distance}, \code{rows} (the rows used by \code{"d1"},
#'   \code{"d1w"}, \code{"d2"}), \code{error_tree} and \code{error_forest} (the out-of-bag error measures of the tree and of
#'   the forest) and, with \code{matrix = TRUE}, \code{dist}. Methods: \code{print()} (the report and the table),
#'   \code{as.data.frame()}, \code{plot()} and \code{ggplot2::autoplot()} (the figure of \code{\link{forest_tree}}, titled
#'   as the representative tree with its mean distance and the median of all trees).
#' @section Interpreting the result:
#' A mean distance of 0.05 against a median over all trees of 0.08 means that the chosen tree uses the covariates much as
#' the typical tree does. The distances have no common scale: \code{"d0"} and \code{"d1"} lie between 0 and 1,
#' \code{"wsv"} and \code{"d2"} do not; compare the mean distance of the tree with the median, the smallest and the largest
#' over all trees, which the report prints. If the mean distance of the chosen tree is close to the median, the forest has no
#' tree that stands out as typical. The error line shows the cost: a representative tree with a one-minus-C of 0.32 against
#' 0.28 of the forest gives up 0.04 of the concordance. The error of one tree is measured on its out-of-bag rows only, so
#' the two numbers are comparable but not on identical rows.
#' The distances answer different questions. \code{"wsv"}, \code{"d0"} and \code{"d1"} choose the tree that is typical in how it
#' splits; in a simulation (competing risks) such a tree reproduced the forest's
#' cumulative incidence no better than a typical tree, whereas the \code{"d2"} tree did far better. If the aim is a tree whose
#' predictions follow the forest, use \code{"d2"}.
#' @section Messages and common problems:
#' \describe{
#'   \item{\dQuote{a representative tree needs a forest of at least 2 trees}}{grow more trees (\code{ntree}).}
#'   \item{\dQuote{representative_tree() works on survival, competing-risks, regression and classification forests; ...}}{
#'     the family has no node summary that the distances compare.}
#'   \item{\dQuote{cause must be between 1 and ...}, \dQuote{the forest has one event type: cause must be 1},
#'     \dQuote{cause applies to competing-risks forests only}}{\code{cause} was given for a forest without such an event
#'     type.}
#'   \item{\dQuote{times must be non-negative numbers}}{give times in the time unit of the data.}
#'   \item{\dQuote{the distance "d1" needs at least 2 rows}}{give \code{newdata} with at least 2 rows.}
#'   \item{\dQuote{newdata is not used by the distance ...}}{a warning: \code{"wsv"} and \code{"d0"} compare the splits only.}
#' }
#' @section Works with:
#' \code{print()}, \code{as.data.frame()}, \code{plot()} and \code{ggplot2::autoplot()} of the result, and the arguments of
#' \code{\link{forest_tree}} for the figure (\code{max_depth}, \code{hide}, texts, colours). It is refused, naming the
#' reason, for ordinal, multivariate, unsupervised, quantile, pseudo-value and causal forests.
#' @section Validation:
#' The five distances equal their definitions written out in R from the tables of the trees (maximum absolute difference
#' \eqn{10^{-12}}{1e-12} tested, seven trees, 60 rows); the usage score and \code{"wsv"} reproduce the worked example of
#' Laabs et al. (2024), \eqn{1/8}{1/8}, and \code{"d0"}, \code{"d1"} the hand examples of Banerjee et al. (2012).
#' Against \code{timbR} 3.3.4, the implementation of Laabs et al., on the same trees (12 regression and survival forests of 25
#' trees, 80 rows): \code{"d0"}, \code{"wsv"}, \code{"d1"} and, for regression, \code{"d2"} agree to
#' \eqn{4.4 \times 10^{-16}}{4.4e-16} and the same tree is chosen in all 42 comparisons; \code{representative_tree()} took between
#' 1/2 and 1/72 of the time (200 and 500 rows, 50 to 200 trees). \code{"d1w"}, and \code{"d2"} for survival and competing-risks
#' forests, are not offered by \code{timbR}. The competing-risks version is an extension and was checked by simulation.
#' @references
#' Banerjee M, Ding Y, Noone AM (2012). Identifying representative trees from ensembles. Statistics in Medicine 31:1601-1616.
#'
#' Laabs BH, Westenberger A, Koenig IR (2024). Identification of representative trees in random forests based on a new tree-based distance measure. Advances in Data Analysis and Classification 18:363-380.
#'
#' Ishwaran H, Kogalur UB, Blackstone EH, Lauer MS (2008). Random survival forests. Annals of Applied Statistics 2:841-860.
#'
#' Ishwaran H, Gerds TA, Kogalur UB, Moore RD, Gange SJ, Lau BM (2014). Random survival forests for competing risks. Biostatistics 15:757-773.
#'
#' All references: \code{sx_references("representative_tree")}.
#' @seealso \code{\link{forest_tree}}, \code{\link{rforest}}, \code{\link{importance}}, \code{\link{min_depth}}
#' @examples
#' set.seed(1)
#' d <- data.frame(x1 = rnorm(300), x2 = runif(300), g = factor(sample(c("a", "b"), 300, TRUE)))
#' t1 <- rexp(300, exp(d$x1)); cens <- runif(300, 0, 3)
#' d$time <- pmin(t1, cens); d$status <- as.integer(t1 <= cens)
#' f <- rforest(Event(time, status) ~ x1 + x2 + g, d, ntree = 40, nodesize = 30, seed = 1,
#'   rng = "core")
#' # the tree closest to all the others; read the mean distance against the median, and the error
#' # against the forest
#' r <- representative_tree(f)
#' r
#' plot(r)
#' # another distance: the trees are compared by their predictions at the median event time
#' representative_tree(f, "d2")
#' @export
representative_tree <- S7::new_generic("representative_tree", "object",
  function(object, distance = c("wsv", "d0", "d1", "d2", "d1w"), times = NULL, cause = NULL, newdata = NULL, matrix = FALSE, ...) S7::S7_dispatch())

S7::method(representative_tree, SurvXForest) <- function(object, distance = c("wsv", "d0", "d1", "d2", "d1w"), times = NULL, cause = NULL,
                                                         newdata = NULL, matrix = FALSE, ...) {
  .sx_check_args()
  f <- object
  if (!f@family %in% c("survival", "competing", "regression", "classification"))
    stop("representative_tree() works on survival, competing-risks, regression and classification forests; the trees of a ",
         .rf_family_names[[f@family]], " have no node summary that its distances compare", call. = FALSE)
  distance <- match.arg(distance)
  if (f@ntree < 2L) stop("a representative tree needs a forest of at least 2 trees", call. = FALSE)
  if (!is.logical(matrix) || length(matrix) != 1L || is.na(matrix)) stop("matrix must be TRUE or FALSE", call. = FALSE)
  type <- .rf_tree_distances[[distance]]
  surv <- f@family %in% c("survival", "competing")
  if (surv) {
    if (f@family == "competing") {
      cause <- if (is.null(cause)) 1L else .rf_count(cause, "cause")
      if (cause > f@ncause) stop("cause must be between 1 and ", f@ncause, call. = FALSE)
    } else if (!is.null(cause) && (length(cause) != 1L || cause != 1)) stop("the forest has one event type: cause must be 1", call. = FALSE)
    if (is.null(times)) times <- .sx_signif(.sx_quantile(f@time[f@status > 0L], 0.5), 3L)
    if (!is.numeric(times) || !length(times) || anyNA(times) || any(times < 0)) stop("times must be non-negative numbers", call. = FALSE)
    times <- sort(unique(as.double(times)))
  } else {
    if (!is.null(cause)) stop("cause applies to competing-risks forests only", call. = FALSE)
    if (!is.null(times)) stop("times applies to survival and competing-risks forests only", call. = FALSE)
  }
  # rows on which the trees are compared: the training rows, or newdata
  if (is.null(newdata)) { leaf <- f@leaf; m <- f@n }
  else {
    if (distance %in% c("wsv", "d0")) warning("newdata is not used by the distance \"", distance, "\", which compares the splits only", call. = FALSE)
    X <- .rf_newX(f, newdata); m <- nrow(X)
    leaf <- .rf_apply(f@trees, f@ntree, X, f@xtype, f@settings$threads)
  }
  if (type %in% c(1L, 3L) && m < 2L) stop("the distance \"", distance, "\" needs at least 2 rows", call. = FALSE)
  pred <- NULL; d <- 1L
  if (type == 2L) {
    if (surv) {
      ng <- length(times)
      if (f@family == "survival") v <- .rf_values(f, 1L, grid = times)
      else {
        v <- .rf_values(f, 2L, grid = times)
        v <- list(value = .rm(matrix(v$value, ncol = v$d, byrow = TRUE)[, (cause - 1L) * ng + seq_len(ng), drop = FALSE]), d = ng)
      }
    } else v <- .rf_values(f, 6L)
    d <- v$d
    pred <- .rf_average(f, v, leaf, m, oob = FALSE, tree = TRUE)$tree
  }
  p <- ncol(f@X)
  r <- do.call(.rf_C, c(list("SX_rf_tree_distance"), .rf_args(f@trees, f@ntree),
    list(as.integer(type), as.integer(p), as.integer(m), as.integer(type %in% c(1L, 3L)), as.integer(leaf), as.integer(m), as.integer(d),
         as.integer(!is.null(pred)), if (is.null(pred)) double(1) else pred, as.integer(f@settings$threads),
         dist = double(as.double(f@ntree) * f@ntree)), list(.what = "the distances between trees")))
  dist <- r$dist
  q <- .rf_C("SX_rf_representative", f@ntree, dist, mean = double(f@ntree), best = integer(1), .what = "the representative tree")
  b <- q$best + 1L
  mean_distance <- q$mean; mean_distance[is.nan(mean_distance)] <- NA_real_
  tt <- forest_tree(f, b, times = times, cause = cause)
  # error of the forest and of this tree on the rows that are out of bag for it (the measure of the forest, 1 - C, mean squared error, ...)
  f1 <- .rf_one_tree(f, b)
  est <- .rf_main(f1)
  if (f@family == "classification") est$value <- .rf_decide(f, est$value)
  one <- .rf_average(f1, est, f1@leaf, f@n, oob = TRUE)$out
  err_tree <- .rf_error_value(f, one)
  err_forest <- f@error[names(err_tree)]
  rep <- list(tree = b, distance = distance, distance_name = .rf_tree_distance_names[[distance]], mean_distance = mean_distance,
              median_distance = .sx_quantile(mean_distance[!is.na(mean_distance)], 0.5), rows = m, times = if (surv) times, cause = cause,
              error_tree = err_tree, error_forest = err_forest, dist = if (matrix) matrix(dist, f@ntree, byrow = TRUE))
  attr(tt, "representative") <- rep
  class(tt) <- c("SurvXRepTree", class(tt))
  tt
}

#' @export
print.SurvXRepTree <- function(x, ...) {
  r <- attr(x, "representative")
  i <- attr(x, "info")
  cat("Representative tree: tree ", r$tree, " of ", i$ntree, "\n", sep = "")
  cat("Distance: ", r$distance_name, if (r$distance %in% c("d1", "d2", "d1w")) paste0(", on ", r$rows, " rows"), "\n", sep = "")
  cat("Mean distance to the other trees: ", format(.sx_signif(r$mean_distance[r$tree], 4L), trim = TRUE), "; median over all trees ",
      format(.sx_signif(r$median_distance, 4L), trim = TRUE), "; smallest ", format(.sx_signif(.sx_reduce("min", r$mean_distance, na.rm = TRUE), 4L), trim = TRUE),
      ", largest ", format(.sx_signif(.sx_reduce("max", r$mean_distance, na.rm = TRUE), 4L), trim = TRUE), "\n", sep = "")
  for (k in seq_along(r$error_tree))
    cat("Out-of-bag ", names(r$error_tree)[k], ": this tree ", format(.sx_signif(r$error_tree[k], 4L), trim = TRUE), ", forest ",
        format(.sx_signif(r$error_forest[k], 4L), trim = TRUE), "\n", sep = "")
  cat("\n")
  y <- x; class(y) <- setdiff(class(y), "SurvXRepTree")
  print(y)
  invisible(x)
}
