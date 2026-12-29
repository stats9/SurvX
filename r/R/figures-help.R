#' Figures of the package: editing them and drawing your own
#'
#' @description
#' Every figure of the package is available in two engines with the same content: base graphics (\code{plot()} and
#' functions such as \code{\link{cif_plot}}) and \pkg{ggplot2} (\code{ggplot2::autoplot()}, or \code{engine = "ggplot2"}
#' where the function has that argument). This page states what can be changed in each and how to obtain the numbers that
#' are drawn.
#' @details
#' \subsection{Changing a figure through its arguments}{
#' \code{title}, \code{subtitle}, \code{xlab}, \code{ylab} and \code{caption} (the note under the figure) show the text of
#' the package when not given; a string replaces it and \code{NULL} removes it. The optional layers that a figure has are
#' switched off without computing again, for example \code{legend}, \code{reference}, \code{interval}, \code{shade} or
#' \code{band}. Colours, line widths and line types are arguments (\code{col}, \code{lwd}, \code{lty}) where the help page
#' of the figure lists them. These arguments work in both engines.
#' }
#' \subsection{ggplot2 figures are ordinary ggplot objects}{
#' The result of \code{autoplot()} is a \code{ggplot} object. It is changed with \code{+} like any other: themes, fonts and
#' legend position (\code{ggplot2::theme()}), texts (\code{ggplot2::labs()}), axis ranges
#' (\code{ggplot2::coord_cartesian()}), colours (\code{ggplot2::scale_colour_manual()}), further layers, and it is saved
#' with \code{ggplot2::ggsave()}. This is the recommended way when more is wanted than the arguments offer.
#' }
#' \subsection{Limits of the base figures}{
#' A base figure sets its own margins (and, with several panels, its own layout) to make room for texts, legend and note,
#' and restores the graphical parameters afterwards. Elements added later with \code{lines()}, \code{points()} or
#' \code{text()} are placed at the right data coordinates of the last panel but are not clipped to it, so that for example
#' \code{abline()} may run into the margins. In a figure of several panels only the last panel can be added to.
#'
#' Axis limits are set with \code{xlim} and \code{ylim}, which every base figure accepts; in a figure of several panels
#' they apply to each panel.
#'
#' Some settings of \code{par()} made before the call also act on many base figures: \code{col.lab}, \code{cex.lab} and
#' \code{col.axis} for axis titles and tick labels, \code{col.main} for some titles. The sizes of titles, subtitle, note and
#' legend are set by the package, and not every figure follows every setting. The ggplot2 figure with
#' \code{ggplot2::theme()} controls all of them.
#' }
#' \subsection{The numbers that are drawn}{
#' Three ways lead to them, from the most direct:
#' \enumerate{
#'   \item the result object: \code{as.data.frame()} where it is defined (the help page of the result says so), otherwise
#'     the slots named there (for example \code{x@hazard} of \code{\link{hazard_np}}; \code{\link{cif_data}} for cumulative
#'     incidences);
#'   \item the ggplot object: \code{p$data} and \code{p$layers[[i]]$data} hold the data of the figure and of its
#'     \eqn{i}-th layer, on the original scale of the quantities; the usual columns are \code{x}, \code{y}, \code{lo},
#'     \code{hi}, \code{group} and \code{panel} (they differ between figures, so look at them with \code{str()});
#'   \item \code{ggplot2::layer_data(p, i)}: the same after the scales of the figure have been applied (a log axis gives
#'     logarithms).
#' }
#' With these data the figure can be drawn again with any graphics system.
#' }
#' @seealso \code{\link{SurvX-methods}}, \code{\link{cif_plot}}, \code{\link{km}}.
#' @examples
#' set.seed(1)
#' d <- data.frame(time = rexp(100), status = rbinom(100, 1, 0.7), arm = rep(c("A", "B"), 50))
#' fit <- km(Event(time, status) ~ arm, d)
#' plot(fit, title = "Survival by arm", subtitle = NULL, xlab = "Years")   # texts by argument
#'
#' curve <- as.data.frame(fit)                                             # the numbers drawn
#' a <- curve[curve$group == "A", ]
#' plot(c(0, a$time), c(1, a$surv), type = "s", xlab = "Years", ylab = "Survival")   # drawn by hand
#'
#' if (requireNamespace("ggplot2", quietly = TRUE)) {
#'   p <- ggplot2::autoplot(fit)
#'   print(p + ggplot2::theme_bw() + ggplot2::coord_cartesian(xlim = c(0, 2)))   # an ordinary ggplot
#'   str(p$layers[[1]]$data)                                               # data of the curves
#' }
#' @name SurvX-figures
NULL
