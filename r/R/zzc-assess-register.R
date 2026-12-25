# Registry of the sources that assess() can take (item (B) of the plan for assess()).
# assess_register(class, predict) teaches assess() how to obtain the predicted risks of a model class it does not know, once,
# for the session: assess(fit) then behaves as if predict = had been given for it.
.assess_registry <- new.env(parent = emptyenv())

#' Register the predicted risks of a model class for assess()
#'
#' @description
#' \code{assess()} takes models of this package, \code{\link{risk_input}} objects, models of the packages it knows (through
#' \pkg{riskRegression}'s \code{predictRisk()}) and any class with a method \code{predict(object, newdata, times, cause)} that gives the risk. For any other class of model, \code{predict = } can be given in each call; \code{assess_register()}
#' stores that function once for the class, so that \code{assess(fit, ...)}, \code{\link{compare_models}} and \code{\link{model_scan}} work with an object of the class like with any other source.
#' \code{assess_unregister()} removes the entry and \code{assess_registered()} lists the classes registered.
#'
#' \strong{Use it when} models of a class that \code{\link{assess}} does not know (a model of another package or one written
#' by the user) are to be evaluated repeatedly, so that the prediction function need not be given in every call. For a single
#' evaluation, the argument \code{predict} of \code{\link{assess}} is simpler; for predictions already computed,
#' \code{\link{risk_input}}.
#'
#' @param class a class name: the function is used for every object that inherits from it (the first class of the object that is registered wins).
#' @param predict \code{function(object, newdata, times, cause)} that returns the predicted cumulative incidence of \code{cause}: a matrix with one row
#'   per row of \code{newdata} and one column per element of \code{times}, or a vector when there is one time. Arguments the function does not have are not
#'   passed (as for the argument \code{predict} of \code{assess()}); a \code{predict} given in the call of \code{assess()} takes precedence.
#' @param score optional \code{function(object, newdata, cause)} that returns a score that does not depend on the time (a linear predictor), used by the
#'   concordance index; without it the concordance index of this class uses the risk at the first time, with a note.
#' @param replace allow replacing the function of a class that is already registered.
#' @details The registry lasts for the session (it is not saved). A class that \code{assess()} refuses for a stated reason (for example a landmark
#'   supermodel evaluated without \code{landmark = }) cannot be registered around that reason: the refusal comes first.
#' @return \code{assess_register()} and \code{assess_unregister()} return the class names registered, invisibly; \code{assess_registered()} returns them.
#' @seealso \code{\link{assess}}
#' @examples
#' # a model of a class that assess() does not know: a list with a function of the risk
#' toy <- structure(list(rate = 0.2), class = "toy_model")
#' assess_register("toy_model", function(object, newdata, times)
#'   1 - exp(-outer(object$rate * exp(0.5 * newdata$x), times)))
#' set.seed(1); d <- data.frame(x = rnorm(200))
#' tt <- rexp(200, 0.2 * exp(0.5 * d$x)); cc <- runif(200, 0, 8)
#' d$time <- pmin(tt, cc); d$status <- as.integer(tt <= cc)
#' assess(toy, time = "time", status = "status", data = d, times = c(2, 4),
#'        measures = c("brier", "auc"))
#' assess_unregister("toy_model")
#' @export
assess_register <- function(class, predict, score = NULL, replace = FALSE) {
  .sx_check_args()
  if (!is.character(class) || length(class) != 1L || is.na(class) || !nzchar(class)) stop("assess_register(): class must be one class name", call. = FALSE)
  if (!is.function(predict)) stop("assess_register(): predict must be a function(object, newdata, times, cause) that returns the predicted risks", call. = FALSE)
  if (is.null(formals(args(predict)))) stop("assess_register(): predict takes no argument; it must be a function(object, newdata, times, cause)", call. = FALSE)
  if (!is.null(score) && !is.function(score)) stop("assess_register(): score must be NULL or a function(object, newdata, cause)", call. = FALSE)
  if (exists(class, envir = .assess_registry, inherits = FALSE) && !isTRUE(replace))
    stop("assess_register(): the class '", class, "' is already registered; use replace = TRUE to replace it, or assess_unregister() first", call. = FALSE)
  assign(class, list(predict = predict, score = score), envir = .assess_registry)
  invisible(sort(ls(.assess_registry)))
}

#' @rdname assess_register
#' @export
assess_unregister <- function(class) {
  .sx_check_args()
  if (!is.character(class) || length(class) != 1L || is.na(class) || !nzchar(class)) stop("assess_unregister(): class must be one class name", call. = FALSE)
  if (!exists(class, envir = .assess_registry, inherits = FALSE)) stop("assess_unregister(): the class '", class, "' is not registered", call. = FALSE)
  rm(list = class, envir = .assess_registry)
  invisible(sort(ls(.assess_registry)))
}

#' @rdname assess_register
#' @export
assess_registered <- function() sort(ls(.assess_registry))

# the entry of the first class of obj that is registered, or NULL
.assess_registered <- function(obj) {
  for (k in class(obj)) if (exists(k, envir = .assess_registry, inherits = FALSE)) return(get(k, envir = .assess_registry, inherits = FALSE))
  NULL
}
