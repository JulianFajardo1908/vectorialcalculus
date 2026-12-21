#' Evaluate a field, a curve or a surface
#'
#' `vc_evaluate()` computes the value of an object at one or several points.
#' With one point it returns a number (scalar field) or a named vector (vector
#' field, curve, surface). With several points (a matrix with one point per
#' row, a data frame, or a vector of values for one-variable objects) it
#' returns a data frame with the coordinates of each point and its value,
#' ready for tables and plots.
#'
#' Points outside the domain, or where the function is not finite, are an
#' error that names the point.
#'
#' @param x A `vc_scalar_field`, `vc_vector_field`, `vc_curve`, `vc_surface`,
#'   or a plain R function (it is wrapped with [vc_scalar_field()] or
#'   [vc_vector_field()]).
#' @param at A point, a matrix or data frame of points, or a vector of values
#'   of `t` (curves) or `x` (one-variable fields).
#' @param ... Unused.
#' @return A number, a named numeric vector, or a data frame.
#' @examples
#' f <- vc_scalar_field(\(x, y) x^2 + y^2)
#' f |> vc_evaluate(at = c(1, 2))
#' f |> vc_evaluate(at = expand.grid(x = 0:1, y = 0:2))
#'
#' (\(x) x^2) |> vc_evaluate(at = 1:3)
#'
#' F <- vc_vector_field(\(x, y) c(-y, x))
#' F |> vc_evaluate(at = c(1, 0))
#' @export
vc_evaluate <- function(x, at, ...) UseMethod("vc_evaluate")

#' @export
vc_evaluate.function <- function(x, at, ...) vc_evaluate(.vc3_as_field(x), at, ...)

#' @export
vc_evaluate.default <- function(x, at, ...) {
  .vc3_stop("No s\u00e9 evaluar un objeto de clase '%s'.",
            "Cannot evaluate an object of class '%s'.", class(x)[1])
}

#' @export
vc_evaluate.vc_object <- function(x, at, ...) {
  if (missing(at)) {
    .vc3_stop("Falta 'at': el punto donde evaluar.", "Missing 'at': the point to evaluate at.")
  }
  pts <- .vc3_points(at, x$vars)
  values <- .vc3_eval_points(x, pts$points)
  scalar <- inherits(x, "vc_scalar_field")
  if (pts$single) {
    v <- values[1, ]
    if (scalar) return(unname(v))
    return(v)
  }
  out <- as.data.frame(pts$points)
  if (scalar) {
    out$value <- values[, 1]
  } else {
    out <- cbind(out, as.data.frame(values))
  }
  out
}

# Evaluate the object row by row, checking the domain and the values.
.vc3_eval_points <- function(obj, P) {
  k <- nrow(P)
  expected <- if (inherits(obj, "vc_scalar_field")) 1L else obj$m
  out <- NULL
  for (i in seq_len(k)) {
    p <- P[i, ]
    names(p) <- obj$vars
    if (!isTRUE(.vc3_in_domain(obj, p))) {
      where <- if (inherits(obj, "vc_curve")) {
        .vc3_txt("del intervalo del par\u00e1metro %s", "the parameter interval %s",
                 .vc3_lim(obj$t_range))
      } else {
        .vc3_txt("del dominio de %s", "the domain of %s", obj$symbol)
      }
      .vc3_stop("El punto %s est\u00e1 fuera %s.", "The point %s is outside %s.",
                .vc3_format_point(p), where)
    }
    v <- withCallingHandlers(
      obj$fn(p),
      warning = function(w) {
        .vc3_warn("%s en %s: %s", "%s at %s: %s", obj$symbol, .vc3_format_point(p),
                  conditionMessage(w))
        invokeRestart("muffleWarning")
      })
    if (!is.numeric(v) || is.complex(v) || !is.null(dim(v)) || !length(v)) {
      .vc3_stop("%s debe devolver n\u00fameros reales; en %s devolvi\u00f3 un objeto de clase '%s'.",
                "%s must return real numbers; at %s it returned an object of class '%s'.",
                obj$symbol, .vc3_format_point(p), class(v)[1])
    }
    if (is.na(expected)) expected <- length(v)
    if (length(v) != expected) {
      .vc3_stop("%s devolvi\u00f3 %d valores en %s, pero se esperaban %d.",
                "%s returned %d values at %s, but %d were expected.",
                obj$symbol, length(v), .vc3_format_point(p), expected)
    }
    if (any(!is.finite(v))) {
      .vc3_stop("%s no es finita en %s (vale %s). Revise el dominio.",
                "%s is not finite at %s (value %s). Check the domain.",
                obj$symbol, .vc3_format_point(p), paste(format(v), collapse = ", "))
    }
    if (is.null(out)) out <- matrix(NA_real_, k, expected)
    out[i, ] <- as.double(v)
  }
  if (!inherits(obj, "vc_scalar_field")) colnames(out) <- .vc3_component_names(obj, expected)
  out
}
