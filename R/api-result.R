#' Results of operations
#'
#' Every operation evaluated at points (with `at =`) returns a `vc_result`.
#' It keeps the object it came from, the points, the values, the method used
#' and the steps of the procedure. Four methods show it at different depths:
#'
#' * `print()`: a few lines with the value, the method and a mark when a
#'   numerical check did not pass.
#' * `summary()`: the steps and the full numerical diagnostics of the 2.0
#'   engine (step sizes, refinement tables, notes).
#' * `as.data.frame()` and `as_tibble()`: one row per point, ready for dplyr or
#'   ggplot2.
#' * `vc_value()`: only the number, vector or matrix.
#'
#' `vc_steps()` lists the steps of a result, or of a chain of operations on an
#' object (for example `f |> vc_gradient() |> vc_divergence()`), as a data
#' frame. Each step is written as a formula when the derivative could be
#' computed exactly, or says that it was approximated numerically.
#'
#' @param x,object A `vc_result` (or, for `vc_steps()`, also an object built by
#'   operations such as [vc_gradient()]).
#' @param ... Unused.
#' @return `vc_value()` a number, vector, matrix or list; `vc_steps()` a data
#'   frame with columns `step` and `description`; `as.data.frame()` a data
#'   frame.
#' @examples
#' f <- vc_scalar_field(\(x, y) x^2 * y)
#' g <- f |> vc_gradient(at = c(1, 2))
#' g
#' vc_value(g)
#' vc_steps(g)
#' summary(g)
#' f |> vc_gradient(at = expand.grid(x = 0:1, y = 1:2)) |> as.data.frame()
#' @name vc_result
NULL

# A result with no evaluation points (integrals, theorems, arc length).
.vc3_value_result <- function(op, label, object, value, reliable, method, raw, steps,
                              error = NULL, region_text = NULL, extra_class = NULL,
                              table = NULL, status = NULL) {
  r <- .vc3_result(op, label, object, NULL, list(value), isTRUE(reliable), method,
                   list(raw), steps, TRUE)
  r$error <- error
  r$region_text <- region_text
  r$table <- table
  r$status <- status
  if (!is.null(extra_class)) class(r) <- c(class(r)[1], extra_class, class(r)[-1])
  r
}

.vc3_result <- function(op, label, object, points, values, reliable, methods, raw,
                        steps, single, names = NULL) {
  structure(list(operation = op, label = label, object = object, points = points,
                 values = values, value = if (single) values[[1]] else NULL,
                 reliable = reliable, methods = methods, raw = raw, steps = steps,
                 single = single, names = names),
            class = c(paste0("vc_", op), "vc_result"))
}

.vc3_method_text <- function(method) {
  switch(method,
    symbolic = .vc3_txt("simb\u00f3lico (derivada exacta)", "symbolic (exact derivative)"),
    exact = .vc3_txt("exacto (derivada dada por el usuario)", "exact (derivative supplied by the user)"),
    formula = .vc3_txt("f\u00f3rmula con derivadas exactas", "formula with exact derivatives"),
    adaptive = .vc3_txt("cuadratura adaptativa (motor 2.0)", "adaptive quadrature (2.0 engine)"),
    composed = .vc3_txt("integral de l\u00ednea sobre la frontera e integral doble del rotacional (motor 2.0)",
                        "line integral on the boundary and double integral of the curl (2.0 engine)"),
    engine = .vc3_txt("motor num\u00e9rico de la 2.0", "2.0 numerical engine"),
    evaluation = .vc3_txt("evaluaci\u00f3n directa", "direct evaluation"),
    simpson = .vc3_txt("regla de Simpson (motor 2.0)", "Simpson's rule (2.0 engine)"),
    trapezoid = .vc3_txt("regla del trapecio (motor 2.0)", "trapezoidal rule (2.0 engine)"),
    nested = .vc3_txt("regla de Simpson anidada con refinamiento (motor 2.0)",
                      "nested Simpson rule with refinement (2.0 engine)"),
    central = .vc3_txt("diferencias finitas centrales (motor 2.0)", "central finite differences (2.0 engine)"),
    forward = .vc3_txt("diferencias finitas progresivas, por el borde del dominio (motor 2.0)",
                       "forward finite differences, at the domain border (2.0 engine)"),
    backward = .vc3_txt("diferencias finitas regresivas, por el borde del dominio (motor 2.0)",
                        "backward finite differences, at the domain border (2.0 engine)"),
    method)
}

.vc3_format_value <- function(v) {
  if (is.matrix(v)) return(NULL)
  if (is.logical(v)) return(paste(ifelse(v, .vc3_txt("s\u00ed", "yes"), "no"), collapse = ", "))
  vals <- format(signif(unname(v), 7), trim = TRUE)
  if (length(v) == 1L) vals else paste0("(", paste(vals, collapse = ", "), ")")
}

#' @export
print.vc_result <- function(x, ...) {
  if (is.null(x$points)) {
    cat(x$label, "\n", sep = "")
    if (!is.null(x$region_text)) cat("  ", x$region_text, "\n", sep = "")
    if (!is.null(x$value) && !is.data.frame(x$value)) {
      cat("  ", .vc3_txt("valor:  ", "value:  "), .vc3_format_value(x$value), "\n", sep = "")
    }
    if (!is.null(x$status)) cat("  ", .vc3_txt("estado: ", "status: "), x$status, "\n", sep = "")
    if (!is.null(x$table)) {
      out <- utils::capture.output(print(utils::head(x$table, 12L), row.names = FALSE, digits = 7))
      cat(paste0("  ", out), sep = "\n")
      if (nrow(x$table) > 12L) cat("  ... ", nrow(x$table) - 12L, .vc3_txt(" filas m\u00e1s", " more rows"), "\n", sep = "")
    }
    if (!is.null(x$error)) cat("  ", .vc3_txt("error estimado: ", "estimated error: "),
                               format(signif(x$error, 3)), "\n", sep = "")
  } else if (x$single) {
    p <- x$points[1, ]
    cat(x$label, .vc3_txt(" en ", " at "), .vc3_format_point(p), "\n", sep = "")
    v <- x$value
    if (is.matrix(v)) {
      cat("  ", .vc3_txt("valor:", "value:"), "\n", sep = "")
      out <- utils::capture.output(print(signif(v, 7)))
      cat(paste0("    ", out), sep = "\n")
    } else {
      cat("  ", .vc3_txt("valor:  ", "value:  "), .vc3_format_value(v), "\n", sep = "")
    }
  } else {
    cat(x$label, .vc3_txt(" en ", " at "), nrow(x$points), .vc3_txt(" puntos", " points"), "\n", sep = "")
    df <- as.data.frame(x)
    out <- utils::capture.output(print(utils::head(df, 10L), row.names = FALSE))
    cat(paste0("  ", out), sep = "\n")
    if (nrow(df) > 10L) cat("  ... ", nrow(df) - 10L, .vc3_txt(" filas m\u00e1s", " more rows"), "\n", sep = "")
  }
  methods <- unique(x$methods)
  cat("  ", .vc3_txt("m\u00e9todo: ", "method: "),
      paste(vapply(methods, .vc3_method_text, character(1)), collapse = "; "), "\n", sep = "")
  if (!all(x$reliable)) {
    cat("  \u26a0 ", .vc3_txt("alguna comprobaci\u00f3n num\u00e9rica no pas\u00f3; vea summary()",
                              "some numerical check did not pass; see summary()"), "\n", sep = "")
  }
  invisible(x)
}

#' @rdname vc_result
#' @export
summary.vc_result <- function(object, ...) {
  structure(list(result = object, steps = vc_steps(object)), class = "summary.vc_result")
}

#' @export
print.summary.vc_result <- function(x, ...) {
  r <- x$result
  print(r)
  cat("\n", .vc3_txt("Pasos:", "Steps:"), "\n", sep = "")
  for (i in seq_len(nrow(x$steps))) cat("  ", i, ". ", x$steps$description[i], "\n", sep = "")
  if (is.null(r$points)) {
    raw <- r$raw[[1]]
    if (!is.null(raw)) {
      cat("\n", .vc3_txt("Diagn\u00f3sticos del motor 2.0:", "2.0 engine diagnostics:"), "\n", sep = "")
      keys <- intersect(c("estimate", "error_estimate", "error_indicator", "tolerance",
                          "tolerance_met", "within_tolerance", "status", "difference"), names(raw))
      for (k in keys) cat("  ", k, ": ", paste(format(raw[[k]]), collapse = ", "), "\n", sep = "")
      if (!is.null(raw$note)) cat("  ", raw$note, "\n", sep = "")
    }
    return(invisible(x))
  }
  numeric_points <- which(!vapply(r$raw, is.null, logical(1)))
  if (length(numeric_points)) {
    cat("\n", .vc3_txt("Diagn\u00f3sticos del motor 2.0:", "2.0 engine diagnostics:"), "\n", sep = "")
    for (i in utils::head(numeric_points, 5L)) {
      raw <- r$raw[[i]]
      cat("  ", .vc3_format_point(r$points[i, ]), ": ",
          if (isTRUE(r$reliable[i])) .vc3_txt("comprobaciones superadas", "checks passed") else
            .vc3_txt("alguna comprobaci\u00f3n no pas\u00f3", "some check did not pass"), "\n", sep = "")
      tab <- raw$table %||% raw$diagnostics %||% raw$jacobian$table
      if (is.data.frame(tab)) {
        out <- utils::capture.output(print(tab, row.names = FALSE, digits = 6))
        cat(paste0("    ", out), sep = "\n")
      }
      if (!is.null(raw$note)) cat("    ", raw$note, "\n", sep = "")
    }
    if (length(numeric_points) > 5L) {
      cat("  ... ", .vc3_txt("use r$raw para ver todos los puntos", "use r$raw to see every point"), "\n", sep = "")
    }
  }
  invisible(x)
}

#' @rdname vc_result
#' @export
vc_value <- function(x, ...) UseMethod("vc_value")

#' @export
vc_value.default <- function(x, ...) x

#' @export
vc_value.vc_result <- function(x, ...) {
  if (x$single || is.null(x$points)) return(x$value)
  v1 <- x$values[[1]]
  if (is.matrix(v1)) return(x$values)
  if (length(v1) == 1L) return(vapply(x$values, function(v) unname(v), numeric(1)))
  out <- do.call(rbind, x$values)
  rownames(out) <- NULL
  out
}

.vc3_flatten_names <- function(x, v) {
  if (is.matrix(v)) {
    rn <- rownames(v); cn <- colnames(v)
    pre <- if (x$operation == "hessian") paste0(x$object$symbol, "_") else ""
    return(as.vector(outer(rn, cn, function(a, b) paste0(pre, if (pre == "") paste0(a, "_", b) else paste0(a, b)))))
  }
  if (length(v) == 1L) return("value")
  x$names %||% names(v) %||% paste0("v", seq_along(v))
}

#' @rdname vc_result
#' @param row.names,optional Ignored; present for compatibility with the generic.
#' @export
as.data.frame.vc_result <- function(x, row.names = NULL, optional = FALSE, ...) {
  if (is.null(x$points)) {
    if (!is.null(x$table)) return(x$table)
    v <- x$value
    out <- as.data.frame(as.list(if (length(v) == 1L) c(value = unname(v)) else v))
    out$reliable <- all(x$reliable)
    return(out)
  }
  pts <- as.data.frame(x$points)
  vals <- do.call(rbind, lapply(x$values, function(v) as.vector(v)))
  colnames(vals) <- .vc3_flatten_names(x, x$values[[1]])
  out <- cbind(pts, as.data.frame(vals))
  out$reliable <- x$reliable
  out
}

#' @rawNamespace if (getRversion() >= "3.6.0") S3method(tibble::as_tibble, vc_result)
as_tibble.vc_result <- function(x, ...) {
  if (!requireNamespace("tibble", quietly = TRUE)) {
    .vc3_stop("Instale el paquete tibble para usar as_tibble().",
              "Install the tibble package to use as_tibble().")
  }
  tibble::as_tibble(as.data.frame(x))
}

#' @rdname vc_result
#' @export
vc_steps <- function(x, ...) UseMethod("vc_steps")

#' @export
vc_steps.default <- function(x, ...) {
  .vc3_stop("vc_steps() necesita un resultado o un objeto obtenido con operaciones.",
            "vc_steps() needs a result or an object obtained through operations.")
}

#' @export
vc_steps.vc_result <- function(x, ...) .vc3_steps_df(x$steps)

#' @export
vc_steps.vc_object <- function(x, ...) {
  if (is.null(x$history)) {
    return(.vc3_steps_df(paste0(.vc3_txt("Se define ", "Define "), .vc3_rule_text(x))))
  }
  .vc3_steps_df(x$history)
}

.vc3_steps_df <- function(steps) {
  data.frame(step = seq_along(steps), description = unlist(steps), stringsAsFactors = FALSE)
}
