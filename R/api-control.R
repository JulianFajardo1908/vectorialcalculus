#' Numerical settings shared by every operation
#'
#' `vc_control()` groups in one object the numerical settings that version 2.0
#' spread over many argument names (`atol`, `abs_tol`, `h`, `hessian_h`,
#' `n_outer`, ...). Every operation of the package accepts `control = vc_control(...)`,
#' so public functions keep a short signature.
#'
#' @param tol Absolute tolerance used by convergence and stability checks.
#'   `NULL` keeps the default of each operation.
#' @param rel_tol Relative tolerance used by the same checks. `NULL` keeps the
#'   default of each operation (for derivatives, `1e-4`; for integrals, `1e-8`).
#' @param h Initial finite-difference step. `NULL` lets each operation choose
#'   a step from the scale of the point, as the 2.0 engine does.
#' @param n Number of quadrature cells or sample points. `NULL` keeps the
#'   default of each operation.
#' @param warn Logical; whether operations also raise an R warning when a
#'   numerical check fails. Results always record and print the outcome of
#'   their checks, so the default is `FALSE`.
#' @return An object of class `vc_control`.
#' @examples
#' vc_control()
#' vc_control(tol = 1e-10, h = 1e-4)
#' @export
vc_control <- function(tol = NULL, rel_tol = NULL, h = NULL, n = NULL, warn = FALSE) {
  if (!is.null(tol) && (!.vc3_is_number(tol) || !is.finite(tol) || tol < 0)) {
    .vc3_stop("'tol' debe ser un n\u00famero finito no negativo.",
              "'tol' must be a nonnegative finite number.")
  }
  if (!is.null(rel_tol) && (!.vc3_is_number(rel_tol) || !is.finite(rel_tol) || rel_tol < 0)) {
    .vc3_stop("'rel_tol' debe ser un n\u00famero finito no negativo.",
              "'rel_tol' must be a nonnegative finite number.")
  }
  if (identical(as.double(tol), 0) && identical(as.double(rel_tol), 0)) {
    .vc3_stop("'tol' y 'rel_tol' no pueden ser ambas cero.",
              "'tol' and 'rel_tol' cannot both be zero.")
  }
  if (!is.null(h) && (!.vc3_is_number(h) || !is.finite(h) || h <= 0)) {
    .vc3_stop("'h' debe ser NULL o un n\u00famero positivo finito.",
              "'h' must be NULL or a positive finite number.")
  }
  if (!is.null(n) && (!.vc3_is_number(n) || !is.finite(n) || n < 1 || n != round(n))) {
    .vc3_stop("'n' debe ser NULL o un entero positivo.",
              "'n' must be NULL or a positive integer.")
  }
  if (!is.logical(warn) || length(warn) != 1L || is.na(warn)) {
    .vc3_stop("'warn' debe ser TRUE o FALSE.", "'warn' must be TRUE or FALSE.")
  }
  num <- function(z) if (is.null(z)) NULL else as.double(z)
  structure(list(tol = num(tol), rel_tol = num(rel_tol),
                 h = if (is.null(h)) NULL else as.double(h),
                 n = if (is.null(n)) NULL else as.integer(n), warn = warn),
            class = "vc_control")
}

.vc3_control <- function(control) {
  if (is.null(control)) return(vc_control())
  if (!inherits(control, "vc_control")) {
    .vc3_stop("'control' debe crearse con vc_control().",
              "'control' must be created with vc_control().")
  }
  control
}

#' @export
print.vc_control <- function(x, ...) {
  auto <- .vc3_txt("autom\u00e1tico", "automatic")
  cat("<vc_control>\n")
  cat("  tol:     ", if (is.null(x$tol)) auto else format(x$tol), "\n", sep = "")
  cat("  rel_tol: ", if (is.null(x$rel_tol)) auto else format(x$rel_tol), "\n", sep = "")
  cat("  h:       ", if (is.null(x$h)) auto else format(x$h), "\n", sep = "")
  cat("  n:       ", if (is.null(x$n)) auto else format(x$n), "\n", sep = "")
  cat("  warn:    ", x$warn, "\n", sep = "")
  invisible(x)
}
